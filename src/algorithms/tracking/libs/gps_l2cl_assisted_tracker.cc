/*!
 * \file gps_l2cl_assisted_tracker.cc
 * \brief CM-assisted GPS L2CL acquisition and continuity tracking.
 *
 * -----------------------------------------------------------------------------
 *
 * GNSS-SDR is a Global Navigation Satellite System software-defined receiver.
 * This file is part of GNSS-SDR.
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * -----------------------------------------------------------------------------
 */

#include "gps_l2cl_assisted_tracker.h"
#include "GPS_L2C.h"
#include "gps_l2c_signal_replica.h"
#include <volk/volk.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <numeric>


namespace
{
constexpr int32_t L2CL_NUM_SEGMENTS = GPS_L2_L_NUM_SEGMENTS;
constexpr int32_t L2CL_SEGMENT_CHIPS = GPS_L2_L_SEGMENT_LENGTH_CHIPS;
constexpr int32_t L2C_PHYSICAL_SLOTS_PER_EPOCH = 2 * GPS_L2_L_SEGMENT_LENGTH_CHIPS;
constexpr double L2CL_EPOCH_SECONDS = GPS_L2_M_PERIOD_S;


float clamp_guard(float guard)
{
    return std::max(0.0F, std::min(0.49F, guard));
}


float magnitude_median(std::array<float, L2CL_NUM_SEGMENTS> values)
{
    const auto middle = values.begin() + values.size() / 2;
    std::nth_element(values.begin(), middle, values.end());
    return *middle;
}
}  // namespace


Gps_L2cl_Assisted_Tracker::Gps_L2cl_Assisted_Tracker(const Gps_L2cl_Assisted_Tracker_Conf& conf)
{
    configure(conf);
}


void Gps_L2cl_Assisted_Tracker::configure(const Gps_L2cl_Assisted_Tracker_Conf& conf)
{
    d_conf = conf;
    d_conf.acquisition_epochs = std::max(1U, d_conf.acquisition_epochs);
    d_conf.max_lock_fail = std::max(1U, d_conf.max_lock_fail);
    d_conf.fine_chip_search = std::max(0, std::min(16, d_conf.fine_chip_search));
    d_conf.acquisition_min_score = std::max(0.0F, d_conf.acquisition_min_score);
    d_conf.acquisition_min_peak_ratio = std::max(1.0F, d_conf.acquisition_min_peak_ratio);
    d_conf.tracking_min_score = std::max(0.0F, d_conf.tracking_min_score);
    d_conf.slot_guard_fraction = clamp_guard(d_conf.slot_guard_fraction);
}


void Gps_L2cl_Assisted_Tracker::reset(uint32_t prn, double sample_rate_sps)
{
    d_prn = prn;
    d_sample_rate_sps = sample_rate_sps;
    d_cl_code.resize(GPS_L2_L_CODE_LENGTH_CHIPS);
    gps_l2c_l_code_gen_float(d_cl_code, prn);
    d_observation.resize(GPS_L2_L_SEGMENT_LENGTH_CHIPS, gr_complex(0.0F, 0.0F));
    d_observation_counts.resize(GPS_L2_L_SEGMENT_LENGTH_CHIPS, 0U);
    d_state = Gps_L2cl_Tracking_State::acquiring;
    d_segment_at_reference_epoch = -1;
    d_last_sample_stamp = 0U;
    d_lock_fail_count = 0U;
    clear_acquisition(0U);
}


void Gps_L2cl_Assisted_Tracker::disable()
{
    d_state = Gps_L2cl_Tracking_State::disabled;
    d_prn = 0U;
    d_cl_code.clear();
    d_observation.clear();
    d_observation_counts.clear();
}


const char* Gps_L2cl_Assisted_Tracker::state_name(Gps_L2cl_Tracking_State state)
{
    switch (state)
        {
        case Gps_L2cl_Tracking_State::disabled:
            return "disabled";
        case Gps_L2cl_Tracking_State::acquiring:
            return "acquiring";
        case Gps_L2cl_Tracking_State::tracking:
            return "tracking";
        }
    return "unknown";
}


void Gps_L2cl_Assisted_Tracker::clear_acquisition(uint64_t reference_sample_stamp)
{
    d_sequence_score_power.fill(0.0);
    d_candidate_scores.fill(0.0F);
    d_reference_sample_stamp = reference_sample_stamp;
    d_acquisition_epoch_count = 0U;
    d_acquisition_score = 0.0F;
    d_acquisition_peak_ratio = 0.0F;
}


int32_t Gps_L2cl_Assisted_Tracker::wrap_segment(int64_t segment)
{
    segment %= L2CL_NUM_SEGMENTS;
    if (segment < 0)
        {
            segment += L2CL_NUM_SEGMENTS;
        }
    return static_cast<int32_t>(segment);
}


int32_t Gps_L2cl_Assisted_Tracker::signed_segment_delta(int32_t observed, int32_t expected)
{
    int32_t delta = wrap_segment(static_cast<int64_t>(observed) - expected);
    if (delta > L2CL_NUM_SEGMENTS / 2)
        {
            delta -= L2CL_NUM_SEGMENTS;
        }
    return delta;
}


int64_t Gps_L2cl_Assisted_Tracker::epoch_step(uint64_t sample_stamp) const
{
    if (d_sample_rate_sps <= 0.0 || sample_stamp < d_reference_sample_stamp)
        {
            return 0;
        }
    const double nominal_epoch_samples = L2CL_EPOCH_SECONDS * d_sample_rate_sps;
    return static_cast<int64_t>(std::llround(
        static_cast<double>(sample_stamp - d_reference_sample_stamp) / nominal_epoch_samples));
}


gr_complex Gps_L2cl_Assisted_Tracker::correlate_segment(
    const gr_complex* observation,
    int32_t segment,
    int32_t chip_offset) const
{
    const int64_t code_length = GPS_L2_L_CODE_LENGTH_CHIPS;
    int64_t start = static_cast<int64_t>(wrap_segment(segment)) * L2CL_SEGMENT_CHIPS + chip_offset;
    start %= code_length;
    if (start < 0)
        {
            start += code_length;
        }

    const int32_t first_length = static_cast<int32_t>(std::min<int64_t>(L2CL_SEGMENT_CHIPS, code_length - start));
    gr_complex result(0.0F, 0.0F);
    volk_32fc_32f_dot_prod_32fc(
        reinterpret_cast<lv_32fc_t*>(&result),
        reinterpret_cast<const lv_32fc_t*>(observation),
        d_cl_code.data() + start,
        static_cast<unsigned int>(first_length));
    if (first_length < L2CL_SEGMENT_CHIPS)
        {
            gr_complex wrapped_result(0.0F, 0.0F);
            volk_32fc_32f_dot_prod_32fc(
                reinterpret_cast<lv_32fc_t*>(&wrapped_result),
                reinterpret_cast<const lv_32fc_t*>(observation + first_length),
                d_cl_code.data(),
                static_cast<unsigned int>(L2CL_SEGMENT_CHIPS - first_length));
            result += wrapped_result;
        }
    return result;
}


Gps_L2cl_Tracking_Result Gps_L2cl_Assisted_Tracker::make_result(
    uint64_t sample_stamp,
    bool tow_valid,
    uint64_t tow_ms) const
{
    Gps_L2cl_Tracking_Result result{};
    result.sample_stamp = sample_stamp;
    result.tow_ms = tow_ms;
    result.tow_valid = tow_valid;
    result.state = d_state;
    result.acquisition_epoch_count = d_acquisition_epoch_count;
    result.segment_at_reference_epoch = d_segment_at_reference_epoch;
    result.acquisition_score = d_acquisition_score;
    result.acquisition_peak_ratio = d_acquisition_peak_ratio;
    if (d_segment_at_reference_epoch >= 0)
        {
            result.observed_segment = wrap_segment(d_segment_at_reference_epoch + epoch_step(sample_stamp));
        }
    if (tow_valid)
        {
            result.expected_tow_segment = static_cast<int32_t>((tow_ms / 20U) % L2CL_NUM_SEGMENTS);
            if (result.observed_segment >= 0)
                {
                    result.segment_delta = signed_segment_delta(result.observed_segment, result.expected_tow_segment);
                }
        }
    return result;
}


Gps_L2cl_Tracking_Result Gps_L2cl_Assisted_Tracker::process_samples(
    const gr_complex* input_samples,
    int32_t signal_length_samples,
    float rem_carrier_phase_rad,
    float carrier_phase_step_rad,
    float carrier_phase_rate_step_rad,
    float rem_component_code_phase_chips,
    float component_code_phase_step_chips,
    float component_code_phase_rate_step_chips,
    uint64_t sample_stamp,
    bool tow_valid,
    uint64_t tow_ms)
{
    if (d_state == Gps_L2cl_Tracking_State::disabled || input_samples == nullptr || signal_length_samples <= 0)
        {
            return make_result(sample_stamp, tow_valid, tow_ms);
        }

    std::fill(d_observation.begin(), d_observation.end(), gr_complex(0.0F, 0.0F));
    std::fill(d_observation_counts.begin(), d_observation_counts.end(), 0U);

    std::complex<double> dc_accumulator(0.0, 0.0);
    for (int32_t index = 0; index < signal_length_samples; ++index)
        {
            dc_accumulator += static_cast<std::complex<double>>(input_samples[index]);
        }
    const gr_complex dc = static_cast<gr_complex>(dc_accumulator / static_cast<double>(signal_length_samples));

    gr_complex carrier = std::exp(gr_complex(0.0F, -rem_carrier_phase_rad));
    gr_complex carrier_increment = std::exp(gr_complex(0.0F, -carrier_phase_step_rad));
    const gr_complex carrier_increment_rate = std::exp(gr_complex(0.0F, -carrier_phase_rate_step_rad));
    double physical_slot_phase = 2.0 * static_cast<double>(rem_component_code_phase_chips);
    double physical_slot_step = 2.0 * static_cast<double>(component_code_phase_step_chips);
    const double physical_slot_step_rate = 2.0 * static_cast<double>(component_code_phase_rate_step_chips);

    for (int32_t index = 0; index < signal_length_samples; ++index)
        {
            const double slot_floor = std::floor(physical_slot_phase);
            const double fractional_slot = physical_slot_phase - slot_floor;
            int64_t physical_slot = static_cast<int64_t>(slot_floor) % L2C_PHYSICAL_SLOTS_PER_EPOCH;
            if (physical_slot < 0)
                {
                    physical_slot += L2C_PHYSICAL_SLOTS_PER_EPOCH;
                }
            if ((physical_slot & 1) != 0 &&
                fractional_slot >= d_conf.slot_guard_fraction &&
                fractional_slot < 1.0 - d_conf.slot_guard_fraction)
                {
                    const int32_t component_chip = static_cast<int32_t>(physical_slot / 2);
                    d_observation[component_chip] += (input_samples[index] - dc) * carrier;
                    if (d_observation_counts[component_chip] < std::numeric_limits<uint16_t>::max())
                        {
                            ++d_observation_counts[component_chip];
                        }
                }

            carrier *= carrier_increment;
            carrier_increment *= carrier_increment_rate;
            if ((index & 255) == 255)
                {
                    const float carrier_norm = std::abs(carrier);
                    const float increment_norm = std::abs(carrier_increment);
                    if (carrier_norm > 0.0F)
                        {
                            carrier /= carrier_norm;
                        }
                    if (increment_norm > 0.0F)
                        {
                            carrier_increment /= increment_norm;
                        }
                }
            physical_slot_phase += physical_slot_step;
            physical_slot_step += physical_slot_step_rate;
        }

    gr_complex observation_mean(0.0F, 0.0F);
    for (int32_t chip = 0; chip < L2CL_SEGMENT_CHIPS; ++chip)
        {
            if (d_observation_counts[chip] > 0U)
                {
                    d_observation[chip] /= static_cast<float>(d_observation_counts[chip]);
                }
            observation_mean += d_observation[chip];
        }
    observation_mean /= static_cast<float>(L2CL_SEGMENT_CHIPS);
    for (auto& value : d_observation)
        {
            value -= observation_mean;
        }

    return process_observation(
        d_observation.data(),
        d_observation.size(),
        sample_stamp,
        tow_valid,
        tow_ms);
}


Gps_L2cl_Tracking_Result Gps_L2cl_Assisted_Tracker::process_observation(
    const gr_complex* observation,
    std::size_t observation_length,
    uint64_t sample_stamp,
    bool tow_valid,
    uint64_t tow_ms)
{
    if (d_state == Gps_L2cl_Tracking_State::disabled || observation == nullptr || observation_length != L2CL_SEGMENT_CHIPS)
        {
            return make_result(sample_stamp, tow_valid, tow_ms);
        }

    if (d_reference_sample_stamp == 0U)
        {
            d_reference_sample_stamp = sample_stamp;
        }
    if (d_last_sample_stamp != 0U && sample_stamp <= d_last_sample_stamp)
        {
            clear_acquisition(sample_stamp);
            d_state = Gps_L2cl_Tracking_State::acquiring;
            d_segment_at_reference_epoch = -1;
        }
    d_last_sample_stamp = sample_stamp;

    double observation_energy = 0.0;
    for (std::size_t chip = 0; chip < observation_length; ++chip)
        {
            observation_energy += std::norm(observation[chip]);
        }
    const double denominator = std::sqrt(static_cast<double>(L2CL_SEGMENT_CHIPS) * observation_energy);
    if (denominator <= std::numeric_limits<double>::epsilon())
        {
            auto result = make_result(sample_stamp, tow_valid, tow_ms);
            if (d_state == Gps_L2cl_Tracking_State::tracking && ++d_lock_fail_count > d_conf.max_lock_fail)
                {
                    result.just_lost = true;
                    d_state = Gps_L2cl_Tracking_State::acquiring;
                    d_segment_at_reference_epoch = -1;
                    clear_acquisition(sample_stamp);
                    result.state = d_state;
                }
            return result;
        }

    const int64_t step = epoch_step(sample_stamp);
    if (d_state == Gps_L2cl_Tracking_State::acquiring)
        {
            for (int32_t segment = 0; segment < L2CL_NUM_SEGMENTS; ++segment)
                {
                    const float score = static_cast<float>(std::abs(correlate_segment(observation, segment, 0)) / denominator);
                    d_candidate_scores[segment] = score;
                    const int32_t base_segment = wrap_segment(static_cast<int64_t>(segment) - step);
                    d_sequence_score_power[base_segment] += static_cast<double>(score) * score;
                }
            ++d_acquisition_epoch_count;

            std::array<float, L2CL_NUM_SEGMENTS> sequence_scores{};
            for (int32_t segment = 0; segment < L2CL_NUM_SEGMENTS; ++segment)
                {
                    sequence_scores[segment] = static_cast<float>(
                        std::sqrt(d_sequence_score_power[segment] / d_acquisition_epoch_count));
                }
            const auto best_iterator = std::max_element(sequence_scores.begin(), sequence_scores.end());
            const int32_t best_segment = static_cast<int32_t>(std::distance(sequence_scores.begin(), best_iterator));
            const float best_score = *best_iterator;
            sequence_scores[best_segment] = 0.0F;
            const float second_score = *std::max_element(sequence_scores.begin(), sequence_scores.end());
            d_acquisition_score = best_score;
            d_acquisition_peak_ratio = second_score > 0.0F ? best_score / second_score : std::numeric_limits<float>::infinity();

            auto result = make_result(sample_stamp, tow_valid, tow_ms);
            result.candidate_median = magnitude_median(d_candidate_scores);
            result.prompt_score = d_candidate_scores[wrap_segment(static_cast<int64_t>(best_segment) + step)];
            if (d_acquisition_epoch_count >= d_conf.acquisition_epochs)
                {
                    if (d_acquisition_score >= d_conf.acquisition_min_score &&
                        d_acquisition_peak_ratio >= d_conf.acquisition_min_peak_ratio)
                        {
                            d_segment_at_reference_epoch = best_segment;
                            d_state = Gps_L2cl_Tracking_State::tracking;
                            d_lock_fail_count = 0U;
                            result = make_result(sample_stamp, tow_valid, tow_ms);
                            result.just_locked = true;
                            result.prompt_score = d_candidate_scores[result.observed_segment];
                            result.candidate_median = magnitude_median(d_candidate_scores);
                        }
                    else
                        {
                            clear_acquisition(sample_stamp);
                        }
                }
            return result;
        }

    auto result = make_result(sample_stamp, tow_valid, tow_ms);
    float best_fine_score = -1.0F;
    for (int32_t offset = -d_conf.fine_chip_search; offset <= d_conf.fine_chip_search; ++offset)
        {
            const float score = static_cast<float>(std::abs(correlate_segment(observation, result.observed_segment, offset)) / denominator);
            if (offset == -1)
                {
                    result.early_score = score;
                }
            else if (offset == 0)
                {
                    result.prompt_score = score;
                }
            else if (offset == 1)
                {
                    result.late_score = score;
                }
            if (score > best_fine_score)
                {
                    best_fine_score = score;
                    result.fine_chip_offset = offset;
                }
        }

    if (result.prompt_score < d_conf.tracking_min_score)
        {
            ++d_lock_fail_count;
        }
    else if (d_lock_fail_count > 0U)
        {
            --d_lock_fail_count;
        }
    if (d_lock_fail_count > d_conf.max_lock_fail)
        {
            result.just_lost = true;
            d_state = Gps_L2cl_Tracking_State::acquiring;
            d_segment_at_reference_epoch = -1;
            clear_acquisition(sample_stamp);
            result.state = d_state;
        }
    return result;
}
