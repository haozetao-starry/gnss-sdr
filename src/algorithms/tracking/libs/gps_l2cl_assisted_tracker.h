/*!
 * \file gps_l2cl_assisted_tracker.h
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

#ifndef GNSS_SDR_GPS_L2CL_ASSISTED_TRACKER_H
#define GNSS_SDR_GPS_L2CL_ASSISTED_TRACKER_H

#include <gnuradio/gr_complex.h>
#include <volk_gnsssdr/volk_gnsssdr_alloc.h>
#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>


struct Gps_L2cl_Assisted_Tracker_Conf
{
    uint32_t acquisition_epochs{24U};
    uint32_t max_lock_fail{10U};
    int32_t fine_chip_search{2};
    float acquisition_min_score{0.02F};
    float acquisition_min_peak_ratio{1.5F};
    float tracking_min_score{0.015F};
    float slot_guard_fraction{0.10F};
};


enum class Gps_L2cl_Tracking_State : uint8_t
{
    disabled = 0,
    acquiring = 1,
    tracking = 2
};


struct Gps_L2cl_Tracking_Result
{
    uint64_t sample_stamp{};
    uint64_t tow_ms{};
    uint32_t acquisition_epoch_count{};
    Gps_L2cl_Tracking_State state{Gps_L2cl_Tracking_State::disabled};
    int32_t segment_at_reference_epoch{-1};
    int32_t observed_segment{-1};
    int32_t expected_tow_segment{-1};
    int32_t segment_delta{};
    int32_t fine_chip_offset{};
    float acquisition_score{};
    float acquisition_peak_ratio{};
    float early_score{};
    float prompt_score{};
    float late_score{};
    float candidate_median{};
    bool tow_valid{};
    bool just_locked{};
    bool just_lost{};
};


class Gps_L2cl_Assisted_Tracker
{
public:
    explicit Gps_L2cl_Assisted_Tracker(const Gps_L2cl_Assisted_Tracker_Conf& conf = {});

    void configure(const Gps_L2cl_Assisted_Tracker_Conf& conf);
    void reset(uint32_t prn, double sample_rate_sps);
    void disable();

    Gps_L2cl_Tracking_Result process_samples(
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
        uint64_t tow_ms);

    Gps_L2cl_Tracking_Result process_observation(
        const gr_complex* observation,
        std::size_t observation_length,
        uint64_t sample_stamp,
        bool tow_valid,
        uint64_t tow_ms);

    Gps_L2cl_Tracking_State state() const { return d_state; }
    static const char* state_name(Gps_L2cl_Tracking_State state);

private:
    gr_complex correlate_segment(const gr_complex* observation, int32_t segment, int32_t chip_offset) const;
    Gps_L2cl_Tracking_Result make_result(uint64_t sample_stamp, bool tow_valid, uint64_t tow_ms) const;
    void clear_acquisition(uint64_t reference_sample_stamp);
    int64_t epoch_step(uint64_t sample_stamp) const;
    static int32_t wrap_segment(int64_t segment);
    static int32_t signed_segment_delta(int32_t observed, int32_t expected);

    Gps_L2cl_Assisted_Tracker_Conf d_conf;
    Gps_L2cl_Tracking_State d_state{Gps_L2cl_Tracking_State::disabled};
    volk_gnsssdr::vector<float> d_cl_code;
    volk_gnsssdr::vector<gr_complex> d_observation;
    std::vector<uint16_t> d_observation_counts;
    std::array<double, 75> d_sequence_score_power{};
    std::array<float, 75> d_candidate_scores{};
    double d_sample_rate_sps{};
    uint64_t d_reference_sample_stamp{};
    uint64_t d_last_sample_stamp{};
    uint32_t d_prn{};
    uint32_t d_acquisition_epoch_count{};
    uint32_t d_lock_fail_count{};
    int32_t d_segment_at_reference_epoch{-1};
    float d_acquisition_score{};
    float d_acquisition_peak_ratio{};
};


#endif  // GNSS_SDR_GPS_L2CL_ASSISTED_TRACKER_H
