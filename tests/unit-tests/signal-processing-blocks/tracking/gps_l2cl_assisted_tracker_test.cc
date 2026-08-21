/*!
 * \file gps_l2cl_assisted_tracker_test.cc
 * \brief Unit tests for CM-assisted GPS L2CL acquisition and tracking.
 *
 * SPDX-License-Identifier: GPL-3.0-or-later
 */

#include "GPS_L2C.h"
#include "gps_l2c_signal_replica.h"
#include "gps_l2cl_assisted_tracker.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <cstdint>
#include <vector>


namespace
{
std::vector<gr_complex> make_segment(const std::vector<float>& code, int32_t segment)
{
    std::vector<gr_complex> observation(GPS_L2_L_SEGMENT_LENGTH_CHIPS);
    const int32_t start = segment * GPS_L2_L_SEGMENT_LENGTH_CHIPS;
    for (int32_t chip = 0; chip < GPS_L2_L_SEGMENT_LENGTH_CHIPS; ++chip)
        {
            observation[chip] = gr_complex(2.0F * code[start + chip], -0.5F * code[start + chip]);
        }
    return observation;
}
}  // namespace


TEST(GpsL2clAssistedTrackerTest, AcquiresAndTracksACompleteClPeriod)
{
    Gps_L2cl_Assisted_Tracker_Conf conf{};
    conf.acquisition_epochs = GPS_L2_L_NUM_SEGMENTS;
    Gps_L2cl_Assisted_Tracker tracker(conf);
    tracker.reset(28U, 1000.0);

    std::vector<float> code(GPS_L2_L_CODE_LENGTH_CHIPS);
    gps_l2c_l_code_gen_float(code, 28U);
    Gps_L2cl_Tracking_Result result{};
    for (int32_t epoch = 0; epoch < GPS_L2_L_NUM_SEGMENTS; ++epoch)
        {
            const auto observation = make_segment(code, epoch);
            result = tracker.process_observation(
                observation.data(), observation.size(),
                static_cast<uint64_t>((epoch + 1) * 20), true,
                static_cast<uint64_t>(epoch * 20));
        }

    EXPECT_EQ(result.state, Gps_L2cl_Tracking_State::tracking);
    EXPECT_TRUE(result.just_locked);
    EXPECT_EQ(result.segment_at_reference_epoch, 0);
    EXPECT_EQ(result.observed_segment, 74);
    EXPECT_EQ(result.expected_tow_segment, 74);
    EXPECT_EQ(result.segment_delta, 0);
    EXPECT_GT(result.acquisition_score, 0.99F);
    EXPECT_GT(result.acquisition_peak_ratio, 10.0F);

    const auto wrapped_observation = make_segment(code, 0);
    result = tracker.process_observation(
        wrapped_observation.data(), wrapped_observation.size(), 1520U, true, 1500U);
    EXPECT_EQ(result.state, Gps_L2cl_Tracking_State::tracking);
    EXPECT_EQ(result.observed_segment, 0);
    EXPECT_EQ(result.expected_tow_segment, 0);
    EXPECT_EQ(result.fine_chip_offset, 0);
    EXPECT_GT(result.prompt_score, 0.99F);
}


TEST(GpsL2clAssistedTrackerTest, ReportsAStableCnavSegmentOffset)
{
    Gps_L2cl_Assisted_Tracker_Conf conf{};
    conf.acquisition_epochs = GPS_L2_L_NUM_SEGMENTS;
    Gps_L2cl_Assisted_Tracker tracker(conf);
    tracker.reset(10U, 1000.0);

    std::vector<float> code(GPS_L2_L_CODE_LENGTH_CHIPS);
    gps_l2c_l_code_gen_float(code, 10U);
    Gps_L2cl_Tracking_Result result{};
    constexpr int32_t offset_segments = 11;
    for (int32_t epoch = 0; epoch < GPS_L2_L_NUM_SEGMENTS; ++epoch)
        {
            const int32_t segment = (offset_segments + epoch) % GPS_L2_L_NUM_SEGMENTS;
            const auto observation = make_segment(code, segment);
            result = tracker.process_observation(
                observation.data(), observation.size(),
                static_cast<uint64_t>((epoch + 1) * 20), true,
                static_cast<uint64_t>(epoch * 20));
        }

    EXPECT_EQ(result.state, Gps_L2cl_Tracking_State::tracking);
    EXPECT_EQ(result.segment_at_reference_epoch, offset_segments);
    EXPECT_EQ(result.observed_segment, 10);
    EXPECT_EQ(result.expected_tow_segment, 74);
    EXPECT_EQ(result.segment_delta, offset_segments);
}


TEST(GpsL2clAssistedTrackerTest, ReturnsToAcquisitionAfterContinuityLoss)
{
    Gps_L2cl_Assisted_Tracker_Conf conf{};
    conf.acquisition_epochs = 3U;
    conf.max_lock_fail = 2U;
    Gps_L2cl_Assisted_Tracker tracker(conf);
    tracker.reset(28U, 1000.0);

    std::vector<float> code(GPS_L2_L_CODE_LENGTH_CHIPS);
    gps_l2c_l_code_gen_float(code, 28U);
    Gps_L2cl_Tracking_Result result{};
    for (int32_t epoch = 0; epoch < 3; ++epoch)
        {
            const auto observation = make_segment(code, epoch);
            result = tracker.process_observation(
                observation.data(), observation.size(),
                static_cast<uint64_t>((epoch + 1) * 20), false, 0U);
        }
    ASSERT_EQ(result.state, Gps_L2cl_Tracking_State::tracking);

    std::vector<gr_complex> empty_observation(GPS_L2_L_SEGMENT_LENGTH_CHIPS, gr_complex(0.0F, 0.0F));
    for (int32_t epoch = 3; epoch < 6; ++epoch)
        {
            result = tracker.process_observation(
                empty_observation.data(), empty_observation.size(),
                static_cast<uint64_t>((epoch + 1) * 20), false, 0U);
        }
    EXPECT_EQ(result.state, Gps_L2cl_Tracking_State::acquiring);
    EXPECT_TRUE(result.just_lost);
}
