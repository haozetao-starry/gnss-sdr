/*!
 * \file GPS_L2C.h
 * \brief  Defines system parameters for GPS L2C signal
 * \author Javier Arribas, 2015. jarribas(at)cttc.es
 *
 * -----------------------------------------------------------------------------
 *
 * GNSS-SDR is a Global Navigation Satellite System software-defined receiver.
 * This file is part of GNSS-SDR.
 *
 * Copyright (C) 2010-2020  (see AUTHORS file for a list of contributors)
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * -----------------------------------------------------------------------------
 */


#ifndef GNSS_SDR_GPS_L2C_H
#define GNSS_SDR_GPS_L2C_H


#include "GPS_CNAV.h"
#include "gnss_frequencies.h"
#include <cstdint>
#include <utility>  // std::pair
#include <vector>

/** \addtogroup Core
 * \{ */
/** \addtogroup System_Parameters
 * \{ */


// carrier and code frequencies
constexpr double GPS_L2_FREQ_HZ = FREQ2;                                                 //!< L2 [Hz]
constexpr double GPS_L2_L_PERIOD_S = 1.5;                                                //!< GPS L2 L code period [seconds]
constexpr double GPS_L2_M_CODE_RATE_CPS = 0.5115e6;                                      //!< GPS L2 M code rate [chips/s]
constexpr double GPS_L2_M_CODE_RATE_L_ZEROED_CPS = 1.023e6;                              //!< GPS L2 M code rate with L2 M Zeroed [chips/s]
constexpr double GPS_L2_M_PERIOD_S = 0.02;                                               //!< GPS L2 M code period [seconds]
constexpr double GPS_L2_L_CODE_RATE_CPS = 0.5115e6;                                      //!< GPS L2 L code rate [chips/s]
constexpr uint32_t GPS_L2_M_CODE_PERIOD_MS = 20;                                         //!<  GPS L2 L code period [ms]
constexpr int32_t GPS_L2_M_CODE_LENGTH_CHIPS = 10230;                                    //!< GPS L2 M code length [chips]
constexpr int32_t GPS_L2_M_CODE_LENGTH_CHIPS_L_ZEROED = 2 * GPS_L2_M_CODE_LENGTH_CHIPS;  //!< GPS L2 M code length with L2 CL zeroed [chips]
constexpr int32_t GPS_L2_L_CODE_LENGTH_CHIPS = 767250;                                   //!< GPS L2 L code length [chips]
constexpr int32_t GPS_L2_L_SEGMENT_LENGTH_CHIPS = GPS_L2_M_CODE_LENGTH_CHIPS;             //!< GPS L2 L segment length aligned to one CM period [chips]
constexpr int32_t GPS_L2_L_NUM_SEGMENTS = GPS_L2_L_CODE_LENGTH_CHIPS / GPS_L2_L_SEGMENT_LENGTH_CHIPS;  //!< Number of 20-ms segments in one CL period
constexpr int32_t GPS_L2_CNAV_DATA_PAGE_BITS = 300;                                      //!< GPS L2 CNAV page length, including preamble and CRC [bits]
constexpr int32_t GPS_L2_SYMBOLS_PER_BIT = 2;
constexpr int32_t GPS_L2_SAMPLES_PER_SYMBOL = 1;
constexpr int32_t GPS_L2_CNAV_DATA_PAGE_SYMBOLS = 600;
constexpr int32_t GPS_L2_CNAV_DATA_PAGE_DURATION_S = 12;

constexpr int32_t GPS_L2C_HISTORY_DEEP = 5;

// optimum parameters
constexpr uint32_t GPS_L2C_OPT_ACQ_FS_SPS = 2000000;  //!< Sampling frequency that maximizes the acquisition SNR while using a non-multiple of chip rate

constexpr int32_t GPS_L2C_M_INIT_REG[115] =
    {0742417664, 0756014035, 0002747144, 0066265724,     // 1:4
        0601403471, 0703232733, 0124510070, 0617316361,  // 5:8
        0047541621, 0733031046, 0713512145, 0024437606,  // 9:12
        0021264003, 0230655351, 0001314400, 0222021506,  // 13:16
        0540264026, 0205521705, 0064022144, 0120161274,
        0044023533, 0724744327, 0045743577, 0741201660,
        0700274134, 0010247261, 0713433445, 0737324162,
        0311627434, 0710452007, 0722462133, 0050172213,
        0500653703, 0755077436, 0136717361, 0756675453,
        0435506112, 0771353753, 0226107701, 0022025110,
        0402466344, 0752566114, 0702011164, 0041216771,
        0047457275, 0266333164, 0713167356, 0060546335,
        0355173035, 0617201036, 0157465571, 0767360553,
        0023127030, 0431343777, 0747317317, 0045706125,
        0002744276, 0060036467, 0217744147, 0603340174,  // 57:60
        0326616775, 0063240065, 0111460621,              // 61:63
        0604055104, 0157065232, 0013305707, 0603552017,  // 159:162
        0230461355, 0603653437, 0652346475, 0743107103,
        0401521277, 0167335110, 0014013575, 0362051132,
        0617753265, 0216363634, 0755561123, 0365304033,
        0625025543, 0054420334, 0415473671, 0662364360,
        0373446602, 0417564100, 0000526452, 0226631300,
        0113752074, 0706134401, 0041352546, 0664630154,
        0276524255, 0714720530, 0714051771, 0044526647,
        0207164322, 0262120161, 0204244652, 0202133131,
        0714351204, 0657127260, 0130567507, 0670517677,
        0607275514, 0045413633, 0212645405, 0613700455,
        0706202440, 0705056276, 0020373522, 0746013617,
        0132720621, 0434015513, 0566721727, 0140633660};

// IS-GPS-200 L2 CL initial states. Array positions 0..62 represent PRNs
// 1..63, and positions 63..114 represent PRNs 159..210.
constexpr uint32_t GPS_L2C_L_INIT_REG[115] =
    {0624145772, 0506610362, 0220360016, 0710406104,     // 1:4
        0001143345, 0053023326, 0652521276, 0206124777,  // 5:8
        0015563374, 0561522076, 0023163525, 0117776450,  // 9:12
        0606516355, 0003037343, 0046515565, 0671511621,  // 13:16
        0605402220, 0002576207, 0525163451, 0266527765,  // 17:20
        0006760703, 0501474556, 0743747443, 0615534726,  // 21:24
        0763621420, 0720727474, 0700521043, 0222567263,  // 25:28
        0132765304, 0746332245, 0102300466, 0255231716,  // 29:32
        0437661701, 0717047302, 0222614207, 0561123307,  // 33:36
        0240713073, 0101232630, 0132525726, 0315216367,  // 37:40
        0377046065, 0655351360, 0435776513, 0744242321,  // 41:44
        0024346717, 0562646415, 0731455342, 0723352536,  // 45:48
        0000013134, 0011566642, 0475432222, 0463506741,  // 49:52
        0617127534, 0026050332, 0733774235, 0751477772,  // 53:56
        0417631550, 0052247456, 0560404163, 0417751005,  // 57:60
        0004302173, 0715005045, 0001154457,              // 61:63
        0605253024, 0063314262, 0066073422, 0737276117,  // 159:162
        0737243704, 0067557532, 0227354537, 0704765502,  // 163:166
        0044746712, 0720535263, 0733541364, 0270060042,  // 167:170
        0737176640, 0133776704, 0005645427, 0704321074,  // 171:174
        0137740372, 0056375464, 0704374004, 0216320123,  // 175:178
        0011322115, 0761050112, 0725304036, 0721320336,  // 179:182
        0443462103, 0510466244, 0745522652, 0373417061,  // 183:186
        0225526762, 0047614504, 0034730440, 0453073141,  // 187:190
        0533654510, 0377016461, 0235525312, 0507056307,  // 191:194
        0221720061, 0520470122, 0603764120, 0145604016,  // 195:198
        0051237167, 0033326347, 0534627074, 0645230164,  // 199:202
        0000171400, 0022715417, 0135471311, 0137422057,  // 203:206
        0714426456, 0640724672, 0501254540, 0513322453};  // 207:210


/** \} */
/** \} */
#endif  // GNSS_SDR_GPS_L2C_H
