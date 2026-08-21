"""Regression tests for the standalone GPS L2CL analyzer."""

from __future__ import annotations

from pathlib import Path
import sys
import unittest

import numpy as np


LIB_DIR = Path(__file__).resolve().parents[1] / "lib"
sys.path.insert(0, str(LIB_DIR))

from gps_l2c_codes import (  # noqa: E402
    CL_NUM_SEGMENTS,
    CL_SEGMENT_LENGTH,
    cl_segments,
    generate_bipolar,
    generate_bits,
    initial_state_octal,
    packed_code_sha256,
)
from gps_l2cl_offline import (  # noqa: E402
    TRACKING_DUMP_DTYPE,
    carrier_wipeoff,
    integrate_l2c_slots,
    normalized_correlation,
)


class L2CCodeGenerationTest(unittest.TestCase):
    def test_reference_initial_states(self) -> None:
        self.assertEqual(initial_state_octal(1, "CM"), "742417664")
        self.assertEqual(initial_state_octal(1, "CL"), "624145772")
        self.assertEqual(initial_state_octal(10, "CM"), "733031046")
        self.assertEqual(initial_state_octal(10, "CL"), "561522076")

    def test_full_period_regression_hashes(self) -> None:
        expected = {
            (1, "CM"): "282e49fe6735b32f97dc48a2923452590e0c1c4cd60963204df9b9c4737c2622",
            (1, "CL"): "6531ce2a910d733cfe59af37d913543ff169dc8a9f478ec9fad878c0bda9e688",
            (10, "CM"): "c7f8cdc1f97ad4cf6d0d9ef787f8d05be81bbf15ad833299c1ec39456649941b",
            (10, "CL"): "98c8032faca5278cc087e2ecf50e0d3bba4399bd56ee7f2471ad4289d8f1d30a",
        }
        for key, digest in expected.items():
            self.assertEqual(packed_code_sha256(*key), digest)

    def test_segment_views_cover_the_full_cl_period(self) -> None:
        full = generate_bipolar(28, "CL")
        segments = cl_segments(28)
        self.assertEqual(segments.shape, (CL_NUM_SEGMENTS, CL_SEGMENT_LENGTH))
        np.testing.assert_array_equal(segments.reshape(-1), full)

    def test_cyclic_generation_wraps_at_period(self) -> None:
        full = generate_bits(2, "CM")
        wrapped = generate_bits(
            2,
            "CM",
            start_chip=full.size - 3,
            length=8,
        )
        np.testing.assert_array_equal(
            wrapped,
            np.concatenate((full[-3:], full[:5])),
        )

    def test_invalid_prn_is_rejected(self) -> None:
        with self.assertRaises(ValueError):
            generate_bits(100, "CL")


class L2CLSignalProcessingTest(unittest.TestCase):
    def test_exact_rate_slot_integration_recovers_cm_and_cl(self) -> None:
        prn = 10
        segment = 17
        cm = generate_bipolar(prn, "CM")
        cl = cl_segments(prn)[segment]
        slots = np.empty(2 * CL_SEGMENT_LENGTH, dtype=np.float32)
        slots[0::2] = cm
        slots[1::2] = cl

        sample_rate = 5_115_000.0
        samples_per_slot = 5
        start_sample = 12_345
        doppler = 1_250.0
        baseband = np.repeat(slots, samples_per_slot).astype(np.complex64)
        absolute_samples = start_sample + np.arange(baseband.size)
        carrier = np.exp(
            1j * 2.0 * np.pi * doppler * absolute_samples / sample_rate
        ).astype(np.complex64)
        received = baseband * carrier
        wiped = carrier_wipeoff(
            received,
            absolute_start_sample=start_sample,
            sample_rate=sample_rate,
            doppler_hz=doppler,
        )
        recovered, counts = integrate_l2c_slots(
            wiped,
            sample_rate=sample_rate,
            component_code_rate_hz=511_500.0,
            phase_samples=0.0,
            guard_fraction=0.1,
        )

        self.assertTrue(np.all(counts > 0))
        self.assertGreater(abs(normalized_correlation(cm, recovered[0::2])), 0.99)
        self.assertGreater(abs(normalized_correlation(cl, recovered[1::2])), 0.99)
        self.assertLess(abs(normalized_correlation(cm, recovered[1::2])), 0.05)

    def test_sequential_segment_search_finds_base_segment(self) -> None:
        rng = np.random.default_rng(20260821)
        prn = 28
        base_segment = 41
        templates = cl_segments(prn)
        epoch_count = 8
        correlations = np.empty((epoch_count, CL_NUM_SEGMENTS))
        for epoch in range(epoch_count):
            expected = (base_segment + epoch) % CL_NUM_SEGMENTS
            observation = templates[expected].astype(np.complex64)
            observation += 0.8 * (
                rng.standard_normal(CL_SEGMENT_LENGTH)
                + 1j * rng.standard_normal(CL_SEGMENT_LENGTH)
            ).astype(np.complex64)
            denominator = np.sqrt(
                CL_SEGMENT_LENGTH * float(np.vdot(observation, observation).real)
            )
            correlations[epoch] = np.abs(templates @ observation / denominator)

        scores = np.empty(CL_NUM_SEGMENTS)
        for candidate in range(CL_NUM_SEGMENTS):
            values = [
                correlations[epoch, (candidate + epoch) % CL_NUM_SEGMENTS]
                for epoch in range(epoch_count)
            ]
            scores[candidate] = np.sqrt(np.mean(np.square(values)))
        self.assertEqual(int(np.argmax(scores)), base_segment)
        self.assertGreater(scores[base_segment] / np.partition(scores, -2)[-2], 10.0)

    def test_tracking_dump_record_size_matches_current_gnss_sdr(self) -> None:
        self.assertEqual(TRACKING_DUMP_DTYPE.itemsize, 108)


if __name__ == "__main__":
    unittest.main()

