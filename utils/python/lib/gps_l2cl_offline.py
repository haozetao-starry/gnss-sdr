"""CM-assisted offline GPS L2CL acquisition and continuity tracking."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np

from gps_l2c_codes import (
    CL_NUM_SEGMENTS,
    CL_SEGMENT_LENGTH,
    cl_segments,
    generate_bipolar,
)


TRACKING_DUMP_DTYPE = np.dtype(
    [
        ("abs_very_early", "<f4"),
        ("abs_early", "<f4"),
        ("abs_prompt", "<f4"),
        ("abs_late", "<f4"),
        ("abs_very_late", "<f4"),
        ("prompt_i", "<f4"),
        ("prompt_q", "<f4"),
        ("end_sample", "<u8"),
        ("carrier_phase_rad", "<f4"),
        ("carrier_doppler_hz", "<f4"),
        ("carrier_doppler_rate_hz_s", "<f4"),
        ("code_freq_hz", "<f4"),
        ("code_freq_rate_hz_s", "<f4"),
        ("carrier_error_hz", "<f4"),
        ("carrier_nco_hz", "<f4"),
        ("code_error_chips", "<f4"),
        ("code_nco_chips", "<f4"),
        ("cn0_db_hz", "<f4"),
        ("carrier_lock_test", "<f4"),
        ("remaining_code_phase_samples", "<f4"),
        ("end_sample_double", "<f8"),
        ("prn", "<u4"),
        ("tow_ms", "<u8"),
        ("week_number", "<i4"),
    ]
)


@dataclass(frozen=True)
class AlignmentResult:
    phase_samples: float
    cm_slot_parity: int
    cl_slot_parity: int
    cm_score: float
    other_slot_cm_score: float


def read_tracking_dump(path: str | Path) -> np.ndarray:
    """Read a current GNSS-SDR DLL/PLL VEML tracking dump."""

    path = Path(path)
    size = path.stat().st_size
    if size % TRACKING_DUMP_DTYPE.itemsize != 0:
        raise ValueError(
            f"{path} size {size} is not a multiple of the "
            f"{TRACKING_DUMP_DTYPE.itemsize}-byte tracking record"
        )
    records = np.fromfile(path, dtype=TRACKING_DUMP_DTYPE)
    if records.size == 0:
        raise ValueError(f"tracking dump is empty: {path}")
    return records


def iq_sample_count(path: str | Path) -> int:
    """Return the number of little-endian complex-float32 I/Q samples."""

    size = Path(path).stat().st_size
    if size % np.dtype("<c8").itemsize != 0:
        raise ValueError(f"I/Q file size is not divisible by 8 bytes: {path}")
    return size // np.dtype("<c8").itemsize


def _epoch_bounds(records: np.ndarray, index: int, sample_rate: float) -> tuple[int, int]:
    end = int(records["end_sample"][index])
    nominal = int(round(0.020 * sample_rate))
    if index > 0:
        previous = int(records["end_sample"][index - 1])
        difference = end - previous
        if 0.8 * nominal <= difference <= 1.2 * nominal:
            return previous, end
    return end - nominal, end


def select_tracking_epochs(
    records: np.ndarray,
    *,
    prn: int,
    sample_rate: float,
    total_iq_samples: int,
    max_epochs: int,
    warmup_epochs: int,
) -> np.ndarray:
    """Select one long, consecutive and valid tracking interval."""

    nominal = 0.020 * sample_rate
    valid = np.flatnonzero(
        (records["prn"] == prn)
        & np.isfinite(records["carrier_doppler_hz"])
        & np.isfinite(records["code_freq_hz"])
        & (records["end_sample"] >= nominal)
        & (records["end_sample"] <= total_iq_samples)
    )
    if valid.size == 0:
        raise ValueError(f"no valid PRN {prn} epochs in tracking dump")

    runs: list[np.ndarray] = []
    run_start = 0
    for position in range(1, valid.size):
        indices_are_adjacent = valid[position] == valid[position - 1] + 1
        sample_gap = int(records["end_sample"][valid[position]]) - int(
            records["end_sample"][valid[position - 1]]
        )
        samples_are_adjacent = 0.8 * nominal <= sample_gap <= 1.2 * nominal
        if not (indices_are_adjacent and samples_are_adjacent):
            runs.append(valid[run_start:position])
            run_start = position
    runs.append(valid[run_start:])

    candidates: list[tuple[float, np.ndarray]] = []
    for run in runs:
        if len(run) < 2:
            continue
        required = max_epochs if max_epochs > 0 else 2
        skip = min(warmup_epochs, max(0, len(run) - required))
        usable = run[skip:]
        if max_epochs > 0 and len(usable) > max_epochs:
            # Choose the strongest consecutive window while keeping code progression.
            prompt = records["abs_prompt"][usable].astype(np.float64)
            window_energy = np.convolve(prompt, np.ones(max_epochs), mode="valid")
            start = int(np.argmax(window_energy))
            usable = usable[start : start + max_epochs]
        quality = float(np.mean(records["abs_prompt"][usable]))
        candidates.append((quality, usable))

    if not candidates:
        raise ValueError("at least two consecutive tracking epochs are required")
    full_length = [candidate for candidate in candidates if len(candidate[1]) >= max_epochs]
    if max_epochs > 0 and full_length:
        candidates = full_length
    return max(candidates, key=lambda candidate: candidate[0])[1]


def carrier_wipeoff(
    samples: np.ndarray,
    *,
    absolute_start_sample: int,
    sample_rate: float,
    doppler_hz: float,
    remove_dc: bool = True,
) -> np.ndarray:
    """Remove a constant carrier Doppler from one short I/Q block."""

    working = samples.astype(np.complex64, copy=True)
    if remove_dc:
        working -= np.mean(working, dtype=np.complex128)
    start_phase = np.remainder(
        -2.0 * np.pi * doppler_hz * absolute_start_sample / sample_rate,
        2.0 * np.pi,
    )
    phase_step = -2.0 * np.pi * doppler_hz / sample_rate
    phase = start_phase + phase_step * np.arange(working.size, dtype=np.float64)
    working *= np.exp(1j * phase).astype(np.complex64)
    return working


def integrate_l2c_slots(
    samples: np.ndarray,
    *,
    sample_rate: float,
    component_code_rate_hz: float,
    phase_samples: float,
    guard_fraction: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Integrate samples into the 20,460 interleaved CM/CL physical slots."""

    if not 0.0 <= guard_fraction < 0.5:
        raise ValueError("guard_fraction must be in [0, 0.5)")
    slot_rate = 2.0 * component_code_rate_hz
    slot_phase = (
        np.arange(samples.size, dtype=np.float64) + phase_samples
    ) * slot_rate / sample_rate
    slot_index = np.floor(slot_phase).astype(np.int32)
    fractional = slot_phase - slot_index
    slot_count = 2 * CL_SEGMENT_LENGTH
    valid = (
        (slot_index >= 0)
        & (slot_index < slot_count)
        & (fractional >= guard_fraction)
        & (fractional < 1.0 - guard_fraction)
    )
    indices = slot_index[valid]
    values = samples[valid]
    counts = np.bincount(indices, minlength=slot_count).astype(np.float32)
    real_sum = np.bincount(indices, weights=values.real, minlength=slot_count)
    imag_sum = np.bincount(indices, weights=values.imag, minlength=slot_count)
    slots = (real_sum + 1j * imag_sum).astype(np.complex64)
    nonempty = counts > 0
    slots[nonempty] /= counts[nonempty]
    return slots, counts


def normalized_correlation(template: np.ndarray, observation: np.ndarray) -> complex:
    """Return an energy-normalized complex correlation value."""

    observation = observation - np.mean(observation, dtype=np.complex128)
    denominator = np.sqrt(
        float(template.size) * float(np.vdot(observation, observation).real)
    )
    if denominator == 0.0:
        return 0.0j
    return complex(np.dot(template, observation) / denominator)


def _load_wiped_epoch(
    iq: np.memmap,
    records: np.ndarray,
    index: int,
    sample_rate: float,
) -> tuple[np.ndarray, int, int]:
    start, end = _epoch_bounds(records, index, sample_rate)
    if start < 0 or end > iq.size or end <= start:
        raise ValueError(f"invalid I/Q bounds [{start}, {end}) for tracking epoch {index}")
    wiped = carrier_wipeoff(
        iq[start:end],
        absolute_start_sample=start,
        sample_rate=sample_rate,
        doppler_hz=float(records["carrier_doppler_hz"][index]),
    )
    return wiped, start, end


def calibrate_cm_alignment(
    iq: np.memmap,
    records: np.ndarray,
    epoch_indices: Iterable[int],
    *,
    prn: int,
    sample_rate: float,
    phase_span_samples: float,
    phase_step_samples: float,
    guard_fraction: float,
) -> AlignmentResult:
    """Use CM to estimate the fractional slot boundary and CM slot parity."""

    if phase_step_samples <= 0.0:
        raise ValueError("phase_step_samples must be positive")
    cm = generate_bipolar(prn, "CM")
    prepared = [
        (index, *_load_wiped_epoch(iq, records, index, sample_rate))
        for index in epoch_indices
    ]
    phases = np.arange(
        -phase_span_samples,
        phase_span_samples + 0.5 * phase_step_samples,
        phase_step_samples,
    )
    best: tuple[float, float, int, float] | None = None
    for phase_samples in phases:
        parity_scores = [[], []]
        for index, wiped, _start, _end in prepared:
            code_rate = float(records["code_freq_hz"][index])
            slots, _counts = integrate_l2c_slots(
                wiped,
                sample_rate=sample_rate,
                component_code_rate_hz=code_rate,
                phase_samples=float(phase_samples),
                guard_fraction=guard_fraction,
            )
            for parity in (0, 1):
                score = abs(normalized_correlation(cm, slots[parity::2]))
                parity_scores[parity].append(score)
        means = [float(np.sqrt(np.mean(np.square(scores)))) for scores in parity_scores]
        parity = int(np.argmax(means))
        candidate = (means[parity], float(phase_samples), parity, means[1 - parity])
        if best is None or candidate[0] > best[0]:
            best = candidate
    if best is None:
        raise RuntimeError("CM alignment search produced no candidate")
    return AlignmentResult(
        phase_samples=best[1],
        cm_slot_parity=best[2],
        cl_slot_parity=1 - best[2],
        cm_score=best[0],
        other_slot_cm_score=best[3],
    )


def analyze_l2cl(
    *,
    iq_path: str | Path,
    tracking_path: str | Path,
    prn: int,
    sample_rate: float,
    max_epochs: int = 24,
    warmup_epochs: int = 50,
    alignment_epochs: int = 3,
    phase_span_samples: float = 5.0,
    phase_step_samples: float = 0.5,
    fine_chip_search: int = 2,
    guard_fraction: float = 0.10,
    detection_peak_ratio: float = 1.5,
    detection_min_score: float = 0.02,
) -> tuple[dict, list[dict], np.ndarray]:
    """Run CM-assisted CL acquisition and epoch-by-epoch continuity tracking."""

    iq_path = Path(iq_path)
    tracking_path = Path(tracking_path)
    total_samples = iq_sample_count(iq_path)
    records = read_tracking_dump(tracking_path)
    selected = select_tracking_epochs(
        records,
        prn=prn,
        sample_rate=sample_rate,
        total_iq_samples=total_samples,
        max_epochs=max_epochs,
        warmup_epochs=warmup_epochs,
    )
    iq = np.memmap(iq_path, dtype="<c8", mode="r")
    alignment_count = min(alignment_epochs, selected.size)
    alignment = calibrate_cm_alignment(
        iq,
        records,
        selected[:alignment_count],
        prn=prn,
        sample_rate=sample_rate,
        phase_span_samples=phase_span_samples,
        phase_step_samples=phase_step_samples,
        guard_fraction=guard_fraction,
    )

    fine_offsets = np.arange(-fine_chip_search, fine_chip_search + 1, dtype=np.int32)
    templates = [cl_segments(prn, int(offset)) for offset in fine_offsets]
    correlations = np.zeros(
        (selected.size, fine_offsets.size, CL_NUM_SEGMENTS), dtype=np.complex64
    )
    cm_expected_scores = np.zeros(selected.size, dtype=np.float64)
    cm_other_scores = np.zeros(selected.size, dtype=np.float64)
    epoch_bounds: list[tuple[int, int]] = []
    cm = generate_bipolar(prn, "CM")

    for epoch_position, record_index in enumerate(selected):
        wiped, start, end = _load_wiped_epoch(iq, records, int(record_index), sample_rate)
        epoch_bounds.append((start, end))
        slots, _counts = integrate_l2c_slots(
            wiped,
            sample_rate=sample_rate,
            component_code_rate_hz=float(records["code_freq_hz"][record_index]),
            phase_samples=alignment.phase_samples,
            guard_fraction=guard_fraction,
        )
        cm_expected_scores[epoch_position] = abs(
            normalized_correlation(cm, slots[alignment.cm_slot_parity::2])
        )
        cm_other_scores[epoch_position] = abs(
            normalized_correlation(cm, slots[alignment.cl_slot_parity::2])
        )
        cl_observation = slots[alignment.cl_slot_parity::2]
        cl_observation = cl_observation - np.mean(cl_observation, dtype=np.complex128)
        denominator = np.sqrt(
            CL_SEGMENT_LENGTH * float(np.vdot(cl_observation, cl_observation).real)
        )
        if denominator == 0.0:
            continue
        for offset_position, segment_templates in enumerate(templates):
            correlations[epoch_position, offset_position, :] = (
                segment_templates @ cl_observation / denominator
            )

    reference_end = int(records["end_sample"][selected[0]])
    nominal_samples = 0.020 * sample_rate
    epoch_steps = np.rint(
        (records["end_sample"][selected].astype(np.float64) - reference_end)
        / nominal_samples
    ).astype(np.int64)

    sequence_scores = np.zeros((fine_offsets.size, CL_NUM_SEGMENTS), dtype=np.float64)
    for offset_position in range(fine_offsets.size):
        for base_segment in range(CL_NUM_SEGMENTS):
            segment_indices = (base_segment + epoch_steps) % CL_NUM_SEGMENTS
            values = np.abs(
                correlations[
                    np.arange(selected.size), offset_position, segment_indices
                ]
            )
            sequence_scores[offset_position, base_segment] = float(
                np.sqrt(np.mean(np.square(values)))
            )

    segment_scores = np.max(sequence_scores, axis=0)
    order = np.argsort(segment_scores)[::-1]
    best_segment = int(order[0])
    second_segment = int(order[1])
    best_offset_position = int(np.argmax(sequence_scores[:, best_segment]))
    best_fine_offset = int(fine_offsets[best_offset_position])
    peak_score = float(segment_scores[best_segment])
    second_score = float(segment_scores[second_segment])
    peak_ratio = peak_score / second_score if second_score > 0.0 else float("inf")
    detected = peak_ratio >= detection_peak_ratio and peak_score >= detection_min_score

    epoch_rows: list[dict] = []
    prompt_scores = []
    prompt_ratios = []
    for epoch_position, record_index in enumerate(selected):
        expected_segment = int((best_segment + epoch_steps[epoch_position]) % CL_NUM_SEGMENTS)
        candidate_magnitudes = np.abs(correlations[epoch_position, :, :])
        prompt = float(
            candidate_magnitudes[best_offset_position, expected_segment]
        )
        local_offsets = candidate_magnitudes[:, expected_segment]
        local_best_position = int(np.argmax(local_offsets))
        background = float(np.median(candidate_magnitudes))
        ratio = prompt / background if background > 0.0 else float("inf")
        prompt_scores.append(prompt)
        prompt_ratios.append(ratio)
        start, end = epoch_bounds[epoch_position]
        epoch_rows.append(
            {
                "epoch": epoch_position,
                "tracking_record": int(record_index),
                "start_sample": start,
                "end_sample": end,
                "time_s": end / sample_rate,
                "expected_cl_segment": expected_segment,
                "acquired_fine_chip_offset": best_fine_offset,
                "local_best_fine_chip_offset": int(fine_offsets[local_best_position]),
                "cl_prompt_score": prompt,
                "cl_candidate_median": background,
                "cl_prompt_to_median": ratio,
                "cm_expected_slot_score": float(cm_expected_scores[epoch_position]),
                "cm_other_slot_score": float(cm_other_scores[epoch_position]),
                "doppler_hz": float(records["carrier_doppler_hz"][record_index]),
                "code_rate_hz": float(records["code_freq_hz"][record_index]),
                "cn0_db_hz": float(records["cn0_db_hz"][record_index]),
            }
        )

    summary = {
        "iq_file": str(iq_path.resolve()),
        "tracking_file": str(tracking_path.resolve()),
        "prn": int(prn),
        "sample_rate_hz": float(sample_rate),
        "iq_samples": int(total_samples),
        "selected_epoch_count": int(selected.size),
        "selected_first_tracking_record": int(selected[0]),
        "selected_last_tracking_record": int(selected[-1]),
        "cm_alignment": {
            "phase_samples": alignment.phase_samples,
            "cm_slot_parity": alignment.cm_slot_parity,
            "cl_slot_parity": alignment.cl_slot_parity,
            "calibration_cm_score": alignment.cm_score,
            "calibration_other_slot_cm_score": alignment.other_slot_cm_score,
            "median_cm_expected_slot_score": float(np.median(cm_expected_scores)),
            "median_cm_other_slot_score": float(np.median(cm_other_scores)),
        },
        "cl_acquisition": {
            "detected": bool(detected),
            "reference_end_sample": reference_end,
            "segment_at_reference_epoch": best_segment,
            "fine_chip_offset": best_fine_offset,
            "peak_score": peak_score,
            "second_segment": second_segment,
            "second_score": second_score,
            "peak_ratio": peak_ratio,
            "detection_peak_ratio_threshold": detection_peak_ratio,
            "detection_min_score_threshold": detection_min_score,
        },
        "cl_tracking": {
            "median_prompt_score": float(np.median(prompt_scores)),
            "minimum_prompt_score": float(np.min(prompt_scores)),
            "median_prompt_to_candidate_median": float(np.median(prompt_ratios)),
            "fine_offset_stability_fraction": float(
                np.mean(
                    [
                        row["local_best_fine_chip_offset"] == best_fine_offset
                        for row in epoch_rows
                    ]
                )
            ),
        },
    }
    return summary, epoch_rows, sequence_scores
