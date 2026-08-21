#!/usr/bin/env python3
"""Generate GPS L2CL codes or run CM-assisted offline CL analysis."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import re
import sys

import numpy as np


SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR / "lib"))

from gps_l2c_codes import (  # noqa: E402
    CL_CODE_LENGTH,
    CL_NUM_SEGMENTS,
    CL_SEGMENT_LENGTH,
    generate_bits,
    initial_state_octal,
    packed_code_sha256,
    valid_prns,
)
from gps_l2cl_offline import analyze_l2cl  # noqa: E402


def _write_csv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def command_self_test(args: argparse.Namespace) -> int:
    failures = []
    expected_states = {
        (1, "CM"): "742417664",
        (1, "CL"): "624145772",
        (10, "CM"): "733031046",
        (10, "CL"): "561522076",
    }
    for key, expected in expected_states.items():
        actual = initial_state_octal(*key)
        if actual != expected:
            failures.append(f"PRN {key[0]} {key[1]} state {actual} != {expected}")

    for prn in args.prn:
        cm = generate_bits(prn, "CM")
        cl = generate_bits(prn, "CL")
        if cm.size != CL_SEGMENT_LENGTH:
            failures.append(f"PRN {prn} CM length is {cm.size}")
        if cl.size != CL_CODE_LENGTH:
            failures.append(f"PRN {prn} CL length is {cl.size}")
        if cl.reshape(CL_NUM_SEGMENTS, CL_SEGMENT_LENGTH).shape != (75, 10230):
            failures.append(f"PRN {prn} CL segmentation failed")
        print(
            f"PRN {prn:3d}  CM init={initial_state_octal(prn, 'CM')}  "
            f"CL init={initial_state_octal(prn, 'CL')}"
        )
        print(f"         CM packed SHA-256={packed_code_sha256(prn, 'CM')}")
        print(f"         CL packed SHA-256={packed_code_sha256(prn, 'CL')}")

    if args.reference_matlab is not None:
        source = args.reference_matlab.read_text(encoding="utf-8")
        cm_part = source.split('if strcmpi(type,"CM")', 1)[1].split(
            "else % CL code", 1
        )[0]
        cl_part = source.split("else % CL code", 1)[1].split("end\nnumReg", 1)[0]

        def extract_states(part: str) -> list[str]:
            before_gap, after_gap = part.split("ones(1,95)", 1)
            pattern = r"(?<![A-Za-z])\d{9}(?![A-Za-z])"
            return re.findall(pattern, before_gap) + re.findall(pattern, after_gap)

        reference_tables = {
            "CM": extract_states(cm_part),
            "CL": extract_states(cl_part),
        }
        prns = valid_prns()
        for component, states in reference_tables.items():
            if len(states) != len(prns):
                failures.append(
                    f"MATLAB {component} table has {len(states)} states, expected {len(prns)}"
                )
                continue
            mismatch = [
                prn
                for prn, state in zip(prns, states)
                if initial_state_octal(prn, component) != state
            ]
            if mismatch:
                failures.append(
                    f"MATLAB {component} initial-state mismatches: {mismatch}"
                )
        if not failures:
            print(
                f"PASS: all 115 CM and 115 CL states match {args.reference_matlab}"
            )

    if failures:
        for failure in failures:
            print(f"FAIL: {failure}", file=sys.stderr)
        return 1
    print("PASS: initial states, code lengths, and 75-segment layout are valid")
    return 0


def command_analyze(args: argparse.Namespace) -> int:
    output_dir = args.output_dir.resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    summary, epoch_rows, sequence_scores = analyze_l2cl(
        iq_path=args.iq,
        tracking_path=args.tracking,
        prn=args.prn,
        sample_rate=args.sample_rate,
        max_epochs=args.epochs,
        warmup_epochs=args.warmup_epochs,
        alignment_epochs=args.alignment_epochs,
        phase_span_samples=args.phase_span_samples,
        phase_step_samples=args.phase_step_samples,
        fine_chip_search=args.fine_chip_search,
        guard_fraction=args.guard_fraction,
        detection_peak_ratio=args.detection_peak_ratio,
        detection_min_score=args.detection_min_score,
    )

    summary_path = output_dir / "cl_summary.json"
    epochs_path = output_dir / "cl_tracking_epochs.csv"
    candidates_path = output_dir / "cl_segment_candidates.csv"
    summary_path.write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    _write_csv(epochs_path, epoch_rows)

    fine_offsets = np.arange(-args.fine_chip_search, args.fine_chip_search + 1)
    candidate_rows = []
    for offset_position, fine_offset in enumerate(fine_offsets):
        for segment in range(CL_NUM_SEGMENTS):
            candidate_rows.append(
                {
                    "fine_chip_offset": int(fine_offset),
                    "segment_at_reference_epoch": segment,
                    "sequence_score": float(sequence_scores[offset_position, segment]),
                }
            )
    _write_csv(candidates_path, candidate_rows)

    acquisition = summary["cl_acquisition"]
    alignment = summary["cm_alignment"]
    print(f"PRN: {summary['prn']}")
    print(
        "CM alignment: "
        f"phase={alignment['phase_samples']:.3f} samples, "
        f"CM slot={alignment['cm_slot_parity']}, "
        f"CL slot={alignment['cl_slot_parity']}"
    )
    print(
        "CL acquisition: "
        f"detected={acquisition['detected']}, "
        f"segment={acquisition['segment_at_reference_epoch']}, "
        f"fine offset={acquisition['fine_chip_offset']} chips, "
        f"peak ratio={acquisition['peak_ratio']:.3f}"
    )
    print(f"Results: {output_dir}")
    return 0 if acquisition["detected"] else 2


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="GPS L2CL code self-test and CM-assisted offline analyzer"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    self_test = subparsers.add_parser("self-test", help="generate full CM/CL codes")
    self_test.add_argument("--prn", type=int, nargs="+", default=[1, 10])
    self_test.add_argument("--reference-matlab", type=Path)
    self_test.set_defaults(func=command_self_test)

    analyze = subparsers.add_parser(
        "analyze", help="search 75 CL segments using GNSS-SDR CM tracking"
    )
    analyze.add_argument("--iq", type=Path, required=True)
    analyze.add_argument("--tracking", type=Path, required=True)
    analyze.add_argument("--prn", type=int, required=True)
    analyze.add_argument("--sample-rate", type=float, default=10_000_000.0)
    analyze.add_argument("--output-dir", type=Path, required=True)
    analyze.add_argument("--epochs", type=int, default=24)
    analyze.add_argument("--warmup-epochs", type=int, default=50)
    analyze.add_argument("--alignment-epochs", type=int, default=3)
    analyze.add_argument("--phase-span-samples", type=float, default=5.0)
    analyze.add_argument("--phase-step-samples", type=float, default=0.5)
    analyze.add_argument("--fine-chip-search", type=int, default=2)
    analyze.add_argument("--guard-fraction", type=float, default=0.10)
    analyze.add_argument("--detection-peak-ratio", type=float, default=1.5)
    analyze.add_argument("--detection-min-score", type=float, default=0.02)
    analyze.set_defaults(func=command_analyze)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
