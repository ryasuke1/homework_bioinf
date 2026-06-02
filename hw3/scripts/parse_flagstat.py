#!/usr/bin/env python3
"""Parse samtools flagstat output and classify mapping quality."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path


MAPPED_RE = re.compile(
    r"^(?P<passed>\d+)\s+\+\s+(?P<failed>\d+)\s+mapped\s+"
    r"\((?P<percent>[0-9]+(?:\.[0-9]+)?)%\s*:"
)
TOTAL_RE = re.compile(
    r"^(?P<passed>\d+)\s+\+\s+(?P<failed>\d+)\s+in total\s+"
    r"\(QC-passed reads \+ QC-failed reads\)"
)


def parse_flagstat(path: Path, threshold: float) -> dict[str, int | float | str]:
    total_passed = total_failed = None
    mapped_passed = mapped_failed = None
    mapped_percent = None

    for line in path.read_text(encoding="utf-8").splitlines():
        if total_match := TOTAL_RE.match(line):
            total_passed = int(total_match.group("passed"))
            total_failed = int(total_match.group("failed"))
            continue

        if mapped_match := MAPPED_RE.match(line):
            mapped_passed = int(mapped_match.group("passed"))
            mapped_failed = int(mapped_match.group("failed"))
            mapped_percent = float(mapped_match.group("percent"))
            break

    if mapped_passed is None or mapped_failed is None or mapped_percent is None:
        raise ValueError(f"Could not find the main 'mapped (...%)' line in {path}")

    status = "OK" if mapped_percent >= threshold else "not OK"
    return {
        "flagstat_file": str(path),
        "total_reads": (total_passed or 0) + (total_failed or 0),
        "mapped_reads": mapped_passed + mapped_failed,
        "mapped_percent": mapped_percent,
        "threshold_percent": threshold,
        "status": status,
    }


def render_tsv(result: dict[str, int | float | str]) -> str:
    fields = [
        "flagstat_file",
        "total_reads",
        "mapped_reads",
        "mapped_percent",
        "threshold_percent",
        "status",
    ]
    return "\t".join(fields) + "\n" + "\t".join(str(result[field]) for field in fields) + "\n"


def render_text(result: dict[str, int | float | str]) -> str:
    return (
        f"Mapped reads: {result['mapped_reads']} / {result['total_reads']}\n"
        f"Mapped percent: {result['mapped_percent']:.2f}%\n"
        f"Threshold: {result['threshold_percent']:.2f}%\n"
        f"Status: {result['status']}\n"
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("flagstat", type=Path, help="samtools flagstat text file")
    parser.add_argument("--threshold", type=float, default=90.0, help="OK threshold in percent")
    parser.add_argument(
        "--format",
        choices=("text", "tsv", "json"),
        default="text",
        help="output format",
    )
    parser.add_argument("--output", type=Path, help="optional output file")
    parser.add_argument(
        "--fail-on-not-ok",
        action="store_true",
        help="return exit code 2 when mapped percent is below threshold",
    )
    args = parser.parse_args()

    result = parse_flagstat(args.flagstat, args.threshold)
    if args.format == "json":
        output = json.dumps(result, indent=2) + "\n"
    elif args.format == "tsv":
        output = render_tsv(result)
    else:
        output = render_text(result)

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(output, encoding="utf-8")
    print(output, end="")

    if args.fail_on_not_ok and result["status"] != "OK":
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

