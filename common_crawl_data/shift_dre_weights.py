#!/usr/bin/env python3
"""Shift all integer weights in a .dre file to non-negative values."""

import argparse
from pathlib import Path
import re
import sys


WEIGHT_PATTERN = re.compile(r"w(-?\d+)")
ORPHAN_TRAILING_WEIGHTS = re.compile(
    r"(?:(?<=:)[ \t]*|(?<=\S)[ \t]+)w-?\d+(?:[ \t]+w-?\d+)*(?=;)"
)


def shift_weights(input_path: Path, output_path: Path) -> tuple[int, int]:
    if input_path.suffix.lower() != ".dre":
        raise ValueError(f"input must be a .dre file: {input_path}")
    if input_path.resolve() == output_path.resolve():
        raise ValueError("input and output paths must be different")

    content = input_path.read_text(encoding="utf-8")
    content = ORPHAN_TRAILING_WEIGHTS.sub("", content)
    weights = [int(match.group(1)) for match in WEIGHT_PATTERN.finditer(content)]
    if not weights:
        raise ValueError(f"no weighted values found in {input_path}")

    offset = max(0, -min(weights))
    shifted_content = WEIGHT_PATTERN.sub(
        lambda match: f"w{int(match.group(1)) + offset}", content
    )
    output_path.write_text(shifted_content, encoding="utf-8", newline="")
    return offset, len(weights)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Add the magnitude of the most negative weight to every .dre weight."
    )
    parser.add_argument("input", type=Path, help="input .dre file")
    parser.add_argument(
        "output",
        nargs="?",
        type=Path,
        help="output file (default: INPUT stem with _positive suffix)",
    )
    args = parser.parse_args()
    output_path = args.output or args.input.with_name(
        f"{args.input.stem}_positive{args.input.suffix}"
    )

    try:
        offset, count = shift_weights(args.input, output_path)
    except (OSError, UnicodeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    print(f"Shifted {count} weights by +{offset}; wrote {output_path}.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())