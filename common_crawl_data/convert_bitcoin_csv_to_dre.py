#!/usr/bin/env python3
"""Convert the Bitcoin trust CSV to the project's weighted .dre format."""

import argparse
import csv
from pathlib import Path
import sys


DEFAULT_INPUT = Path(__file__).parent / "bitcoin" / "soc-sign-bitcoinalpha.csv"


def read_edges(input_path: Path) -> tuple[list[int], dict[int, dict[int, int]]]:
    nodes: set[int] = set()
    outgoing: dict[int, dict[int, int]] = {}

    with input_path.open(encoding="utf-8", newline="") as source:
        reader = csv.reader(source)
        for row in reader:
            line_number = reader.line_num
            if not row or all(not field.strip() for field in row):
                continue
            fields = [field.strip() for field in row]
            if [field.upper() for field in fields] == [
                "SOURCE",
                "TARGET",
                "RATING",
                "TIME",
            ]:
                continue
            if len(fields) != 4:
                raise ValueError(
                    f"{input_path}:{line_number}: expected 4 CSV columns"
                )
            try:
                source_id, target_id, rating = map(int, fields[:3])
            except ValueError as error:
                raise ValueError(
                    f"{input_path}:{line_number}: SOURCE, TARGET, and RATING "
                    "must be integers"
                ) from error

            existing_edges = outgoing.setdefault(source_id, {})
            if (
                target_id in existing_edges
                and existing_edges[target_id] != rating
            ):
                raise ValueError(
                    f"{input_path}:{line_number}: conflicting ratings for "
                    f"edge {source_id}->{target_id}"
                )
            existing_edges[target_id] = rating
            nodes.update((source_id, target_id))

    if not nodes:
        raise ValueError(f"{input_path}: no edges found")
    return sorted(nodes), outgoing


def write_dre(
    output_path: Path,
    nodes: list[int],
    outgoing: dict[int, dict[int, int]],
) -> None:
    labels = {node: index for index, node in enumerate(nodes)}
    with output_path.open("w", encoding="utf-8", newline="\n") as output:
        output.write(f"n={len(nodes)} dg\n")
        for node in nodes:
            output.write(f"{labels[node]} :")
            for target, rating in sorted(outgoing.get(node, {}).items()):
                output.write(f"w{rating} {labels[target]}")
            output.write(";\n")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert SOURCE,TARGET,RATING,TIME CSV rows to weighted .dre."
    )
    parser.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=DEFAULT_INPUT,
        help=f"input CSV (default: {DEFAULT_INPUT})",
    )
    parser.add_argument(
        "output",
        nargs="?",
        type=Path,
        help="output .dre file (default: input filename with .dre extension)",
    )
    args = parser.parse_args()
    output_path = args.output or args.input.with_suffix(".dre")

    try:
        nodes, outgoing = read_edges(args.input)
        write_dre(output_path, nodes, outgoing)
    except (OSError, ValueError, csv.Error) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    edge_count = sum(len(edges) for edges in outgoing.values())
    print(f"Wrote {output_path}: {len(nodes)} nodes, {edge_count} directed edges.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
