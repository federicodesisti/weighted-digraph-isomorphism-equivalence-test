#!/usr/bin/env python3
"""Convert a symmetric Matrix Market pattern graph to .dre format."""

import argparse
from pathlib import Path
import sys


DEFAULT_INPUT = Path(__file__).with_name("web-webbase-2001.mtx")


def read_graph(input_path: Path) -> tuple[int, set[tuple[int, int]]]:
    with input_path.open(encoding="utf-8") as source:
        header = source.readline().strip().lstrip("%")
        fields = header.split()
        if len(fields) != 5 or tuple(field.lower() for field in fields) != (
            "matrixmarket",
            "matrix",
            "coordinate",
            "pattern",
            "symmetric",
        ):
            raise ValueError(
                f"{input_path}: expected a symmetric Matrix Market coordinate pattern"
            )

        dimensions: tuple[int, int, int] | None = None
        edges: set[tuple[int, int]] = set()
        entry_count = 0

        for line_number, line in enumerate(source, start=2):
            stripped = line.strip()
            if not stripped or stripped.startswith("%"):
                continue
            values = stripped.split()

            if dimensions is None:
                if len(values) != 3:
                    raise ValueError(
                        f"{input_path}:{line_number}: expected matrix dimensions"
                    )
                try:
                    dimensions = tuple(map(int, values))
                except ValueError as error:
                    raise ValueError(
                        f"{input_path}:{line_number}: dimensions must be integers"
                    ) from error
                rows, columns, _ = dimensions
                if rows <= 0 or rows != columns:
                    raise ValueError(
                        f"{input_path}:{line_number}: graph matrix must be square"
                    )
                continue

            if len(values) != 2:
                raise ValueError(
                    f"{input_path}:{line_number}: expected two node indices"
                )
            try:
                row, column = map(int, values)
            except ValueError as error:
                raise ValueError(
                    f"{input_path}:{line_number}: node indices must be integers"
                ) from error

            rows, columns, expected_entries = dimensions
            if not (1 <= row <= rows and 1 <= column <= columns):
                raise ValueError(
                    f"{input_path}:{line_number}: node index outside matrix dimensions"
                )

            left, right = row - 1, column - 1
            edges.add((min(left, right), max(left, right)))
            entry_count += 1

        if dimensions is None:
            raise ValueError(f"{input_path}: missing matrix dimensions")
        rows, _, expected_entries = dimensions
        if entry_count != expected_entries:
            raise ValueError(
                f"{input_path}: expected {expected_entries} entries, found {entry_count}"
            )

    return rows, edges


def write_dre(
    output_path: Path, node_count: int, edges: set[tuple[int, int]]
) -> None:
    adjacency: list[set[int]] = [set() for _ in range(node_count)]
    for left, right in edges:
        adjacency[left].add(right)
        adjacency[right].add(left)

    with output_path.open("w", encoding="utf-8", newline="\n") as output:
        output.write(f"n={node_count} g\n")
        for node, neighbors in enumerate(adjacency):
            output.write(f"{node} :")
            for neighbor in sorted(neighbors):
                output.write(f" {neighbor}")
            output.write(";\n")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert a symmetric Matrix Market pattern graph to .dre."
    )
    parser.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=DEFAULT_INPUT,
        help=f"input .mtx file (default: {DEFAULT_INPUT.name})",
    )
    parser.add_argument(
        "output",
        nargs="?",
        type=Path,
        help="output .dre file (default: input filename with .dre extension)",
    )
    args = parser.parse_args()
    output_path = args.output or args.input.with_suffix(".dre")

    if args.input.resolve() == output_path.resolve():
        print("error: input and output paths must be different", file=sys.stderr)
        return 2

    try:
        node_count, edges = read_graph(args.input)
        write_dre(output_path, node_count, edges)
    except (OSError, UnicodeError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    print(f"Wrote {output_path}: {node_count} nodes, {len(edges)} undirected edges.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())