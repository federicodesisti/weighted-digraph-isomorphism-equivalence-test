#!/usr/bin/env python3
"""Convert an integer edge list to dreadnaut graph format."""

import argparse
from pathlib import Path
import sys


DEFAULT_INPUT = Path(__file__).with_name("facebook_combined.txt")


def read_edges(
    input_path: Path, directed: bool, ego_node: int | None
) -> tuple[list[int], set[tuple[int, int]]]:
    edges: set[tuple[int, int]] = set()
    nodes: set[int] = set()

    with input_path.open(encoding="utf-8") as source:
        for line_number, line in enumerate(source, start=1):
            fields = line.partition("#")[0].split()
            if not fields:
                continue
            if len(fields) != 2:
                raise ValueError(
                    f"{input_path}:{line_number}: expected two node IDs"
                )
            try:
                left, right = map(int, fields)
            except ValueError as error:
                raise ValueError(
                    f"{input_path}:{line_number}: node IDs must be integers"
                ) from error
            if left == right:
                raise ValueError(
                    f"{input_path}:{line_number}: self-loops are not supported"
                )

            nodes.update((left, right))
            edges.add(
                (left, right)
                if directed
                else (min(left, right), max(left, right))
            )

    if ego_node is not None:
        nodes.add(ego_node)
        for node in nodes.copy():
            if node != ego_node:
                edge = (ego_node, node)
                edges.add(edge if directed else (min(edge), max(edge)))

    if not nodes:
        raise ValueError(f"{input_path}: no nodes found")

    return sorted(nodes), edges


def write_dre(
    output_path: Path,
    nodes: list[int],
    edges: set[tuple[int, int]],
    directed: bool,
) -> None:
    labels = {node: index for index, node in enumerate(nodes)}
    adjacency: list[set[int]] = [set() for _ in nodes]

    for left, right in edges:
        left_index = labels[left]
        right_index = labels[right]
        adjacency[left_index].add(right_index)
        if not directed:
            adjacency[right_index].add(left_index)

    graph_type = "dg" if directed else "g"
    with output_path.open("w", encoding="utf-8", newline="\n") as output:
        output.write(f"n={len(nodes)} {graph_type}\n")
        for node, neighbors in enumerate(adjacency):
            output.write(f"{node} :")
            for neighbor in sorted(neighbors):
                output.write(f" {neighbor}")
            output.write(";\n")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert an edge-list graph to the project's .dre format."
    )
    parser.add_argument(
        "input",
        nargs="?",
        type=Path,
        default=DEFAULT_INPUT,
        help=f"input edge list (default: {DEFAULT_INPUT.name})",
    )
    parser.add_argument(
        "output",
        nargs="?",
        type=Path,
        help="output .dre file (default: input filename with .dre extension)",
    )
    parser.add_argument(
        "--directed",
        action="store_true",
        help="treat each input pair as a one-way edge (default: undirected)",
    )
    parser.add_argument(
        "--ego-node",
        type=int,
        help="add this omitted ego node and connect it to every input node",
    )
    args = parser.parse_args()
    output_path = args.output or args.input.with_suffix(".dre")

    try:
        nodes, edges = read_edges(args.input, args.directed, args.ego_node)
        write_dre(output_path, nodes, edges, args.directed)
    except (OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        return 2

    print(
        f"Wrote {output_path}: {len(nodes)} nodes, {len(edges)} "
        f"{'arcs' if args.directed else 'edges'}."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
