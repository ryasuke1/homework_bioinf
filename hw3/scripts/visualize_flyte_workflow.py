#!/usr/bin/env python3
"""Render the Flyte workflow DAG to DOT and PNG using Flytekit node metadata."""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path


def _node_label(node: object) -> str:
    entity = getattr(node, "flyte_entity", None)
    name = getattr(entity, "name", None) or getattr(entity, "__name__", None)
    if not name:
        name = getattr(node, "id", "node")
    return str(name).split(".")[-1]


def _dot_escape(value: str) -> str:
    return value.replace("\\", "\\\\").replace('"', '\\"')


def build_dot(workflow: object) -> str:
    nodes = list(getattr(workflow, "nodes"))
    downstream = {getattr(node, "id"): set() for node in nodes}
    lines = [
        "digraph flyte_mapping_qc {",
        "  graph [rankdir=LR, bgcolor=white, pad=0.25, nodesep=0.45, ranksep=0.6];",
        "  node [shape=box, style=\"rounded,filled\", fillcolor=\"#F7F9FC\", color=\"#506078\", fontname=\"Helvetica\", fontsize=11];",
        "  edge [color=\"#506078\", arrowsize=0.7];",
        "  start [shape=circle, label=\"start\", fillcolor=\"#E8F5E9\", width=0.55];",
        "  end [shape=doublecircle, label=\"end\", fillcolor=\"#E3F2FD\", width=0.55];",
    ]

    for node in nodes:
        node_id = getattr(node, "id")
        label = _node_label(node)
        lines.append(f'  "{_dot_escape(node_id)}" [label="{_dot_escape(label)}"];')

    for node in nodes:
        node_id = getattr(node, "id")
        upstream_nodes = list(getattr(node, "upstream_nodes", []))
        if not upstream_nodes:
            lines.append(f'  start -> "{_dot_escape(node_id)}";')
        for upstream in upstream_nodes:
            upstream_id = getattr(upstream, "id")
            downstream.setdefault(upstream_id, set()).add(node_id)
            lines.append(f'  "{_dot_escape(upstream_id)}" -> "{_dot_escape(node_id)}";')

    for node in nodes:
        node_id = getattr(node, "id")
        if not downstream.get(node_id):
            lines.append(f'  "{_dot_escape(node_id)}" -> end;')

    lines.append("}")
    return "\n".join(lines) + "\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dot", type=Path, default=Path("results/flyte_mapping_qc_dag.dot"))
    parser.add_argument("--png", type=Path, default=Path("results/flyte_mapping_qc_dag.png"))
    args = parser.parse_args()

    project_root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(project_root))
    from workflows.mapping_qc_workflow import mapping_quality_workflow

    dot = build_dot(mapping_quality_workflow)
    args.dot.parent.mkdir(parents=True, exist_ok=True)
    args.dot.write_text(dot, encoding="utf-8")
    subprocess.run(["dot", "-Tpng", str(args.dot), "-o", str(args.png)], check=True)
    print(f"Wrote {args.dot}")
    print(f"Wrote {args.png}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

