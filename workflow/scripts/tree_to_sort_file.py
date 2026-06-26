#!/usr/bin/env python3
"""Build a taffy sort/pad file from a guide tree, ordered by distance from the reference.

Leaves are emitted in ascending patristic (branch-length) distance from the
reference genome, so the reference sits at the top. Each line is a sequence-name
*prefix* with a trailing '.' appended, the form `taffy sort -n/-p` expects: the
'.' guards against prefix collisions (so ``GCA_000001405.15.`` matches
``GCA_000001405.15.chr1`` but not ``...150...``).
"""

from __future__ import annotations

import argparse
from pathlib import Path

from ete4 import Tree


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tree", required=True, type=Path, help="Newick guide tree")
    ap.add_argument(
        "--reference", required=True, help="reference leaf name (e.g. GCA_000001405.15)"
    )
    ap.add_argument("--out", required=True, type=Path, help="output sort file")
    args = ap.parse_args()

    tree = Tree(args.tree.read_text(), parser=1)

    # Fail-fast single-element unpack: the reference must be a unique leaf.
    (ref,) = list(tree.search_nodes(name=args.reference))

    ordered = sorted(tree.leaves(), key=lambda leaf: tree.get_distance(ref, leaf))
    args.out.write_text("".join(f"{leaf.name}.\n" for leaf in ordered))


if __name__ == "__main__":
    main()
