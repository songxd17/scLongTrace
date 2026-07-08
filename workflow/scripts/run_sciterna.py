#!/usr/bin/env python3

import argparse
import os
import sys


def parse_bool(value):
    return str(value).strip().lower() in {"1", "true", "t", "yes", "y"}


def main():
    parser = argparse.ArgumentParser(
        description="Run the external SCITE-RNA Python implementation."
    )
    parser.add_argument("--repository", required=True)
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--n-rounds", type=int, default=2)
    parser.add_argument("--n-keep", type=int, default=300)
    parser.add_argument("--posterior-cutoff", type=float, default=0.05)
    parser.add_argument(
        "--filter-method",
        choices=("threshold", "first_k", "highest_post"),
        default="threshold",
    )
    parser.add_argument("--tree-space", default="c,m")
    parser.add_argument("--flipped-mutation-direction", default="true")
    parser.add_argument("--reshuffle-nodes", default="false")
    parser.add_argument("--ref-to-alt", default="false")
    parser.add_argument("--complete-marker", required=True)
    args = parser.parse_args()

    repository = os.path.abspath(args.repository)
    if not os.path.isfile(os.path.join(repository, "src_python", "generate_results.py")):
        raise SystemExit(f"SCITE-RNA Python source was not found under: {repository}")
    if not os.path.isfile(os.path.join(repository, "config", "config.yaml")):
        raise SystemExit(f"SCITE-RNA config/config.yaml was not found under: {repository}")

    sys.path.insert(0, repository)
    try:
        from src_python.generate_results import generate_sciterna_results
    except ModuleNotFoundError as error:
        raise SystemExit(
            "SCITE-RNA dependency is missing: "
            f"{error.name}. Run this adapter with the Python executable from "
            "the SCITE-RNA environment."
        ) from error

    tree_space = [
        item.strip() for item in args.tree_space.split(",") if item.strip()
    ]
    if not tree_space or any(item not in {"c", "m"} for item in tree_space):
        raise SystemExit("--tree-space must be a comma-separated combination of c and m")

    os.makedirs(args.output_dir, exist_ok=True)
    generate_sciterna_results(
        path=os.path.abspath(args.input_dir),
        pathout=os.path.abspath(args.output_dir),
        n_bootstrap=0,
        use_bootstrap=False,
        tree_space=tree_space,
        flipped_mutation_direction=parse_bool(args.flipped_mutation_direction),
        n_keep=args.n_keep,
        posterior_cutoff=args.posterior_cutoff,
        n_rounds=args.n_rounds,
        only_preprocessing=False,
        method=args.filter_method,
        reshuffle_nodes=parse_bool(args.reshuffle_nodes),
        ref_to_alt=parse_bool(args.ref_to_alt),
    )
    os.makedirs(os.path.dirname(args.complete_marker), exist_ok=True)
    with open(args.complete_marker, "w", encoding="utf-8") as handle:
        handle.write("SCITE-RNA completed\n")


if __name__ == "__main__":
    main()
