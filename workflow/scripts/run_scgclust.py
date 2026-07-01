#!/usr/bin/env python3

import argparse
import os
import re
import subprocess
import sys


def parse_assignments(text):
    match = re.search(
        r"Best cluster silhouette:\s*\[(.*?)\]\s*best cluster v_measure:",
        text,
        flags=re.DOTALL,
    )
    if not match:
        raise ValueError("SCGclust did not print a best cluster assignment")
    return [int(value) for value in re.findall(r"-?\d+", match.group(1))]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repository", required=True)
    parser.add_argument("--snv", required=True)
    parser.add_argument("--cnv", required=True)
    parser.add_argument("--labels", required=True)
    parser.add_argument("--assignment-output", required=True)
    parser.add_argument("--log-output", required=True)
    parser.add_argument("--n-clusters", type=int, required=True)
    parser.add_argument("--n-epochs", type=int, default=1000)
    parser.add_argument("--architecture", default="99,99,16")
    parser.add_argument("--learning-rates", default="0.001")
    parser.add_argument("--dropout-rate", type=float, default=0.5)
    parser.add_argument("--collapse-regularization", type=float, default=1.0)
    parser.add_argument("--model-type", choices=["gat", "gcn", "gatcn"], default="gatcn")
    parser.add_argument(
        "--feature-type",
        choices=["dot", "cosine", "euclidean", "pearson"],
        default="euclidean",
    )
    args = parser.parse_args()

    train = os.path.join(os.path.abspath(args.repository), "train.py")
    if not os.path.isfile(train):
        raise SystemExit(f"SCGclust train.py not found: {train}")
    command = [
        sys.executable, train,
        "--CNA_path", os.path.abspath(args.cnv),
        "--SNV_path", os.path.abspath(args.snv),
        "--labels_path", os.path.abspath(args.labels),
        "--architecture", args.architecture,
        "--n_clusters", str(args.n_clusters),
        "--n_epochs", str(args.n_epochs),
        "--learning_rates", args.learning_rates,
        "--dropout_rate", str(args.dropout_rate),
        "--collapse_regularization", str(args.collapse_regularization),
        "--model_type", args.model_type,
        "--feature_type", args.feature_type,
    ]
    result = subprocess.run(
        command,
        cwd=args.repository,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        check=False,
    )
    os.makedirs(os.path.dirname(args.log_output), exist_ok=True)
    with open(args.log_output, "w", encoding="utf-8") as handle:
        handle.write(result.stdout)
    if result.returncode:
        raise SystemExit(
            f"SCGclust failed with exit code {result.returncode}; "
            f"see {args.log_output}"
        )
    try:
        assignments = parse_assignments(result.stdout)
    except ValueError as error:
        raise SystemExit(f"{error}; see {args.log_output}")
    with open(args.assignment_output, "w", encoding="utf-8") as handle:
        handle.write("\n".join(str(value) for value in assignments) + "\n")


if __name__ == "__main__":
    main()
