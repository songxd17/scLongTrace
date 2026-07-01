#!/usr/bin/env python3

import argparse
import os
import subprocess


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--executable", required=True)
    parser.add_argument("--bulk", required=True)
    parser.add_argument("--single-cell", required=True)
    parser.add_argument("--hyperparameters", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--done-output", required=True)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--mcmc", type=int, default=2000)
    parser.add_argument("--mh", type=int, default=2000)
    parser.add_argument("--thinning", type=int, default=20)
    parser.add_argument("--burn-in", type=int, default=500)
    parser.add_argument("--alpha0-max", type=float, default=1.0)
    parser.add_argument("--lambda-max", type=float, default=0.2)
    parser.add_argument("--gamma-max", type=float, default=0.5)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    config_path = os.path.join(args.output_dir, "main.config")
    values = {
        "seed": args.seed,
        "bulk_data_path": os.path.abspath(args.bulk),
        "sc_rna_data_path": os.path.abspath(args.single_cell),
        "hyperparams_path": os.path.abspath(args.hyperparameters),
        "output_path": os.path.abspath(args.output_dir),
        "n_mcmc_iter": args.mcmc,
        "n_mh_iter": args.mh,
        "thinning": args.thinning,
        "burn_in": args.burn_in,
        "alpha0_max": args.alpha0_max,
        "lambda_max": args.lambda_max,
        "gamma_max": args.gamma_max,
        "alpha0_min": 0,
        "lambda_min": 0,
        "gamma_min": 0,
        "seq_err": 0.001,
        "var_cp_prob": 0.25,
        "sc_bursty_alpha0": 0.01,
        "sc_bursty_beta0": 0.01,
        "geometric_mean": 0,
    }
    with open(config_path, "w", encoding="utf-8") as handle:
        for key, value in values.items():
            handle.write(f"{key}: {value}\n")
    log_path = os.path.join(args.output_dir, "phylex.log")
    with open(log_path, "w", encoding="utf-8") as log_handle:
        result = subprocess.run(
            [args.executable, "-c", config_path],
            stdout=log_handle,
            stderr=subprocess.STDOUT,
            check=False,
        )
    if result.returncode:
        raise SystemExit(
            f"PhylEx failed with exit code {result.returncode}; see {log_path}"
        )
    expected = os.path.join(args.output_dir, "joint", "tree0", "datum2node.tsv")
    if not os.path.isfile(expected):
        raise SystemExit(f"PhylEx output is missing: {expected}")
    with open(args.done_output, "w", encoding="utf-8") as handle:
        handle.write("complete\n")


if __name__ == "__main__":
    main()
