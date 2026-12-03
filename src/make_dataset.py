"""Generate the synthetic dataset once and save it.
"""
import argparse
import pathlib

from synth import generate_dataset, save_dataset

ap = argparse.ArgumentParser()
ap.add_argument("--pairs", type=int, default=20)
ap.add_argument("--core", type=int, default=100)
ap.add_argument("--flank", type=int, default=40)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--out", default="data/synthetic_pairs.csv")
args = ap.parse_args()

pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
n = save_dataset(generate_dataset(args.pairs, args.core, args.flank, args.seed), args.out)
print(f"saved {n} pairs to {args.out}")