"""Run every scoring configuration on every synthetic pair
"""
import argparse
from itertools import product
from math import gcd

import pandas as pd

from align import needleman_wunsch, smith_waterman
from metrics import evaluate
from synth import generate_dataset, load_dataset

MATCH = [1, 2, 3]
MISMATCH = [-1, -2, -3]
GAP = [-1, -2, -4, -6]
ALGORITHMS = {"global": needleman_wunsch, "local": smith_waterman}


def scoring_configs(dedupe=True):
    seen, out = set(), []
    for m, mm, g in product(MATCH, MISMATCH, GAP):
        d = gcd(gcd(abs(m), abs(mm)), abs(g))
        key = (m // d, mm // d, g // d)
        if dedupe and key in seen:
            continue
        seen.add(key)
        out.append((m, mm, g))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pairs", type=int, default=10)
    ap.add_argument("--core", type=int, default=100)
    ap.add_argument("--flank", type=int, default=40)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--data", default=None, help="saved dataset CSV from make_dataset.py")
    ap.add_argument("--full-grid", action="store_true", help="keep redundant ratio configs")
    ap.add_argument("--out", default="results/results.csv")
    args = ap.parse_args()

    configs = scoring_configs(dedupe=not args.full_grid)
    print(f"{len(configs)} scoring configs x {len(ALGORITHMS)} algorithms")
    rows = []
    records = load_dataset(args.data) if args.data else generate_dataset(
        args.pairs, args.core, args.flank, args.seed)
    last_id = None
    for rec in records:
        a, b = rec["a"], rec["b"]
        for (m, mm, g), (name, fn) in product(configs, ALGORITHMS.items()):
            score, pairs = fn(a, b, m, mm, g)
            res = evaluate(set(pairs), rec["truth"], len(a), len(b), score)
            rows.append(dict(condition=rec["condition"], partial=rec["partial"],
                             pair_id=rec["pair_id"], algorithm=name,
                             match=m, mismatch=mm, gap=g, **res))
        tag = (rec["condition"], rec["partial"])
        if tag != last_id:
            print("running:", rec["condition"], "partial" if rec["partial"] else "full")
            last_id = tag
    pd.DataFrame(rows).to_csv(args.out, index=False)
    print("saved", args.out, f"({len(rows)} rows)")


if __name__ == "__main__":
    main()