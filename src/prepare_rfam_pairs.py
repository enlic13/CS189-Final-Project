import argparse
import gzip
import itertools
import pathlib
import random

from metrics import pairs_from_gapped
from synth import save_dataset

VALID = set("ACGTU-")


def read_stockholm(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    seqs = {}
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line == "//":
                break
            if not line or line.startswith("#"):
                continue
            name, seq = line.split(None, 1)
            seqs[name] = seqs.get(name, "") + seq.replace(" ", "").replace(".", "-").upper()
    return {k: v for k, v in seqs.items() if set(v) <= VALID}


def identity(ga, gb):
    both = [(x, y) for x, y in zip(ga, gb) if x != "-" and y != "-"]
    if not both:
        return 0.0, 0
    return sum(x == y for x, y in both) / len(both), len(both)


def select_pairs(seqs, bins, per_bin, min_overlap, seed, max_tries=50000):
    rng = random.Random(seed)
    names = sorted(seqs)
    chosen = {b: [] for b in bins}
    seen = set()
    for _ in range(max_tries):
        if all(len(v) >= per_bin for v in chosen.values()):
            break
        n1, n2 = rng.sample(names, 2)
        if (n1, n2) in seen or (n2, n1) in seen:
            continue
        seen.add((n1, n2))
        ident, overlap = identity(seqs[n1], seqs[n2])
        if overlap < min_overlap:
            continue
        for (lo, hi) in bins:
            if lo <= ident < hi and len(chosen[(lo, hi)]) < per_bin:
                chosen[(lo, hi)].append((n1, n2, ident))
                break
    return chosen


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sto", required=True)
    ap.add_argument("--per-bin", type=int, default=10)
    ap.add_argument("--min-overlap", type=int, default=50,
                    help="min columns where both sequences have a base")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out", default="data/real/rfam_pairs.csv")
    args = ap.parse_args()

    seqs = read_stockholm(args.sto)
    print(f"{len(seqs)} usable sequences")
    bins = [(0.0, 0.6), (0.6, 0.75), (0.75, 0.9), (0.9, 1.01)]
    chosen = select_pairs(seqs, bins, args.per_bin, args.min_overlap, args.seed)

    records = []
    for (lo, hi), pairs in chosen.items():
        label = f"real_id{int(lo*100)}-{min(int(hi*100), 100)}"
        print(f"{label}: {len(pairs)} pairs")
        for k, (n1, n2, ident) in enumerate(pairs):
            ga, gb = seqs[n1], seqs[n2]
            records.append(dict(condition=label, partial=False, pair_id=k,
                                a=ga.replace("-", ""), b=gb.replace("-", ""),
                                truth=pairs_from_gapped(ga, gb)))
    pathlib.Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    save_dataset(records, args.out)
    print(f"saved {len(records)} pairs to {args.out}")


if __name__ == "__main__":
    main()