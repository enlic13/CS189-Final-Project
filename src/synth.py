import numpy as np

BASES = "ACGT"

CONDITIONS = {
    "control":  dict(sub=0.00, ins=0.00, dele=0.00, max_indel=1),
    "low":      dict(sub=0.03, ins=0.00, dele=0.00, max_indel=1),
    "moderate": dict(sub=0.075, ins=0.00, dele=0.00, max_indel=1),
    "high":     dict(sub=0.15, ins=0.00, dele=0.00, max_indel=1),
    "indels":   dict(sub=0.00, ins=0.02, dele=0.02, max_indel=5),
    "mixed":    dict(sub=0.05, ins=0.01, dele=0.01, max_indel=3),
}


def random_dna(rng, length):
    return "".join(rng.choice(list(BASES), size=length))


def mutate(anc, rng, sub, ins, dele, max_indel):
    out, truth, i = [], [], 0
    while i < len(anc):
        # insertion before base i
        if rng.random() < ins:
            n_ins = int(rng.integers(1, max_indel + 1))
            out.extend(str(x) for x in rng.choice(list(BASES), size=n_ins))
        
        # delete a run starting at i
        if rng.random() < dele:
            i += int(rng.integers(1, max_indel + 1))
            continue
        base = anc[i]

        # substitution
        if rng.random() < sub:
            base = str(rng.choice([x for x in BASES if x != base]))
        truth.append((i, len(out)))
        out.append(base)
        i += 1
    return "".join(out), truth


def make_pair(condition, rng, core_len=100, flank_len=0):
    anc = random_dna(rng, core_len)
    mut, truth = mutate(anc, rng, **CONDITIONS[condition])
    if flank_len:
        a = random_dna(rng, flank_len) + anc + random_dna(rng, flank_len)
        b = random_dna(rng, flank_len) + mut + random_dna(rng, flank_len)
        truth = [(i + flank_len, j + flank_len) for i, j in truth]
    else:
        a, b = anc, mut
    return a, b, set(truth)


def generate_dataset(n_pairs=20, core_len=100, flank_len=40, seed=0):
    rng = np.random.default_rng(seed)
    for cond in CONDITIONS:
        for partial in (False, True):
            for k in range(n_pairs):
                a, b, truth = make_pair(cond, rng, core_len, flank_len if partial else 0)
                yield dict(condition=cond, partial=partial, pair_id=k, a=a, b=b, truth=truth)


if __name__ == "__main__":
    rng = np.random.default_rng(0)
    a, b, truth = make_pair("mixed", rng, 40)
    print(a); print(b); print(len(truth), "true aligned pairs")


# saving / loading 
import json
import pandas as pd


def save_dataset(records, path):
    rows = [dict(condition=r["condition"], partial=r["partial"], pair_id=r["pair_id"],
                 len_a=len(r["a"]), len_b=len(r["b"]), n_true_pairs=len(r["truth"]),
                 a=r["a"], b=r["b"], truth=json.dumps(sorted(r["truth"])))
            for r in records]
    pd.DataFrame(rows).to_csv(path, index=False)
    return len(rows)


def load_dataset(path):
    df = pd.read_csv(path)
    for r in df.itertuples():
        yield dict(condition=r.condition, partial=bool(r.partial), pair_id=int(r.pair_id),
                   a=r.a, b=r.b, truth={tuple(p) for p in json.loads(r.truth)})