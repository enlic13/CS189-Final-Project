def gap_stats(pairs):
    """Internal gaps: runs of unaligned bases between consecutive aligned pairs"""
    runs = []
    for (i1, j1), (i2, j2) in zip(pairs, pairs[1:]):
        if i2 - i1 > 1:
            # gap in b
            runs.append(i2 - i1 - 1) 
        if j2 - j1 > 1:
            # gap in a
            runs.append(j2 - j1 - 1)
    return len(runs), (sum(runs) / len(runs) if runs else 0.0)


def evaluate(pred, truth, n, m, score):
    n_gaps, mean_gap = gap_stats(sorted(pred))
    out = dict(score=score, n_aligned=len(pred), n_gaps=n_gaps, mean_gap_len=mean_gap,
               coverage=2 * len(pred) / (n + m))
    if truth is not None:
        tp = len(pred & truth)
        precision = tp / len(pred) if pred else 0.0
        recall = tp / len(truth) if truth else 0.0
        f1 = 2 * precision * recall / (precision + recall) if tp else 0.0
        out.update(precision=precision, recall=recall, f1=f1)
    return out


def pairs_from_gapped(ga, gb):
    pairs, i, j = set(), 0, 0
    for x, y in zip(ga, gb):
        if x != "-" and y != "-":
            pairs.add((i, j))
        i += x != "-"
        j += y != "-"
    return pairs