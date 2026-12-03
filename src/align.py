def _dp_traceback(S, a, b, match, mismatch, gap, i, j, local):
    pairs = []
    while True:
        if local and S[i][j] <= 0:
            break
        if not local and i == 0 and j == 0:
            break
        if i > 0 and j > 0 and S[i][j] == S[i-1][j-1] + (match if a[i-1] == b[j-1] else mismatch):
            pairs.append((i-1, j-1))
            i -= 1
            j -= 1
        elif i > 0 and S[i][j] == S[i-1][j] + gap:
            i -= 1
        else:
            j -= 1
    return pairs[::-1]


def needleman_wunsch(a, b, match=1, mismatch=-1, gap=-2):
    """Global alignment: mismatch and gap are given as negative numbers"""
    n, m = len(a), len(b)
    S = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1):
        S[i][0] = i * gap
    for j in range(1, m + 1):
        S[0][j] = j * gap
    for i in range(1, n + 1):
        ai = a[i-1]
        for j in range(1, m + 1):
            diag = S[i-1][j-1] + (match if ai == b[j-1] else mismatch)
            up = S[i-1][j] + gap
            left = S[i][j-1] + gap
            S[i][j] = max(diag, up, left)
    pairs = _dp_traceback(S, a, b, match, mismatch, gap, n, m, local=False)
    return S[n][m], pairs


def smith_waterman(a, b, match=1, mismatch=-1, gap=-2):
    """Local alignment: zero floor, start at the best cell, stop at a zero"""
    n, m = len(a), len(b)
    S = [[0] * (m + 1) for _ in range(n + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, n + 1):
        ai = a[i-1]
        for j in range(1, m + 1):
            diag = S[i-1][j-1] + (match if ai == b[j-1] else mismatch)
            up = S[i-1][j] + gap
            left = S[i][j-1] + gap
            S[i][j] = max(0, diag, up, left)
            if S[i][j] > best:
                best, bi, bj = S[i][j], i, j
    if best == 0:
        return 0, []
    pairs = _dp_traceback(S, a, b, match, mismatch, gap, bi, bj, local=True)
    return best, pairs


def format_alignment(a, b, pairs):
    """Gapped strings for the aligned span"""
    if not pairs:
        return "", ""
    top, bot = [], []
    pi, pj = pairs[0]
    for k, (i, j) in enumerate(pairs):
        if k > 0:
            for x in range(pi + 1, i):
                top.append(a[x]); bot.append("-")
            for y in range(pj + 1, j):
                top.append("-"); bot.append(b[y])
        top.append(a[i]); bot.append(b[j])
        pi, pj = i, j
    return "".join(top), "".join(bot)


if __name__ == "__main__":
    s, p = needleman_wunsch("GATTACA", "GCATGCU", 1, -1, -1)
    print("NW score:", s)
    print("\n".join(format_alignment("GATTACA", "GCATGCU", p)))