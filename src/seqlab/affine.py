"""Affine gap alignment (Gotoh): a gap of length n costs open + (n - 1) * extend."""

from seqlab.alignment import _scorer
from seqlab.matrices import BLOSUM62

NEG = float("-inf")
M, X, Y = 0, 1, 2  # residue pair, gap in b, gap in a


def _best(values):
    """Return (highest value, its state); ties prefer M, then X, then Y."""
    k = max(range(3), key=values.__getitem__)
    return values[k], k


def _gotoh(a, b, matrix, gap_open, gap_extend, match, mismatch, local):
    if gap_open < 0 or gap_extend < 0:
        raise ValueError("Gap penalties must be zero or positive")
    a, b = a.upper(), b.upper()
    s = _scorer(matrix, match, mismatch)
    m, n = len(a), len(b)
    f = [[[NEG] * (n + 1) for _ in range(m + 1)] for _ in range(3)]
    back = [[[None] * (n + 1) for _ in range(m + 1)] for _ in range(3)]
    f[M][0][0] = 0
    if not local:
        for i in range(1, m + 1):
            f[X][i][0] = -(gap_open + (i - 1) * gap_extend)
            back[X][i][0] = X if i > 1 else M
        for j in range(1, n + 1):
            f[Y][0][j] = -(gap_open + (j - 1) * gap_extend)
            back[Y][0][j] = Y if j > 1 else M
    best, end = 0, None
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            score, k = _best([f[t][i - 1][j - 1] for t in (M, X, Y)])
            if local and score <= 0:
                score, k = 0, None  # start a new local alignment here
            f[M][i][j] = score + s(a[i - 1], b[j - 1])
            back[M][i][j] = k
            f[X][i][j], back[X][i][j] = _best([f[M][i - 1][j] - gap_open,
                f[X][i - 1][j] - gap_extend, f[Y][i - 1][j] - gap_open])
            f[Y][i][j], back[Y][i][j] = _best([f[M][i][j - 1] - gap_open,
                f[X][i][j - 1] - gap_open, f[Y][i][j - 1] - gap_extend])
            if local and f[M][i][j] > best:
                best, end = f[M][i][j], (M, i, j)
    if not local:
        best, state = _best([f[t][m][n] for t in (M, X, Y)])
        end = (state, m, n)
    if end is None:
        return 0, "", ""
    state, i, j = end
    top, bottom = [], []
    while state is not None and (i > 0 or j > 0):
        previous = back[state][i][j]
        if state == M:
            top.append(a[i - 1]); bottom.append(b[j - 1]); i -= 1; j -= 1
        elif state == X:
            top.append(a[i - 1]); bottom.append("-"); i -= 1
        else:
            top.append("-"); bottom.append(b[j - 1]); j -= 1
        state = previous
    return best, "".join(reversed(top)), "".join(reversed(bottom))


def needleman_wunsch_affine(a, b, matrix=BLOSUM62, gap_open=10, gap_extend=0.5,
                            match=1, mismatch=-1):
    """Global alignment with affine gaps. Returns (score, aligned_a, aligned_b)."""
    return _gotoh(a, b, matrix, gap_open, gap_extend, match, mismatch, local=False)


def smith_waterman_affine(a, b, matrix=BLOSUM62, gap_open=10, gap_extend=0.5,
                          match=1, mismatch=-1):
    """Local alignment with affine gaps. Returns (score, aligned_a, aligned_b)."""
    return _gotoh(a, b, matrix, gap_open, gap_extend, match, mismatch, local=True)
