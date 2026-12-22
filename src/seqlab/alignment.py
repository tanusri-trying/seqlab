"""Pairwise alignment: Needleman-Wunsch (global) and Smith-Waterman (local), Lab 5."""

from seqlab.matrices import BLOSUM62


def _scorer(matrix, match, mismatch):
    """Return a function score(a, b). Uses `matrix` if given, else match/mismatch."""
    if matrix is None:
        return lambda x, y: match if x == y else mismatch

    def score(x, y):
        try:
            return matrix[(x, y)]
        except KeyError:
            raise ValueError(f"No score for residue pair ({x!r}, {y!r}) in matrix")

    return score


def needleman_wunsch(a, b, matrix=BLOSUM62, gap=-4, match=1, mismatch=-1):
    """Global alignment with a linear gap penalty.

    Returns (score, aligned_a, aligned_b). Pass matrix=None to use simple
    match/mismatch scores (handy for DNA). `gap` is added once per gap column.
    """
    a, b = a.upper(), b.upper()
    s = _scorer(matrix, match, mismatch)
    m, n = len(a), len(b)
    f = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        f[i][0] = i * gap
    for j in range(1, n + 1):
        f[0][j] = j * gap
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            f[i][j] = max(
                f[i - 1][j - 1] + s(a[i - 1], b[j - 1]),
                f[i - 1][j] + gap,
                f[i][j - 1] + gap,
            )
    # traceback from the bottom-right corner; ties prefer diagonal, then up, then left
    i, j = m, n
    top, bottom = [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and f[i][j] == f[i - 1][j - 1] + s(a[i - 1], b[j - 1]):
            top.append(a[i - 1]); bottom.append(b[j - 1]); i -= 1; j -= 1
        elif i > 0 and f[i][j] == f[i - 1][j] + gap:
            top.append(a[i - 1]); bottom.append("-"); i -= 1
        else:
            top.append("-"); bottom.append(b[j - 1]); j -= 1
    return f[m][n], "".join(reversed(top)), "".join(reversed(bottom))


def smith_waterman(a, b, matrix=BLOSUM62, gap=-4, match=1, mismatch=-1):
    """Local alignment with a linear gap penalty.

    Returns (score, aligned_a, aligned_b) for the best-scoring local region.
    If nothing scores above zero, returns (0, "", "").
    """
    a, b = a.upper(), b.upper()
    s = _scorer(matrix, match, mismatch)
    m, n = len(a), len(b)
    f = [[0] * (n + 1) for _ in range(m + 1)]
    best, bi, bj = 0, 0, 0
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            f[i][j] = max(
                0,
                f[i - 1][j - 1] + s(a[i - 1], b[j - 1]),
                f[i - 1][j] + gap,
                f[i][j - 1] + gap,
            )
            if f[i][j] > best:
                best, bi, bj = f[i][j], i, j
    # traceback from the best cell until the score drops to zero
    i, j = bi, bj
    top, bottom = [], []
    while i > 0 and j > 0 and f[i][j] > 0:
        if f[i][j] == f[i - 1][j - 1] + s(a[i - 1], b[j - 1]):
            top.append(a[i - 1]); bottom.append(b[j - 1]); i -= 1; j -= 1
        elif f[i][j] == f[i - 1][j] + gap:
            top.append(a[i - 1]); bottom.append("-"); i -= 1
        else:
            top.append("-"); bottom.append(b[j - 1]); j -= 1
    return best, "".join(reversed(top)), "".join(reversed(bottom))


def score_alignment(top, bottom, matrix=BLOSUM62, gap=-4, match=1, mismatch=-1):
    """Re-score an existing alignment column by column (used to cross-check results)."""
    s = _scorer(matrix, match, mismatch)
    total = 0
    for x, y in zip(top, bottom):
        total += gap if "-" in (x, y) else s(x, y)
    return total
