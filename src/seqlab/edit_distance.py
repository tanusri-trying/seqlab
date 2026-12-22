"""Levenshtein edit distance with traceback (Lab 3)."""


def edit_matrix(a, b):
    """Fill the dynamic-programming matrix for the edit distance of a and b.

    d[i][j] is the minimum number of edits to turn a[:i] into b[:j].
    """
    m, n = len(a), len(b)
    d = [[0] * (n + 1) for _ in range(m + 1)]
    for i in range(m + 1):
        d[i][0] = i
    for j in range(n + 1):
        d[0][j] = j
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            cost = 0 if a[i - 1] == b[j - 1] else 1
            d[i][j] = min(
                d[i - 1][j] + 1,         # delete a[i-1]
                d[i][j - 1] + 1,         # insert b[j-1]
                d[i - 1][j - 1] + cost,  # match or substitute
            )
    return d


def levenshtein_distance(a, b):
    """Minimum number of insertions, deletions and substitutions to turn a into b."""
    return edit_matrix(a, b)[len(a)][len(b)]


def levenshtein_traceback(a, b):
    """Return (distance, aligned_a, aligned_b, operations).

    Operations turn a into b, one per alignment column: "match", "substitute",
    "delete" (character in a only) or "insert" (character in b only).
    Gaps are written as "-" in the aligned strings.
    """
    d = edit_matrix(a, b)
    i, j = len(a), len(b)
    top, bottom, ops = [], [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0 and d[i][j] == d[i - 1][j - 1] + (a[i - 1] != b[j - 1]):
            ops.append("match" if a[i - 1] == b[j - 1] else "substitute")
            top.append(a[i - 1])
            bottom.append(b[j - 1])
            i -= 1
            j -= 1
        elif i > 0 and d[i][j] == d[i - 1][j] + 1:
            ops.append("delete")
            top.append(a[i - 1])
            bottom.append("-")
            i -= 1
        else:
            ops.append("insert")
            top.append("-")
            bottom.append(b[j - 1])
            j -= 1
    return (
        d[len(a)][len(b)],
        "".join(reversed(top)),
        "".join(reversed(bottom)),
        list(reversed(ops)),
    )
