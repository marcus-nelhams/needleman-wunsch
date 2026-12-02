"""Two ways to find the best global alignment of two sequences.

1. needleman_wunsch: dynamic programming. Fills a table once, so it is fast.
2. naive_alignment:  plain recursion. Recomputes the same subproblems over and
                     over, so it gets very slow as sequences get longer.

Both use the same scoring and always give the same best score.
"""

# Scoring
MATCH = 1  # same letter in both sequences
MISMATCH = -1  # different letters
GAP = -2  # a letter lined up with a gap "-"


def letter_score(x, y):
    return MATCH if x == y else MISMATCH


def needleman_wunsch(a, b):
    """Return (score, aligned_a, aligned_b) using the Needleman-Wunsch algorithm."""
    rows, cols = len(a) + 1, len(b) + 1

    # table[i][j] = best score for aligning the first i letters of a
    #               with the first j letters of b
    table = [[0] * cols for _ in range(rows)]

    # First column and first row: only gaps
    for i in range(1, rows):
        table[i][0] = i * GAP
    for j in range(1, cols):
        table[0][j] = j * GAP

    # Fill in the rest of the table
    for i in range(1, rows):
        for j in range(1, cols):
            diagonal = table[i - 1][j - 1] + letter_score(a[i - 1], b[j - 1])
            up = table[i - 1][j] + GAP  # gap in b
            left = table[i][j - 1] + GAP  # gap in a
            table[i][j] = max(diagonal, up, left)

    # Traceback: walk from the bottom-right corner back to the top-left
    aligned_a, aligned_b = "", ""
    i, j = len(a), len(b)
    while i > 0 or j > 0:
        if i > 0 and j > 0 and table[i][j] == table[i - 1][j - 1] + letter_score(a[i - 1], b[j - 1]):
            aligned_a = a[i - 1] + aligned_a
            aligned_b = b[j - 1] + aligned_b
            i -= 1
            j -= 1
        elif i > 0 and table[i][j] == table[i - 1][j] + GAP:
            aligned_a = a[i - 1] + aligned_a
            aligned_b = "-" + aligned_b
            i -= 1
        else:
            aligned_a = "-" + aligned_a
            aligned_b = b[j - 1] + aligned_b
            j -= 1

    return table[len(a)][len(b)], aligned_a, aligned_b


def naive_alignment(a, b):
    """Return the best alignment score using plain recursion (no table).

    Same rule as Needleman-Wunsch, but nothing is saved, so the same
    subproblems are solved again and again.
    """
    if len(a) == 0:
        return len(b) * GAP
    if len(b) == 0:
        return len(a) * GAP

    diagonal = naive_alignment(a[:-1], b[:-1]) + letter_score(a[-1], b[-1])
    up = naive_alignment(a[:-1], b) + GAP
    left = naive_alignment(a, b[:-1]) + GAP
    return max(diagonal, up, left)


def percent_identity(aligned_a, aligned_b):
    """Percent of alignment columns where both letters are the same."""
    same = sum(1 for x, y in zip(aligned_a, aligned_b) if x == y)
    return 100 * same / len(aligned_a)
