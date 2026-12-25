"""Helpers for the command line: loading sequences and printing alignments."""

import os

from seqlab.basics import read_fasta


def load_sequence(arg):
    """Return a sequence from a FASTA file path (first record) or a raw sequence string."""
    if os.path.isfile(arg):
        records = read_fasta(arg)
        if not records:
            raise ValueError(f"No sequences found in {arg}")
        return next(iter(records.values()))
    seq = arg.strip().upper()
    if not seq or not seq.isalpha():
        raise ValueError(f"'{arg}' is neither an existing file nor a valid sequence")
    return seq


def alignment_stats(top, bottom):
    """Return (identical_columns, alignment_length, percent_identity, gap_columns)."""
    length = len(top)
    matches = sum(x == y and x != "-" for x, y in zip(top, bottom))
    gaps = sum("-" in (x, y) for x, y in zip(top, bottom))
    pct = 100.0 * matches / length if length else 0.0
    return matches, length, pct, gaps


def format_alignment(top, bottom, width=60):
    """Pretty-print an alignment in blocks, with '|' under identical columns."""
    lines = []
    for start in range(0, len(top), width):
        a, b = top[start:start + width], bottom[start:start + width]
        mid = "".join("|" if x == y and x != "-" else " " for x, y in zip(a, b))
        lines += [a, mid, b, ""]
    return "\n".join(lines).rstrip("\n")
