"""Benchmark SeqLab alignments against EMBOSS Needle (global) and Water (local).

Run from the repo root:  python scripts/benchmark.py
Outputs: results/benchmark.csv and results/gap_penalty.png
"""

import csv
import random
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

from seqlab.alignment import needleman_wunsch, smith_waterman

GAP = 4  # penalty per gap column (EMBOSS: gapopen = gapextend = 4 gives a linear gap)
AA = "ARNDCQEGHILKMFPSTWYV"
RESULTS = Path("results")


def make_pairs(seed=42):
    """Reproducible synthetic protein pairs at increasing divergence, plus a fragment pair."""
    rng = random.Random(seed)
    base = "".join(rng.choice(AA) for _ in range(150))

    def mutate(seq, rate):
        out = []
        for c in seq:
            r = rng.random()
            if r < rate * 0.7:
                out.append(rng.choice(AA))      # substitution
            elif r < rate * 0.85:
                continue                        # deletion
            elif r < rate:
                out.append(c + rng.choice(AA))  # insertion
            else:
                out.append(c)
        return "".join(out)

    pairs = [(f"diverged_{int(r * 100)}pct", base, mutate(base, r)) for r in (0.1, 0.3, 0.5, 0.7)]
    pairs.append(("fragment", base, base[40:110]))
    return pairs


def write_fasta(path, name, seq):
    Path(path).write_text(f">{name}\n{seq}\n")


def emboss_score(tool, seq_a, seq_b, workdir):
    """Run EMBOSS needle or water with a linear gap penalty and return its score."""
    fa, fb, out = (Path(workdir) / n for n in ("a.fa", "b.fa", f"{tool}.txt"))
    write_fasta(fa, "A", seq_a)
    write_fasta(fb, "B", seq_b)
    cmd = [tool, "-asequence", str(fa), "-bsequence", str(fb),
           "-gapopen", str(GAP), "-gapextend", str(GAP),
           "-datafile", "EBLOSUM62", "-outfile", str(out), "-auto"]
    if tool == "needle":  # our Needleman-Wunsch also penalises end gaps, so EMBOSS must too
        cmd += ["-endweight", "Y", "-endopen", str(GAP), "-endextend", str(GAP)]
    subprocess.run(cmd, check=True, capture_output=True)
    return parse_score(out.read_text())


def parse_score(text):
    match = re.search(r"#\s*Score:\s*(-?\d+(?:\.\d+)?)", text)
    if not match:
        raise ValueError("Could not find a score in the EMBOSS output")
    return float(match.group(1))


def run_benchmark():
    for tool in ("needle", "water"):
        if shutil.which(tool) is None:
            raise SystemExit(f"EMBOSS '{tool}' not found. Install it first.")
    RESULTS.mkdir(exist_ok=True)
    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for name, a, b in make_pairs():
            ours_g = needleman_wunsch(a, b, gap=-GAP)[0]
            ours_l = smith_waterman(a, b, gap=-GAP)[0]
            emb_g = emboss_score("needle", a, b, tmp)
            emb_l = emboss_score("water", a, b, tmp)
            rows.append({
                "pair": name, "len_a": len(a), "len_b": len(b),
                "seqlab_global": ours_g, "needle": emb_g, "global_match": ours_g == emb_g,
                "seqlab_local": ours_l, "water": emb_l, "local_match": ours_l == emb_l,
            })
    with open(RESULTS / "benchmark.csv", "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    print(f"{'pair':<14}{'SeqLab NW':>10}{'needle':>9}{'ok':>5}{'SeqLab SW':>11}{'water':>9}{'ok':>5}")
    for r in rows:
        print(f"{r['pair']:<14}{r['seqlab_global']:>10.0f}{r['needle']:>9.0f}"
              f"{'yes' if r['global_match'] else 'NO':>5}{r['seqlab_local']:>11.0f}"
              f"{r['water']:>9.0f}{'yes' if r['local_match'] else 'NO':>5}")
    return rows


def gap_penalty_plot():
    """Plot how the gap penalty changes global and local scores for one diverged pair."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    RESULTS.mkdir(exist_ok=True)
    _, a, b = make_pairs()[1]
    gaps = list(range(1, 13))
    glob = [needleman_wunsch(a, b, gap=-g)[0] for g in gaps]
    loc = [smith_waterman(a, b, gap=-g)[0] for g in gaps]
    plt.figure(figsize=(6, 4))
    plt.plot(gaps, glob, "o-", label="Global (Needleman-Wunsch)")
    plt.plot(gaps, loc, "s-", label="Local (Smith-Waterman)")
    plt.xlabel("Gap penalty per gap column")
    plt.ylabel("Alignment score (BLOSUM62)")
    plt.title("Effect of gap penalty on alignment score")
    plt.legend()
    plt.tight_layout()
    plt.savefig(RESULTS / "gap_penalty.png", dpi=150)
    print("Saved results/gap_penalty.png")


if __name__ == "__main__":
    gap_penalty_plot()
    run_benchmark()
