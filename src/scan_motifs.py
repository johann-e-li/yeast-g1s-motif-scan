"""Scan promoter sequences for SCB and MCB motifs.

Both strands, overlapping matches, whitespace-normalized. Reports per-gene raw
counts and density (occurrences per kb), since promoter length varies widely
after neighbor-truncation (see fetch_sequences.py).
"""
import re
from pathlib import Path

import pandas as pd

SCB_SITES = ["CACGAAA", "CGCGAAA"]
MCB_SITES = ["ACGCGA", "ACGCGT"]

COMPLEMENT = str.maketrans("ACGT", "TGCA")

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
RESULTS_DIR = REPO_ROOT / "results"


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def clean_sequence(seq):
    """Strip whitespace/newlines and uppercase. Sequences sourced from FASTA
    should already be clean; this also makes the scanner safe for sequences
    pasted from formatted sources (triple-quoted strings, line-wrapped FASTA)."""
    return "".join(str(seq).split()).upper()


def count_overlapping(seq, motif):
    return sum(1 for _ in re.finditer(f"(?=({re.escape(motif)}))", seq))


def _count_both_strands(seq, sites):
    """Count occurrences of `sites` on both strands of `seq`.

    Rather than reverse-complementing the whole sequence, each site's own
    reverse complement is searched for directly in the given (forward)
    sequence -- equivalent to scanning both strands, but without the bug of
    double-counting palindromic sites (e.g. MCB's ACGCGT, which equals its
    own reverse complement): if site == revcomp(site), it is only searched
    for once, not twice.
    """
    patterns = set()
    for site in sites:
        patterns.add(site)
        patterns.add(reverse_complement(site))
    return sum(count_overlapping(seq, p) for p in patterns)


def scan_sequence(seq):
    """Count SCB/MCB occurrences on both strands, overlapping, whitespace-normalized."""
    seq = clean_sequence(seq)
    scb = _count_both_strands(seq, SCB_SITES)
    mcb = _count_both_strands(seq, MCB_SITES)
    length_bp = len(seq)
    length_kb = length_bp / 1000 if length_bp else 0.0
    return {
        "scb_count": scb,
        "mcb_count": mcb,
        "length_bp": length_bp,
        "scb_density_per_kb": (scb / length_kb) if length_kb else 0.0,
        "mcb_density_per_kb": (mcb / length_kb) if length_kb else 0.0,
    }


def scan_promoters(promoters_df):
    results = promoters_df["promoter_seq"].apply(scan_sequence).apply(pd.Series)
    out = pd.concat(
        [promoters_df[["gene_id", "gene_name", "chrom", "strand", "group"]], results],
        axis=1,
    )
    return out


def main():
    promoters_df = pd.read_csv(DATA_DIR / "promoters.csv")
    counts_df = scan_promoters(promoters_df)
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    out_path = RESULTS_DIR / "motif_counts.csv"
    counts_df.to_csv(out_path, index=False)

    for group, sub in counts_df.groupby("group"):
        print(
            f"{group} (n={len(sub)}): "
            f"SCB present in {(sub.scb_count > 0).mean():.1%}, "
            f"MCB present in {(sub.mcb_count > 0).mean():.1%}, "
            f"mean SCB density/kb={sub.scb_density_per_kb.mean():.3f}, "
            f"mean MCB density/kb={sub.mcb_density_per_kb.mean():.3f}"
        )
    print(f"Wrote {out_path}")
    return counts_df


if __name__ == "__main__":
    main()
