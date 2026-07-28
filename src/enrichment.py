"""Test SCB/MCB motif enrichment in the G1/S regulon vs. background promoters.

Two complementary tests, both motifs, BH-corrected across the resulting 4
comparisons:

  1. Fisher's exact test on gene-level presence/absence (regulon vs.
     background), full background population, odds ratio + 95% CI. This is
     the standard test for "is this motif over-represented in this gene set,"
     matches convention in the motif-enrichment literature, and gives a clean
     interpretable effect size — but it discards magnitude (a promoter with
     1 hit counts the same as one with 5) and is sensitive to promoter length.

  2. A dinucleotide-content-preserving permutation test on motif density
     (occurrences/kb). Each regulon promoter is shuffled N times preserving
     its exact dinucleotide composition (Altschul-Erikson algorithm, via
     random Eulerian-path sampling over the sequence's transition graph) to
     build a null distribution of expected density under "no real motif,
     just this sequence's own composition." Naive mononucleotide shuffling
     would inflate significance because yeast promoters have real dinucleotide
     bias; this controls for that. Reported as an effect size (observed -
     null mean) / null SD with a percentile CI from the null distribution.

This is a positive control: SCB/MCB enrichment in the G1/S regulon is
established biology (Iyer et al. 2001; Simon et al. 2001), not a novel
finding. If these tests fail to recover it, that indicates a bug in this
pipeline, not a biological result.
"""
import random
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.contingency_tables import Table2x2
from statsmodels.stats.multitest import multipletests

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from scan_motifs import scan_sequence, clean_sequence

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
RESULTS_DIR = REPO_ROOT / "results"

N_PERMUTATIONS = 1000
RANDOM_SEED = 0
MOTIFS = ["scb", "mcb"]


def dinucleotide_shuffle(seq, rng):
    """Random Eulerian-path resample of the sequence's dinucleotide transition
    graph. Preserves sequence length, mononucleotide counts, dinucleotide
    counts, and the first/last base exactly; verified in tests/test_scan.py.
    """
    seq = seq.upper()
    n = len(seq)
    if n < 3:
        return seq
    start_char, end_char = seq[0], seq[-1]

    edges = {}
    eid = 0
    for i in range(n - 1):
        a, b = seq[i], seq[i + 1]
        edges.setdefault(a, []).append((eid, b))
        eid += 1
    virtual_id = None
    if start_char != end_char:
        virtual_id = eid
        edges.setdefault(end_char, []).append((virtual_id, start_char))
        eid += 1
    for node in edges:
        rng.shuffle(edges[node])
    remaining = {node: len(lst) for node, lst in edges.items()}

    def walk(start_node):
        path_nodes = [start_node]
        path_edges = []
        cur = start_node
        while remaining.get(cur, 0) > 0:
            remaining[cur] -= 1
            idx = remaining[cur]
            eid_, nxt = edges[cur][idx]
            path_edges.append(eid_)
            path_nodes.append(nxt)
            cur = nxt
        return path_nodes, path_edges

    circuit_nodes, circuit_edges = walk(start_char)
    changed = True
    while changed:
        changed = False
        for idx, node in enumerate(circuit_nodes):
            if remaining.get(node, 0) > 0:
                sub_nodes, sub_edges = walk(node)
                circuit_nodes = circuit_nodes[:idx] + sub_nodes + circuit_nodes[idx + 1:]
                circuit_edges = circuit_edges[:idx] + sub_edges + circuit_edges[idx:]
                changed = True
                break

    if virtual_id is None:
        return "".join(circuit_nodes)
    vpos = circuit_edges.index(virtual_id)
    linear_nodes = circuit_nodes[vpos + 1:] + circuit_nodes[1:vpos + 1]
    return "".join(linear_nodes)


def fisher_test(counts_df, motif):
    present_col = f"{motif}_count"
    regulon = counts_df[counts_df.group == "regulon"]
    background = counts_df[counts_df.group == "background"]
    a = int((regulon[present_col] > 0).sum())          # regulon, motif present
    b = int((regulon[present_col] == 0).sum())         # regulon, motif absent
    c = int((background[present_col] > 0).sum())       # background, motif present
    d = int((background[present_col] == 0).sum())      # background, motif absent

    table = Table2x2([[a, b], [c, d]])
    odds_ratio = table.oddsratio
    ci_low, ci_high = table.oddsratio_confint(alpha=0.05)
    _, p_value = stats.fisher_exact([[a, b], [c, d]])

    return {
        "motif": motif.upper(),
        "test": "fisher_exact_presence_absence",
        "regulon_n": a + b,
        "regulon_with_motif": a,
        "background_n": c + d,
        "background_with_motif": c,
        "odds_ratio": odds_ratio,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "p_value": p_value,
    }


def permutation_test(promoters_df, motif, n_perms=N_PERMUTATIONS, seed=RANDOM_SEED):
    rng = random.Random(seed)
    regulon_seqs = [
        clean_sequence(s) for s in promoters_df.loc[promoters_df.group == "regulon", "promoter_seq"]
    ]
    density_col = f"{motif}_density_per_kb"

    observed = [scan_sequence(s)[density_col] for s in regulon_seqs]
    observed_mean = float(np.mean(observed))

    null_means = np.empty(n_perms)
    for p in range(n_perms):
        densities = np.empty(len(regulon_seqs))
        for i, s in enumerate(regulon_seqs):
            shuffled = dinucleotide_shuffle(s, rng)
            densities[i] = scan_sequence(shuffled)[density_col]
        null_means[p] = densities.mean()

    null_mean = float(null_means.mean())
    null_sd = float(null_means.std(ddof=1))
    effect_size = (observed_mean - null_mean) / null_sd if null_sd > 0 else float("nan")
    # one-sided: is the observed mean density higher than expected by chance?
    p_value = float((np.sum(null_means >= observed_mean) + 1) / (n_perms + 1))
    ci_low, ci_high = np.percentile(null_means, [2.5, 97.5])

    return {
        "motif": motif.upper(),
        "test": "dinucleotide_shuffle_permutation_density",
        "n_permutations": n_perms,
        "observed_mean_density_per_kb": observed_mean,
        "null_mean_density_per_kb": null_mean,
        "null_ci_low": ci_low,
        "null_ci_high": ci_high,
        "effect_size_z": effect_size,
        "p_value": p_value,
    }


GROUP_COLORS = {"background": "#888888", "regulon": "#0072B2"}  # Okabe-Ito gray/blue, CVD-safe
GROUP_LABELS = {"background": "background", "regulon": "G1/S regulon"}


def _bootstrap_ci(values, n_boot=2000, seed=0):
    values = np.asarray(values)
    rng = np.random.default_rng(seed)
    means = np.empty(n_boot)
    for i in range(n_boot):
        sample = rng.choice(values, size=len(values), replace=True)
        means[i] = sample.mean()
    lo, hi = np.percentile(means, [2.5, 97.5])
    return values.mean(), lo, hi


def make_figure(counts_df, summary_df, out_path):
    """Mean motif density per kb, background vs. regulon, with bootstrap 95%
    CI error bars. A bar-of-means is used instead of a raw scatter/box because
    both motifs are zero-inflated (>75% of promoters have zero hits) -- a small
    number of high-density outliers otherwise dominate the axis and hide the
    group-level comparison the statistics are actually testing.
    """
    fig, axes = plt.subplots(1, 2, figsize=(8, 4.5), sharey=False)
    groups = ["background", "regulon"]
    for ax, motif in zip(axes, MOTIFS):
        col = f"{motif}_density_per_kb"
        means, los, his = [], [], []
        for g in groups:
            vals = counts_df.loc[counts_df.group == g, col]
            m, lo, hi = _bootstrap_ci(vals)
            means.append(m)
            los.append(m - lo)
            his.append(hi - m)
        x = np.arange(len(groups))
        colors = [GROUP_COLORS[g] for g in groups]
        ax.bar(x, means, yerr=[los, his], capsize=4, color=colors, width=0.55)
        ax.set_xticks(x)
        ax.set_xticklabels([GROUP_LABELS[g] for g in groups])
        ax.set_ylabel("mean occurrences per kb")
        ax.set_title(f"{motif.upper()}")

        perm_row = summary_df[
            (summary_df.motif == motif.upper())
            & (summary_df.test == "dinucleotide_shuffle_permutation_density")
        ].iloc[0]
        p_bh = perm_row["p_value_bh"]
        label = f"BH-adj p = {p_bh:.3f}" if p_bh >= 0.001 else f"BH-adj p = {p_bh:.1e}"
        ax.text(
            0.5, 0.95, label, transform=ax.transAxes, ha="center", va="top", fontsize=9,
        )

    for ax in axes:
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)

    fig.suptitle(
        "SCB/MCB motif density: G1/S regulon vs. background promoters\n"
        "(mean occurrences/kb, error bars = bootstrap 95% CI)"
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def main():
    counts_df = pd.read_csv(RESULTS_DIR / "motif_counts.csv")
    promoters_df = pd.read_csv(DATA_DIR / "promoters.csv")

    fisher_results = [fisher_test(counts_df, m) for m in MOTIFS]
    perm_results = [permutation_test(promoters_df, m) for m in MOTIFS]

    all_p = [r["p_value"] for r in fisher_results] + [r["p_value"] for r in perm_results]
    reject, p_adj, _, _ = multipletests(all_p, alpha=0.05, method="fdr_bh")
    for r, padj, rej in zip(fisher_results + perm_results, p_adj, reject):
        r["p_value_bh"] = padj
        r["significant_bh_0.05"] = bool(rej)

    summary_df = pd.DataFrame(fisher_results + perm_results)
    summary_path = RESULTS_DIR / "enrichment_summary.csv"
    summary_df.to_csv(summary_path, index=False)

    make_figure(counts_df, summary_df, RESULTS_DIR / "enrichment_figure.png")

    print("=" * 70)
    print("SCB/MCB enrichment in the G1/S regulon vs. background promoters")
    print("(positive control -- recovering established biology, not a new finding)")
    print("=" * 70)
    for r in fisher_results:
        print(
            f"[Fisher's exact, presence/absence] {r['motif']}: "
            f"odds ratio = {r['odds_ratio']:.2f} "
            f"(95% CI {r['ci_low']:.2f}-{r['ci_high']:.2f}), "
            f"p = {r['p_value']:.2e}, BH-adjusted p = {r['p_value_bh']:.2e}, "
            f"significant @ 0.05 = {r['significant_bh_0.05']}"
        )
    for r in perm_results:
        print(
            f"[Dinucleotide-shuffle permutation, density] {r['motif']}: "
            f"observed mean = {r['observed_mean_density_per_kb']:.3f}/kb, "
            f"null mean = {r['null_mean_density_per_kb']:.3f}/kb "
            f"(95% null CI {r['null_ci_low']:.3f}-{r['null_ci_high']:.3f}), "
            f"effect size (z) = {r['effect_size_z']:.2f}, "
            f"p = {r['p_value']:.2e}, BH-adjusted p = {r['p_value_bh']:.2e}, "
            f"significant @ 0.05 = {r['significant_bh_0.05']}"
        )
    print(f"Wrote {summary_path}")
    print(f"Wrote {RESULTS_DIR / 'enrichment_figure.png'}")
    return summary_df


if __name__ == "__main__":
    main()
