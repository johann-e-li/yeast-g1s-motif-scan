"""Fetch S. cerevisiae genome data and build promoter sequence sets.

Data sources (versions pinned for reproducibility):
  - Genome sequence + gene coordinates: Ensembl Fungi release 57,
    Saccharomyces_cerevisiae.R64-1-1 (SGD R64-1-1 assembly, genebuild 2011-09).
  - G1/S regulon gene list: EBI QuickGO annotation search for GO:0000082
    ("G1/S transition of mitotic cell cycle"), S. cerevisiae S288C (taxon 559292).

All downloads are cached under data/raw/ so re-running the pipeline does not
re-fetch anything that is already present.
"""
import gzip
import json
import re
from pathlib import Path
from urllib.request import Request, urlopen

import pandas as pd

ENSEMBL_RELEASE = 57
ASSEMBLY = "R64-1-1"
ENSEMBL_BASE = f"http://ftp.ensemblgenomes.org/pub/fungi/release-{ENSEMBL_RELEASE}"
GFF3_URL = (
    f"{ENSEMBL_BASE}/gff3/saccharomyces_cerevisiae/"
    f"Saccharomyces_cerevisiae.{ASSEMBLY}.{ENSEMBL_RELEASE}.gff3.gz"
)
FASTA_URL = (
    f"{ENSEMBL_BASE}/fasta/saccharomyces_cerevisiae/dna/"
    f"Saccharomyces_cerevisiae.{ASSEMBLY}.dna.toplevel.fa.gz"
)
QUICKGO_URL = "https://www.ebi.ac.uk/QuickGO/services/annotation/search"
GO_TERM = "GO:0000082"
TAXON_ID = 559292  # S. cerevisiae S288C (species-level 4932 is not used in SGD annotations)

PROMOTER_LENGTH = 800
NUCLEAR_CHROMS = {
    "I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X",
    "XI", "XII", "XIII", "XIV", "XV", "XVI",
}  # excludes Mito: mitochondrial genes are not transcribed by Pol II / regulated by SBF-MBF

REPO_ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = REPO_ROOT / "data"
RAW_DIR = DATA_DIR / "raw"

COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _download(url, dest, headers=None):
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = Request(url, headers=headers or {"User-Agent": "yeast-g1s-motif-scan/1.0"})
    with urlopen(req, timeout=120) as resp:
        data = resp.read()
    dest.write_bytes(data)
    return dest


def fetch_genome_fasta():
    dest = RAW_DIR / f"Saccharomyces_cerevisiae.{ASSEMBLY}.dna.toplevel.fa.gz"
    _download(FASTA_URL, dest)
    sequences = {}
    with gzip.open(dest, "rt") as fh:
        chrom = None
        chunks = []
        for line in fh:
            if line.startswith(">"):
                if chrom is not None:
                    sequences[chrom] = "".join(chunks)
                chrom = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
        if chrom is not None:
            sequences[chrom] = "".join(chunks)
    return sequences


def fetch_gff3_genes():
    dest = RAW_DIR / f"Saccharomyces_cerevisiae.{ASSEMBLY}.{ENSEMBL_RELEASE}.gff3.gz"
    _download(GFF3_URL, dest)
    genes = []
    with gzip.open(dest, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) != 9 or cols[2] != "gene":
                continue
            chrom, _, _, start, end, _, strand, _, attrs = cols
            if chrom not in NUCLEAR_CHROMS:
                continue
            attr_dict = dict(a.split("=", 1) for a in attrs.split(";") if "=" in a)
            if attr_dict.get("biotype") != "protein_coding":
                continue
            if attr_dict.get("description", "").startswith("Dubious open reading frame"):
                # SGD-flagged annotation artifact ("unlikely to encode a functional
                # protein"), frequently overlapping a real neighboring gene. Excluded
                # from both the background set and the promoter-truncation boundary
                # so it doesn't spuriously zero out a real gene's upstream window.
                continue
            gene_id = attr_dict.get("gene_id") or attr_dict.get("ID", "").replace("gene:", "")
            gene_name = attr_dict.get("Name", gene_id)
            genes.append(
                {
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "chrom": chrom,
                    "start": int(start),
                    "end": int(end),
                    "strand": strand,
                }
            )
    return pd.DataFrame(genes)


def fetch_go_regulon_gene_names():
    """G1/S regulon gene list: GO:0000082 annotations, S. cerevisiae S288C.

    Filters out GO Complex Portal entries (e.g. "sbf_yeast", "sit4-sap155_yeast")
    which are annotated under this term but do not correspond to a single gene
    locus and cannot be mapped to a promoter.
    """
    dest = RAW_DIR / "go_0000082_annotations.json"
    if not dest.exists():
        url = f"{QUICKGO_URL}?goId={GO_TERM}&taxonId={TAXON_ID}&taxonUsage=exact&limit=200"
        _download(url, dest, headers={"Accept": "application/json", "User-Agent": "yeast-g1s-motif-scan/1.0"})
    payload = json.loads(dest.read_text())
    symbols = set()
    for r in payload.get("results", []):
        sym = r.get("symbol")
        if sym and re.match(r"^[A-Z0-9\-]+$", sym):
            symbols.add(sym.upper())
    return symbols


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def compute_promoters(genes_df, sequences, promoter_length=PROMOTER_LENGTH):
    """800 bp upstream of the start codon, truncated at the nearest neighboring
    gene so the window never includes another gene's coding sequence.
    """
    records = []
    for chrom, group in genes_df.groupby("chrom"):
        group = group.sort_values("start").reset_index(drop=True)
        chrom_seq = sequences[chrom]
        chrom_len = len(chrom_seq)
        starts = group["start"].tolist()
        running_max_end = 0
        for i, row in group.iterrows():
            if row.strand == "+":
                window_end = row.start - 1
                window_start = max(1, row.start - promoter_length, running_max_end + 1)
            else:
                window_start = row.end + 1
                window_end = min(chrom_len, row.end + promoter_length)
                if i < len(group) - 1:
                    window_end = min(window_end, starts[i + 1] - 1)

            if window_end < window_start:
                seq = ""
            else:
                seq = chrom_seq[window_start - 1:window_end]
                if row.strand == "-":
                    seq = reverse_complement(seq)

            records.append(
                {
                    "gene_id": row.gene_id,
                    "gene_name": row.gene_name,
                    "chrom": chrom,
                    "strand": row.strand,
                    "window_start": window_start,
                    "window_end": window_end,
                    "promoter_length": len(seq),
                    "truncated": len(seq) < promoter_length,
                    "promoter_seq": seq,
                }
            )
            running_max_end = max(running_max_end, row.end)
    return pd.DataFrame(records)


def build_dataset():
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    sequences = fetch_genome_fasta()
    genes_df = fetch_gff3_genes()
    regulon_symbols = fetch_go_regulon_gene_names()

    promoters_df = compute_promoters(genes_df, sequences)
    promoters_df = promoters_df[promoters_df["promoter_length"] > 0].reset_index(drop=True)

    lookup = {}
    for _, row in promoters_df.iterrows():
        lookup.setdefault(row.gene_id.upper(), row.gene_id)
        lookup.setdefault(row.gene_name.upper(), row.gene_id)
    matched_ids = {lookup[s] for s in regulon_symbols if s in lookup}
    unmatched = sorted(s for s in regulon_symbols if s not in lookup)

    promoters_df["group"] = promoters_df["gene_id"].apply(
        lambda gid: "regulon" if gid in matched_ids else "background"
    )

    out_path = DATA_DIR / "promoters.csv"
    promoters_df.to_csv(out_path, index=False)

    print(f"Genes with usable promoters: {len(promoters_df)}")
    print(f"GO:{GO_TERM.split(':')[1]} symbols fetched: {len(regulon_symbols)}")
    print(f"  matched to a promoter (regulon set): {len(matched_ids)}")
    print(f"  unmatched (no corresponding gene/promoter found): {len(unmatched)}")
    if unmatched:
        print(f"  unmatched symbols: {unmatched}")
    print(f"Background set size: {(promoters_df['group'] == 'background').sum()}")
    print(f"Wrote {out_path}")
    return promoters_df


if __name__ == "__main__":
    build_dataset()
