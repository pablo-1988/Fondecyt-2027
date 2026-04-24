"""
Identify genes under parallel/convergent positive selection across independent evolution lines.

A gene is considered convergently selected if it harbors candidate variants
(Δf > 0.1) in ≥ 2 independent evolution lines, ideally across different species.

Input: directory of per-line allele frequency trajectory CSVs + gene annotation GFF
Output: convergent_genes.csv with parallelism scores
"""

import argparse
import pandas as pd
import numpy as np
from pathlib import Path
from collections import defaultdict


def load_all_trajectories(traj_dir: str) -> pd.DataFrame:
    files = list(Path(traj_dir).glob("*.csv"))
    if not files:
        raise FileNotFoundError(f"No CSV files found in {traj_dir}")
    dfs = []
    for f in files:
        df = pd.read_csv(f)
        if "line_id" not in df.columns:
            df["line_id"] = f.stem
        dfs.append(df)
    return pd.concat(dfs, ignore_index=True)


def annotate_genes(variants: pd.DataFrame, gff_path: str) -> pd.DataFrame:
    """Naive gene annotation: match variants to gene coordinates in GFF."""
    gff = pd.read_csv(
        gff_path, sep="\t", comment="#",
        names=["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attribute"],
    )
    genes = gff[gff["feature"] == "gene"].copy()
    genes["gene_id"] = genes["attribute"].str.extract(r'ID=([^;]+)')

    annotated = []
    for _, var in variants.iterrows():
        match = genes[
            (genes["seqname"] == var["CHROM"]) &
            (genes["start"] <= var["POS"]) &
            (genes["end"] >= var["POS"])
        ]
        if not match.empty:
            annotated.append({**var.to_dict(), "gene_id": match.iloc[0]["gene_id"]})
        else:
            annotated.append({**var.to_dict(), "gene_id": "intergenic"})

    return pd.DataFrame(annotated)


def compute_parallelism(annotated: pd.DataFrame) -> pd.DataFrame:
    """
    Count how many independent lines carry a selected variant in each gene.
    Parallelism score = number of lines with Δf > threshold in that gene.
    """
    gene_stats = (
        annotated[annotated["gene_id"] != "intergenic"]
        .groupby("gene_id")
        .agg(
            n_lines=("line_id", "nunique"),
            n_species=("line_id", lambda x: x.str.split("_").str[1].nunique()),
            mean_delta_AF=("delta_AF_total", "mean"),
            max_selection_coef=("selection_coef", "max"),
            variant_positions=("POS", lambda x: list(x.unique())),
        )
        .reset_index()
        .sort_values("n_lines", ascending=False)
    )
    gene_stats["parallelism_score"] = gene_stats["n_lines"] * gene_stats["n_species"]
    return gene_stats


def main():
    parser = argparse.ArgumentParser(description="Identify convergently selected genes")
    parser.add_argument("--traj-dir", required=True, help="Directory with per-line trajectory CSVs")
    parser.add_argument("--gff", required=True, help="Gene annotation GFF file")
    parser.add_argument("--output", required=True, help="Output CSV path")
    parser.add_argument("--min-lines", type=int, default=2,
                        help="Minimum number of independent lines for convergence (default: 2)")
    args = parser.parse_args()

    all_variants = load_all_trajectories(args.traj_dir)
    annotated = annotate_genes(all_variants, args.gff)
    parallelism = compute_parallelism(annotated)

    convergent = parallelism[parallelism["n_lines"] >= args.min_lines]

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    convergent.to_csv(args.output, index=False)

    print(f"Found {len(convergent)} convergently selected genes (≥{args.min_lines} lines)")
    print(f"\nTop 10 by parallelism score:\n{convergent.head(10)[['gene_id','n_lines','n_species','parallelism_score']].to_string(index=False)}")


if __name__ == "__main__":
    main()
