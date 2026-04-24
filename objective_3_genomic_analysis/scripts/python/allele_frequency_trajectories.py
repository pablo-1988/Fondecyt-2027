"""
Compute SNP allele frequency trajectories across evolution checkpoints.

Input: GATK VariantsToTable output (TSV) with columns:
  CHROM, POS, REF, ALT, sample_gen0.AF, sample_gen200.AF, ...

Output: CSV with variants showing delta_AF > threshold across checkpoints,
annotated with selection coefficient estimates (Burke et al. approach).
"""

import argparse
import pandas as pd
import numpy as np
from pathlib import Path

CHECKPOINTS = [0, 200, 400, 600, 800, 1000]
MIN_COVERAGE = 20


def load_gatk_table(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t")
    df.columns = [c.strip() for c in df.columns]
    return df


def compute_delta_af(df: pd.DataFrame, line_id: str, min_delta: float = 0.1) -> pd.DataFrame:
    """Identify variants with consistent allele frequency increases (Δf > min_delta per 200 gen)."""
    af_cols = [c for c in df.columns if f"{line_id}_gen" in c and ".AF" in c]
    if not af_cols:
        raise ValueError(f"No allele frequency columns found for line {line_id}")

    result = df[["CHROM", "POS", "REF", "ALT"]].copy()
    for col in af_cols:
        gen = int(col.split("_gen")[1].split(".")[0])
        result[f"AF_gen{gen}"] = df[col]

    gen_cols = [f"AF_gen{g}" for g in CHECKPOINTS if f"AF_gen{g}" in result.columns]
    result["delta_AF_total"] = result[gen_cols[-1]] - result[gen_cols[0]]
    result["line_id"] = line_id

    return result[result["delta_AF_total"] > min_delta].copy()


def estimate_selection_coefficient(af_series: pd.Series, generations: list) -> float:
    """
    Estimate selection coefficient s using log-ratio method (Burke et al. 2010).
    s ≈ slope of log(p/(1-p)) vs generation
    """
    p = af_series.clip(0.001, 0.999).values
    log_ratio = np.log(p / (1 - p))
    valid = ~np.isnan(log_ratio)
    if valid.sum() < 3:
        return np.nan
    slope = np.polyfit(np.array(generations)[valid], log_ratio[valid], 1)[0]
    return round(slope, 6)


def main():
    parser = argparse.ArgumentParser(description="Compute allele frequency trajectories from GATK output")
    parser.add_argument("--input", required=True, help="GATK VariantsToTable TSV")
    parser.add_argument("--line", required=True, help="Evolution line ID")
    parser.add_argument("--output", required=True, help="Output CSV path")
    parser.add_argument("--min-delta", type=float, default=0.1,
                        help="Minimum total allele frequency change to report (default: 0.1)")
    args = parser.parse_args()

    df = load_gatk_table(args.input)
    candidates = compute_delta_af(df, args.line, min_delta=args.min_delta)

    gen_af_cols = [c for c in candidates.columns if c.startswith("AF_gen")]
    af_gens = [int(c.replace("AF_gen", "")) for c in gen_af_cols]
    candidates["selection_coef"] = candidates[gen_af_cols].apply(
        lambda row: estimate_selection_coefficient(row, af_gens), axis=1
    )

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    candidates.to_csv(args.output, index=False)
    print(f"Found {len(candidates)} candidate variants with Δf > {args.min_delta}")
    print(f"Results saved to {args.output}")


if __name__ == "__main__":
    main()
