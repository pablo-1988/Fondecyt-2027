"""
Analyze longitudinal phenotypic trajectories across 1,000 generations.

For each evolution line:
  - Fit a linear model (slope = rate of adaptation)
  - Detect significant adaptation (p < 0.05, Bonferroni corrected)
  - Identify lines showing convergent adaptation across species
"""

import argparse
import pandas as pd
import numpy as np
from scipy import stats
from pathlib import Path


CHECKPOINTS = [0, 200, 400, 600, 800, 1000]


def fit_trajectory(line_data: pd.DataFrame) -> dict:
    """Fit linear regression of CAI vs generation for a single evolution line."""
    x = line_data["generation"].values
    y = line_data["CAI"].values

    if len(x) < 3:
        return {"slope": np.nan, "intercept": np.nan, "r_squared": np.nan, "p_value": np.nan}

    slope, intercept, r, p, _ = stats.linregress(x, y)
    return {
        "slope": round(slope, 6),
        "intercept": round(intercept, 4),
        "r_squared": round(r**2, 4),
        "p_value": round(p, 6),
    }


def analyze_trajectories(cai_df: pd.DataFrame, alpha: float = 0.05) -> pd.DataFrame:
    records = []
    lines = cai_df.groupby(["line_id", "species", "regime"])

    for (line_id, species, regime), group in lines:
        group_sorted = group.sort_values("generation")
        traj = fit_trajectory(group_sorted)
        records.append({
            "line_id": line_id,
            "species": species,
            "regime": regime,
            "n_checkpoints": len(group_sorted),
            "CAI_final": group_sorted[group_sorted["generation"] == group_sorted["generation"].max()]["CAI"].values[0],
            **traj,
        })

    results = pd.DataFrame(records)

    n_tests = len(results)
    results["p_bonferroni"] = np.minimum(results["p_value"] * n_tests, 1.0)
    results["significant_adaptation"] = results["p_bonferroni"] < alpha
    results["adaptation_rate"] = results["slope"]

    return results.sort_values("CAI_final", ascending=False).reset_index(drop=True)


def convergence_analysis(trajectories: pd.DataFrame) -> pd.DataFrame:
    """Identify regimes where multiple species show significant adaptation."""
    conv = trajectories[trajectories["significant_adaptation"]].groupby("regime").agg(
        n_significant_lines=("line_id", "count"),
        n_species=("species", "nunique"),
        mean_slope=("slope", "mean"),
        mean_CAI_final=("CAI_final", "mean"),
    ).reset_index()
    return conv


def main():
    parser = argparse.ArgumentParser(description="Analyze evolution trajectories across 1,000 generations")
    parser.add_argument("--input", required=True, help="CAI scores CSV from cai_composite_adaptation_index.py")
    parser.add_argument("--output", required=True, help="Output CSV path for trajectory summary")
    parser.add_argument("--alpha", type=float, default=0.05)
    args = parser.parse_args()

    cai = pd.read_csv(args.input)
    trajectories = analyze_trajectories(cai, alpha=args.alpha)
    convergence = convergence_analysis(trajectories)

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    trajectories.to_csv(args.output, index=False)

    conv_path = Path(args.output).parent / "convergence_summary.csv"
    convergence.to_csv(conv_path, index=False)

    n_sig = trajectories["significant_adaptation"].sum()
    print(f"Trajectory analysis complete: {n_sig}/{len(trajectories)} lines show significant adaptation")
    print(f"\nConvergence by regime:\n{convergence.to_string(index=False)}")


if __name__ == "__main__":
    main()
