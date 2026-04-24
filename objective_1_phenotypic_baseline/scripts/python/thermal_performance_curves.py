"""
Fit Thermal Performance Curves (TPCs) to growth rate data for ancestral Candida isolates.

Model: Eppley (1972) unimodal TPC
    r(T) = a * exp(b*T) * (1 - ((T - z) / w/2)^2)

Outputs per isolate: T_opt, r_max, T_min, T_max, thermal breadth
"""

import argparse
import pandas as pd
import numpy as np
from lmfit import Model, Parameters
import matplotlib.pyplot as plt
from pathlib import Path


SPECIES = ["C_sake", "C_railenensis", "C_boleticola", "C_parapsilosis"]
TEMPERATURES = [15, 20, 25, 28, 30, 32, 34, 36, 37, 38, 40, 42]


def eppley_tpc(T, a, b, z, w):
    """Eppley unimodal thermal performance curve."""
    performance = a * np.exp(b * T) * (1 - ((T - z) / (w / 2)) ** 2)
    return np.maximum(performance, 0)


def fit_tpc(temperatures: np.ndarray, growth_rates: np.ndarray) -> dict:
    """Fit Eppley TPC model and return parameter estimates."""
    model = Model(eppley_tpc)
    params = Parameters()
    params.add("a", value=0.01, min=1e-6)
    params.add("b", value=0.05, min=0, max=0.5)
    params.add("z", value=30.0, min=15, max=45)
    params.add("w", value=30.0, min=5, max=60)

    result = model.fit(growth_rates, params, T=temperatures, nan_policy="omit")

    p = result.best_values
    t_opt = p["z"]
    r_max = eppley_tpc(t_opt, p["a"], p["b"], p["z"], p["w"])
    t_min = p["z"] - p["w"] / 2
    t_max = p["z"] + p["w"] / 2

    return {
        "T_opt": round(t_opt, 2),
        "r_max": round(r_max, 4),
        "T_min": round(t_min, 2),
        "T_max": round(t_max, 2),
        "thermal_breadth": round(p["w"], 2),
        "a": round(p["a"], 6),
        "b": round(p["b"], 4),
        "AIC": round(result.aic, 2),
        "r_squared": round(1 - result.residual.var() / np.var(growth_rates), 4),
    }


def process_isolates(input_path: str, output_path: str) -> pd.DataFrame:
    df = pd.read_csv(input_path)
    required_cols = {"isolate_id", "species", "temperature", "growth_rate"}
    if not required_cols.issubset(df.columns):
        raise ValueError(f"Input CSV must contain columns: {required_cols}")

    records = []
    for isolate_id, group in df.groupby("isolate_id"):
        species = group["species"].iloc[0]
        temps = group["temperature"].values
        rates = group["growth_rate"].values

        try:
            params = fit_tpc(temps, rates)
            records.append({"isolate_id": isolate_id, "species": species, **params})
        except Exception as e:
            print(f"Warning: TPC fitting failed for {isolate_id}: {e}")

    results = pd.DataFrame(records)
    Path(output_path).parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(output_path, index=False)
    print(f"TPC parameters saved to {output_path} ({len(results)} isolates)")
    return results


def main():
    parser = argparse.ArgumentParser(description="Fit Thermal Performance Curves to Candida growth data")
    parser.add_argument("--input", required=True, help="CSV with columns: isolate_id, species, temperature, growth_rate")
    parser.add_argument("--output", required=True, help="Output CSV path for TPC parameters")
    parser.add_argument("--figures", default=None, help="Directory to save TPC plots (optional)")
    args = parser.parse_args()

    results = process_isolates(args.input, args.output)

    if args.figures:
        Path(args.figures).mkdir(parents=True, exist_ok=True)
        df = pd.read_csv(args.input)
        for isolate_id, group in df.groupby("isolate_id"):
            row = results[results["isolate_id"] == isolate_id]
            if row.empty:
                continue
            r = row.iloc[0]
            t_range = np.linspace(10, 45, 200)
            fitted = eppley_tpc(t_range, r["a"], r["b"], r["T_opt"], r["thermal_breadth"])

            fig, ax = plt.subplots(figsize=(6, 4))
            ax.scatter(group["temperature"], group["growth_rate"], color="black", zorder=5, label="Observed")
            ax.plot(t_range, fitted, color="steelblue", label="Eppley fit")
            ax.axvline(r["T_opt"], color="red", linestyle="--", alpha=0.6, label=f"T_opt = {r['T_opt']}°C")
            ax.set_xlabel("Temperature (°C)")
            ax.set_ylabel("Growth rate (OD/h)")
            ax.set_title(f"{isolate_id} — {group['species'].iloc[0]}")
            ax.legend()
            fig.tight_layout()
            fig.savefig(f"{args.figures}/{isolate_id}_TPC.pdf", dpi=150)
            plt.close(fig)
        print(f"Figures saved to {args.figures}/")


if __name__ == "__main__":
    main()
