"""Compare atomic first ionization energies against NIST ASD v5.12.

By default, analyze the archived results, not newly generated fits.
This comparison does not validate the underlying CBS extrapolation.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference" / "ionization_data.csv"
NIST = ROOT / "data" / "experimental" / "nist_ionization.csv"
OUTPUT = ROOT / "outputs" / "ionization_benchmark"
METHODS = ["RHF", "UHF", "RKS_pbe", "UKS_pbe", "RKS_pbe0", "UKS_pbe0",
           "RKS_b3lyp", "UKS_b3lyp"]
ENERGIES = {"CBS": "ionizE_cbs", "largest_basis": "ionizE_largeb"}


def compare(calculated, reference):
    required = ["atom", "method", *ENERGIES.values()]
    missing = set(required) - set(calculated.columns)
    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")
    if calculated.duplicated(["atom", "method"]).any():
        raise ValueError("Duplicate atom/method pairs")
    if reference.duplicated("atom").any():
        raise ValueError("Duplicate experimental atoms")
    merged = calculated[required].merge(reference, on="atom", how="left", validate="many_to_one")
    if merged["ionization_ev"].isna().any():
        raise ValueError("Missing experimental reference for: " + ", ".join(
            sorted(merged.loc[merged.ionization_ev.isna(), "atom"].unique())))
    if not np.isfinite(merged[[*ENERGIES.values(), "ionization_ev"]].to_numpy(dtype=float)).all():
        raise ValueError("Non-finite ionization energies")
    if (merged.ionization_ev <= 0).any():
        raise ValueError("Non-positive experimental energy")
    results = []
    for label, column in ENERGIES.items():
        table = merged[["atom", "atomic_number", "method", "ionization_ev", column]].copy()
        table = table.rename(columns={column: "calculated_ev", "ionization_ev": "reference_ev"})
        table["estimate"] = label
        table["error_ev"] = table.calculated_ev - table.reference_ev
        table["absolute_error_ev"] = table.error_ev.abs()
        table["relative_error_percent"] = 100 * table.error_ev / table.reference_ev
        results.append(table)
    return pd.concat(results, ignore_index=True).sort_values(["estimate", "method", "atomic_number"])


def summarize(errors):
    return (errors.groupby(["estimate", "method"], sort=True)
            .agg(n_atoms=("atom", "size"), bias_ev=("error_ev", "mean"),
                 mae_ev=("absolute_error_ev", "mean"),
                 rmse_ev=("error_ev", lambda x: np.sqrt(np.mean(x**2))),
                 max_abs_error_ev=("absolute_error_ev", "max"))
            .reset_index())


def plot_errors(errors, output):
    import matplotlib.pyplot as plt
    methods = [m for m in METHODS if m in set(errors.method)]
    methods += sorted(set(errors.method) - set(methods))
    for label in ENERGIES:
        subset = errors[errors.estimate == label]
        table = subset.pivot(index="atomic_number", columns="method", values="error_ev")
        atoms = subset.drop_duplicates("atomic_number").set_index("atomic_number").atom
        fig, ax = plt.subplots(figsize=(10, 5), constrained_layout=True)
        for method in methods:
            if method in table:
                ax.plot(table.index, table[method], marker="o", markersize=3, linewidth=1, label=method)
        ax.axhline(0, color="0.35", linestyle="--", linewidth=1)
        ax.set_xticks(table.index, atoms.reindex(table.index))
        ax.set_xlabel("Element")
        ax.set_ylabel("Calculated - NIST (eV)")
        ax.set_title(f"First ionization energy errors: {label}")
        ax.legend(ncol=2, fontsize=8)
        fig.savefig(output / f"errors_{label}.png", dpi=300)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=REFERENCE, help="Ionization CSV; default: historical archive")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    args = parser.parse_args()
    errors = compare(pd.read_csv(args.input), pd.read_csv(NIST))
    summary = summarize(errors)
    args.output.mkdir(parents=True, exist_ok=True)
    errors.to_csv(args.output / "errors.csv", index=False)
    summary.to_csv(args.output / "metrics.csv", index=False)
    plot_errors(errors, args.output)
    (args.output / "provenance.txt").write_text(f"Input: {args.input.resolve()}\nReference: NIST ASD v5.12\nHistorical CBS fits are not validated by this comparison.\n", encoding="utf-8")
    print(f"Input: {args.input}")
    print(summary.to_string(index=False, float_format=lambda x: f"{x:.6f}"))
    print(f"Saved to {args.output}")


if __name__ == "__main__":
    main()
