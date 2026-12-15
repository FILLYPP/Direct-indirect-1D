"""Compare atomic first ionization energies against NIST ASD v5.12.

By default, analyze the archived results, not newly generated fits.
This comparison does not validate the underlying CBS extrapolation.
"""
import argparse
import hashlib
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



def compare_modern(calculated, reference):
    required = ['atom', 'method', 'estimate', 'basis', 'status', 'ionization_ev']
    if set(required) - set(calculated.columns) or calculated.empty:
        raise ValueError('Missing modern ionization columns or empty input')
    if calculated.duplicated(['atom', 'method', 'estimate']).any():
        raise ValueError('Duplicate atom/method/estimate')
    if not calculated.status.isin(['computed', 'provisional', 'unavailable', 'nonpositive']).all():
        raise ValueError('Unknown ionization status')
    if ((calculated.status == 'provisional') & (calculated.estimate != 'CBS')).any() or ((calculated.status == 'computed') & (calculated.estimate == 'CBS')).any():
        raise ValueError('Inconsistent CBS status')
    if reference.duplicated('atom').any():
        raise ValueError('Duplicate experimental atoms')
    merged = calculated.merge(reference[['atom','atomic_number','ionization_ev']].rename(
        columns={'ionization_ev':'reference_ev'}), on='atom', how='left', validate='many_to_one')
    if not np.isfinite(merged.reference_ev).all() or (merged.reference_ev <= 0).any():
        raise ValueError('Missing or invalid experimental reference')
    available = merged.status.isin(['computed','provisional'])
    coverage = (merged.assign(available=available).groupby(['estimate','method'], sort=True)
                .agg(n_total=('atom','size'), n_available=('available','sum')).reset_index())
    coverage['n_unavailable'] = coverage.n_total - coverage.n_available
    errors = merged.loc[available, ['atom','atomic_number','method','estimate','basis','status','ionization_ev','reference_ev']].copy()
    errors = errors.rename(columns={'ionization_ev':'calculated_ev'})
    if not np.isfinite(errors.calculated_ev).all() or (errors.calculated_ev <= 0).any():
        raise ValueError('Invalid available ionization energy')
    errors['error_ev'] = errors.calculated_ev - errors.reference_ev
    errors['absolute_error_ev'] = errors.error_ev.abs()
    errors['relative_error_percent'] = 100*errors.error_ev/errors.reference_ev
    return errors.sort_values(['estimate','method','atomic_number']), coverage


def matched_cbs_metrics(errors):
    """Compare CBS and largest common basis on the same atom/method cohort."""
    cbs = errors.loc[errors.estimate == 'CBS', ['atom','method']]
    common = errors.loc[errors.estimate == 'largest_basis', ['atom','method']]
    matched = cbs.merge(common, on=['atom','method'], validate='one_to_one')
    selected = errors[errors.estimate.isin(['CBS','largest_basis'])].merge(matched, on=['atom','method'])
    return summarize(selected)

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
    for label in errors.estimate.unique():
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
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    calculated = pd.read_csv(args.input)
    reference = pd.read_csv(NIST)
    modern = 'estimate' in calculated.columns
    output = args.output or (args.input.parent/'benchmark' if modern else OUTPUT)
    if modern and output.exists():
        parser.error('Choose a new output directory; existing modern results are never overwritten')
    if modern:
        errors, coverage = compare_modern(calculated, reference)
    else:
        errors = compare(calculated, reference)
    summary = summarize(errors)
    output.mkdir(parents=True, exist_ok=not modern)
    errors.to_csv(output / 'errors.csv', index=False)
    summary.to_csv(output / 'metrics.csv', index=False)
    if modern:
        coverage.to_csv(output/'coverage.csv', index=False)
        matched_cbs_metrics(errors).to_csv(output/'matched_cbs_metrics.csv', index=False)
    plot_errors(errors, output)
    note = ('CBS estimates are provisional; metrics use available cases only. Compare on the same cohort. '
            'Largest basis can vary by element/method.' if modern else 'Historical CBS fits are not validated by this comparison.')
    (output/'provenance.txt').write_text(
        f'Input: {args.input.resolve()}\nInput SHA256: {hashlib.sha256(args.input.read_bytes()).hexdigest()}\n'
        f'Reference: NIST ASD v5.12\nReference SHA256: {hashlib.sha256(NIST.read_bytes()).hexdigest()}\n{note}\n', encoding='utf-8')
    print(f'Input: {args.input}')
    print(summary.to_string(index=False, float_format=lambda x: f'{x:.6f}'))
    if modern:
        print(coverage.to_string(index=False))
    print(f'Saved to {output}')


if __name__ == "__main__":
    main()
