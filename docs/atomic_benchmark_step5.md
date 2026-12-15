# Atomic benchmark — Update 05: first ionization and comparison

The modern `ionization.py` consumes one SCF `energies.csv`, and optionally a
screened `fits.csv` from CBS Update 4.1. The original historical CSVs are not
modified. The default legacy analysis in `plot_ionization.py` is retained.

## Method

For each element, method and common basis, compute Delta-SCF:

    I_X = [E_X(+1) - E_X(0)] * Hartree_to_eV

Both charge states must be converged, finite, and have the expected spin and
solver (the bare proton is analytic). `largest_basis` is the largest *common*
usable finite basis, not the difference of separately selected basis energies.
The actual basis is recorded. If the charge pair is missing or a calculation
failed, no ionization value is fabricated. Nonpositive ionization values are
retained for diagnostics but excluded from experimental metrics.

CBS requires both charge states to be `accepted` or `analytic`. No mixing of
CBS with finite-basis energies is allowed. The CBS estimate remains provisional;
numerical screening is not proof of a physical CBS limit. The CLI checks the
SCF input SHA-256 against the CBS metadata, checks source metadata equality,
and requires the Update 4.1 physical screening metadata. Files are assumed to
be trusted outputs of the project; this is not a cryptographic signature of
scientific correctness. All calculations should originate from one consistent
SCF configuration. The Hartree conversion is taken from SCF metadata when
available, otherwise from SciPy constants.

## Commands (from repository root)

```powershell
python benchmarks/atoms/ionization.py --input benchmarks/atoms/outputs/scf/pilot_dz/energies.csv
python benchmarks/atoms/plot_ionization.py --input benchmarks/atoms/outputs/scf/pilot_dz/ionization/ionization.csv
python benchmarks/atoms/ionization.py --input benchmarks/atoms/outputs/scf/pilot_cbs_h/energies.csv --fits benchmarks/atoms/outputs/scf/pilot_cbs_h/cbs_v2/fits.csv
python benchmarks/atoms/plot_ionization.py --input benchmarks/atoms/outputs/scf/pilot_cbs_h/ionization/ionization.csv
```

New output folders must not exist. Use `--output` to choose a different folder
for another analysis. The legacy plot command without an input still reads the
archived ionization data, not modern results.

## Outputs

`ionization/ionization.csv` has one row per observed basis, largest common basis,
and CBS for each atom/method. It preserves status, reasons, solver labels, spins,
and component energies. `metadata.json` records input hashes and provenance.
`benchmark/` contains `errors.csv`, `metrics.csv`, `coverage.csv`,
`matched_cbs_metrics.csv`, plots for available estimates and `provenance.txt`.
Metrics exclude unavailable/nonpositive values. Coverage counts rows for the
observed atom/method pairs; it is not an inventory of all intended SCF cases.
`matched_cbs_metrics.csv` compares CBS and largest basis on the identical
atom/method cohort. The largest basis may vary among elements and methods, so
use fixed-basis comparisons for controlled method rankings. Empty matched
metrics indicate no usable CBS pairs.

## Validation and limitations

The user's reported H/UHF energies reproduce the rejected CBS estimate and
four finite-basis ionizations. The finite-basis 5Z result is approximately
13.605544 eV; the experimental NIST value is 13.598435 eV. The theoretical
infinite-nuclear-mass, nonrelativistic target is approximately 13.605693 eV.
Finite nuclear mass and other physical corrections distinguish the experimental
and model energies; agreement with NIST is not a pure basis-convergence test.
No new SCF calculations or physical stability checks were performed in this
update. Grid stress tests and multi-electron CBS validation remain pending.
