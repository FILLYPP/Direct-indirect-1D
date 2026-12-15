# Atomic benchmark: final-scope consolidation (updates 10–12)

No new SCF computations are required. The SCF engine and checkpoint format are unchanged.

## Exact planned inventory

- H–Ar, neutral and first cation, eight methods in cc-pVDZ and cc-pVTZ.
- RHF (ROHF for open shells), UHF, RKS_pbe, UKS_pbe, RKS_pbe0, UKS_pbe0 also in cc-pVQZ and cc-pV5Z.
- B3LYP QZ/5Z is deliberately outside scope. This is not an SCF failure. B3LYP nonanalytic CBS estimates remain unavailable because they lack four bases.
- 1,008 finalized energy cases (28 analytic protons), 504 distinct finite-basis ionization pairs, 288 state/method fit records.

The new `--final-scope` flag permits methods to differ between input campaigns, while requiring exactly this inventory. All other computational configuration fields, versions, platform, SCF code hash, grid, guesses and thread count must still match. Every source is checked against finalized checkpoints. The original Cartesian merge behavior remains the default. Missing or extra cases, overlap, nonconverged energies and inconsistent settings are rejected. The final combined output is not a resumable SCF run.

## Commands (from repository root)

```powershell
python -m unittest discover -s tests -v
python benchmarks/atoms/merge_runs.py --final-scope --name atomic_final_v1 --runs production_dz_v1 production_tz_v1 pilot_qz_v1 production_qz_remaining pilot_5z_v1 production_5z_remaining extended_dz_v1 extended_tz_v1 extended_qz_v1 extended_5z_v1
$final = "benchmarks/atoms/outputs/combined/atomic_final_v1"
python benchmarks/atoms/run_benchmark.py analyze --input "$final/energies.csv" --analysis-name v1
python benchmarks/atoms/analyze_convergence.py --run $final --analysis-name v1 --output "$final/analyses/v1/convergence"
python benchmarks/atoms/audit_scf.py --run $final --output "$final/scf_audit_v1"
```

Use a new output name if any destination already exists. Do not delete or overwrite previous runs. The final analysis validates the explicit scope and file hashes. `planned_basis_coverage.csv` distinguishes intentionally unplanned basis/method combinations from the finite-basis coverage report, whose generic `unavailable` status can include unplanned pairs. Energy step rows are produced only for calculated adjacent bases; ionization-step missing values remain blank. All comparisons of CBS and 5Z are matched within method on the same atoms. `largest_basis` is an alias, not an additional independent computed ionization, and differs by method (TZ for B3LYP, 5Z otherwise). The eight convergence figures are exported as PDF and PNG. The audit is read-only with respect to SCF runs; do not use `--probe` for the final consolidation.

## Scientific limits

Convergence is not proof of a global minimum. Internal stability was probed only for selected reconstructed states. Grid 5 was checked on limited systems. CBS screening is provisional; it is not an independently validated limit. Experimental first-ionization accuracy is not a validation of molecular or periodic band gaps. The final scope is intentionally reduced to avoid unnecessary calculations; it does not establish B3LYP behavior at QZ/5Z. Preserve original data, final snapshots, and previous stability/grid/thread results outside Git if outputs are ignored.
