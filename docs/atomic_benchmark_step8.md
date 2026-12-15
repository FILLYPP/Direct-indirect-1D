# Atomic benchmark update 08 — consolidated convergence diagnostics

Run after completing update 07. No SCF calculations are performed.

```powershell
python benchmarks/atoms/analyze_convergence.py --run benchmarks/atoms/outputs/combined/production_all_bases_v1 --analysis-name v1 --output benchmarks/atoms/outputs/combined/production_all_bases_v1/analyses/v1/convergence
```

The output directory must not exist. Input files remain unchanged. The program checks merged file hashes, analysis source hashes and completed stage artifact hashes, requires all four bases and the complete Cartesian case inventory, and recomputes ionization from the SCF and CBS tables to verify status and values. The reference is the existing NIST CSV. Output metadata records input and output hashes and the Hartree conversion. The tolerances for consistency checks are not bounds on scientific uncertainty.

## Outputs

- `finite_errors.csv`, `finite_metrics.csv`: finite-basis errors and aggregate metrics for the same atoms.
- `cost_precision.csv`: summed elapsed case times, median/max, and error metrics per method and basis.
- `energy_steps.csv`: signed differences of total energy in successive bases, in Hartree and eV.
- `ionization_steps.csv`: signed differences of first ionization energy between successive bases.
- `spin_diagnostics.csv`: S², target S(S+1), and excess for each calculation.
- `cbs_paired.csv`, `cbs_paired_metrics.csv`: CBS versus 5Z only for matching available atom/method pairs, with counts of improvements and deteriorations.
- `cbs_screening.csv`, `cbs_reasons.csv`, `coverage.csv`: full fit diagnostics and coverage.
- Eight figures in PNG (300 dpi) and vector PDF: MAE, RMSE, summed time, cost versus MAE, energy steps, ionization steps, spin excess, and paired CBS errors.

CBS estimates remain provisional. Basis differences are convergence diagnostics, not rigorous error bounds; spin excess does not establish SCF orbital stability. Timing sums omit process startup and downstream analysis. Experimental agreement does not establish accuracy of periodic band structures. No new SCF runs, tolerance changes, or changes to historical data are introduced.

## Update 08.1 — cross-platform manifest compatibility

Accepts Windows and POSIX path separators in existing pipeline manifests while requiring the exact expected relative artifact paths and SHA-256 hashes. No changes to saved runs or manifests are needed. The integration test exercises Windows-style paths and rejects unexpected paths and corrupted artifacts.
