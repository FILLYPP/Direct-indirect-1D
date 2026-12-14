# Atomic benchmark — checkpoint and resume (SCF v2.1)

This update preserves the electronic-structure methods and settings of step 2. It adds case-level checkpoints, elapsed time and a run configuration fingerprint. It does not validate SCF stability or complete the heavy-atom grid study.

## Example

Run from the repository root (with the environment activated):

```powershell
python benchmarks/atoms/calculate.py --atoms H --bases cc-pVDZ --methods UHF --guesses 1e --threads 2 --run-name checkpoint_smoke
python benchmarks/atoms/calculate.py --atoms H --bases cc-pVDZ --methods UHF --guesses 1e --threads 2 --run-name checkpoint_smoke --resume
```

The second command recovers both finalized cases without repeating SCF. `--resume` requires the same explicit run name and the same effective parameters, code and recorded software/platform versions. Use a new name if changing any setting. A lock prevents concurrent writers to a run. Do not keep CSV files open in software that locks them on Windows.

## Outputs

Under `benchmarks/atoms/outputs/scf/<run-name>/`:

- `metadata.json`: settings, recorded software versions, start time, configuration ID and code SHA-256.
- `checkpoints/case_*.json`: source of truth, one complete record for each finalized case, including all SCF attempts and elapsed seconds.
- `energies.csv`, `attempts.csv`: regenerated from checkpoints; original column schemas retained.
- `timing.csv`: elapsed wall-clock seconds per finalized case and its final status.

Checkpoints and CSV files are individually replaced atomically after writing and flushing. On resume, derived CSVs are rebuilt from the checkpoint files. Interruption during a case can lose that case's progress; this is not orbital-level SCF restart. Finalized failures are also retained and skipped on resume; the run returns a nonzero status if failures remain. Use a separate run to investigate failures. Keep output directories backed up locally; they are ignored by Git. This mechanism is intended for normal process interruptions, not guaranteed recovery from all hardware or filesystem failures.

Legacy run directories (`pilot_dz`, `pilot_grid3`, `pilot_grid7`, `stress_grid5`) are not modified or implicitly imported. They lack the checkpoint records. Use a new run name for checkpoint-enabled calculations. Do not delete legacy data. If desired, inspect their CSVs separately.

## Verification

Run `python -m unittest discover -s tests -v`. The checkpoint tests simulate interruptions and validate restart, configuration mismatch rejection, legacy run rejection, atomic writes, failure retention and writer locking. The existing hydrogen test uses real PySCF when installed. Windows runtime and PySCF validation should be performed locally before production runs.
