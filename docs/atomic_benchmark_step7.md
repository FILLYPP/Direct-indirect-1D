# Atomic benchmark — step 7: merge independent production runs

`merge_runs.py` combines completed checkpoint-enabled runs from `outputs/scf` into a new directory in `outputs/combined`. It does not execute PySCF. Only the atom and basis subsets may differ between sources: all other settings (including method order, guesses, grid, threads and SCF tolerances), software/platform metadata and engine code hash must match. Each source is read under its run lock. The script verifies its configuration fingerprint, complete checkpoint inventory, and consistency of all three CSV exports with the checkpoint records. It rejects failed energies, duplicate cases, missing combinations in the combined Cartesian inventory, and existing destinations. Source runs remain unchanged. The merged folder is an analysis input, not a resumable SCF run.

Run from the repository root (PowerShell, one line):

```powershell
python benchmarks/atoms/merge_runs.py --name production_all_bases_v1 --runs production_dz_v1 production_tz_v1 pilot_qz_v1 production_qz_remaining pilot_5z_v1 production_5z_remaining
python benchmarks/atoms/run_benchmark.py analyze --input benchmarks/atoms/outputs/combined/production_all_bases_v1/energies.csv --analysis-name v1
```

Expected merged inventory: 288 cases (18 atoms, 2 charges, 4 bases, 2 methods); 72 CBS state series, 36 possible CBS ionization energies. `accepted` means numerical screening only, not proof of physical accuracy. The combined `metadata.json` includes source and output hashes, compatible settings and software versions. `sources/` holds original CSV and metadata snapshots; `source_index.csv` maps each case to its original run. `timing.csv` and `attempts.csv` remain available for subsequent performance and convergence analyses. Do not include grid or thread benchmarks in this production merge. If compatibility checks fail, inspect metadata; do not bypass them. No source metadata or checkpoints were obtained from the user's Windows computer during development; local verification remains necessary.

Tests: `python -m unittest discover -s tests -v` (58 tests with previous updates installed). Eight new tests use synthetic checkpoints, not live electronic structure calculations. Historical reference data and SCF engine are unchanged.
