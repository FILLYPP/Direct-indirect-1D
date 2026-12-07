# Direct–indirect band gaps in one-dimensional solids

Research code and historical datasets for electronic-structure calculations of atoms, diatomic molecules and monoatomic periodic chains. The project investigates how structural parameters may affect the band structure and the character of the gap in one-dimensional solids.

## Scope and status

- **Atomic benchmarks:** HF and DFT, basis-set extrapolation and first ionization energies. Historical CSV data include H–Ar; the current atomic calculation driver explicitly scans Li–Ne.
- **Molecular benchmarks:** diatomic systems, total energies and distance scans. Historical CSV tables include HF and DFT results. The current calculation driver is a restricted Kohn–Sham B3LYP scan of heteronuclear combinations.
- **Periodic chains:** PySCF periodic KRKS/PBE, convergence with vacuum, cutoff, basis, real-space cutoff and k-point sampling, and band energies from `get_bands()` and `mo_energy`.

This is a reorganized research snapshot, not a validated general-purpose software package. No direct/indirect gap classifier, binary chain implementation or ML model is supplied in the original snapshot. The historical project plan is preserved in [docs/archive/original_readme.md](docs/archive/original_readme.md).

## Repository layout

```text
benchmarks/
  atoms/             # atomic calculations, fits, ionization and plots
    data/reference/  # historical CSVs (unchanged)
    experiments/     # exploratory scripts
  molecules/         # molecular calculation driver
    data/reference/
    experiments/
crystals/
  monoatomic/        # periodic DFT, convergence analysis, plotting
    data/reference/convergence/
docs/
  archive/           # original README files
  notes/             # historical LaTeX notes
  migration.md       # original-to-new file mapping
  scientific_review.md
  reference_data_sha256.json
tests/               # automated archive integrity and syntax tests
requirements.txt
```

Each study writes new files to its own ignored `outputs/` directory. Historical reference files are kept separately. Atomic analysis scripts prefer generated data if present and otherwise fall back to the corresponding reference CSV. The atomic calculation script retains its historical merge-and-deduplicate behavior using the available reference/generated raw file; generated raw data may therefore include historical calculations. Use a fresh working tree to avoid mixing stages from different runs.

## Installation

Use a Python virtual environment; Linux/WSL is recommended for PySCF. The exact environment used for the historical calculations is not available. The dependency list is intentionally not presented as a fully validated lockfile.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

PowerShell activation (if your Python/PySCF platform is supported): `.venv\Scripts\Activate.ps1`.

## Reproduce existing analysis

Run these examples from the repository root. Input arguments are ordinary paths; scripts resolve their own outputs independently of the current working directory.

```bash
# Plot the historical ionization data (Li–Ne comparison only)
python benchmarks/atoms/plot_ionization.py
# Recalculate the ionization energies from the historical fitted data
python benchmarks/atoms/ionization.py
# Inspect the convergence dataset
python crystals/monoatomic/analyze_convergence.py crystals/monoatomic/data/reference/convergence/C_Lx1.00_Q0_S0_psd-gth-pbe_ecp-None.csv
# Plot convergence
python crystals/monoatomic/plot.py convergence crystals/monoatomic/data/reference/convergence/C_Lx1.00_Q0_S0_psd-gth-pbe_ecp-None.csv
```

## Run electronic-structure calculations

The following entry points preserve the original numerical settings, apart from documented implementation fixes. They can be computationally expensive and require PySCF. Review the [scientific audit](docs/scientific_review.md) before running or interpreting them.

```bash
python benchmarks/atoms/calculate.py
# Legacy basis fitting: requires scientific/statistical review before use
python benchmarks/atoms/fit_basis.py
python benchmarks/molecules/calculate.py
python crystals/monoatomic/calculate.py
```

The periodic driver currently scans a carbon chain with `Lx` from 2.6 to 3.0 Å using the original settings. This snapshot contains convergence CSVs but no band-structure CSVs. After generating one, run `python crystals/monoatomic/plot.py bands <path-to-band-csv>` (replace the placeholder).

## Data and reproducibility

The ten supplied CSVs are preserved byte-for-byte. Their checksums are recorded in `docs/reference_data_sha256.json`. Atomic `totalE` is in eV according to the calculation script; molecular total energies and periodic `total_en`/band energies are in Hartree according to the source scripts. Molecular CSV provenance is incomplete: verify each dataset's units and generation history before publication. The notes are historical drafts; their bibliography file was not included.

Run archive integrity and Python syntax tests with:

```bash
python -m unittest discover -s tests -v
```

See [migration map](docs/migration.md) for renamed files. No author names, license or publication details have been invented; add these after confirming project ownership and attribution.
