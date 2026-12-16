# M02 — Neutral diatomic SCF pilot engine

## Historical audit (M01)

The local audit passed four tests. In the historical raw molecular data, 94 of 4,275 atom-order comparisons differ by more than 1 meV, 86 by more than 0.1 eV. Of the 94 discrepancies above 1 meV, 86 (91.49%) occur at 2.2–3.0 Å and 82 (87.23%) at 2.4–3.0 Å. These are counts, not normalized rates at each distance. All 94 endpoint minima occur at 3.0 Å. The historical selected HF and DFT O2 curves have recorded spin=0; this does not establish the ground triplet. Causes of SCF discrepancies cannot be uniquely inferred from those CSVs.

## Scope

`benchmarks/molecules/calculate_scf.py` adds a new driver; the legacy `calculate.py` and reference CSVs remain untouched. The neutral diatomics H2, LiH, N2, O2, CO, HF, NO and F2 have explicit ground-state spin defaults (2S), with O2=2 and NO=1, all others=0. The numerical geometry seeds are approximate pilot inputs, not experimental references or optimized structures. An explicit single-species `--spin` override is only a diagnostic and does not establish a spectroscopic state. `--reverse` permits an independent atom-order check. Normal production does not duplicate equivalent orientations. Charge-changing calculations are out of scope for M02.

The method names, basis choices, default tolerances (1e-10 Eh energy, 1e-6 orbital gradient), two guesses, Newton recovery, grid level 5 and two threads follow the atomic benchmark. The 3000 MB PySCF memory target is not a hard RAM limit. The restricted labels select ROHF/ROKS when spin is nonzero. Every guess is tried independently; the lowest finite converged energy is retained. This does not prove orbital stability, global optimality, correct spatial symmetry or dissociation behavior. At stretched distances, broken-symmetry and orbital-state tracking require separate validation; automatic guess selection alone is insufficient.

## Outputs and provenance

Each finalized case includes method, basis, molecule, atom order, spin, charge, distance (Å), selected guess, solver, energy (Eh and eV), convergence, spin-square diagnostic and deviation from the nominal S(S+1). Optional dipole magnitude (debye) and frontier orbital energies (eV) are extracted from converged solutions. The unrestricted orbital gap uses the lowest virtual and highest occupied energies across both spin channels; separate alpha and beta gaps are also recorded. These are orbital-energy differences, not fundamental/optical gaps or solid-state band gaps. RO open-shell gaps are deliberately left blank pending a defined convention. Fractional occupations, unavailable diagnostics and other extraction errors leave fields blank with a message, and do not masquerade as zero. Converged energy is not a guarantee of valid properties.

Output directory: `benchmarks/molecules/outputs/scf/<run-name>/`. `energies.csv` has the selected result, `attempts.csv` preserves guesses and Newton attempts, `timing.csv` records finalized-case times, `metadata.json` contains numerical settings, software, code hashes and explicit inventory, and `checkpoints/` stores case records. Atomic JSON/CSV publication and run locking reuse the tested helper functions from the unchanged atomic driver. Resume requires identical inventory, code (including the shared driver), software and settings. Resume skips all finalized cases, including failures; a failed case requires a separate diagnostic run. Orbitals are not stored, and resume is case-level, not SCF-iteration-level. Output directories are ignored by git and require backup.

## First smoke test

From the repository root, with the existing virtual environment active:

```powershell
python -m unittest discover -s tests -p "test_molecular*.py" -v
python -m unittest discover -s tests -p "test_archive.py" -v
python benchmarks/molecules/calculate_scf.py --run-name molecular_pilot_dz_v1 --molecules H2 CO O2 --bases cc-pVDZ --methods RHF UHF RKS_pbe0 UKS_pbe0 --guesses atom minao --threads 2 --grid-level 5
```

Expected inventory: 12 cases (3 species × 4 methods × 1 geometry × 1 basis). Check convergence, energies, spin, property messages and timing. No curves, equilibrium optimization, BSSE, experimental accuracy, stability or physical dissociation claims yet. Next, establish documented references and diagnostic pilots before larger grids. The 11 molecular unit tests (7 new) and 2 archive tests passed in the preparation environment using synthetic/mocked SCF integration. PySCF was not installed in that environment; this first real smoke test is necessary before production.
