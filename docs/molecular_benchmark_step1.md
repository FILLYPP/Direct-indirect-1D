# Molecular benchmark — Step 1: historical reference audit

## Purpose
Audit the supplied diatomic calculations before developing a modern molecular driver. This step does not run SCF, change historical files or declare the archived energies validated. It assumes Hartree and angstrom in the historical tables, consistent with the archived drivers; the precise generation history is unknown.

## Reproduce
From the repository root:

```powershell
python -m unittest discover -s tests -p 'test_molecular_reference.py' -v
python -m unittest discover -s tests -p 'test_archive.py' -v
python benchmarks/molecules/audit_reference.py
```

The audit verifies the original SHA-256 checksums. It writes a JSON summary, ordered-pair comparisons, sampled minima and cross-table comparisons under `benchmarks/molecules/outputs/reference_audit_v1/`. Choose `--output` with a fresh path to repeat. It does not overwrite existing output.

## Findings
- `raw_data.csv`: 8,600 rows, 50 isolated-atom records, 8,550 molecular records, 45 unordered heteronuclear pairs, 450 ordered curves (5 bases, 19 distances each). No spin, charge, solver or convergence metadata. The 4,275 reversed-pair comparisons include 94 discrepancies above 1 meV, 86 above 0.1 eV, and a maximum of 384.41156 eV (CF/FC, cc-pVTZ, 2.8 angstrom). 94 sampled minima are at a scan endpoint.
- `sorted_raw_data.csv`: all 8,600 keys match; differences are at floating-point rounding level. It is not an independent calculation dataset.
- `FM_DFT_data.csv`: 1,425 rows, 15 ordered pairs, 14 distinct unordered pairs, 75 curves. 95 reversed OH/HO comparisons, one above 1 meV (MINAO, 2.2 angstrom, 1.37577 eV).
- `FM_HF_data.csv`: 1,425 rows, same pair inventory; reversed OH/HO energies agree to numerical precision. This alone is not physical validation.
- FM DFT vs raw: 760 shared ordered keys (species, distance, method, basis); 39 differences above 1 meV, 35 above 0.1 eV, maximum 158.72565 eV. This comparison cannot ensure matching spin or charge because the raw table lacks those fields. Neither table is a certified reference.
- Legacy drivers select spin via electron-number parity, exclude homonuclear species from the main sweep, duplicate reversed pairs, lack convergence filtering/checkpoints, and use misspelled basis strings. The `FM` tables include O2 with spin=0; neutral ground-state O2 is triplet, corresponding to PySCF spin=2. Correct state identification is necessary before using a molecular energy as a ground-state benchmark.

## Proposed next steps (not yet implemented)
Start with H2, CO and O2 to exercise singlet and triplet workflows. Then consider LiH, HF, N2, F2 and NO. Start with small basis/method pilots rather than a Cartesian sweep. Use explicit molecular spin and charge, record actual solver, convergence and attempts, make geometry units explicit, and retain reproducible output metadata. Test translation/reversal invariance within a specified numerical tolerance. Distinguish a sampled minimum from an optimized equilibrium geometry. Use atomic ground-state fragment references at matching method/basis for electronic dissociation energy; assess BSSE, spin symmetry and dissociation separately. Distinguish De from D0 and Kohn–Sham orbital gaps from fundamental/optical gaps. Do not infer periodic band-gap performance from atomic ionization or molecular orbital gaps alone.
