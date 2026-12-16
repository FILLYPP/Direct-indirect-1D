# M04 — H2 singlet FCI reference

The 0.025 Å grid gives observed onset brackets 1.200–1.225 Å (HF) and
1.475–1.500 Å (PBE0). Local linear extrapolation of the first two positive
S² values gives 1.20945 and 1.49717 Å, respectively. These are operational
estimates, not a restricted-orbital stability Hessian determination.

`h2_fci.py` is independent of the existing SCF driver and does not modify
its code, checkpoints or outputs. It computes a fresh RHF orbital basis
and uses all its spatial orbitals, no frozen orbitals, with a spin-adapted
singlet FCI solver. Nuclear repulsion is included. The CI residual,
normalization, spin, variational RHF bound and spin-traced density matrix
trace/occupation bounds are validated. Natural orbital occupations are
sorted descending, not labeled as canonical bonding/antibonding orbitals.
FCI is exact only in the specified finite orbital basis and Hamiltonian.
Correlation energy is E_FCI - E_RHF, not E_FCI - E_DFT. The script saves
one CSV row per attempted distance and basis; a new output directory is
required for reruns. This small reference driver has no checkpoint resume.

Run tests:

```
python -m unittest discover -s tests -p "test_molecular_fci.py" -v
```

Run production:

```
python benchmarks/molecules/h2_fci.py --run-name h2_fci_dz_v1 --distances 0.5 0.74 1.0 1.2 1.225 1.25 1.275 1.30 1.325 1.35 1.375 1.40 1.425 1.45 1.475 1.50 1.525 1.55 1.575 1.60 2.0 2.5 3.0 4.0 6.0 --bases cc-pVDZ --threads 2
```

Output: `benchmarks/molecules/outputs/fci/h2_fci_dz_v1/{fci.csv,metadata.json}`.
Compare against the existing HF/DFT results at identical distances and basis.
No new DFT calculations are required. Only the four numerical/logic tests
were executed without PySCF in the packaging environment; the physical test
must be run on the target machine. See https://pyscf.org/user/ci.html and
https://pyscf.org/_modules/pyscf/fci/direct_spin0.html for the solver API.
