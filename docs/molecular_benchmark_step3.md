# Molecular benchmark step 3 — H2 broken-spin-symmetry diagnostic

## Motivation
The original cc-pVDZ H2 scan (0.5–6.0 Å, spin=0) returned identical restricted and unrestricted energies within numerical tolerance, and S² approximately zero. At 6 Å the UHF energy was -0.751715250371198 Eh, showing that ordinary atom/minao guesses did not access the expected localized dissociation branch. The initial 62 cases all converged; convergence does not establish stability or a global minimum.

## Change
`calculate_scf.py` adds the opt-in guess `localized_h2` for neutral H2 with spin=0 and unrestricted methods only. The seed places one alpha electron in the first AO of atom A and one beta electron in the first AO of atom B. Each AO density is normalized in the overlap metric, Tr(Pσ S)=1. This is a starting density, not an optimized atomic orbital or a constraint during SCF. The PySCF `kernel(dm0=...)` interface is used. Ordinary guesses and lowest-converged-energy selection remain unchanged. All attempts are retained in attempts.csv; the selected result is in energies.csv. The lower unrestricted determinant is not necessarily a pure singlet or a global minimum. In the separated-atom limit a localized opposite-spin determinant has S² approaching 1, whereas the exact spin-adapted singlet has S²=0. Spin symmetry breaking is a mean-field diagnostic, not a cure for static correlation. A subsequent FCI comparison for H2 in the same basis is recommended.

## Run
Use a new run name because the script hash changed. Old runs and their checkpoints remain untouched; do not resume an old run with the modified driver. Run only molecular tests during this step.

```powershell
python -m unittest discover -s tests -p "test_molecular*.py" -v
python benchmarks/molecules/calculate_scf.py --run-name h2_broken_symmetry_dz_v1 --molecules H2 --distances 0.5 0.74 1.0 1.2 1.5 2.0 2.5 3.0 4.0 6.0 --bases cc-pVDZ --methods UHF UKS_pbe0 --guesses atom minao localized_h2 --threads 2 --grid-level 5
```

20 cases, three starting guesses per case, additional Newton attempts if needed. Compare same-method results to the previous symmetric curve, check each guess independently, and test against twice the corresponding isolated-H energy from the atomic benchmark (same basis and method). Near equilibrium the lowest-energy solution may remain symmetric; at large R a lower-energy localized branch is expected but not yet demonstrated. A denser grid near the bifurcation is a later step. No new atomic calculations are required for this diagnostic.

## Validation
16 molecular tests: 15 passed and 1 real PySCF integration test skipped in the packaging environment (PySCF unavailable). The new tests check restricted scope, overlap normalization, electron count, mocked kernel and energy selection. The real stretched-H2 UHF smoke test will run automatically on a PySCF-equipped machine. No claim of physical validation of the new seed is made before local execution.

API: https://pyscf.org/pyscf_api_docs/pyscf.scf.html ; https://pyscf.org/user/scf.html
