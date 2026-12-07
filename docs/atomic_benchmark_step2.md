# Atomic benchmark — step 2: ground-state SCF driver

The former driver scanned every parity-compatible spin, manually modified the initial unrestricted density matrix, merged old and new CSVs, and rounded energies to 1 meV. This revision targets spectroscopic ground-term spin projections for neutral atoms and first cations H–Ar. `spin` is N_alpha - N_beta = 2M_S, set to 2S for the highest-weight projection of the reference term; unrestricted determinants need not be S^2 eigenstates. Ground-term spin does not guarantee the correct orbital occupation, term or global SCF minimum.

Method labels identify restricted/unrestricted families. RHF/RKS are used for spin zero, ROHF/ROKS for nonzero spin; UHF/UKS are used for all spin sectors. The actual solver is recorded separately. No arbitrary density perturbation is applied. Atomic and MINAO guesses are tried separately, and Newton is attempted from the last density if SCF fails. The lowest finite converged energy among the attempted guesses is selected; this is not a stability proof. All attempts (including failures) are recorded. S^2 is logged, not used to automatically reject results. For KS this is a determinant diagnostic rather than a direct interacting-system observable. H+ is handled analytically with zero electronic energy.

Use correlation-consistent bases D/T/Q/5Z; MINAO is only an initial guess, never a cardinal basis in this new run. Total energies are stored in Hartree and eV without intentional rounding. DFT grid level 5, energy tolerance 1e-10 Hartree, gradient tolerance 1e-6 and two threads are configurable starting defaults, not validated convergence thresholds for all atoms.

```powershell
python benchmarks/atoms/calculate.py --atoms H He C O --bases cc-pVDZ --methods RHF UHF RKS_pbe0 UKS_pbe0 --run-name pilot_dz
```

New runs write to `benchmarks/atoms/outputs/scf/<run-name>/`: `energies.csv`, `attempts.csv`, `metadata.json`. Run names must be unique; no files in `data/reference/` are modified. The legacy `fit_basis.py`, `ionization.py` and `plot_ionization.py` do not automatically consume these new outputs. Their revision is a separate step. Check nonconvergence, spin excess and orbital configurations before fitting or publishing. No new CBS estimates are provided here.

References: [PySCF SCF](https://pyscf.org/user/scf.html), [NIST ground levels](https://www.nist.gov/pml/ground-levels-and-ionization-energies-neutral-atoms), [NIST neutral and ion configurations](https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations/atomic-reference-data-electronic-8), [NIST ASD](https://physics.nist.gov/PhysRefData/ASD/ionEnergy.html).

Validation: logic and syntax tested without PySCF in the packaging environment; the optional real hydrogen test must run on a PySCF installation. No full SCF sweep or stability analysis performed during packaging.
