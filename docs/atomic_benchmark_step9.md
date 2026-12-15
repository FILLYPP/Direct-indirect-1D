# Step 09: SCF attempt audit and internal stability pilot

This independent diagnostic does not modify `calculate.py`, merged inputs,
checkpoints, or previous CBS/ionization analyses. No new SCF is needed for the
attempt audit. Existing attempt records lack individual iteration counts,
per-attempt times, and molecular orbital coefficients; case times cannot be
allocated to individual guesses retrospectively.

From the repository root, with the production environment activated:

```powershell
$run = 'benchmarks/atoms/outputs/combined/production_all_bases_v1'
python benchmarks/atoms/audit_scf.py --run $run --output "$run/scf_audit_v1"
python benchmarks/atoms/audit_scf.py --run $run --output "$run/stability_pilot_v1" --probe --atoms C Na --bases cc-pVQZ --methods UHF UKS_pbe0
```

The first command checks merged file hashes and checks that selected converged
energies are the minima among recorded converged attempts. It writes
`attempt_diagnostics.csv`, sorted by case duration, including Newton usage,
failed attempts, selected guess/stage and converged energy spread. A single
converged attempt has unknown spread (blank), not zero.

The second command recomputes eight selected states using the original software,
platform, threads, base, grid, SCF tolerances and selected starting guess. It
refuses a changed production software signature or calculate.py code hash.
The same Newton fallback is available. `stability.csv` records the rerun energy,
spin diagnostic, actual solver stage, energy/spin comparison, separate SCF and
stability durations, and the PySCF internal stability verdict. Each completed
row is saved atomically. Output directories are never overwritten; an interrupted
pilot retains completed rows but has no automated resume. Choose a new output
name for a repeat.

Internal stability uses `mf.stability(internal=True, external=False,
return_status=True)` on the reconstructed converged orbitals (real orbital
rotations, fixed spin populations). No automatic correction is applied. The
energy and spin comparison thresholds (1e-6 Hartree and 1e-5 in S^2) are
provisional diagnostics, not proof of determinant identity. Even a matched,
internally stable rerun is not proof of the stability of the original unsaved
orbitals, external stability, a global minimum or the exact physical ground state.
An instability or mismatch should trigger a targeted follow-up before changing
any production energy. Degenerate atomic states and iterative eigensolver
limitations require care when interpreting stability. Errors and nonconverged
reruns are retained explicitly, rather than treated as stable.

Reference: PySCF SCF methods and stability API,
https://pyscf.org/user/scf.html and
https://pyscf.org/_modules/pyscf/scf/stability.html .

Tests cover audit counts, integrity, output protection, mocked stable/unstable
and unmatched/nonconverged cases, and an optional real H UHF probe. PySCF is
not installed in the packaging environment, so the real integration test must
be exercised locally. The production CSVs are not available here; run the audit
against the actual merged results on the production machine.
