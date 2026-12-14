# Atomic benchmark — step 4: CBS screening

`fit_basis.py` now consumes **one modern SCF energies.csv**, not legacy raw data.
It uses the cc-pVXZ family (X=2,3,4,5) in Hartree. MINAO is not a cardinal basis.
The archived CSVs are not changed. Do not concatenate different runs manually.

The candidate model is E(X) = E_CBS + A exp(-b X), A >= 0, b > 0.
The code fits all four points and separately TZ/QZ/5Z, using scaled residuals,
constrained least squares and multiple starting values. The tail estimate is
reported as the screened CBS energy only when both fits pass the checks.
Three tail points determine three parameters and do not give independent
residual degrees of freedom. The four-point residual and difference between
fits are numerical diagnostics, not a confidence interval or chi-square test.

Provisional screening rules (not universal scientific standards): all four
converged bases, consistent spin/solver, no energy increase beyond 1e-8 Eh,
resolved final step, decay 0.1 < b < 5, four-point RMSE <= 1e-4 Eh, difference
between asymptotes <= 1e-3 Eh and corrections <= 5 times the QZ-to-5Z step.
These rules are intentionally conservative; DFT or non-nested bases can show
nonmonotonic convergence without a bug. No accepted CBS energy is returned
for rejected or incomplete electronic sequences. The largest available
converged energy is always retained. A consistent analytic bare proton is
exactly zero even without four bases. No automatic substitution of finite-basis
energies into the CBS column occurs.

An accepted result is not proof of the physical ground state, model accuracy
or agreement with experiment. The exponential form is motivated by HF basis
convergence; for DFT it is a candidate requiring validation. Compare against
larger bases/numerical limits when feasible, and later calculate ionization
energies using matched neutral/cation methods and basis sets.

References: Halkier et al., Chem. Phys. Lett. 302, 437–446 (1999),
https://doi.org/10.1016/S0009-2614(99)00179-7 ; Christensen and Jensen,
The basis set convergence of the density functional energy for H2 (1999),
https://www.sciencedirect.com/science/article/abs/pii/S0009261499014190 .

Example (from repository root):

```powershell
python benchmarks/atoms/fit_basis.py --input benchmarks/atoms/outputs/scf/pilot_dz/energies.csv
```

This should report insufficient electronic basis data, not fabricated CBS.
The default output is a new `cbs/` directory beside the input file, containing
`fits.csv` and `metadata.json`. To repeat, use a new `--output` path.
The legacy ionization and plotting interfaces are not yet integrated with
these results. Do not feed the new CSV into the old ionization script.

## Step 4.1 — exact one-electron regression

The real H/UHF pilot (DZ through 5Z) revealed that both exponential
asymptotes undershoot the exact -0.5 Eh ground energy. The selected tail
estimate has an absolute error of 2.21617e-5 Eh versus 5.46484e-6 Eh
for 5Z. A small fit residual is not evidence of physical accuracy.

For H and He+ in all-electron HF (UHF or ROHF), the exact nonrelativistic
infinite-nuclear-mass reference is -Z^2/2 Eh. Reject a finite-basis sequence
or either fitted candidate below that value by more than 1e-8 Eh. Require
that the selected tail estimate strictly improve the largest-basis absolute
error for these known systems. The bound is an independent validation policy,
not a constraint on the fit; the original candidates and their errors are
retained for diagnosis, and rejected CBS values are blank. Do not substitute
the known solution or select the other candidate post hoc. The proton remains
analytic. These checks do not apply to approximate DFT or general many-electron
systems; acceptance elsewhere still means provisional numerical screening only.
The 1e-8 Eh allowance is a numerical policy, not a physical uncertainty.

Reprocess the existing pilot without overwriting earlier results:

```powershell
python benchmarks/atoms/fit_basis.py --input benchmarks/atoms/outputs/scf/pilot_cbs_h/energies.csv --output benchmarks/atoms/outputs/scf/pilot_cbs_h/cbs_v2
```

Expected statuses: one rejected neutral H and one analytic proton. Six new
regression tests cover the real H pilot, a valid exponential, He+, a finite-
basis violation, the DFT exclusion and the strict improvement policy.
