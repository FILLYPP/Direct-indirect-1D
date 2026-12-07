# Scientific and implementation audit

## Changes applied during migration

- Paths resolved relative to scripts; outputs isolated from reference data. Historical CSVs and LaTeX notes unchanged.
- Script-level execution placed in `main()` guards; exploratory scripts moved out of the test suite. Original physics, functional, basis selections and sweep settings otherwise retained.
- Molecular driver: replaced two undefined `spin` references with the existing `sp` variable passed to PySCF. This does not validate the spin selection itself.
- Convergence analysis: replaced obsolete `numpy.NaN` import with `numpy.nan`; corrected the loop filter to use `key` rather than the last value of `k`. This changes the reported filtered rows, not the source CSV.
- Ionization plotting: explicitly excludes elements without an entry in the embedded experimental reference (Li–Ne only), reporting the omitted elements instead of raising a KeyError. No external reference values added.
- Original README documents preserved, original ignore rules replaced with generated-output and environment rules. Figures and documents outside outputs may now be tracked intentionally.

## Review before using results scientifically

1. **Basis extrapolation:** `fit_basis.py` and `experiments/compare_fits.py` use `scipy.stats.chisquare` on signed electronic energies, not frequency counts or residuals with known uncertainties. Negative chi-square values appear in the supplied fit table. The alternate fit statistic uses `popt` instead of `popt_b`. Basis order is assumed, and the minimum-point condition does not ensure four points remain after excluding MINAO. The fit procedure is retained as legacy; design and validate a statistical replacement rather than silently change past results. The script may fail under current SciPy.
2. **Ionization analysis:** chooses minima independently per method and charge; verify spin convergence, units, the validity of the fit and completeness of each charge pair. The archived dataset covers H–Ar while the current calculation driver covers Li–Ne only.
3. **Molecular driver:** `cc-pqdz`, `cc-pqtz`, `cc-pq5z` look like misspelled basis identifiers (confirm with PySCF before running). The original scan excludes homonuclear combinations, duplicates ordered heteronuclear pairs, uses minimum spin parity without comparing other spin states, and does not filter nonconverged runs. Historical CSV schemas differ from the current driver. The temperature print in `experiments/distance_scan.py` divides the eV result by 10,000; review the conversion. `carbon_monoxide.py` has CO rather than C2 as its actual species. These issues are not silently corrected.
4. **Periodic system:** the cell uses transverse vacuum and defaults to three-dimensional periodicity; review vacuum convergence, electrostatics and whether true 1D boundary conditions are needed. Check checkpoint names (they omit the k-mesh and pseudo/ECP), convergence filtering, units and special-k labels, restricted spin treatment, and smearing/occupation assumptions in the valence-edge estimate. `plot.py` convergence curves aggregate across basis choices, and band plotting relies on the exported row order to identify bands. Both need explicit scientific review. The convergence analysis is based on energy differences rather than derivatives normalized by parameter step.
5. **Gap characterization:** no explicit VBM/CBM k-point extraction, direct/indirect classification or metallicity tolerance is implemented in this snapshot. Add these with unit-tested synthetic cases and converged numerical reference examples. Band calculations are not supplied as reference CSVs.
6. **Exploratory symmetry breaking:** `symmetry_breaking.py` intentionally retains an original early `exit()` after the first calculation. Remove or parameterize it only after deciding how to compare the other branches.

## Validation limits

Archive integrity and syntax can be checked without PySCF. Historical dependency versions, original publication metadata, and the full research provenance are unavailable. Do not treat successful syntax or postprocessing tests as independent physical validation. The PySCF SCF calculations were not rerun in this environment.

## Migration smoke checks

In the migration environment (NumPy 2.3.5, pandas 2.2.3, SciPy 1.17.0, Matplotlib 3.10.8 and seaborn 0.13.2), both archive tests passed. The ionization calculation, its plotting script, the convergence analysis and convergence plotting completed with exit code zero when launched from outside the repository using absolute paths. Generated smoke-check outputs are not included in the delivery. Legacy basis fitting and new SCF runs were not validated. PySCF is not installed in the migration environment.
