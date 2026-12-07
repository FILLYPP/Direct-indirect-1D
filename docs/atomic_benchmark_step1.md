# Atomic benchmark — step 1: experimental reference

The previous plot used eight values attributed to NIST that do not match the NIST Atomic Spectra Database. Their provenance is unknown. The historical input CSVs remain unchanged. The new comparison uses first ionization energies for H–Ar, with the reference kept separately under `benchmarks/atoms/data/experimental/`.

Source: Kramida, A., Ralchenko, Yu., Reader, J., and NIST ASD Team (2024), NIST Atomic Spectra Database, v5.12, DOI: https://doi.org/10.18434/T4W30F. Data retrieved 2026-12-07 from https://physics.nist.gov/cgi-bin/ASD/ie.pl?at_num_out=on&e_out=0&el_name_out=on&format=0&level_out=on&order=0&spectra=H-Zn+I&submit=Retrieve+Data&units=1 (first 18 rows). Energies are in eV. These are critically evaluated reference values; the hydrogen entry is listed as a theoretical value by ASD. Uncertainties are not used in this unweighted comparison.

Run from repository root:

```sh
python benchmarks/atoms/plot_ionization.py
python -m unittest discover -s tests -v
```

Outputs: `benchmarks/atoms/outputs/ionization_benchmark/`. The default input is explicitly the historical ionization table. To analyze a revised ionization file, use `--input PATH --output NEW_DIRECTORY`.

Signed error = calculated minus reference; MAE = mean absolute error; RMSE = root mean square error; bias = mean signed error. Each method is summarized separately for the two historical estimates (CBS and largest basis). The number of atoms is reported; comparison across methods should use the same atom set. No statistical p-values are inferred.

The historical CBS estimates remain provisional: the legacy chi-square and fit selection require revision. Historical method labels are kept unchanged, and may conceal open-shell dispatch in PySCF. No new SCF calculations are performed by this change.
