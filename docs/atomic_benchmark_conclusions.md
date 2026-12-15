# Atomic benchmark — final scientific conclusions

**Campaign closure:** 2026-12-15  
**Combined dataset:** `benchmarks/atoms/outputs/combined/atomic_final_v1`  
**Analysis:** `analyses/v1`

## Scope and reproducibility

The planned production inventory contains 1,008 finalized energy cases (980 electronic SCF cases and 28 analytic bare-proton cases), covering neutral H–Ar and their first cations. All finalized cases were reported converged; this does not mean all individual SCF attempts converged. There are 504 distinct finite-basis first-ionization energies, computed as the same-method, same-basis ΔSCF difference. The `largest_basis` estimate is an alias and is not counted again.

RHF/ROHF, UHF, RKS/ROKS-PBE, UKS-PBE, RKS/ROKS-PBE0 and UKS-PBE0 cover cc-pVDZ, cc-pVTZ, cc-pVQZ and cc-pV5Z. RKS/ROKS-B3LYP and UKS-B3LYP cover DZ and TZ only; QZ and 5Z were deliberately excluded to limit computational cost. These are unplanned calculations, not failures.

Production settings: two threads, DFT grid level 5, atom and MINAO initial guesses, existing checkpointed SCF engine and Newton fallback. The RHF and RKS method identifiers denote restricted open-shell solvers for open-shell cases. Preserve run metadata for exact software versions, convergence settings and code hashes.

The final aggregation, pipeline, convergence analysis and read-only SCF audit completed locally. The numbers below are transcribed from the final local terminal summary. This document does not independently certify the original orbitals or raw checkpoints.

## Finite-basis first-ionization accuracy

All entries use the same 18 elements and the archived NIST reference table `benchmarks/atoms/data/experimental/nist_ionization.csv`. Values in eV. An em dash denotes a deliberately uncalculated combination.

| Method | DZ MAE | TZ MAE | QZ MAE | 5Z MAE |
|---|---:|---:|---:|---:|
| RHF/ROHF | 0.833616 | 0.839148 | 0.843121 | 0.843375 |
| UHF | 0.844678 | 0.849364 | 0.852360 | 0.852604 |
| RKS/ROKS-PBE | 0.132152 | 0.131053 | 0.143253 | 0.150284 |
| UKS-PBE | 0.138751 | 0.137369 | 0.146340 | 0.153437 |
| RKS/ROKS-PBE0 | 0.138109 | **0.124673** | 0.126022 | 0.127200 |
| UKS-PBE0 | 0.138448 | 0.133603 | 0.133405 | 0.135123 |
| RKS/ROKS-B3LYP | 0.151694 | 0.182262 | — | — |
| UKS-B3LYP | 0.156070 | 0.182273 | — | — |

| Method | DZ RMSE | TZ RMSE | QZ RMSE | 5Z RMSE |
|---|---:|---:|---:|---:|
| RHF/ROHF | 1.001378 | 1.004157 | 1.008773 | 1.009065 |
| UHF | 1.019295 | 1.022952 | 1.026908 | 1.027308 |
| RKS/ROKS-PBE | 0.173300 | 0.178936 | 0.189770 | 0.197424 |
| UKS-PBE | 0.181947 | 0.184697 | 0.194802 | 0.201922 |
| RKS/ROKS-PBE0 | 0.174701 | **0.158465** | 0.159186 | 0.160864 |
| UKS-PBE0 | 0.184255 | 0.167140 | 0.167773 | 0.169179 |
| RKS/ROKS-B3LYP | 0.189671 | 0.222872 | — | — |
| UKS-B3LYP | 0.197562 | 0.226848 | — | — |

Restricted PBE0/TZ has the lowest observed MAE and RMSE in this finite-basis benchmark, with bias +0.042770 eV. Larger bases do not systematically improve agreement with experiment. HF substantially underestimates first-ionization energies on average for this dataset; missing correlation and error cancellation between neutral and cation energies must be considered. Restricted formulations have lower MAE than their unrestricted counterparts in every matched basis/functional combination evaluated here. This is a statement about the observable and dataset, not a general ranking of electronic-structure methods. B3LYP worsens from DZ to TZ; its QZ/5Z behavior is unknown.

## CBS screening and paired comparisons

The exponential CBS model and screening thresholds are provisional. The exact one-electron HF bound is applied only in its specified domain. Rejected estimates are not substituted by finite-basis energies under the CBS label. The B3LYP series lack the four bases needed for nonanalytic extrapolation.

| Method | Matched atoms | MAE 5Z | MAE CBS | RMSE 5Z | RMSE CBS | Improved | Worsened |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| RHF/ROHF | 11 | 0.999781 | 0.999297 | 1.128353 | 1.127901 | 8 | 3 |
| RKS/ROKS-PBE | 4 | 0.157444 | 0.160416 | 0.188729 | 0.193314 | 2 | 2 |
| RKS/ROKS-PBE0 | 8 | 0.169099 | 0.172329 | 0.187581 | 0.191670 | 2 | 6 |
| UHF | 14 | 0.992323 | 0.991950 | 1.117781 | 1.117429 | 9 | 5 |
| UKS-PBE | 3 | 0.116589 | 0.114161 | 0.146048 | 0.141206 | 2 | 1 |
| UKS-PBE0 | 8 | 0.180668 | 0.183877 | 0.201005 | 0.205024 | 2 | 6 |

48 of 108 ionization pairs are provisionally available among methods with four bases (44.44%). The paired cohorts differ by method; their absolute MAEs cannot be used to rank methods against one another. The CBS extrapolation does not consistently improve experimental agreement. Finite-basis results remain the primary benchmark and CBS estimates are supplemental. Experimental agreement alone cannot validate convergence to the basis-set limit of a given approximate theory.

## Computational performance and SCF diagnostics

| Basis | Cases | Sum of case times (s) |
|---|---:|---:|
| DZ | 288 | 978.774953 |
| TZ | 288 | 2256.225846 |
| QZ | 216 | 1787.178146 |
| 5Z | 216 | 3462.461756 |
| Total | 1008 | 8484.640701 |

These sums exclude postprocessing, additional pilots, stability probes and setup overhead; they are not measured end-to-end wall-clock durations. Different method counts prevent interpreting total times per basis as a controlled scaling comparison. Restricted PBE0/TZ took 348.121994 s versus 793.730665 s at 5Z for the same 36 cases (2.28×). Timing is specific to the local hardware and convergence strategy.

134 cases (13.29%) had at least one Newton attempt. The ten longest cases all selected a Newton solution and accounted for approximately 1,330 s (15.7% of total case time). This does not isolate the time spent inside Newton from earlier attempts. A thread pilot supported retaining two threads as a reproducible production setting rather than maximizing throughput.

All 12 targeted reconstructed states in C, Na and Al passed the internal orbital stability probe and matched production energy and spin within diagnostic tolerances. This was a limited pilot, not a stability certification of all 1,008 cases, nor a test of global minima or external instabilities. The original orbitals were not retained. The Na/UHF nonmonotonic QZ-to-5Z sequence remains flagged; its CBS estimate remains rejected. Grid level 5 was tested only on selected systems, not all methods/bases. Spin-excess diagnostics do not replace orbital stability tests.

## Decision for the next research phase

Retain PBE0 as a strong molecular candidate and PBE as a semilocal comparison; retain HF as a theoretical baseline and B3LYP as a candidate. Use cc-pVTZ as an initial molecular basis and QZ for targeted basis checks, with grid 5 and two threads as provisional molecular defaults. Compare restricted and unrestricted treatments according to physical spin state. These settings require fresh molecular validation; periodic systems require independent basis, k-point, cell and numerical convergence checks. Atomic ΔSCF first-ionization errors cannot establish accuracy of Kohn–Sham or generalized Kohn–Sham band gaps, direct/indirect character, or molecular dissociation curves.

No further atomic production is planned unless a consequential inconsistency is identified. The benchmark supports method selection for the research on one-dimensional electronic structure; it is not itself a demonstration of direct-to-indirect gap transitions.

## Reproduction and archival

See `docs/atomic_benchmark_step10.md` for commands to reconstruct the combined inventory and analysis from the ten original runs. Preserve `atomic_final_v1`, the ten source campaigns, grid and thread pilots, and original stability probe directories. Save copies of the complete `benchmarks/atoms/outputs` tree outside the repository if it is ignored by Git. The final merged run is not an SCF resume target. Retain metadata, source hashes, CSVs, and generated PDF/PNG figures. Do not overwrite previous analysis directories.
