# Step 5.1 — FCI cc-pVQZ

The Step 4 FCI CLI allowed only cc-pVDZ and cc-pVTZ. This patch adds cc-pVQZ; the Hamiltonian, solver, tolerances, checks and output format are unchanged. The equilibrium analyzer accepts the exact source hashes of the original and updated FCI scripts (LF and CRLF variants) as one compatible protocol, retaining the original hashes in provenance. Other FCI code versions still require exact agreement; software and tolerance checks remain unchanged. SCF validation is unchanged. Missing campaign files now produce a descriptive error. No existing results are modified; do not rerun completed SCF cases.

Run the FCI and equilibrium test suites, then the seven QZ FCI geometries and the QZ and combined analyses. The FCI physical tests require PySCF locally; synthetic tests do not establish numerical convergence of QZ.
