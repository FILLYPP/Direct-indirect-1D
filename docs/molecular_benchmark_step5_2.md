# Step 5.2 — FCI/QZ recovery

The original QZ run has six accepted cases and one rejected case at R=0.80 Å.
The CSV digest is intact. Preserve this run unchanged; use a new run name.

The initial PySCF direct_spin0 solver and all RHF settings remain unchanged.
If its eigenpair fails validation or the solver raises ValueError/RuntimeError,
construct the full symmetric two-electron spatial Hamiltonian using the same
orthonormal MO integrals, diagonalize its lowest eigenpair with scipy.linalg.eigh,
and reconstruct the normalized symmetric CI coefficient matrix. This subspace
is the spin singlet; all orbitals are retained. Nuclear repulsion is added once.
Both routes must satisfy the original independent eigenvector residual (<=1e-7 Ha),
spin (abs(S2)<=1e-7), normalization (1e-8), variational and density checks.
The memory guard is a conservative estimate for the dense routine, not a global cap.
The CSV records the chosen solver and initial rejection message, including numeric
S2 and residual when available. The updated analyzer accepts only the exact known
source versions as one physical protocol; per-run original hashes, complete
inventories and CSV digests are still checked. No old CSV or metadata is rewritten.

Use `h2_fci_equilibrium_qz_v2` for all seven QZ geometries. Do not mix incomplete v1
with v2 in the analyzer. 14 local non-PySCF tests passed; two physical tests skipped
because PySCF is absent locally. The QZ physical test now includes 0.80 Å.
