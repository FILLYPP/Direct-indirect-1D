from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT.parent / "data" / "reference"
OUTPUT = ROOT.parent / "outputs" / "experiments" / Path(__file__).stem


from os import path, makedirs
from pyscf import gto, scf, dft
from numpy import arange, zeros, set_printoptions, trace
from pandas import DataFrame, read_csv, concat
from sys import maxsize


def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    set_printoptions(threshold=maxsize)

    hartree_to_ev = 27.2114  # Hartree to electronvolt convertion

    atom='N'
    charge=0
    spin=1
    method=scf.UHF
    #basis='minao'
    #basis='cc-pvdz'
    basis='cc-pvtz'
    #basis='cc-pvqz'
    #basis='cc-pv5z'

    print('------------------------ CALCULATION WITHOUT SYMMETRY BREAKING ------------------------')
    mol = gto.M(atom=f'{atom} 0 0 0;', basis=basis, charge=charge, spin=spin)
    mf = method(mol)

    # Mulliken population analysis tries to assign each electron to a given atomic orbital
    # This is however an approximate analysis and should be viewed as qualitative
    print('\n--- The Mulliken population analysis for the initial guess "init_guess_by_atom" has the charge density ---\n')
    dm=scf.uhf.init_guess_by_atom(mol) # The atomic initial guess is coded in the electron density matrix
    # Mulliken population analysis
    mf.mulliken_pop(mol,dm)
    mf.mulliken_spin_pop(mol,dm)
    print('\n --- Electrons with spin up (alpha) and spin down (beta) have the same distribution over orbitals (spin is zero on each orbital) ---\n')

    mf.verbose = 0
    mf.max_cycle = 150
    # Runs the SCF calculation (which will result in an optimized density matrix corresponding to a different electron distribution)
    total_energy = mf.kernel(dm) * hartree_to_ev
    print(f'Calculation: {atom}, charge={charge}, spin={spin}, {basis}, {method.__name__}, totalE={total_energy}, converged={mf.converged}')

    # The mulliken population analysis of the converged density matrix
    print('\n--- The Mulliken population analysis for the converged charge density ---\n')
    dm_new=mf.make_rdm1()
    mf.mulliken_pop(mol,dm_new)
    mf.mulliken_spin_pop(mol,dm_new)
    print('\n --- Electrons with spin up (alpha) and spin down (beta) have the same distribution over orbitals (spin is zero on each orbital) ---\n')
    exit()


    print('------------------------ CALCULATION WITH SPIN SYMMETRY BREAKING ------------------------')
    mol = gto.M(atom=f'{atom} 0 0 0;', basis=basis, charge=charge, spin=spin)
    mf = method(mol)
    dm=scf.uhf.init_guess_by_atom(mol)
    dm_old=dm.copy()
    # Now we manually change the initial guess density matrix so that the spin-up density matrix, i.e. dm[0],
    # becomes different from the spin-down density matrix, i.e. dm[1].
    for i in range(dm_old.shape[1]):
        dm[0,i,:]-=pow(-1,i%2)*dm_old[1,i,:]/5
        dm[1,i,:]+=pow(-1,i%2)*dm_old[1,i,:]/5

    print('\n--- The Mulliken population analysis for an initial guess manually modified to break spin up-down symmetry ---\n')
    mf.mulliken_pop(mol,dm)
    mf.mulliken_spin_pop(mol,dm)
    print('\n --- Electrons with spin up (alpha) and spin down (beta) have different distributions over orbitals (spin non-zero on some orbitals) ---\n')

    total_energy = mf.kernel(dm) * hartree_to_ev
    print(f'Calculation: {atom}, charge={charge}, spin={spin}, {basis}, {method.__name__}, totalE={total_energy}, converged={mf.converged}')

    print('\n--- The Mulliken population analysis for the converged density matrix ---\n')
    dm_new=mf.make_rdm1()
    mf.mulliken_pop(mol,dm_new)
    mf.mulliken_spin_pop(mol,dm_new)
    print('\n --- Electrons with spin up (alpha) and spin down (beta) have different distributions over orbitals (spin non-zero on some orbitals) ---\n')


    print('------------------------ CALCULATION WITH SPIN+ORBITAL SYMMETRY BREAKING ------------------------')
    print('For the case of N, chg=0, spn=1 we need to also break orbital symmetry (besides spin)...\n')
    mol = gto.M(atom=f'{atom} 0 0 0;', basis=basis, charge=charge, spin=spin)
    mf = method(mol)
    dm=scf.uhf.init_guess_by_atom(mol)
    dm_old=dm.copy()
    # Now we manually change the initial guess density matrix so that the spin-up density matrix, i.e. dm[0],
    # becomes different from the spin-down density matrix, i.e. dm[1].
    for i in range(dm_old.shape[1]):
        dm[0,i,:]-=pow(-1,i%2)*dm_old[1,i,:]/5/(1+i%3)
        dm[1,i,:]+=pow(-1,i%2)*dm_old[1,i,:]/5/(1+i%3)

    print('\n--- The Mulliken population analysis for an initial guess manually modified to break spin up-down symmetry as well as px,py,pz symetry ---\n')
    mf.mulliken_pop(mol,dm)
    mf.mulliken_spin_pop(mol,dm)
    print('\n --- Electrons with spin up (alpha) and spin down (beta) have different distributions over orbitals (spin non-zero on some orbitals) ---\n')

    total_energy = mf.kernel(dm) * hartree_to_ev
    print(f'Calculation: {atom}, charge={charge}, spin={spin}, {basis}, {method.__name__}, totalE={total_energy}, converged={mf.converged}')

    print('\n--- The Mulliken population analysis for the converged density matrix ---\n')
    dm_new=mf.make_rdm1()
    mf.mulliken_pop(mol,dm_new)
    mf.mulliken_spin_pop(mol,dm_new)
    print('\n --- Electrons with spin up (alpha) and spin down (beta) have different distributions over orbitals (spin non-zero on some orbitals) ---\n')


if __name__ == "__main__":
    main()
