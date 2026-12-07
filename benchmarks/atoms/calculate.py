from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference"
OUTPUT = ROOT / "outputs"

def input_csv(name):
    generated = OUTPUT / "data" / name
    return generated if generated.is_file() else REFERENCE / name


from os import path, makedirs
from pyscf import gto, scf, dft
from numpy import arange
from pandas import DataFrame, read_csv, concat



def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    hartree_to_ev = 27.2114  # Hartree to electronvolt convertion

    # Basis sets
    basis_sets = ['minao','ccpvdz','ccpvtz','ccpvqz','ccpv5z']
    # Methods
    methods = ['RHF','UHF','RKS_b3lyp','RKS_pbe','UKS_b3lyp','UKS_pbe','RKS_pbe0','UKS_pbe0']
    # Atomic number dictionary
    atomic_numbers = {'Li': 3, 'Be':4, 'B':5, 'C':6, 'N':7, 'O':8, 'F':9, 'Ne':10}
    # Total energies dictionary
    data = {'atom':[],'charge':[],'spin':[],'basis':[],'totalE':[],'method':[]}
    # Initial guess for the electrons distribution on the atomic orbitals
    restricted_init_guess = scf.hf.init_guess_by_atom
    unrestricted_init_guess = scf.uhf.init_guess_by_atom

    for atom in atomic_numbers.keys():
        for charge in [0,1]:
            spins = arange(atomic_numbers[atom]-charge,-1,-2) # Lists all possible spin states for that charge state
            for spin in spins:
                charge = charge
                spin = spin

                for basis in basis_sets:
                    for method in methods:
                        mol = gto.M(atom=f'{atom} 0 0 0;', basis=basis, charge=charge, spin=spin)
                        method = method.split('_')
                        if len(method)==1: # Hartree-Fock
                            if method[0]=='RHF':
                                mf = scf.RHF(mol)
                                dm = restricted_init_guess(mol) # Density matrix from atomic initial guess
                            elif method[0]=='UHF':
                                mf = scf.UHF(mol)
                                dm = unrestricted_init_guess(mol) # Density matrix from atomic initial guess
                                # Explicit breaking of spin-up symmetry and orbital symmetry of init_guess density matrix
                                dm_old = dm.copy()
                                for i in range(dm_old.shape[1]):
                                    dm[0,i,:]-=pow(-1,i%2)*dm_old[1,i,:]/5/(1+i%3) # Number 3 for breaking between the px,py,pz
                                    dm[1,i,:]+=pow(-1,i%2)*dm_old[1,i,:]/5/(1+i%3)
                            else:
                                print(f"Error: Method '{method[0]}' not recognized.")
                                exit()
                        elif len(method)==2:
                            if method[0]=='RKS':
                                mf = dft.RKS(mol)
                                dm = restricted_init_guess(mol) # Density matrix from atomic initial guess
                            elif method[0]=='UKS':
                                mf = dft.UKS(mol)
                                dm = unrestricted_init_guess(mol) # Density matrix from atomic initial guess
                                # Explicit breaking of spin-up symmetry and orbital symmetry of init_guess density matrix
                                dm_old = dm.copy()
                                for i in range(dm_old.shape[1]):
                                    dm[0,i,:]-=pow(-1,i%2)*dm_old[1,i,:]/5/(1+i%3) # Number 3 for breaking between the px,py,pz
                                    dm[1,i,:]+=pow(-1,i%2)*dm_old[1,i,:]/5/(1+i%3)
                            else:
                                print(f"Error: Method '{method[0]}' not recognized.")
                                exit()
                            #  Functional
                            mf.xc = method[1]
                        else:
                            print(f"Error: Method '{'_'.join(method)}' not recognized.")
                            exit()
                        mf.verbose = 0
                        mf.max_cycle = 150
                        total_energy = mf.kernel(dm) * hartree_to_ev
                        print(f'Calculation: {atom}, charge={charge}, spin={spin}, {basis}, {"_".join(method)}, totalE={total_energy}, converged={mf.converged}')
                        if mf.converged:
                            data['atom'].append(atom)
                            data['charge'].append(charge)
                            data['spin'].append(spin)
                            data['basis'].append(basis)
                            data['totalE'].append(total_energy)
                            data['method'].append('_'.join(method))
                        # In case convergence was not achieved, try Newton's method (slower but more robust)
                        else:
                            mf = mf.newton()
                            total_energy = mf.kernel() * hartree_to_ev
                            print(f'Calculation: {atom}, charge={charge}, spin={spin}, {basis}, {"_".join(method)}, totalE={total_energy}, converged={mf.converged}')
                            if mf.converged:
                                data['atom'].append(atom)
                                data['charge'].append(charge)
                                data['spin'].append(spin)
                                data['basis'].append(basis)
                                data['totalE'].append(total_energy)
                                data['method'].append('_'.join(method))

    # Checks if data folder exists else create it
    

    df_new = DataFrame(data)
    print(df_new)

    if input_csv("raw_data.csv").is_file():
        # Loads the raw data file with data previously generated
        df_old = read_csv(input_csv("raw_data.csv"))
        # Merges both the old and new data, dropping duplicates (with same values in all the columns except total energy)
        # and keeping the last (i.e. the instance in the df_new) pieces of data generated
        df = concat([df_old,df_new]).drop_duplicates(['atom','charge','spin','basis','method'],keep='last').reset_index(drop=True)
    else:
        df = df_new

    # Rounds numbers so that they have no more that 3 decimal places (1 meV)
    df = df.round(decimals=3)
    # Saves data to csv file
    df.to_csv(OUTPUT / "data" / "raw_data.csv",index=False)


if __name__ == "__main__":
    main()
