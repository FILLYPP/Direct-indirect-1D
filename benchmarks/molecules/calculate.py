from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference"
OUTPUT = ROOT / "outputs"


from pyscf import gto, dft
import pandas as pd

# Lista de átomos a serem considerados


def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    atoms = {'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10}

    # Bases a serem consideradas (cluster)
    bases_cluster = ['minao','cc-pvdz','cc-pqdz','cc-pqtz','cc-pq5z']

    # Criação do DataFrame
    data_cluster = {'atom': [], 'other_atom': [], 'distance': [], 'charge':[], 'spin':[], 'method':[], 'basis': [], 'totalE': []}

    charge=0
    method='b3lyp'

    for basis in bases_cluster:
        for atom in atoms.keys():
            print(f'--> {atom} ({basis})')
            # Energia do átomo isolado
            sp = atoms[atom] % 2 # Escolhe o estado de spin menor!? Não é necessariamente o mais favorável energeticamente! 
            mol = gto.M(atom=f'{atom} 0 0 0', basis=basis, spin=sp, charge=charge)
            rks = dft.RKS(mol)
            rks.xc = method # Escolhe o método RKS_b3lyp
            rks.verbose = 0
            total_energy_atom = rks.kernel()
            data_cluster['atom'].append(atom)
            data_cluster['other_atom'].append('None')
            data_cluster['distance'].append('N/A')
            data_cluster['charge'].append(charge)
            data_cluster['spin'].append(sp)
            data_cluster['method'].append('RKS_'+method)
            data_cluster['basis'].append(basis)
            data_cluster['totalE'].append(total_energy_atom)

            # Combinações moleculares com outros átomos
            other_atoms = [a for a in atoms if a != atom]
            for other_atom in other_atoms:
                print(f'----> {other_atom}')
                sp = (atoms[atom] + atoms[other_atom]) % 2 # Escolhe o estado de spin menor!? Não é necessariamente o mais favorável energeticamente!  
                for dist in [0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0]:
                    mol = gto.M(atom=f'{atom} 0 0 0; {other_atom} 0 0 {dist}', basis=basis, spin=sp, charge=charge)
                    rks = dft.RKS(mol)
                    rks.xc = 'b3lyp' # Escolhe o método RKS_b3lyp
                    rks.verbose = 0
                    total_energy_molecule = rks.kernel()
                    data_cluster['atom'].append(atom)
                    data_cluster['other_atom'].append(other_atom)
                    data_cluster['distance'].append(dist)
                    data_cluster['charge'].append(charge)
                    data_cluster['spin'].append(sp)
                    data_cluster['method'].append('RKS_'+method)
                    data_cluster['basis'].append(basis)
                    data_cluster['totalE'].append(total_energy_molecule)

    # Criar DataFrame e escrever para CSV
    df_cluster = pd.DataFrame(data_cluster)
    df_cluster.to_csv(OUTPUT / "data" / "raw_data.csv", index=False)


if __name__ == "__main__":
    main()
