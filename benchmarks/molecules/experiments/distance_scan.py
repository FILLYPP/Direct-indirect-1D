from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT.parent / "data" / "reference"
OUTPUT = ROOT.parent / "outputs" / "experiments" / Path(__file__).stem


from pyscf import gto, dft
import csv



def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    kB = 1.380649e-23
    eV2J = 1.602e-19
    T = 300
    Ha2eV = 27.2114

    print(f'E(T=300)={kB*T/eV2J/10000}eV')

    # Lista de átomos a serem considerados
    atoms = {'H': 1, 'He': 2, 'Li': 3,  'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8, 'F': 9, 'Ne': 10}

    # Criação do arquivo CSV
    csv_file = open(OUTPUT / "data" / "energies.csv", 'w', newline='')
    csv_writer = csv.writer(csv_file)
    csv_writer.writerow(['Atom', 'Other Atom', 'Distance', 'Total Energy'])

    for atom in atoms.keys():
        print(f'--> {atom}')
        # Energia do átomo isolado
        sp = atoms[atom] % 2
        mol = gto.M(atom=f'{atom} 0 0 0', basis='ccpvdz', spin=sp)
        rks = dft.RKS(mol)
        rks.xc = 'b3lyp'
        rks.verbose = 0
        total_energy_atom = rks.kernel()
        csv_writer.writerow([atom, 'None', 'N/A', total_energy_atom])

        # Combinações moleculares com outros átomos
        other_atoms = [a for a in atoms if a != atom]
        for other_atom in other_atoms:
            print(f'----> {other_atom}')
            sp = (atoms[atom] + atoms[other_atom]) % 2
            for dist in [1.0, 1.1, 1.2, 1.3, 1.4, 1.6, 1.8]:
                mol = gto.M(atom=f'{atom} 0 0 0; {other_atom} 0 0 {dist}', basis='ccpvdz', spin=sp)
                rks = dft.RKS(mol)
                rks.xc = 'b3lyp'
                rks.verbose = 0
                total_energy_molecule = rks.kernel()
                csv_writer.writerow([atom, other_atom, dist, total_energy_molecule])

    # Fechar o arquivo CSV
    csv_file.close()


if __name__ == "__main__":
    main()
