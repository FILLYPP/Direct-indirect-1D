from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT.parent / "data" / "reference"
OUTPUT = ROOT.parent / "outputs" / "experiments" / Path(__file__).stem


from pyscf import gto, dft



def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    kB=1.380649#x10^-23
    eV2J=1.602#x10-19
    T=300#K
    Ha2eV=27.2114

    print(f'E(T=300)={kB*T/eV2J/10000}eV')



    mol = gto.M(atom = 'C 0 0 0', basis = 'ccpvdz', charge = 0, spin = 0) # Sets up the system (a single Carbon atom at position x=0,y=0,z=0)
    rks = dft.RKS(mol) # Initializes an instance of the restricted Kohn-Sham method for the above system
    rks.xc = 'b3lyp' # Chooses the exchange-correlation functional
    rks.verbose=0 # Sets the level of output to 4 (the larger the verbose, the more information is printed to the command line)
    total_energy_1 = rks.kernel() # Solves the quantum problem (iteratively) finding the ground state energy of the system

    print('\nThe RKS ground state total energy (in Hartrees) of an isolated Carbon atom is',total_energy_1)


    for dist in [1.0,1.1,1.2,1.3,1.4,1.6,1.8]:
        mol = gto.M(atom = f'C 0 0 0; O 0 0 {dist}', basis = 'ccpvdz', charge = 0, spin = 0) # Sets up the system (a single Carbon atom at position x=0,y=0,z=0)
        rks = dft.RKS(mol) # Initializes an instance of the restricted Kohn-Sham method for the above system
        rks.xc = 'b3lyp' # Chooses the exchange-correlation functional
        rks.verbose=0 # Sets the level of output to 4 (the larger the verbose, the more information is printed to the command line)
        total_energy_1 = rks.kernel() # Solves the quantum problem (iteratively) finding the ground state energy of the system
        print(f'The RKS ground state total energy (in Hartrees) of an isolated CO(d={dist}) molecule is',total_energy_1)


if __name__ == "__main__":
    main()
