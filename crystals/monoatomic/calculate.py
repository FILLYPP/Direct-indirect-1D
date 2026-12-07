from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference"
OUTPUT = ROOT / "outputs"


from os.path import isfile
from numpy import array, zeros, arange, pi, concatenate
from pyscf.pbc import gto, dft, df
import pyscf.pbc.scf as pscf
from pyscf import scf
from pandas import DataFrame, read_csv
from itertools import product
from csv import writer


# Bohr radius
r_Bohr = 0.529177210544


def print_mulliken(envs):
    '''Does mulliken analysis.'''
    envs['mf'].mulliken_meta(envs['mol'],envs['dm'])  

  
  
def system_setup(species, Lx, Lperp, totcharge, totspin, basis, exp_to_discard=0.1, pseudo=None, ecp=None, ke_cutoff=220, rcut=30.0):
    '''Sets up the periodic system: 1D chain along the x direction with (periodic) vacuum along the perpendicular direction (y and z).
       We use FFTDF density fitting method to approximate the ERIs (acelerating the calculation).
    
    Args:
      species (str): chemical symbol of atom in unit cell.
      Lx (float): unit cell dimension along the x-direction (chain direction).
      Lperp (float): unit cell dimension along the yz-directions (perpendicular to chain direction).
      totcharge (int): total charge in the chain.
      totspin (int): total spin in the chain.
      basis (str): defines the basis set.
      exp_to_discard (float): gaussians with exponents smaller than these are removed from basis set.
      pseudo (str): defines the pseudopotential.
      ecp (str): defines effective core potential.
      ke_cutoff (float): kinetic energy cutoff for the plane waves in the FFTDF (controls accuracy of FFTDF). 
      rcut (float): cutoff radius (in Bohr) of the lattice summation (in integral evaluations).
    Returns:
      cell: Cell object.
    '''

    # Cell object properties definition
    cell = gto.Cell() # Initialization of Cell() object
    cell.atom = unit_cell = "%s 0 0 0"%species # Atomic positions (trivial in the A chain case)
    cell.unit = 'A'
    cell.basis = basis
    if pseudo is not None:
        cell.pseudo = pseudo
    if ecp is not None:
        cell.ecp = ecp
    cell.a = [[Lx, 0.0, 0.0], [0, Lperp, 0.0], [0.0, 0.0, Lperp]] # Lattice vectors
    cell.charge = totcharge
    cell.spin = totspin
    cell.exp_to_discard = exp_to_discard # Cuts diffuse gaussians
    cell.precision = 1e-12
    cell.rcut = rcut
    cell.ke_cutoff = ke_cutoff
    cell.verbose = 4

    # Construction of Cell object
    cell.build()

    # Checks
    print('\n -------')
    print('Lattice vectors:', cell.a)
    print('AO labels:', cell.ao_labels())
    print('Number of AOs:', cell.nao_nr())
    print('Number of electrons:', cell.nelec,sum(cell.nelec))
    print(' -------\n')

    return cell
  

  
def run_scf(cell, nk=1):
    '''Runs DFT calculation (restricted Kohn-Sham DFT).
    
    Args:
      cell (Cell): pySCF's Cell object. 
      nk (int): number of k-points (in the SCF calculation) along the chain direction.
    Returns:
      kmf (MF): pySCF's mean field object.
    '''

    # k-point mesh set up
    nks = [nk,1,1]
    kpts = cell.make_kpts(nks)
    print('K-point mesh:\n', kpts, '\n')

    # SCF calculation set up
    kmf = dft.KRKS(cell,kpts)
    kmf.grids = dft.gen_grid.BeckeGrids(cell)
    kmf.xc = 'pbe,pbe' # Exchange-correlation functional
    kmf = scf.addons.remove_linear_dep_(kmf) # Removes linear dependencies to avoid numerical instabilities
    kmf.direct_scf_tol = 1e-09
    kmf.conv_tol = 1e-07
    kmf.max_cycle = 100
    kmf = pscf.addons.smearing_(kmf, sigma=0.01, method='gauss')
    
    # Setting checkfile and initial state
    (OUTPUT / "chkfiles").mkdir(parents=True, exist_ok=True) # Creates chkfiles folder if absent
    #_P{cell.pseudo}-{cell.ecp}
    chkfile=f"{OUTPUT}/chkfiles/chkfile_{cell.atom.split()[0]}_Lx{cell.a[0][0]:.2f}_Lp{cell.a[1][1]:.2f}_Q{cell.charge}_S{cell.spin}_{cell.basis}_ke{cell.ke_cutoff}_rc{cell.rcut}.chk"
    if isfile(chkfile):
        dm_kpts = pscf.khf.init_guess_by_chkfile(cell, chkfile, kpts=kpts)
    else:
        kmf.chkfile=chkfile # Check file only if one doesn't exist
        dm=kmf.get_init_guess()
        dm_kpts=array(dm)
    #kmf.callback=print_mulliken # Prints mulliken analysis at each scf step

    # Runs SCF
    edft=kmf.kernel(dm_kpts)
    kmf.mulliken_meta()
    print("DFT total energy (per unit cell) = %.17g"%edft)

    return kmf
    


def bandstructure(cell, kmf, nkb=1):
    '''Computes the bandstructure (following the SCF calculation) from the get_bands() method.
    
    Args:
      cell (Cell): PySCF's Cell object.
      kmf (MF): PySCF's mean-field object.
      nkb (int): number of k-points along the k-path.
    Returns:
    '''    
    # Defines the k-path
    band_kpts=arange(0,2*pi,2*pi/nkb)*r_Bohr/cell.a[0][0]
    band_kpts=concatenate([band_kpts,zeros(2*nkb)]).reshape(-1,nkb).T
    special_kpoints={-round(pi*r_Bohr,5):'X',0:r'$\Gamma$',round(pi*r_Bohr,5):'X'}

    # Retrieves bands along k-path
    e_kn = kmf.get_bands(band_kpts)[0] # Grabs KS eigenvalues in list of arrays: nkb+1 arrays each with cell.nao_nr() KS eigenvalues.
    
    # Valence band maximum
    ens=concatenate(e_kn, axis=0)
    ens.sort()
    vbmax=ens[((nkb)*sum(cell.nelec))//2-1]
    # Shift energy bands
    e_kn = [en - vbmax for en in e_kn]
    #print('KS eigenvalues at X point:',e_kn[0])

    # Dictionary with bands
    data={'kpt':[],'k_label':[],'En':[]}
    for i,ens_kpt in enumerate(e_kn):
        for e in ens_kpt:
            data['kpt'].append(round(band_kpts[i,0],5))
            if round(band_kpts[i,0],5) in special_kpoints.keys():
                data['k_label'].append(special_kpoints[round(band_kpts[i,0],5)])
            else:
                data['k_label'].append('')
            data['En'].append(e)
    
    # Store bands in CSV file
    df = DataFrame(data)
    (OUTPUT / "bands").mkdir(parents=True, exist_ok=True) # Creates bandstructures folder if absent
    bandsfile=f"{OUTPUT}/bands/{cell.atom.split()[0]}_Lx{cell.a[0][0]:.2f}_Lp{cell.a[1][1]:.2f}_Q{cell.charge}_S{cell.spin}_{cell.basis}_nk{len(kmf.kpts)}_ke{cell.ke_cutoff}_rc{cell.rcut}_nkb{nkb}.csv"
    df.to_csv(bandsfile)


    

def bandstructure2(cell, kmf):
    '''Computes the bandstructure (following the SCF calculation) from the mo_energy attribute.
    
    Args:
      cell (Cell): PySCF's Cell object.
      kmf (MF): PySCF's mean-field object.
    Returns:
    '''
    # Defines the k-path
    band_kpts = kmf.kpts
    special_kpoints={-round(pi,5):'X',0:r'$\Gamma$',round(pi,5):'X'}

    # Retrieves bands along k-path
    e_kn = kmf.mo_energy # Notice that the k-points given to the SCK, nk, will be the ones for which we will get the KS energy levels
    
    # Valence band maximum
    ens=concatenate(e_kn, axis=0)
    ens.sort()
    vbmax=ens[((band_kpts.shape[0])*sum(cell.nelec))//2-1]
    # Shift energy bands
    e_kn = [en - vbmax for en in e_kn]
    #print('KS eigenvalues at X point:',e_kn[0])

    # Dictionary with bands
    data={'kpt':[],'k_label':[],'En':[]}
    for i,ens_kpt in enumerate(e_kn):
        for e in ens_kpt:
            data['kpt'].append(round(band_kpts[i,0],5))
            if round(band_kpts[i,0],5) in special_kpoints.keys():
                data['k_label'].append(special_kpoints[round(band_kpts[i,0],5)])
            else:
                data['k_label'].append('')
            data['En'].append(e)

    # Store bands in CSV file
    df = DataFrame(data)
    (OUTPUT / "bands2").mkdir(parents=True, exist_ok=True) # Creates bandstructures folder if absent
    bandsfile=f"{OUTPUT}/bands2/{cell.atom.split()[0]}_Lx{cell.a[0][0]:.2f}_Lp{cell.a[1][1]:.2f}_Q{cell.charge}_S{cell.spin}_{cell.basis}_nk{len(kmf.kpts)}_ke{cell.ke_cutoff}_rc{cell.rcut}.csv"
    df.to_csv(bandsfile)

    

def single_dft_calc(params,nk_bands):
    '''Does a single DFT calculation, followed by computing the bandstructure.
    Args:
      params (dict): dictionary with dft parameters for the calculation.
      nk_bands (int): number of k-points in the bandstructure path.
    Returns:
    '''
    # Sets up the system
    cell = system_setup(species=params['species'], Lx=params['Lx'], Lperp=params['Lperp'], totcharge=params['charge'], totspin=params['spin'], basis=params['basis'], exp_to_discard=0.1, pseudo=params['scf_pseudo'], ecp=params['scf_ecp'], ke_cutoff=params['ke_cutoff'], rcut=params['rcut'])
    # Runs the DFT scf
    kmf = run_scf(cell, nk=params['nk'])
    # Computes bandstructure from kmf.get_bands()
    bandstructure(cell, kmf, nkb=nk_bands)
    # Computes bandstructure from kmf.mo_energy
    bandstructure2(cell, kmf)
    

def avoid_duplicates(outfile, calculations):
    '''Avoids duplicate calculations. Checks on the set of user-defined calculations, preserving only the ones that are not yet on the
       output CSV file.
    Args:
      outfile (str): path to output file that stores the convergence data for the system in questions.
      calculations (iter): itertools sequence of calculations too be done; list defined by the user.
    Returns:
      new_calculations (list): list of calculations that are new (with respect to what is in outfile), and thus will be done.
    '''
    df=read_csv(outfile)
    # If data file is empty (only has header line) return original list of calculations
    if df.empty:
        new_calculations = calculations
    else:
        # If the data file is not empty trim the list of calculations
        new_calculations = []
        for calc in calculations:
            if df[ (df.Lperp==calc[0]) & (df.ke_cutoff==calc[1]) & (df.rcut==calc[2]) & (df.basis==calc[3]) & (df.nk==calc[4]) ].empty:
                new_calculations.append(calc)
        print("Trimmed list of calculations to be done:")
        for calc in new_calculations:
            print(f"Lperp={calc[0]}; ke_cutoff={calc[1]}; rcut={calc[2]}; basis={calc[3]}; nkpts={calc[4]};")
    return new_calculations



def convergence(Lperp,ke_cutoff,rcut,basis,nk,args):
    '''Runs DFT calculations with different parameters to estimate parameters convergence.

    Args:
      Lpfactor (list): list (of floats) of perpendicular distances.
      ke_cutoff (list): list (of floats) of ke_cutoff values.
      rcut (list): list (of floats) of rcut values.
      basis (list): list (of str) of basis sets.
      nk (list): list (of int) of number of k-points along the x direction.
      args (dict): dictionary with immutable parameters for the DFT calculations.
    Returns:
    '''
    # Data dictionary
    #data={'Lperp':[], 'ke_cutoff':[], 'rcut':[], 'basis':[], 'nk':[], 'total_en':[], 'converged':[]}
    data_keys=('Lperp', 'ke_cutoff', 'rcut', 'basis', 'nk', 'total_en', 'converged')

    # Calculations to be done (according to user definitions
    calculations=product(Lperp,ke_cutoff,rcut,basis,nk)

    # Prepares data folder and file
    (OUTPUT / "convergence").mkdir(parents=True, exist_ok=True) # Creates convergence folder if absent
    outfile = f"{OUTPUT}/convergence/{args['species']}_Lx{args['Lx']:.2f}_Q{args['charge']}_S{args['spin']}_psd-{str(args['scf_pseudo'])}_ecp-{str(args['scf_ecp'])}.csv"
    # Opens file in the 'append' mode and initializes writer
    conv_file=open(f"{OUTPUT}/convergence/{args['species']}_Lx{args['Lx']:.2f}_Q{args['charge']}_S{args['spin']}_psd-{str(args['scf_pseudo'])}_ecp-{str(args['scf_ecp'])}.csv", 'a', newline='')
    csv_writer = writer(conv_file, delimiter=',')
    
    # Trimming calculations that will be done (only keeps new calculations) 
    if ( (Path(outfile).is_file()) and (Path(outfile).stat().st_size>0) ): # Only runs avoid_duplicates if file exists and is not empty
        calculations=avoid_duplicates(outfile,calculations)
    else:
        csv_writer = writer(conv_file, delimiter=',')
        csv_writer.writerow(data_keys) # Writes first line
        conv_file.flush() # Forces the actual writing to the file

    # Run calculations
    for params in calculations:
        # Sets up the system
        cell = system_setup(species=args['species'], Lx=args['Lx'], totcharge=args['charge'], totspin=args['spin'], pseudo=args['scf_pseudo'], ecp=args['scf_ecp'], Lperp=params[0], ke_cutoff=params[1], rcut=params[2], basis=params[3])
        # Runs the DFT scf
        kmf = run_scf(cell, nk=params[4])

        # Data storing
        #data['Lperp'].append(params[0])
        #data['ke_cutoff'].append(params[1])
        #data['rcut'].append(params[2])
        #data['basis'].append(params[3])
        #data['nk'].append(params[4])
        #data['total_en'].append(kmf.e_tot)
        #data['converged'].append(kmf.converged)
        
        # Saves data to conv_file        
        csv_writer.writerow([params[0], params[1], params[2], params[3], params[4], kmf.e_tot, kmf.converged])
        conv_file.flush() # Forces the actual writing to the file
        
    #df = DataFrame(data)
    #convfile=f"{OUTPUT}/convergence/{cell.atom.split()[0]}_Lx{cell.a[0][0]:.2f}_Q{cell.charge}_S{cell.spin}_psd-{str(cell.pseudo)}_ecp-{str(cell.ecp)}.csv"
    #df.to_csv(convfile)

    # Closes output file
    conv_file.close()
    
    
     
if __name__ == "__main__":    
    # Convergence calculations
    #dft_args={'species':'C', 'Lx':1.0, 'charge':0, 'spin':0, 'scf_pseudo':'gth-pbe', 'scf_ecp':None}
    #convergence(Lperp=[5.0,5.5,6.0],ke_cutoff=[200,210,220],rcut=[29,30,31],basis=['minao','cc-pvdz','cc-pvtz'],nk=[3,4,5],args=dft_args)
    #convergence(Lperp=[5.0,5.5,6.0],ke_cutoff=[200,210,220,230],rcut=[29,30,31,32],basis=['minao','cc-pvdz','cc-pvtz','cc-pvqz','cc-pv5z'],nk=[3,4,5,6],args=dft_args)

    optimal_params={'Lperp':5.5,'ke_cutoff':180,'rcut':29,'basis':'cc-pv5z','nk':31}
    dft_args={'species':'C', 'Lx':1.0, 'charge':0, 'spin':0, 'scf_pseudo':'gth-pbe', 'scf_ecp':None}
    params={**optimal_params, **dft_args} # Merges dictionaries
    nk_bands=101
    for lx in arange(2.6,3.01,0.1):
        params['Lx']=lx # Updates the interatomic distance
        # Single DFT calculation
        single_dft_calc(params,nk_bands)
        

