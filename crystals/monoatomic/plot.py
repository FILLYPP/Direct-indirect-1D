from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference"
OUTPUT = ROOT / "outputs"


from sys import argv
from pandas import read_csv
import matplotlib.pyplot as plt
from seaborn import lineplot

# Constants
au2ev = 27.21139 # Conversion from a.u. to eV


def plot_convergence(datafile):
    '''Plots the total energy against ke_cutoff for several combinations of parameters. Can be modified to plot other variables.

    Args:
      datafile (str): CSV with total energy (and convergence) from DFT calculations.
    Returns:
    '''
    df0 = read_csv(datafile)
    df = df0[ df0.converged ]
    print(df)

    fig, ax = plt.subplots(len(list(set(df['Lperp'].tolist()))),len(list(set(df['nk'].tolist()))),sharex=True)
    for i,k in enumerate(list(set(df['nk'].tolist()))):
        for j,Lp in enumerate(list(set(df['Lperp'].tolist()))):
            lineplot(data=df[ (df.nk==k) & (df.Lperp==Lp) ],x='ke_cutoff',y='total_en',hue='rcut',ax=ax[j,i])
    plt.tight_layout()
    (OUTPUT / "figures" / "convergence").mkdir(parents=True, exist_ok=True) # Creates convergence plots folder if absent
    plt.savefig(OUTPUT / "figures" / "convergence" / (Path(datafile).stem + ".png"))

    

def plot_bands(bandsfile,emin=-2.5,emax=2.5,):
    '''Plots the bandstructure using a bandsfile.

    Args:
      bandsfile (str): CSV with kpts vs. energy bands from DFT calculations.
      emin (float): lower energy bound of the bandstructure plot.
      emax (float): upper energy bound of the bandstructure plot.
    Returns:
    '''
    from pandas import set_option
    set_option("display.max_rows", None)
    df = read_csv(bandsfile,index_col=0).sort_values(by=['kpt','En'])
    #nkpts = len(list(set(df['kpt'].tolist())))
    nbands = len(df[ df.kpt==df['kpt'].tolist()[0] ])
    df['band_idx'] = df.index%nbands
    
    plt.figure(figsize=(5, 6))
    g = lineplot(data=df,x='kpt',y='En',hue='band_idx')
    plt.ylim([emin,emax])
    plt.xlabel('k ($L_x^{-1}$)')
    plt.ylabel('Energy (a.u.)')

    bands_folder=Path(bandsfile).parent.name
    (OUTPUT / "figures" / bands_folder).mkdir(parents=True, exist_ok=True) # Creates bandstructures plots folder if absent
    plt.savefig(OUTPUT / "figures" / bands_folder / (Path(bandsfile).stem + ".png"))




    
if __name__ == "__main__":
    # Check if arguments provided
    if len(argv)<3:
        print('Error! Bad usage. Use as:\n  python plot.py [mode] [input file]')
        exit()
        
    if argv[1]=='convergence':
        plot_convergence(argv[2])
    elif argv[1]=='bands':
        plot_bands(bandsfile=argv[2])
    else:
        print("Error. Unknown [mode]. Recognized modes are:\n  convergence -- use as 'python plot.py convergence [_path_to_csv_file_with_convergence_data_]'.\n  bands       -- use as 'python plot.py bandstructure [_path_to_csv_file_with_bandstructure_data_]'.") 
        exit()
