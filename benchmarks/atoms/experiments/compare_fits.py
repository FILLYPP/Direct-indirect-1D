from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT.parent / "data" / "reference"
OUTPUT = ROOT.parent / "outputs" / "experiments" / Path(__file__).stem


from os import path, makedirs
from pandas import read_csv, DataFrame
from seaborn import scatterplot
from matplotlib.pyplot import subplots, tight_layout, savefig, close, legend
from scipy.optimize import curve_fit
from scipy.stats import chisquare
from numpy import exp, arange
import os



def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    # Checks if data folder exists else create it
    if not path.exists(str(OUTPUT / "data") + "/"):
        makedirs(str(OUTPUT / "data") + "/")
    # Checks if data folder exists else create it
    if not path.exists(str(OUTPUT / "figures") + "/"):
        makedirs(str(OUTPUT / "figures") + "/")

    # Criação do diretório para armazenar as saídas
    output_directory = str(OUTPUT / "data") + "/"
    figures_directory = str(OUTPUT / "figures") + "/"
    
    def func(x, a, b, c):
        return a * exp(-b * x) + c

    df = read_csv(REFERENCE / "raw_data.csv")
    atoms = sorted(list(set(df['atom'].tolist())))
    print(atoms)
    charge_states = [0, 1]
    basis_size = {'minao': 1, 'ccpvdz': 2, 'ccpvtz': 3, 'ccpvqz': 4, 'ccpv5z': 5}
    df['bsize'] = df['basis'].apply(lambda x: basis_size[x])

    # Defina as combinações específicas
    specific_pairs = [('N', 'UHF'), ('N', 'UKS_pbe0'), ('C', 'UHF'), ('B','UHF')]

    # Extrapolated total energies
    data = {'atom': [], 'charge': [], 'spin': [], 'totalE_cbs': [], 'totalE_largeb': [], 'fit_chisq': [],
            'fit_pvalue': [], 'method': []}

    for atom, method in specific_pairs:
        for charge in sorted(set(df[(df.atom == atom)]['charge'])):
            for spin in list(set(df[(df.atom == atom) & (df.charge == charge)]['spin'])):
                print(f'atom={atom}; charge={charge}; spin={spin}; method={method};')
                df_tmp = df[(df.atom == atom) & (df.charge == charge) & (df.spin == spin) & (df.method == method)].copy()
                xdata = df_tmp['bsize'].to_numpy()
                ydata = df_tmp['totalE'].to_numpy()

                # If less than 4 data points does not attempt fit, just plots the points
                if len(xdata) < 4:
                    fig, ax = subplots(1, 1)
                    scatterplot(data=df_tmp, x='bsize', y='totalE', hue='charge', ax=ax)  # DFT data points
                    tight_layout()
                    savefig(f'{figures_directory}/En-vs-basis_fit_{atom}_chg{charge}_sp{spin}_{method}.png')
                    close()
                    continue

                try:
                    # Curve fit with initial parameter values set for better convergence
                    popt, pcov = curve_fit(func, xdata, ydata, p0=[(ydata[0]-ydata[-1])*exp(1), 1, ydata[-1]],
                                           **{'maxfev': 2500})
                    chisq, pvalue = chisquare(ydata, func(xdata, *popt))

                    # Attempts fit without the minao basis (if there are 4 data points remaining)
                    #if ( (xdata[0] == 1) & (len(xdata) > 3) & (abs(chisq) > 1e-6)):
                    #print('  Fitting without minao data point...')
                    popt_b, pcov_b = curve_fit(func, xdata[1:], ydata[1:], p0=[(ydata[1]-ydata[-1])*exp(2), 1, ydata[-1]], **{'maxfev': 2500})
                    chisq_b, pvalue_b = chisquare(ydata[1:], func(xdata[1:], *popt))

                    new_xdata = arange(0.5, 5.5, 0.1)
                    fig, ax = subplots(2, 1)
                    for j in range(2):
                        scatterplot(data=df_tmp, x='bsize', y='totalE', hue='charge', ax=ax[j])  # DFT data points
                        # Fit
                        ax[j].plot(new_xdata, func(new_xdata, *popt), color='gray', label='fit all basis')
                        ax[j].plot(new_xdata, func(new_xdata, *popt_b), color='darkgray', label='fit no minao')
                        # Line indicating Etot at the Complete Basis Set limit (i.e. parameter c of func)
                        ax[j].plot([0.5, 5.5], [popt[2]]*2, '--', color='gray')
                        ax[j].plot([0.5, 5.5], [popt_b[2]]*2, '--', color='darkgray')
                    # Zoomed around the SCF points
                    scfEns=sorted(df_tmp['totalE'].tolist())
                    deltaE=(scfEns[-1]-scfEns[0])*1.4
                    ax[0].set_ylim([scfEns[0]-deltaE*0.2,scfEns[-1]+deltaE*0.2])
                    ax[0].annotate('ZOOM IN',xy=(10, 10), xycoords='axes points', size=14, bbox=dict(boxstyle="round", fc="0.9"))
                    ax[0].legend()

                    if abs(chisq_b) < abs(chisq):
                        print(f'  Using this fit (chisq_old={chisq}; chisq_new={chisq_b})...')
                        chisq = chisq_b
                        pvalue = pvalue_b
                        popt = popt_b
                        pcov = pcov_b
                        ax[1].annotate(r'Chose fit WITHOUT minao',xy=(0.3, 0.8), xycoords='axes fraction', size=12)
                    else:
                        ax[1].annotate(r'Chose fit WITH minao',xy=(0.3, 0.8), xycoords='axes fraction', size=12)
                    
                    
                    tight_layout()
                    savefig(f'{figures_directory}/En-vs-basis_fit_{atom}_chg{charge}_sp{spin}_{method}.png')
                    close()

                    data['atom'].append(atom)
                    data['charge'].append(charge)
                    data['spin'].append(spin)
                    data['totalE_cbs'].append(popt[2])  # In eV
                    data['totalE_largeb'].append(ydata[-1])  # Total energy of the largest basis set
                    data['fit_chisq'].append(chisq)
                    data['fit_pvalue'].append(pvalue)
                    data['method'].append(method)

                except Exception as e:
                    print(f"Error fitting data for atom={atom}, charge={charge}, spin={spin}, method={method}: {e}")

    # Crie um DataFrame com os dados ajustados
    df_fits = DataFrame(data).round({'totalE_cbs': 3, 'totalE_largeb': 3, 'fit_chisq': 10, 'fit_pvalue': 3})
    print(df_fits)
    df_fits.to_csv(f'{output_directory}/fits_data.csv',index=False)


if __name__ == "__main__":
    main()
