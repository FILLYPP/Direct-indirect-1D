from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference"
OUTPUT = ROOT / "outputs"

def input_csv(name):
    generated = OUTPUT / "data" / name
    return generated if generated.is_file() else REFERENCE / name


from pandas import read_csv, DataFrame
from seaborn import scatterplot
from matplotlib.pyplot import subplots, tight_layout, savefig, show, close
from scipy.optimize import curve_fit
from scipy.stats import chisquare
from numpy import exp, arange

def func(x,a,b,c):
    return a*exp(-b*x) + c



def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    df = read_csv(input_csv("raw_data.csv"))
    atoms=sorted(list(set(df['atom'].tolist())))
    print(atoms)
    charge_states=[0,1]
    basis_size={'minao':1,'ccpvdz':2,'ccpvtz':3,'ccpvqz':4,'ccpv5z':5}
    df['bsize'] = df['basis'].apply(lambda x: basis_size[x])
    #df['totalE'] = df['totalE'].apply(lambda x: -x)

    # Extrapolated total energies
    data = {'atom':[],'charge':[],'spin':[],'totalE_cbs':[],'totalE_largeb':[],'fit_chisq':[],'fit_pvalue':[],'method':[]}

    for atom in atoms:
        for charge in charge_states:
            for spin in list(set(df[ (df.atom==atom) & (df.charge==charge) ]['spin'])):
                for method in list(set(df[ (df.atom==atom) & (df.charge==charge) & (df.spin==spin) ]['method'].tolist())):
                    print(f'atom={atom}; charge={charge}; spin={spin}; method={method};')
                    df_tmp=df[ (df.atom==atom) & (df.charge==charge) & (df.spin==spin) & (df.method==method) ].copy() # & (df.basis!='minao')
                    xdata=df_tmp['bsize'].to_numpy()
                    ydata=df_tmp['totalE'].to_numpy()

                    # If less than 4 data points does not attempt fit, just plots the points
                    if len(xdata)<4:
                        fig, ax = subplots(1,1)
                        scatterplot(data=df_tmp,x='bsize',y='totalE',hue='charge',ax=ax) # DFT data points
                        tight_layout()
                        savefig(f'{OUTPUT}/figures/En-vs-basis_fit_{atom}_chg{charge}_sp{spin}_{method}.png')
                        close()
                        continue

                    # Curve fit with initial parameter values set for better convergence 
                    popt, pcov = curve_fit(func,xdata,ydata,p0=[(ydata[0]-ydata[-1])*exp(1),1,ydata[-1]],**{'maxfev':2500})
                    chisq, pvalue = chisquare(ydata,func(xdata,*popt))
                    #print(f'  Goodness of fit: chi^2={chisq}; pvalue={pvalue};')
                    #print(f'  popt={popt};')
                    #print(f'  Etot(cbs)={popt[2]};')

                    # Attempts fit without the minao basis (if there are 4 data points remaining)
                    if ( (xdata[0]==1) & (len(xdata)>3) ):
                        print('  Fitting without minao data point...')
                        popt_b, pcov_b = curve_fit(func,xdata[1:],ydata[1:],p0=[(ydata[1]-ydata[-1])*exp(2),1,ydata[-1]],**{'maxfev':2500})
                        chisq_b, pvalue_b = chisquare(ydata[1:],func(xdata[1:],*popt))
                        #print(f'  Goodness of fit: chi^2={chisq_b[0]}; pvalue={chisq_b[1]};')
                        #print(f'  popt={popt_b};')
                        #print(f'  Etot(cbs)={popt_b[2]};')

                        if abs(chisq_b)<abs(chisq):
                            print(f'  Using this fit (chisq_old={chisq}; chisq_new={chisq_b})...')
                            chisq = chisq_b
                            pvalue = pvalue_b
                            popt = popt_b
                            pcov = pcov_b

                    fig, ax = subplots(1,1)
                    scatterplot(data=df_tmp,x='bsize',y='totalE',hue='charge',ax=ax) # DFT data points
                    # Fit
                    new_xdata=arange(0.5,5.5,0.1)
                    ax.plot(new_xdata,func(new_xdata,*popt),color='gray')
                    # Line indicating Etot at the Complete Basis Set limit (i.e. parameter c of func)
                    ax.plot([0.5,5.5],[popt[2]]*2,'--',color='gray')
                    tight_layout()
                    savefig(f'{OUTPUT}/figures/En-vs-basis_fit_{atom}_chg{charge}_sp{spin}_{method}.png')
                    close()
                    #show()

                    data['atom'].append(atom)
                    data['charge'].append(charge)
                    data['spin'].append(spin)
                    data['totalE_cbs'].append(popt[2]) # In eV
                    data['totalE_largeb'].append(ydata[-1]) # Total energy of the largest basis set
                    data['fit_chisq'].append(chisq)
                    data['fit_pvalue'].append(pvalue)
                    data['method'].append(method)
                


    df_fits = DataFrame(data).round({'totalE_cbs':3,'totalE_largeb':3,'fit_chisq':10,'fit_pvalue':3})
    print(df_fits)
    df_fits.to_csv(OUTPUT / "data" / "fits_data.csv",index=False)


if __name__ == "__main__":
    main()
