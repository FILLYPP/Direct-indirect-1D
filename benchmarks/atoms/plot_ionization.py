from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference"
OUTPUT = ROOT / "outputs"

def input_csv(name):
    generated = OUTPUT / "data" / name
    return generated if generated.is_file() else REFERENCE / name


from pandas import read_csv
from matplotlib.pyplot import subplots, tight_layout, show, savefig, clf, plot
from seaborn import stripplot


# Get the ionization data


def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    df_ion = read_csv(input_csv("ionization_data.csv"))
    print(df_ion)

    # Experimental ionization energies (from NIST database)
    exp_ionization = {'Li':5.613747332741696, 'Be':9.160976191281406, 'B':8.725568145051852, 'C':11.518296856499546, 'N':14.5876905848952, 'O':13.912786585243111, 'F':17.46351506616611, 'Ne':21.357354457192287}

    # Historical tables contain more elements than the embedded experimental reference.
    excluded = sorted(set(df_ion['atom']) - set(exp_ionization))
    if excluded:
        print(f"Skipping atoms without embedded experimental references: {excluded}")
    df_ion = df_ion[df_ion['atom'].isin(exp_ionization)].copy()

    # Subtracts experimental ionization energies to the theoretical values
    ls_tmp = [ exp_ionization[a] for a in df_ion['atom'].to_list() ]
    df_ion['delta_ionizE_cbs'] = df_ion['ionizE_cbs'] - ls_tmp
    df_ion['percent_ionizE_cbs'] = 100*df_ion['ionizE_cbs']/ls_tmp
    df_ion['delta_ionizE_largeb'] = df_ion['ionizE_largeb'] - ls_tmp
    df_ion['percent_ionizE_largeb'] = 100*df_ion['ionizE_largeb']/ls_tmp


    print(exp_ionization)
    print(df_ion)

    methods_order=['RHF','UHF','RKS_pbe','UKS_pbe','RKS_pbe0','UKS_pbe0','RKS_b3lyp','UKS_b3lyp']
    atoms_order=['Li','Be','B','C','N','O','F','Ne']

    fig, ax = subplots(2,1)
    stripplot(data=df_ion,x='delta_ionizE_cbs',y='method',order=methods_order,hue='atom',hue_order=atoms_order,ax=ax[0],jitter=False)
    stripplot(data=df_ion,x='delta_ionizE_largeb',y='method',order=methods_order,hue='atom',hue_order=atoms_order,ax=ax[1],jitter=False)
    ax[0].set_xlabel('$E_{ion}^{th} - E_{ion}^{exp}$ (eV) from extrapolation to CBS limit')
    ax[1].set_xlabel('$E_{ion}^{th} - E_{ion}^{exp}$ (eV) from largest basis sets')

    # Saves figure
    tight_layout()
    savefig(OUTPUT / "figures" / "ionization_Ens.png")

    clf()
    fig, ax = subplots(2,2,sharey=True,figsize=(10,5))
    stripplot(data=df_ion,x='percent_ionizE_cbs',y='method',order=methods_order,hue='atom',hue_order=atoms_order,ax=ax[0,0],jitter=0.2)
    stripplot(data=df_ion,x='percent_ionizE_cbs',y='method',order=methods_order,hue='atom',hue_order=atoms_order,ax=ax[0,1],jitter=0.2)
    stripplot(data=df_ion,x='percent_ionizE_largeb',y='method',order=methods_order,hue='atom',hue_order=atoms_order,ax=ax[1,0],jitter=0.2)
    stripplot(data=df_ion,x='percent_ionizE_largeb',y='method',order=methods_order,hue='atom',hue_order=atoms_order,ax=ax[1,1],jitter=0.2)
    ax[0,0].plot([100,100],[0,7],'--',c='gray')
    ax[0,1].plot([100,100],[0,7],'--',c='gray')
    ax[1,0].plot([100,100],[0,7],'--',c='gray')
    ax[1,1].plot([100,100],[0,7],'--',c='gray')
    ax[0,0].set_xlabel('$E_{ion}^{th}$ as % of $E_{ion}^{exp}$ from extrapolation to CBS limit')
    ax[0,1].set_xlabel('$E_{ion}^{th}$ as % of $E_{ion}^{exp}$ from extrapolation to CBS limit (ZOOM)')
    ax[0,1].set_xlim([97,102])
    ax[1,0].set_xlabel('$E_{ion}^{th}$ as % of $E_{ion}^{exp}$ from largest basis sets')
    ax[1,1].set_xlabel('$E_{ion}^{th}$ as % of $E_{ion}^{exp}$ from largest basis sets (ZOOM)')
    ax[1,1].set_xlim([97,102])
    ax[0,1].get_legend().remove()
    ax[1,0].get_legend().remove()
    ax[1,1].get_legend().remove()

    # Saves figure
    tight_layout()
    savefig(OUTPUT / "figures" / "ionization_Ens_percent.png")


if __name__ == "__main__":
    main()
