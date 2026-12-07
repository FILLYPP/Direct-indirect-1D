from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT / "data" / "reference"
OUTPUT = ROOT / "outputs"

def input_csv(name):
    generated = OUTPUT / "data" / name
    return generated if generated.is_file() else REFERENCE / name


from pandas import read_csv, DataFrame

# Reading fitted data from external file


def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    df = read_csv(input_csv("fits_data.csv"))
    print(df)

    # Dictionary which will carry ionization data
    data_ion = {'atom':[],'ionizE_cbs':[],'ionizE_largeb':[],'chisq_sum':[],'method':[]}

    for method in list(set(df['method'].to_list())):
        for atom in list(set(df[ df.method==method ]['atom'].to_list())):
            data_charge = []
            for charge in [0,1]:#list(set(df[ (df.method==method) & (df.atom==atom) ]['charge'].to_list())):
                df_tmp = df[ (df.method==method) & (df.atom==atom) & (df.charge==charge) ].copy()
                imin_cbs = df_tmp['totalE_cbs'].idxmin()
                imin_largeb = df_tmp['totalE_largeb'].idxmin()
                data_charge.append([df_tmp.loc[imin_cbs,'totalE_cbs'],df_tmp.loc[imin_largeb,'totalE_largeb'],df_tmp.loc[imin_cbs,'fit_chisq']])
                #print(df_tmp)

            # Appends to ionization data dictionary
            data_ion['atom'].append(atom)
            data_ion['ionizE_cbs'].append(data_charge[1][0]-data_charge[0][0])
            data_ion['ionizE_largeb'].append(data_charge[1][1]-data_charge[0][1])
            data_ion['chisq_sum'].append(data_charge[1][2]+data_charge[0][2])
            data_ion['method'].append(method)
        
    # Saves ionization data
    df_ion = DataFrame(data_ion).round({'ionizE_cbs':3,'ionizE_largeb':3,'chisq_sum':10})
    print(df_ion)
    df_ion.to_csv(OUTPUT / "data" / "ionization_data.csv",index=False)


if __name__ == "__main__":
    main()
