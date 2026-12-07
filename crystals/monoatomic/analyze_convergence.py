# Analyze the convergence over the DFT parameters
# Take finite differences derivatives of parameters and use criterium to indicate best parameter choice.
# Implement it in a way that is easy to automatize.

from sys import argv
from pandas import read_csv, DataFrame, set_option
from numpy import nan as NaN



def main():
    Ethreshold=0.1

    basis_ordering={'minao':1,'cc-pvdz':2,'cc-pvtz':3,'cc-pvqz':4,'cc-pv5z':5}

    df = read_csv(argv[1])
    df = df[ df.converged ] # Only converged calculations
    #print(df)

    values={}
    values['Lperp']=sorted(df['Lperp'].unique())
    values['ke_cutoff']=sorted(df['ke_cutoff'].unique())
    values['rcut']=sorted(df['rcut'].unique())
    values['basis']=sorted(df['basis'].unique(), key=lambda x: basis_ordering[x])
    values['nk']=sorted(df['nk'].unique())

    # Initializes gradient
    gradient={ k:[] for k in ( [k for k in values.keys()] + [f'd/d{k}' for k in values.keys()] ) }
    print(gradient)
    # Computes "gradient" (in fact is just the energy difference to the next calculation) dictionary at each calculation
    for ir,row in df.iterrows():
        key_values={ k:row[k] for k in values.keys()} # Stores the values of the parameters defining the current row 
        # Original values (since these serve as coordinates on the 6-dimensional parameter space)
        for k in values.keys():
            gradient[k].append(row[k])
        # Actual computation of the energy differences along different directions
        for ik,key in enumerate(values.keys()):
            key_values_tmp = key_values.copy()
            idx=values[key].index(row[key])
            if idx<len(values[key])-1:
                key_values_tmp[key]=values[key][idx+1]
                tmp = [ df[key]==key_values_tmp[key] for key in key_values_tmp.keys() ]
                val=df[ tmp[0] & tmp[1] & tmp[2] & tmp[3] & tmp[4] ]['total_en']-row['total_en']
                if not val.empty:
                    gradient[f'd/d{key}'].append(val.tolist()[0])
                else:
                    gradient[f'd/d{key}'].append(NaN)
            else:
                gradient[f'd/d{key}'].append(NaN)

    # Transforms gradient dictionary into pandas dataframe
    grad=DataFrame(gradient)
    #grad=grad[ grad.basis=='cc-pvqz' ]
    grad['basis_idx']=grad['basis'].apply(lambda x: basis_ordering[x])

    print(f"Energy threshold chosen to be {Ethreshold}...\n")

    set_option("display.max_rows", None)
    for ik,key in enumerate(values.keys()):
        print(f"Along the {key} direction the Ethreshold={Ethreshold} is respected by:")
        if key=='basis':
            print(grad[ (grad[f'd/d{key}'].abs()<Ethreshold)].sort_values(by=[key+'_idx',f'd/d{key}']))
        else:
            print(grad[ (grad[f'd/d{key}'].abs()<Ethreshold)].sort_values(by=[key,f'd/d{key}']))
        for val in values[key][:-1]:
            print(f"Mean [{key}={val}]: {grad[ grad[key]==val ][[f'd/d{key}']].mean(axis=0)[f'd/d{key}']} +- {grad[ grad[key]==val ][[f'd/d{key}']].std(axis=0)[f'd/d{key}']}; abs(Mean)+std smaller than Ethreshold={Ethreshold}? {abs(grad[ grad[key]==val ][[f'd/d{key}']].mean(axis=0)[f'd/d{key}'])+grad[ grad[key]==val ][[f'd/d{key}']].std(axis=0)[f'd/d{key}'] < Ethreshold}.")
            #
            #if


if __name__ == "__main__":
    main()
