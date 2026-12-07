from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT.parent / "data" / "reference"
OUTPUT = ROOT.parent / "outputs" / "experiments" / Path(__file__).stem


from os import path, makedirs
import matplotlib.pyplot as plt
import seaborn as sns
import pandas as pd



def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    # Checks if figures folder exists else create it
    if not path.exists(str(OUTPUT / "figures") + "/"):
        makedirs(str(OUTPUT / "figures") + "/")

    df = pd.read_csv(REFERENCE / "fits_data.csv")
    df['Dif_relativa'] = (df['totalE_cbs'] - df['totalE_largeb']) / df['totalE_largeb']

    # Use a função scatter do seaborn
    sns.scatterplot(data=df, x='fit_chisq', y='Dif_relativa', hue='atom', hue_order=['Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne'])

    plt.xlabel('fit_chisq')
    plt.ylabel('[E(n=\\infty) - E(n=5)] / E(n=5)')
    plt.title('Gráfico de chi^2 vs. Diferença Relativa')
    plt.grid(True)
    plt.savefig(OUTPUT / "figures" / "chisq_vs_Edif.png")


if __name__ == "__main__":
    main()
