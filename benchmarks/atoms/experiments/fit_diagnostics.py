from pathlib import Path

ROOT = Path(__file__).resolve().parent
REFERENCE = ROOT.parent / "data" / "reference"
OUTPUT = ROOT.parent / "outputs" / "experiments" / Path(__file__).stem


from pandas import read_csv, DataFrame
from seaborn import scatterplot
from matplotlib.pyplot import subplots, tight_layout, savefig, close
from scipy.optimize import curve_fit
from scipy.stats import chisquare
from numpy import exp, linspace

# Função para ajuste exponencial
def func(x, a, b, c):
    return a * exp(-b * x) + c

# Carregar os dados e realizar o ajuste


def main():
    (OUTPUT / "data").mkdir(parents=True, exist_ok=True)
    (OUTPUT / "figures").mkdir(parents=True, exist_ok=True)
    df = read_csv(REFERENCE / "raw_data.csv")  # Substitua por seu caminho correto de arquivo
    atoms = sorted(list(set(df['atom'].tolist())))
    charge_states = [0, 1]
    basis_size = {'minao': 1, 'ccpvdz': 2, 'ccpvtz': 3, 'ccpvqz': 4, 'ccpv5z': 5}
    df['bsize'] = df['basis'].apply(lambda x: basis_size[x])

    # Dados para armazenar os resultados do ajuste
    data = {'atom': [], 'charge': [], 'spin': [], 'totalE_cbs': [], 'totalE_largeb': [], 'fit_chisq': [], 'fit_pvalue': [], 'method': []}

    # Início do loop principal
    for atom in atoms:
        for charge in charge_states:
            for spin in list(set(df[(df.atom == atom) & (df.charge == charge)]['spin'])):
                for method in list(set(df[(df.atom == atom) & (df.charge == charge) & (df.spin == spin)]['method'].tolist())):
                    df_tmp = df[(df.atom == atom) & (df.charge == charge) & (df.spin == spin) & (df.method == method)].copy()
                    xdata = df_tmp['bsize'].to_numpy()
                    ydata = df_tmp['totalE'].to_numpy()

                    # Se houver menos de 4 pontos de dados, não tenta o ajuste, apenas plota os pontos
                    if len(xdata) < 4:
                        fig, ax = subplots(1, 1)
                        scatterplot(data=df_tmp, x='bsize', y='totalE', hue='basis', palette='bright', ax=ax)
                        tight_layout()
                        savefig(f'{OUTPUT}/figures/En-vs-basis_fit_{atom}_chg{charge}_sp{spin}_{method}.png')
                        close()
                        continue

                    # Ajuste da curva com valores iniciais dos parâmetros para uma melhor convergência
                    popt, pcov = curve_fit(func, xdata, ydata, p0=[(ydata[0] - ydata[-1]) * exp(1), 1, ydata[-1]], maxfev=2500)
                    chisq, pvalue = chisquare(ydata, func(xdata, *popt))

                    fig, ax = subplots(1, 1)
                    scatterplot(data=df_tmp, x='bsize', y='totalE', hue='basis', palette='bright', ax=ax)

                    # Verifica a qualidade do ajuste antes de plotar a linha de ajuste
                    if chisq < 10 and pvalue < 0.05:  # Limiar de qui-quadrado para um bom ajuste
                        new_xdata = linspace(0.5, 5.5, 100)
                        ax.plot(new_xdata, func(new_xdata, *popt), linestyle='--', color='gray')
                        ax.plot([0.5, 5.5], [popt[2]]*2, '--', color='gray', label='Limite CBS')
                    else:
                        # Se o ajuste for ruim, destacamos os pontos de dados em vermelho
                        ax.scatter(xdata, ydata, color='red', label='Pontos de Dados', zorder=5)
                    
                    ax.set_title(f'Ajuste para {atom} carga {charge} spin {spin} método {method}')
                    ax.set_xlabel('Tamanho da Base')
                    ax.set_ylabel('Energia Total')
                    ax.legend()
                    tight_layout()
                    savefig(f'{OUTPUT}/figures/En-vs-basis_fit_{atom}_chg{charge}_sp{spin}_{method}.png')
                    close(fig)


if __name__ == "__main__":
    main()
