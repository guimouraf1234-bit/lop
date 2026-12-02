"""Escolha do regressor do híbrido paralelo: RMSE fora da dobra (CV, 4 dobras da Tabela B.3, 10 sementes).
O teste cego (Ensaios 7, 8 e 14) não participa da escolha."""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

d = pd.read_csv('particao_comum_cv.csv')
NOME = {'gp': 'Processo gaussiano (Matérn 3/2)', 'hist_gbdt': 'HistGBDT', 'gbdt': 'GBDT', 'random_forest': 'Random Forest',
        'mlp_tanh': 'MLP (tanh)', 'adaboost': 'AdaBoost', 'extra_trees': 'Extra Trees', 'knn': 'k-NN', 'gp_rbf': 'Processo gaussiano (RBF)',
        'svr': 'SVR', 'kernel_ridge': 'Kernel Ridge', 'poly_ridge': 'Ridge polinomial'}
h = d[d.tipo == 'hibrido'].copy(); h['slug'] = h.modelo.str.extract(r'Híbrido (\w+) \[B\]')
c = d[d.tipo == 'caixa-preta'].copy(); c['slug'] = c.modelo.str.replace('Caixa-preta ', '', regex=False)
h = h.sort_values('RMSE', ascending=False)             # maior erro em cima -> menor embaixo
wb = float(d[d.modelo == 'White-Box'].RMSE.iloc[0])
AZUL, AZUL_ESC, CINZA = '#56B4E9', '#0072B2', '#7F7F7F'

plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 13, 'axes.linewidth': 1.1})
fig, ax = plt.subplots(figsize=(10, 6.4))
y = np.arange(len(h))
sel = (h.slug == 'gp').values
cores = [AZUL_ESC if s else '#BFE3F6' for s in sel]
ax.barh(y, h.RMSE, color=cores, edgecolor=[('black' if s else '#8FC6E3') for s in sel], lw=[1.8 if s else .8 for s in sel],
        height=.62, zorder=3)
cb = c.set_index('slug').RMSE
vis = np.array([cb[s] <= .065 for s in h.slug])
ax.scatter(np.array([cb[s] for s in h.slug])[vis], y[vis], marker='D', s=46, color='white', edgecolor=CINZA, lw=1.5, zorder=5)
ax.axvline(wb, color='#555555', ls=':', lw=1.6, zorder=2)
ax.text(wb + .0012, len(h) - 1, f'White-box\n({wb:.3f})'.replace('.', ','), ha='left', va='center', fontsize=11.5, color='#333333')
for yi, r, s_ in zip(y, h.RMSE, sel):
    ax.text(.0015, yi, f'{r:.3f}'.replace('.', ','), va='center', ha='left', fontsize=12, zorder=6,
            fontweight='bold', color='white' if s_ else '#222222')
ax.set_yticks(y); ax.set_yticklabels([NOME[s] for s in h.slug])
for lab, s in zip(ax.get_yticklabels(), sel):
    if s: lab.set_fontweight('bold')
ax.set_xlim(0, .08); ax.set_ylim(-.6, len(h) - .4)
ax.set_xticks(np.arange(0, .0751, .01)); ax.xaxis.set_major_formatter(lambda v, _: f'{v:.2f}'.replace('.', ','))
ax.set_xlabel('RMSE fora da dobra na validação cruzada (conversão de zinco)')
ax.grid(axis='x', color='#bfbfbf', lw=.8, ls=':', zorder=0); ax.tick_params(direction='in', top=True, right=True, length=4)
ax.legend(handles=[Line2D([], [], marker='s', ls='none', mfc=AZUL_ESC, mec='black', ms=11, label='Híbrido paralelo (regressor no resíduo)'),
                   Line2D([], [], marker='s', ls='none', mfc='#BFE3F6', mec='#8FC6E3', ms=11, label='Híbrido paralelo (outros regressores)'),
                   Line2D([], [], marker='D', ls='none', mfc='white', mec=CINZA, mew=1.5, ms=7, label='Mesmo regressor como caixa-preta')],
          loc='lower center', bbox_to_anchor=(.45, 1.0), ncol=1, frameon=False, fontsize=11.5)
fig.text(.01, -.01, 'Caixa-preta com RMSE > 0,065 não aparece no gráfico (SVR, k-NN, Kernel Ridge e Ridge polinomial).', fontsize=10.5, style='italic', color='#444444')
fig.tight_layout()
for ext in ('png', 'pdf'):
    fig.savefig(f'selecao_regressor_rmse_cv.{ext}', dpi=300, bbox_inches='tight', facecolor='white')
print(h[['slug', 'RMSE']].sort_values('RMSE').to_string(index=False)); print('white-box', wb)
