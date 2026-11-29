"""Valores e figuras dos Apêndices B.7 e B.8 (híbrido paralelo), com o ponto t = 1e-6 min (X_exp = 0)."""
import sys, json, runpy, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0, 'scripts')
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ns = runpy.run_path('entregas/graficos_paralelo/graficos_paralelo.py')
curvas, b, cn, med, painel, LEG, OUT = ns['curvas'], ns['b'], ns['cn'], ns['med'], ns['painel'], ns['LEG'], ns['OUT']
TESTE = {7, 8, 14}

def met(y, p):
    y, p = np.asarray(y, float), np.asarray(p, float); e = y - p
    return {'RMSE': float(np.sqrt((e**2).mean())), 'Erro_max': float(np.abs(e).max()),
            'R2': float(1 - (e**2).sum() / ((y - y.mean())**2).sum())}

def x0(c, e):
    return float(c[(c.ensaio_id == e) & np.isclose(c.tempo_min, 1e-6)].x_hat.iloc[0])

saida = {'b7': [], 'b8': []}
for e, g in b[b.tempo_min > 0].groupby('ensaio_id'):
    p0 = x0(curvas, e)
    m = met(np.r_[0, g.X_zn_exp], np.r_[p0, g.x_hat])
    saida['b7'].append({'ensaio': f'{e}*' if e in TESTE else str(e), 'C_A0': float(g.C_acid_0_mol_L.iloc[0]),
                        'eta': float(g.razao_molar_eta.iloc[0]), 'medida': [0.0] + [float(v) for v in g.X_zn_exp],
                        'prevista': [p0] + [float(v) for v in g.x_hat], **m})
for e, g in med.groupby('ensaio_id'):
    p0 = x0(cn, e)
    m = met(np.r_[0, g.X_relatorio], np.r_[p0, g.x_hat])
    saida['b8'].append({'ensaio': e, 'C_A0': float(g.C_acid_0_mol_L.iloc[0]), 'eta': float(g.razao_molar_eta.iloc[0]),
                        'medida': [0.0] + [float(v) for v in g.X_relatorio], 'prevista': [p0] + [float(v) for v in g.x_hat], **m})
json.dump(saida, open(OUT / 'apendice_b7_b8.json', 'w'), indent=1)

# Figura B.15: 16 ensaios (4 x 4)
fig, axs = plt.subplots(4, 4, figsize=(15, 12.5), sharex=True, sharey=True)
for ax, (e, g) in zip(axs.flat, curvas.groupby('ensaio_id')):
    m = b[b.ensaio_id == e]
    painel(ax, g, m.tempo_min, m.X_zn_exp, f'Ensaio {e}*' if e in TESTE else f'Ensaio {e}', 0, 0)
for ax in axs.flat:
    for t in ax.texts: t.set_fontsize(min(t.get_fontsize(), 12.5))
fig.supxlabel('Tempo de reação, $t$ (min)', fontsize=16); fig.supylabel(r'Conversão de zinco, $X_{\mathrm{Zn}}$ (–)', fontsize=16)
fig.legend(handles=LEG, loc='upper center', ncol=4, frameon=False, fontsize=14, bbox_to_anchor=(.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, .965))
fig.savefig(OUT / 'figura_B15_paralelo_16_ensaios.png', dpi=250, bbox_inches='tight', facecolor='white'); plt.close(fig)
print('ok')
