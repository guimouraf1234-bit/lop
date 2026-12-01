"""Comparação híbrido paralelo x híbrido serial: ensaios novos e sensibilidade a η (0,5 e 15 min).
Dados do serial: repositório MatheusEnder172/LOP. Cores: paralelo #56B4E9, serial #CC79A7 (Okabe-Ito)."""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.legend_handler import HandlerTuple

D = Path('dados'); OUT = Path('.')
COR_P, COR_S, COR_WB, COR_LIM = '#56B4E9', '#CC79A7', '#0072B2', '#555555'
plt.rcParams.update({'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'font.size': 13, 'axes.linewidth': 1.1})
virg = lambda v, _=None: f'{v:.1f}'.replace('.', ',')

# ------------------------------------------------------------------ ensaios novos (2 x 2)
par = pd.read_csv(D / 'paralelo_curvas_ensaios_novos.csv')
ser = pd.read_csv(D / 'serial_curvas_ensaios_novos.csv')
med = pd.read_csv(D / 'medicoes_ensaios_novos.csv')
cond = par.groupby('ensaio_id').first()
fig, axs = plt.subplots(2, 2, figsize=(10, 7.8))
for ax, e in zip(axs.flat, ['E1', 'E2', 'E3', 'E4']):
    p, s, m = par[par.ensaio_id == e], ser[ser.ensaio == e], med[med.ensaio == e]
    eta, ca = cond.loc[e, 'razao_molar_eta'], cond.loc[e, 'C_acid_0_mol_L']
    ax.plot(p.tempo_min, p.X_pbm, ':', color=COR_WB, lw=2.4)
    ax.plot(p.tempo_min, p.x_hat, '-', color=COR_P, lw=3)
    ax.plot(s.t_min, s.XZn, '-', color=COR_S, lw=3)
    ax.axhline(min(1, eta), color=COR_LIM, ls=':', lw=1.2)
    ax.scatter(np.r_[0, m.t_min], np.r_[0, m.XZn], s=50, fc='white', ec='black', lw=1.3, zorder=6, clip_on=False)
    ax.text(.03, .96, f'Ensaio {e}', transform=ax.transAxes, fontweight='bold', va='top', fontsize=15.5)
    ax.text(.97, .05, f'$C_{{\\mathrm{{A0}}}}$ = {ca:.2f} mol/L, η = {eta:.2f}'.replace('.', ','), transform=ax.transAxes,
            ha='right', va='bottom', fontsize=12)
    ax.set(xlim=(-.3, 15.5), ylim=(0, 1.2), xticks=[0, 5, 10, 15], yticks=np.arange(0, 1.01, .2))
    ax.yaxis.set_major_formatter(virg); ax.grid(color='#bfbfbf', lw=.8, ls=':'); ax.tick_params(direction='in', top=True, right=True)
fig.supxlabel('Tempo de reação, $t$ (min)', fontsize=15); fig.supylabel(r'Conversão de zinco, $X_{\mathrm{Zn}}$ (–)', fontsize=15)
fig.legend(handles=[Line2D([], [], color=COR_WB, ls=':', lw=3, marker='^', ms=9, label='White-box'),
                    Line2D([], [], color=COR_P, lw=3, marker='o', ms=8, label='Híbrido paralelo'),
                    Line2D([], [], color=COR_S, lw=3, marker='o', ms=8, label='Híbrido serial'),
                    Line2D([], [], color=COR_LIM, ls=':', lw=1.2, label='Limite estequiométrico, min(1; η)'),
                    Line2D([], [], ls='none', marker='o', mfc='white', mec='black', mew=1.3, ms=7, label='Experimental')],
           loc='upper center', ncol=3, frameon=False, fontsize=12, bbox_to_anchor=(.5, 1.01))
fig.tight_layout(rect=(0, 0, 1, .93))
for ext in ('png', 'pdf'):
    fig.savefig(OUT / f'comparacao_ensaios_novos.{ext}', dpi=300, bbox_inches='tight', facecolor='white')
plt.close(fig)

# ------------------------------------------------------------------ sensibilidade a η
P = pd.read_csv(D / 'paralelo_sensibilidade_eta.csv')
E = pd.read_csv(D / 'medicoes_16_ensaios.csv')
CAS = [.1, .5, 1., 1.5]
EST = {.1: dict(ls=':', mk='v', al=.55), .5: dict(ls='--', mk='s', al=.7), 1.: dict(ls='-.', mk='D', al=.85), 1.5: dict(ls='-', mk='o', al=1.)}
for t, rot, nome in [(.5, '0,5', 'sensibilidade_eta_0,5min'), (15., '15', 'sensibilidade_eta_15min')]:
    S = pd.read_csv(D / f'serial_sensibilidade_eta_{rot}min.csv')
    Pt = P[np.isclose(P.tempo_min, t)]
    ex = E[np.isclose(E.tempo_min, t)]
    fig, ax = plt.subplots(figsize=(10, 5.4))
    ax.axvspan(.5, 3.1, color='#ececec', zorder=0)
    ax.plot([0, 1, 5], [0, 1, 1], ':', color=COR_LIM, lw=1.2, zorder=1)
    for ca in CAS:
        st = EST[ca]
        gp = Pt[np.isclose(Pt.C_A0_mol_L, ca)]; gs = S[np.isclose(S.CA0_mol_L, ca)]
        for g, col, cor in [(gp, 'X_hibrido_paralelo', COR_P), (gs, 'XZn_serial', COR_S)]:
            x = g.eta.values if 'eta' in g else g.razao_molar_eta
            ax.plot(x, g[col], color=cor, lw=2.3, ls=st['ls'], alpha=st['al'], zorder=3, clip_on=False)
            m5 = np.isclose((np.asarray(x) * 2) % 1, 0) | np.isclose((np.asarray(x) * 2) % 1, 1)
            ax.plot(np.asarray(x)[m5], g[col].values[m5], ls='none', marker=st['mk'], ms=6, color=cor, alpha=st['al'], zorder=4, clip_on=False)
        q = ex[np.isclose(ex.C_acid_0_mol_L, ca)]
        ax.scatter(q.razao_molar_eta, q.X_zn_exp, s=70, marker=st['mk'], fc='white', ec='black', lw=1.5, zorder=7)
    ax.set(xlim=(0, 5), ylim=(-.03, 1.05), xticks=np.arange(0, 5.01, .5), yticks=np.arange(0, 1.01, .2))
    ax.xaxis.set_major_formatter(virg); ax.yaxis.set_major_formatter(virg)
    ax.set_xlabel('η (–)'); ax.set_ylabel(fr'$X_{{\mathrm{{Zn}}}}$ em $t$ = {rot} min (–)')
    ax.grid(color='#bfbfbf', lw=.8, ls=':'); ax.tick_params(direction='in', top=True, right=True)
    hm = [Line2D([], [], color=COR_P, lw=3), Line2D([], [], color=COR_S, lw=3)]
    hc = [tuple(Line2D([], [], color='#444444', ls=EST[c]['ls'], marker=EST[c]['mk'], lw=2) for _ in [0])
          for c in CAS]
    hx = tuple(Line2D([], [], ls='none', marker=EST[c]['mk'], mfc='white', mec='black', mew=1.5, ms=8) for c in CAS)
    h = hm + [Line2D([], [], color='#444444', ls=EST[c]['ls'], marker=EST[c]['mk'], lw=2, alpha=.9) for c in CAS] \
        + [hx, Line2D([], [], color=COR_LIM, ls=':', lw=1.2), Patch(color='#ececec')]
    lab = ['Híbrido paralelo', 'Híbrido serial'] + [fr'$C_{{\mathrm{{A0}}}}$ = {virg(c)} mol/L' for c in CAS] \
        + ['Experimental (16 ensaios)', 'min(1, η)', 'Faixa de η do treino']
    fig.tight_layout(rect=(0, 0, 1, .87))
    fig.legend(h, lab, handler_map={tuple: HandlerTuple(ndivide=None, pad=.6)}, loc='upper center', ncol=4,
               frameon=False, fontsize=12, bbox_to_anchor=(.5, 1.0), columnspacing=1.4)
    for ext in ('png', 'pdf'):
        fig.savefig(OUT / f'comparacao_{nome}.{ext}', dpi=300, bbox_inches='tight', facecolor='white')
    plt.close(fig)
print('ok')

# ------------------------------------------------------------------ teste cego (7 em cima; 8 e 14 embaixo)
pc = pd.read_csv(D / 'paralelo_curvas_teste_cego.csv')
sc = pd.read_csv(D / 'serial_curvas_16_ensaios.csv')
mc = pd.read_csv(D / 'medicoes_teste_cego.csv')
fig = plt.figure(figsize=(10, 7.8))
gs = fig.add_gridspec(2, 4)
eixos = {7: fig.add_subplot(gs[0, 1:3]), 8: fig.add_subplot(gs[1, 0:2]), 14: fig.add_subplot(gs[1, 2:4])}
for e, ax in eixos.items():
    p, s, m = pc[pc.ensaio_id == e], sc[sc.ensaio == e], mc[mc.ensaio_id == e]
    eta, ca = p.razao_molar_eta.iloc[0], p.C_acid_0_mol_L.iloc[0]
    ax.plot(p.tempo_min, p.X_pbm, ':', color=COR_WB, lw=2.4)
    ax.plot(p.tempo_min, p.x_hat, '-', color=COR_P, lw=3)
    ax.plot(s.t_min, s.XZn, '-', color=COR_S, lw=3)
    ax.axhline(min(1, eta), color=COR_LIM, ls=':', lw=1.2)
    ax.scatter(m.tempo_min, m.X_zn_exp, s=50, fc='white', ec='black', lw=1.3, zorder=6, clip_on=False)
    ax.text(.03, .96, f'Ensaio {e}*', transform=ax.transAxes, fontweight='bold', va='top', fontsize=15.5)
    ax.text(.97, .05, f'$C_{{\\mathrm{{A0}}}}$ = {ca:.2f} mol/L, η = {eta:.2f}'.replace('.', ','), transform=ax.transAxes,
            ha='right', va='bottom', fontsize=12)
    ax.set(xlim=(-.3, 15.5), ylim=(0, 1.2), xticks=[0, 5, 10, 15], yticks=np.arange(0, 1.01, .2))
    ax.yaxis.set_major_formatter(virg); ax.grid(color='#bfbfbf', lw=.8, ls=':'); ax.tick_params(direction='in', top=True, right=True)
fig.supxlabel('Tempo de reação, $t$ (min)', fontsize=15); fig.supylabel(r'Conversão de zinco, $X_{\mathrm{Zn}}$ (–)', fontsize=15)
fig.legend(handles=[Line2D([], [], color=COR_WB, ls=':', lw=3, marker='^', ms=9, label='White-box'),
                    Line2D([], [], color=COR_P, lw=3, marker='o', ms=8, label='Híbrido paralelo'),
                    Line2D([], [], color=COR_S, lw=3, marker='o', ms=8, label='Híbrido serial'),
                    Line2D([], [], color=COR_LIM, ls=':', lw=1.2, label='Limite estequiométrico, min(1; η)'),
                    Line2D([], [], ls='none', marker='o', mfc='white', mec='black', mew=1.3, ms=7, label='Experimental')],
           loc='upper center', ncol=3, frameon=False, fontsize=12, bbox_to_anchor=(.5, 1.01))
fig.tight_layout(rect=(0, 0, 1, .93))
for ext in ('png', 'pdf'):
    fig.savefig(OUT / f'comparacao_teste_cego.{ext}', dpi=300, bbox_inches='tight', facecolor='white')
plt.close(fig)
