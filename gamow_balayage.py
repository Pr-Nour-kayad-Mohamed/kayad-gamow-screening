"""gamow_balayage.py - balayage U0 x sigma et figures (utilise gamow_screening_v3.py)."""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import gamow_screening_v3 as G

E = 10e3 * G.eV_to_J                       # energie centre de masse : 10 keV
R_N = 3e-15                                 # rayon nucleaire : 3 fm
U0s = np.linspace(0, 100, 21)               # eV
sigs = [0.1e-9, 0.2e-9, 0.5e-9, 1.0e-9]     # m

rows = []
for sysn, mu in (('D-D', G.mu_DD), ('p-D', G.mu_pD)):
    for l in (0, 1):
        for s in sigs:
            for U0 in U0s:
                rows.append((sysn, l, 'gaussien', s*1e9, U0, G.amplification(mu, E, U0, s, l, 'gaussien', R_N)))
df = pd.DataFrame(rows, columns=['systeme', 'l', 'forme', 'sigma_nm', 'U0_eV', 'G_avec_sur_G_sans'])
df.to_csv('gamow_balayage_U0_sigma.csv', index=False)

def fig_sys(sysn, fn):
    fig, ax = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for k, l in enumerate((0, 1)):
        for s in sigs:
            d = df[(df.systeme == sysn) & (df.l == l) & (df.sigma_nm == s*1e9)]
            ax[k].plot(d.U0_eV, d.G_avec_sur_G_sans, marker='o', ms=3, label=f'sigma = {s*1e9:.1f} nm')
        ax[k].set_title(f'{sysn}, l = {l}'); ax[k].set_xlabel('U0 (eV)'); ax[k].grid(alpha=.3)
    ax[0].set_ylabel('G_avec / G_sans'); ax[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(fn, dpi=150); plt.close(fig)

fig_sys('D-D', 'fig1_DD.png'); fig_sys('p-D', 'fig2_pD.png')

fig, ax = plt.subplots(figsize=(5.5, 3.8))
for sysn, c_ in (('D-D', 'C0'), ('p-D', 'C3')):
    for l, ls in ((0, '-'), (1, '--')):
        d = df[(df.systeme == sysn) & (df.l == l) & (df.sigma_nm == 0.5)]
        ax.plot(d.U0_eV, d.G_avec_sur_G_sans, ls, color=c_, label=f'{sysn}, l={l}')
ax.set_xlabel('U0 (eV)'); ax.set_ylabel('G_avec / G_sans'); ax.grid(alpha=.3); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig('fig3_DD_vs_pD.png', dpi=150); plt.close(fig)

sg = np.logspace(-15, -9, 31)                # supplement : sigma de 1 fm a 1 nm, U0 = 50 eV
rs = [(f, l, s, G.amplification(G.mu_DD, E, 50, s, l, f, R_N)) for f in ('gaussien', 'exponentiel') for l in (0, 1) for s in sg]
ds = pd.DataFrame(rs, columns=['forme', 'l', 'sigma_m', 'amp']); ds.to_csv('gamow_balayage_sigma_etendu.csv', index=False)
fig, ax = plt.subplots(figsize=(5.8, 3.8))
for f in ('gaussien', 'exponentiel'):
    for l, ls in ((0, '-'), (1, '--')):
        d = ds[(ds.forme == f) & (ds.l == l)]; ax.semilogx(d.sigma_m*1e9, d.amp, ls, label=f'{f}, l={l}')
ax.set_xlabel('sigma (nm)'); ax.set_ylabel('G_avec / G_sans'); ax.grid(alpha=.3); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig4_sigma_etendu.png', dpi=150); plt.close(fig)
