"""gamow_ecrans_et_experience.py - autres potentiels d'ecran et comparaison aux Ue mesures.
Utilise gamow_screening_v3.py. Sorties : gamow_autres_ecrans.csv, gamow_comparaison_Ue_mesures.csv, fig5, fig6."""
import numpy as np, pandas as pd
from scipy.optimize import brentq
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import gamow_screening_v3 as G

c = 2.99792458e8; alpha = 1/137.035999084
k = G.e_charge**2 / (4*np.pi*G.eps0)          # e^2/(4 pi eps0) en J.m

def lnG_V(Vfun, Uf, E, mu, l, RN=3e-15):
    f = lambda r: Vfun(r) + ((G.hbar**2*l*(l+1))/(2*mu*r**2) if l > 0 else 0.0) - Uf(r) - E
    ro = brentq(f, RN, 1e-8, xtol=1e-22, rtol=1e-13)
    def ig(x):
        v = f(x*1e-15)
        return np.sqrt(2*mu*v)/G.hbar*1e-15 if v > 0 else 0.0
    I, _ = G.quad(ig, RN/1e-15, ro/1e-15, epsabs=1e-12, epsrel=1e-10, limit=400)
    return -2*I

def amp_model(model, mu, Ek_keV, U0_eV, l=0):
    E = Ek_keV*1e3*G.eV_to_J; U = U0_eV*G.eV_to_J; zero = lambda r: 0.0
    base = lnG_V(G.V_Coulomb, zero, E, mu, l)
    if model == 'constant':
        a = lnG_V(G.V_Coulomb, lambda r: U, E, mu, l)
    elif model == 'gaussien':        # sigma = 0,1 nm
        a = lnG_V(G.V_Coulomb, lambda r: U*np.exp(-(r/1e-10)**2), E, mu, l)
    elif model == 'exponentiel':     # sigma = 0,1 nm
        a = lnG_V(G.V_Coulomb, lambda r: U*np.exp(-r/1e-10), E, mu, l)
    elif model == 'Yukawa':          # V_C e^{-r/lambda}, lambda = e^2/(4 pi eps0 U0)
        lam = k/U
        a = lnG_V(lambda r: G.V_Coulomb(r)*np.exp(-r/lam), zero, E, mu, l)
    elif model == 'sphere_ionique':  # Salpeter, U0 = 3 e^2/(8 pi eps0 R)
        R = 1.5*k/U
        a = lnG_V(G.V_Coulomb, lambda r: (k/R)*(1.5 - 0.5*(r/R)**2) if r < R else 0.0, E, mu, l)
    return float(np.exp(a - base))

def f_premier_ordre(Ek_keV, U0_eV):
    E = Ek_keV*1e3*G.eV_to_J
    eta = alpha*np.sqrt(G.mu_DD*c**2/(2*E))
    return float(np.exp(np.pi*eta*U0_eV/(Ek_keV*1e3)))

models = ['constant', 'gaussien', 'exponentiel', 'Yukawa', 'sphere_ionique']
rows = []
for Ek in (2, 5, 10):
    for U0 in (25, 300, 800):
        r = {'E_cm_keV': Ek, 'U0_eV': U0}
        for m in models: r[m] = amp_model(m, G.mu_DD, Ek, U0)
        r['premier_ordre'] = f_premier_ordre(Ek, U0)
        rows.append(r)
pd.DataFrame(rows).to_csv('gamow_autres_ecrans.csv', index=False)

meas = [('gaz D2', 25), ('Al', 190), ('Zr', 297), ('Ta', 322), ('Pd', 800)]
rows = [(nm, U0, Ek, amp_model('constant', G.mu_DD, Ek, U0), amp_model('constant', G.mu_DD, Ek, U0, 1), f_premier_ordre(Ek, U0))
        for nm, U0 in meas for Ek in (2.5, 5, 10, 30)]
pd.DataFrame(rows, columns=['cible', 'Ue_mesure_eV', 'E_cm_keV', 'f_numerique_l0', 'f_numerique_l1', 'f_premier_ordre']).to_csv('gamow_comparaison_Ue_mesures.csv', index=False)

Eg = np.linspace(2, 30, 15)
fig, ax = plt.subplots(figsize=(6, 4))
for nm, U0 in meas:
    ln, = ax.semilogy(Eg, [amp_model('constant', G.mu_DD, e, U0) for e in Eg], label=f'{nm}, Ue = {U0} eV')
    ax.semilogy(Eg, [f_premier_ordre(e, U0) for e in Eg], '--', color=ln.get_color(), lw=.8)
ax.set_xlabel('E_cm (keV)'); ax.set_ylabel('f = G_avec / G_sans'); ax.grid(alpha=.3, which='both'); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig5_f_vs_E.png', dpi=150); plt.close(fig)

fig, ax = plt.subplots(figsize=(6, 3.8))
for m in models[1:]:
    ax.plot(Eg, [amp_model(m, G.mu_DD, e, 300)/amp_model('constant', G.mu_DD, e, 300) for e in Eg], label=m)
ax.set_xlabel('E_cm (keV)'); ax.set_ylabel('f(modele) / f(constant), U0 = 300 eV'); ax.grid(alpha=.3); ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig('fig6_ecrans_vs_constant.png', dpi=150); plt.close(fig)
