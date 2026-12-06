"""gamow_fermi.py - Debye vs Thomas-Fermi et ecran dynamique (vitesse de Fermi). Utilise gamow_ecrans_et_experience.py."""
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import gamow_screening_v3 as G
from gamow_ecrans_et_experience import amp_model, k
kB = 1.380649e-23; me = 9.1093837015e-31; hbar = G.hbar; e = G.e_charge; eps0 = G.eps0; eV = G.eV_to_J

def E_fermi(n):                       # gaz d'electrons libres (J)
    return hbar**2*(3*np.pi**2*n)**(2/3)/(2*me)

def lam_debye(n, T):  return np.sqrt(eps0*kB*T/(e**2*n))
def lam_TF(n):        return np.sqrt(2*eps0*E_fermi(n)/(3*e**2*n))   # kT -> (2/3) E_F

rows = []
for nm, n_eff, rho_a, T in (('n_eff=1, rho_a=6e28 m^-3, 293 K', 1, 6e28, 293.0), ('n_eff=1, 573 K', 1, 6e28, 573.0), ('n_eff=3 (type Al), rho_a=6e28', 3, 6e28, 293.0)):
    n = n_eff*rho_a
    ld, lt = lam_debye(n, T), lam_TF(n)
    rows.append((nm, n, E_fermi(n)/eV, ld*1e12, k/ld/eV, lt*1e12, k/lt/eV))
pd.DataFrame(rows, columns=['cas', 'n_m3', 'E_F_eV', 'lambda_Debye_pm', 'U_Debye_eV', 'lambda_TF_pm', 'U_TF_eV']).to_csv('gamow_debye_vs_TF.csv', index=False)

def g(x):  # U_dyn^2 / U_ad^2 (Czerski et al.)
    x = np.asarray(x, float)
    return 0.5 + (1 - x**2)/(4*x)*np.log(np.abs((x + 1)/(x - 1)))

def x_ratio(Ecm_keV, EF_eV):          # v/vF, vitesse du deuteron incident (E_lab = 2 E_cm)
    EdF = (G.mdi/me)*EF_eV            # eV : energie du deuteron a v = vF
    return np.sqrt(2*Ecm_keV*1e3/EdF)

Eg = np.logspace(np.log10(1), np.log10(100), 60)
fig, ax = plt.subplots(figsize=(6, 3.8))
for EF in (5.4, 11.7, 20.0):
    ax.semilogx(Eg, np.sqrt(g(x_ratio(Eg, EF))), label=f'E_F = {EF} eV')
ax.set_xlabel('E_cm (keV)'); ax.set_ylabel('U_dyn / U_ad'); ax.grid(alpha=.3, which='both'); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig('fig7_Udyn.png', dpi=150); plt.close(fig)

rows = []
for EF in (11.7,):
    for Ek in (2.5, 5, 10, 30):
        x = float(x_ratio(Ek, EF)); r = float(np.sqrt(g(x)))
        Uad = 190.0
        rows.append((EF, Ek, round(x, 3), round(r, 4), amp_model('constant', G.mu_DD, Ek, Uad), amp_model('constant', G.mu_DD, Ek, Uad*r)))
pd.DataFrame(rows, columns=['E_F_eV', 'E_cm_keV', 'v_sur_vF', 'Udyn_sur_Uad', 'f_adiabatique', 'f_dynamique']).to_csv('gamow_dynamique_Al.csv', index=False)
