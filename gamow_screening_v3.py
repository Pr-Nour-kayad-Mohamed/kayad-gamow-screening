"""
gamow_screening_v3.py  (correction de gamow_screening_v2.py)
Facteur de Gamow D-D et p-D avec ecran electronique U_e(r) et terme centrifuge.

Corrections par rapport a v2 :
 - turning_points : a E << barriere, V_eff - E n'a qu'UN zero (point de rebroussement externe).
   La borne interne de l'integrale est un rayon nucleaire R_N (parametre), pas un second zero.
 - integration en fm (conditionnement), ln G calcule directement (pas d'underflow).
 - masse du deuteron : v2 utilisait 2.0135632120e-27 kg (valeur en u) ; corrige en 3.3435837724e-27 kg.
 - balayage U0 x sigma, l = 0 / 1, figures.
Parametres par defaut (modifiables) : E = 10 keV (centre de masse), R_N = 3 fm,
U0 in [0, 100] eV, sigma in {0.1, 0.2, 0.5, 1.0} nm.
"""
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

hbar = 1.054571817e-34
e_charge = 1.602176634e-19
eps0 = 8.8541878128e-12
mdi = 3.3435837724e-27   # masse du deuteron en kg (v2 : 2.0135632120e-27 = valeur en u, erreur d'unite)
mp = 1.67262192369e-27
eV_to_J = e_charge
FM = 1e-15

def U_gaussien(r, U0, sigma):
    return U0 * np.exp(-(r / sigma) ** 2)

def U_exponentiel(r, U0, sigma):
    return U0 * np.exp(-r / sigma)

def V_Coulomb(r):
    if r == 0:
        return np.inf
    return (e_charge ** 2) / (4.0 * np.pi * eps0 * r)

def masse_reduite(m1, m2):
    return (m1 * m2) / (m1 + m2)

mu_DD = masse_reduite(mdi, mdi)
mu_pD = masse_reduite(mp, mdi)

def V_eff_moins_E(r, V_C, U_e, E, mu, l):
    cen = (hbar**2 * l * (l + 1)) / (2.0 * mu * r**2) if l > 0 else 0.0
    return V_C(r) + cen - U_e(r) - E

def turning_points(V_C, U_e, E, mu, l=0, R_N=3e-15, r_max_guess=1e-8):
    """Renvoie (R_N, r_out) : r_out = unique zero de V_eff - E au-dessus de R_N."""
    f = lambda r: V_eff_moins_E(r, V_C, U_e, E, mu, l)
    if f(R_N) <= 0:
        raise ValueError("E >= barriere en R_N : pas de region interdite")
    if f(r_max_guess) >= 0:
        raise ValueError("pas de zero avant r_max_guess")
    return R_N, brentq(f, R_N, r_max_guess, xtol=1e-22, rtol=1e-13)

def ln_gamow(V_C, U_e, E, mu, l, r_min, r_max):
    """ln G = -2 * integrale_{r_min}^{r_max} sqrt(2 mu (V_eff - E)) / hbar dr  (r en fm)."""
    def integrand(x_fm):
        r = x_fm * 1e-15
        val = V_eff_moins_E(r, V_C, U_e, E, mu, l)
        return np.sqrt(2.0 * mu * val) / hbar * 1e-15 if val > 0 else 0.0
    a, b = r_min / FM, r_max / FM
    I, err = quad(integrand, a, b, epsabs=1e-12, epsrel=1e-10, limit=400)
    return -2.0 * I

def calc_gamow_without_and_with(mu, E_J, U0_eV, sigma_m, l=0, forme="gaussien", R_N=3e-15):
    U0_J = U0_eV * eV_to_J
    if forme == "gaussien":
        U_func = lambda r: U_gaussien(r, U0_J, sigma_m)
    elif forme == "exponentiel":
        U_func = lambda r: U_exponentiel(r, U0_J, sigma_m)
    else:
        raise ValueError("forme must be 'gaussien' or 'exponentiel'")
    U_zero = lambda r: 0.0
    a0, b0 = turning_points(V_Coulomb, U_zero, E_J, mu, l, R_N)
    lnG_sans = ln_gamow(V_Coulomb, U_zero, E_J, mu, l, a0, b0)
    a1, b1 = turning_points(V_Coulomb, U_func, E_J, mu, l, R_N)
    lnG_avec = ln_gamow(V_Coulomb, U_func, E_J, mu, l, a1, b1)
    return lnG_sans, lnG_avec, b0, b1

def amplification(mu, E_J, U0_eV, sigma_m, l=0, forme="gaussien", R_N=3e-15):
    s, a, _, _ = calc_gamow_without_and_with(mu, E_J, U0_eV, sigma_m, l, forme, R_N)
    return float(np.exp(a - s))

def f_sigma(mu, E_J, U0_eV, sigma_m=1e-10, l=0, forme="gaussien", R_N=3e-15):
    """Rapport de sections efficaces au sens de Zeng et al. 2005 (eq. 2) :
    f = sigma_b(E+Ue)/sigma_b(E) ~ E/(E+Ue) * G(E+Ue)/G(E)  (S(E) suppose constant).
    amplification() est le rapport de penetrabilites G_avec/G_sans (sans le facteur E/(E+Ue)).
    Les deux definitions different de E/(E+Ue) ; f_sigma n'a de sens que pour un decalage quasi constant."""
    U0_J = U0_eV * eV_to_J
    return amplification(mu, E_J, U0_eV, sigma_m, l, forme, R_N) * E_J / (E_J + U0_J)
