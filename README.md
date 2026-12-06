# kayad-gamow-screening

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24908132.svg)](https://doi.org/10.5281/zenodo.24908132)

Facteur de Gamow D–D et p–D avec écran électronique et terme centrifuge.
*Gamow factor for D–D and p–D fusion with electron screening and centrifugal term.*

**Statut : document de travail.** Aucune section efficace brute (EXFOR) n'a été ajustée ; les comparaisons aux expériences portent sur des valeurs de Uₑ **publiées**.

## Contenu

| Élément | Fichiers |
|---|---|
| Manuscrit (v7) | `gamow_manuscrit_v7.pdf` |
| Bibliothèque de calcul | `gamow_screening_v3.py` |
| Balayage U₀ × σ, figures 1–4 | `gamow_balayage.py` |
| Autres écrans, comparaison aux Uₑ publiés, figures 5–6 | `gamow_ecrans_et_experience.py` |
| Énergie de Fermi, écrantage dynamique | `gamow_fermi.py` |
| Résultats | `gamow_*.csv`, `fig*.png` |
| Intégrité | `SHA256SUMS.txt` (scripts et PDF) |

## Reproduire

```bash
pip install -r requirements.txt
python3 gamow_balayage.py
python3 gamow_ecrans_et_experience.py
python3 gamow_fermi.py
sha256sum -c SHA256SUMS.txt
```

## Corrections par rapport à `gamow_screening_v2.py`

- **Masse du deutéron** : la v2 utilisait 2,0135632120×10⁻²⁷ kg, valeur en unités u écrite comme des kg ; la v3 utilise 3,3435837724×10⁻²⁷ kg (η(D–D, 10 keV) : 1,23 → 1,58).
- **Points de rebroussement** : à 10 keV il n'y a qu'un zéro de V_eff − E (r_out ≈ 144 fm). La v2 appelait `brentq` deux fois sur des intervalles sans changement de signe et échouait. L'intégrale va maintenant d'un rayon nucléaire R_N (3 fm par défaut) à r_out.
- **Validation** : sans écran et à noyau ponctuel, ln G = −9,918 (D–D) contre −2πη = −9,929.

## Deux définitions de l'amplification

- **f_P = G_avec/G_sans** : rapport de pénétrabilités (`amplification`).
- **f_σ ≈ σ_b(E+Uₑ)/σ_b(E) = [E/(E+Uₑ)]·f_P** : rapport de sections efficaces selon Zeng et al. 2005, éq. 2 (`f_sigma`, valable pour un décalage quasi constant).

Elles diffèrent du facteur E/(E+Uₑ), jusqu'à 21 % à E/Uₑ = 3,7. La définition utilisée par chaque article expérimental pour extraire Uₑ n'a pas été déterminée.

## Résultats principaux

- Pour σ de 0,1 à 1 nm, l'amplification ne dépend que de U₀, pas de σ : les points de rebroussement (~10⁻¹³ m) sont très en deçà de σ.
- Pour σ ≤ 3 fm, f_P vaut 1,0000 à 1,0004 (U₀ ≤ 800 eV, E_cm = 2 et 10 keV).
- Les formes d'écran (constant, gaussien, exponentiel, Yukawa, sphère ionique) donnent la même amplification à 25 eV (0,1 %) ; Yukawa s'écarte de −24 % à 800 eV et 2 keV.
- L'écrantage dynamique (vitesse de Fermi) abaisse f d'environ 1 à 4 % pour Ta (309 eV) selon E_F ; il relève le Uₑ adiabatique requis de 4 à 36 % sur 3,3–15 keV.
- Les grands Uₑ des métaux (190–800 eV) ne sont pas expliqués par ce modèle : il les traduit en facteur d'amplification.

## Limites

- Pas d'ajustement de sections efficaces brutes (EXFOR inaccessible) ; articles complets de Raiola et al. non lus (résumés, tableau de Zeng et al. et revues).
- Ta : trois valeurs (309 ± 12, 322 ± 15, 340 ± 24 eV), non tranchées. Al : 190 ± 15 eV d'une seule source.
- Modèle 1D, S(E+Uₑ)/S(E) ≈ 1, E_F générique (5,6 ; 11,7 ; 20 eV), pas de CAGN/PFGN.

## Auteur et licence

NOUR KAYAD Mohamed — Ministère de l'Éducation nationale et de la Formation professionnelle (MENFOP), République de Djibouti — ORCID [0009-0002-1443-7599](https://orcid.org/0009-0002-1443-7599).

Licence : MIT (voir `LICENSE`).
