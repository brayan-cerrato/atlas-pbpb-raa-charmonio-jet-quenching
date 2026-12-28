# Tablas de HEPData

Tablas publicadas que lee `02_analisis_RAA_Jpsi.ipynb`. Son los archivos CSV tal como se descargan de HEPData (en la página de cada registro: tabla → *Download* → *CSV*); solo se ha unificado el nombre de los archivos.

## ins1622737 — referencia $pp$

ATLAS Collaboration, *Measurement of quarkonium production in proton–lead and proton–proton collisions at 5.02 TeV with the ATLAS detector*, Eur. Phys. J. C 78 (2018) 171. <https://www.hepdata.net/record/ins1622737>

| Archivo | Contenido | Uso en el notebook |
|---|---|---|
| `HEPData-ins1622737-v1-Table_3.csv` | Sección eficaz del J/ψ *prompt* en *pp* a 5.02 TeV, B·d²σ/dp_T dy (nb/GeV), en tres intervalos de \|y\| | Denominador del R_AA y forma del espectro para el peso de la simulación |
| `HEPData-ins1622737-v1-Table_1.csv` | Lo mismo para el J/ψ no *prompt* | Diagnóstico de la fracción no *prompt* |

## ins1672469 — medición publicada en Pb+Pb

ATLAS Collaboration, *Prompt and non-prompt J/ψ and ψ(2S) suppression at high transverse momentum in 5.02 TeV Pb+Pb collisions with the ATLAS experiment*, Eur. Phys. J. C 78 (2018) 762. <https://www.hepdata.net/record/ins1672469>

| Archivo | Contenido | Uso en el notebook |
|---|---|---|
| `HEPData-ins1672469-v1-Table_4.csv` | Fracción no *prompt* del J/ψ frente a p_T, \|y\| < 2, 0–80 % | Diagnóstico de la fracción no *prompt* |
| `HEPData-ins1672469-v1-Table_5.csv` | R_AA del J/ψ *prompt* frente a p_T, \|y\| < 2, 0–80 % | Comparación frente a p_T |
| `HEPData-ins1672469-v1-Table_7.csv` | R_AA del J/ψ no *prompt* frente a p_T, \|y\| < 2, 0–80 % | Diagnóstico de la fracción no *prompt* |
| `HEPData-ins1672469-v1-Table_10.csv` | R_AA del J/ψ *prompt* frente a \|y\|, 9 < p_T < 40 GeV, 0–80 % | Comparación frente a \|y\| |

El valor ⟨T_AA⟩ = 6.99 ± 0.10 mb⁻¹ para la clase 0–80 % procede de la misma publicación (no está en estas tablas; se escribe como constante en el notebook).
