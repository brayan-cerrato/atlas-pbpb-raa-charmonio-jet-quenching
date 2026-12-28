# Tablas de referencia de ATLAS para el R_AA de hadrones cargados

Todas las tablas de esta carpeta provienen de una sola medición:

- ATLAS Collaboration, *Charged-hadron production in pp, p+Pb, Pb+Pb, and Xe+Xe collisions at √s_NN = 5 TeV with the ATLAS detector at the LHC*, JHEP 07 (2023) 074, [arXiv:2211.15257](https://arxiv.org/abs/2211.15257).
- Registro HEPData [ins2601282](https://www.hepdata.net/record/ins2601282), versión 2, doi:10.17182/hepdata.135676.v2.

## Archivos

| Archivo | Tablas de HEPData | Contenido |
|---|---|---|
| `referencia_pp_ATLAS_eta25.csv` | 10 | Sección eficaz invariante de hadrones cargados en pp, (1/2πp_T) d²σ/dp_T dη, en \|η\| < 2.5 |
| `referencia_pp_ATLAS_eta1.csv` | 275, 284, 293, 302, 311 | La misma magnitud en \|η\| < 1: promedio de las cinco franjas 0–0.2, …, 0.8–1.0 |
| `RAA_ATLAS_publicado_<clase>.csv` | 36–43 | R_AA(p_T) publicado en \|η\| < 2.5, una tabla por clase de centralidad (0–5, 5–10, 10–20, 20–30, 30–40, 40–50, 50–60 y 60–80 %) |
| `TAA_ATLAS.csv` | — | ⟨T_AA⟩ por clase: Tabla 2 del artículo; su incertidumbre relativa es la columna «syst, TAA» de las Tablas 36–43 |
| `originales/ins2601282_v2_Table<N>.csv` | ver abajo | Tablas de HEPData sin modificar |
| `preparar_referencia.py` | — | Genera los tres primeros grupos de archivos a partir de `originales/` |

Tablas guardadas en `originales/`:

- **10**: pp, \|η\| < 2.5.
- **275, 284, 293, 302, 311**: pp en las franjas de \|η\| 0–0.2, 0.2–0.4, 0.4–0.6, 0.6–0.8 y 0.8–1.0.
- **11–18**: espectros Pb+Pb divididos por ⟨T_AA⟩ en \|η\| < 2.5, una por clase de centralidad.
- **276–283, 285–292, 294–301, 303–310, 312–319**: espectros Pb+Pb divididos por ⟨T_AA⟩ en las mismas cinco franjas de \|η\| (la tabla de la franja *k* y la clase *i* es la 276 + 9*k* + *i*).
- **36–43**: R_AA en \|η\| < 2.5, una por clase.

El nombre «Table N» de HEPData corresponde al `table_doi` terminado en `t(N+1)`, porque la primera tabla del registro es la de presentación.

## Cómo se construyen las referencias

`python preparar_referencia.py` lee las tablas originales y escribe los archivos derivados. En todos ellos:

- las unidades de la referencia pp son mb GeV⁻² (p_T en GeV) y el valor es por unidad de η;
- `pt_centro_GeV` es el punto medio del intervalo, la convención de HEPData para el factor 1/(2πp_T);
- `stat` es la incertidumbre estadística;
- `sys` es la suma en cuadratura de todas las fuentes sistemáticas de HEPData, excepto la luminosidad pp y ⟨T_AA⟩;
- `lumi` (1.9 %) y `TAA` son incertidumbres globales, comunes a todos los puntos, y se dan aparte;
- todas las incertidumbres son absolutas y simétricas.

**Referencia en \|η\| < 1.** Las cinco franjas tienen el mismo ancho, así que el promedio aritmético de d²σ/dp_T dη es exactamente su valor en \|η\| < 1. La estadística de las franjas es independiente y se combina en cuadratura (dividida entre 5). La sistemática se supone totalmente correlacionada entre franjas (las fuentes son comunes) y se promedia linealmente; es la hipótesis conservadora.

**Comprobación.** El script verifica que el cociente entre los espectros Pb+Pb/⟨T_AA⟩ (Tablas 11–18) y la referencia pp (Tabla 10) reproduce el R_AA publicado (Tablas 36–43) con diferencias relativas menores que 10⁻⁵ en las ocho clases. Esto confirma la fórmula y las unidades que usa el análisis.

## Notas para el uso de las tablas

- La referencia pp depende de η: entre 5 y 20 GeV, el valor en \|η\| < 1 es de un 8 a un 12 % mayor que en \|η\| < 2.5. El rendimiento de Pb+Pb y la referencia pp deben corresponder a la misma región de η.
- ATLAS publica el R_AA en función de p_T solo en \|η\| < 2.5. El análisis en \|η\| < 1 se compara con ese R_AA (el artículo indica que el R_AA no depende fuertemente de η; su Fig. 15 y las Tablas 84–115 de HEPData lo cuantifican) y, como control, con el R_AA construido en \|η\| < 1 a partir de los espectros por franja.
- El R_AA de Pb+Pb empieza en p_T = 0.5 GeV; la referencia pp, en 0.31 GeV. En 50–60 % el último intervalo publicado es 190–300 GeV, que no tiene un intervalo idéntico en la referencia pp, y en 60–80 % la tabla termina en 240 GeV.
- ⟨T_AA⟩ debe tomarse de la misma publicación que la referencia: los valores cambian de un cálculo de Glauber a otro.
