# atlas-pbpb-raa-charmonio-jet-quenching

Análisis de colisiones Pb+Pb a √s_NN = 5.02 TeV con los datos abiertos de ATLAS de 2015 (formato `DAOD_HION14`):

1. **`jpsi/`** — factor de modificación nuclear (R_AA) del J/ψ → μ⁺μ⁻.
2. **`jet_quenching/`** — R_AA de hadrones cargados (*jet quenching*).

Cada carpeta es independiente y sus notebooks están numerados en el orden en que se ejecutan. Todo el código está en los notebooks, sin módulos aparte, y todas las rutas son relativas a la carpeta del notebook.

## Datos

Los datos son públicos: [ATLAS Open Data, Pb+Pb 2015](https://opendata.cern.ch/record/80036). Los notebooks los leen de forma remota por XRootD (`root://eospublic.cern.ch/...`); los archivos ROOT no están en este repositorio.

Las tablas de referencia provienen de HEPData y sí están incluidas, en la carpeta `hepdata/` de cada análisis (cada una tiene un `LEEME.md` con el origen de sus tablas):

| Uso | Publicación | HEPData |
|---|---|---|
| Referencia *pp* del J/ψ | ATLAS, Eur. Phys. J. C 78 (2018) 171 | [ins1622737](https://www.hepdata.net/record/ins1622737) |
| R_AA del J/ψ publicado y ⟨T_AA⟩ | ATLAS, Eur. Phys. J. C 78 (2018) 762 | [ins1672469](https://www.hepdata.net/record/ins1672469) |
| Referencia *pp* y R_AA de hadrones cargados | ATLAS, JHEP 07 (2023) 074 | [ins2601282](https://www.hepdata.net/record/ins2601282) |

## 1. R_AA del J/ψ (`jpsi/`)

| Archivo | Qué hace |
|---|---|
| `01_extraccion_muones.ipynb` | Lee los archivos ROOT de `archivos_ATLAS.txt` y guarda los muones en tablas Parquet (`datos/muones/`), en bloques de cinco archivos. También cuenta los eventos de cada archivo por clase de centralidad (`datos/eventos_por_archivo.csv`); una sección opcional permite repetir solo ese recuento. |
| `02_analisis_RAA_Jpsi.ipynb` | Análisis: selección de pares, masa invariante, ajuste de la señal, referencia *pp*, aceptación por Monte Carlo, rendimiento, R_AA y comparación con la medición publicada por ATLAS. |
| `tablas/`, `figuras/` | Resultados que produce el análisis. |

Selección: |y| < 2, centralidad 0–80 %, siete intervalos de p_T entre 9 y 30 GeV; además, R_AA frente a |y| en 9 < p_T < 40 GeV.

Limitaciones: la medición es inclusiva (no separa el J/ψ *prompt* del no *prompt*, mientras que la referencia *pp* es la del *prompt*) y se corrige por aceptación cinemática, pero no por eficiencia. La comparación con la medición publicada sirve como validación del procedimiento.

**Para reproducir las figuras y las tablas** hacen falta las 366 tablas Parquet de muones (unos 8 GB) en `jpsi/datos/muones/`. No están en el repositorio por su tamaño; se descargan de Zenodo: [doi:10.5281/zenodo.25707592](https://doi.org/10.5281/zenodo.25707592) (15 archivos `.tar`; para extraerlos: `for f in muones_PbPb_2015_parte*.tar; do tar -xf "$f"; done`).

- **Forma recomendada:** descargar las tablas ya extraídas (enlace pendiente de publicación), descomprimirlas en `jpsi/datos/muones/` y ejecutar solo `02_analisis_RAA_Jpsi.ipynb`, que tarda unos cinco minutos. Así se obtienen exactamente las mismas tablas y figuras. **No hace falta ejecutar `01_extraccion_muones.ipynb`.**
- **Desde los archivos ROOT:** ejecutar antes `01_extraccion_muones.ipynb`, que lee unos 1800 archivos por red (del orden de dos días). Sirve para comprobar cómo se obtuvieron las tablas, pero el resultado puede no ser idéntico: si la lectura de algún archivo falla por la red, el conjunto de archivos leídos cambia y los números varían ligeramente.

## 2. R_AA de hadrones cargados (`jet_quenching/`)

| Archivo | Qué hace |
|---|---|
| `01_calculo_RAA_hadrones.ipynb` | Lee de forma remota los 20 archivos de `lista_archivos.csv`, selecciona las trazas, llena los histogramas y calcula el R_AA, la sistemática por trazas falsas y el rango de p_T válido. |
| `histogramas/histogramas_finos_totales.npz` | Histogramas sumados de los 20 archivos. |
| `tablas/` | Tablas del R_AA y de la sistemática por trazas falsas. |
| `02_figuras_RAA_hadrones.ipynb` | Genera todas las figuras (`figuras/eta_1/` y `figuras/eta_25/`) a partir de `tablas/` y `hepdata/`. |
| `hepdata/` | Tablas de HEPData y el programa que construye con ellas las referencias (`preparar_referencia.py`). |

Selección: |η| < 1 como resultado principal y |η| < 2.5 como validación, en ocho clases de centralidad.

**Para reproducir las figuras** basta ejecutar `02_figuras_RAA_hadrones.ipynb`: las tablas que necesita ya están en el repositorio, sin descargar datos. Repetir el cálculo desde los archivos ROOT (`01_calculo_RAA_hadrones.ipynb`) implica leer por red unos 78 GB, alrededor de seis horas.

## Requisitos

Python 3.11 y las bibliotecas de `requirements.txt`, que fija las versiones con las que se obtuvieron las tablas y figuras del repositorio:

```bash
pip install -r requirements.txt
```

Con otras versiones el código funciona igual, pero los resultados de los ajustes pueden diferir en los últimos decimales. El paquete `xrootd` (cliente XRootD, que incluye la orden `xrdfs`) solo hace falta para leer los archivos ROOT por red; no se necesita para reproducir las figuras a partir de las tablas ya extraídas.

Para ejecutar un notebook desde la terminal:

```bash
cd jpsi
jupyter nbconvert --to notebook --execute --inplace 02_analisis_RAA_Jpsi.ipynb
```

El código sigue PEP 8 con líneas de 79 caracteres; se comprueba con [Ruff](https://docs.astral.sh/ruff/) (`ruff check .` y `ruff format --check .`, configuración en `ruff.toml`).

## Licencia

Código: licencia MIT (ver `LICENSE`). Los datos de ATLAS Open Data y las tablas de HEPData conservan sus propias licencias y deben citarse según sus fuentes.
