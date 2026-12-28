"""Lectura de trazas de archivos DAOD_HION14 y llenado de histogramas finos.

Cada archivo de ``lista_archivos.csv`` se lee de forma remota (XRootD) por
fragmentos y se resume en histogramas de trazas con intervalos finos de
centralidad, |eta| y pT, sin y con cortes de calidad. El resultado de cada
archivo se guarda en ``histogramas/cache_por_archivo/<archivo>.npz``; la suma
de todos, en ``histogramas/histogramas_finos_totales.npz``. Con esos
histogramas se puede reagrupar a cualquier clase de centralidad, intervalo
de pT o región de |eta| sin volver a leer los archivos ROOT.

Uso desde el notebook ``01_calculo_RAA_hadrones.ipynb``::

    import lectura_trazas as lt
    lt.leer_archivos(lt.leer_lista())
    totales = lt.sumar_cache(lt.leer_lista())

Uso desde la terminal, para repartir la lectura entre varios procesos (el
proceso ``k`` de ``n`` lee los archivos k, k+n, k+2n, ... de la lista)::

    python lectura_trazas.py <k> <n>

La lectura es reanudable: los archivos que ya tienen su ``.npz`` se saltan.
"""

import os
import sys
import time

import awkward as ak
import numpy as np
import pandas as pd
import uproot

AQUI = os.path.dirname(os.path.abspath(__file__))
LISTA_ARCHIVOS = os.path.join(AQUI, "lista_archivos.csv")
DIR_HISTOGRAMAS = os.path.join(AQUI, "histogramas")
DIR_CACHE = os.path.join(DIR_HISTOGRAMAS, "cache_por_archivo")
ARCHIVO_TOTALES = os.path.join(
    DIR_HISTOGRAMAS, "histogramas_finos_totales.npz"
)

# --- Lectura remota --------------------------------------------------------
ARBOL = "CollectionTree"
TAMANO_FRAGMENTO = "100 MB"  # datos descomprimidos por fragmento
TIEMPO_ESPERA = 600  # s, tiempo máximo de espera de XRootD
N_INTENTOS = 3  # intentos por archivo antes de darlo por fallido
PAUSA_REINTENTO = 30  # s

# Ramas del formato DAOD_HION14 que usa el análisis. Este formato no guarda
# el número de impactos ni de huecos en el silicio, de modo que la calidad
# de las trazas se define con HITight y los parámetros de impacto.
RAMAS = {
    "qop": "InDetTrackParticlesAuxDyn.qOverP",
    "theta": "InDetTrackParticlesAuxDyn.theta",
    "d0": "InDetTrackParticlesAuxDyn.d0",
    "z0": "InDetTrackParticlesAuxDyn.z0",
    "vz": "InDetTrackParticlesAuxDyn.vz",
    "hitight": "InDetTrackParticlesAuxDyn.HITight",
    "pvz": "PrimaryVerticesAuxDyn.z",
    "vtype": "PrimaryVerticesAuxDyn.vertexType",
    "cmin": "EventInfoAuxDyn.CentralityMin",
    "cmax": "EventInfoAuxDyn.CentralityMax",
    "fcal_a": "EventInfoAuxDyn.FCalEtA",
    "fcal_c": "EventInfoAuxDyn.FCalEtC",
}

# --- Cortes de calidad -----------------------------------------------------
ETA_MAX = 2.5  # aceptancia del detector interno
D0_MAX = 1.0  # mm, |d0|
Z0_SIN_THETA_MAX = 1.0  # mm, |z0 sin(theta)| respecto al vértice primario
Z_VERTICE_MAX = 150.0  # mm, |z| del vértice primario
TIPO_VERTICE_PRIMARIO = 1  # valor de vertexType del vértice primario

# --- Rejillas finas --------------------------------------------------------
# pT: pasos de 0.01 GeV hasta 10 GeV, de 0.1 GeV hasta 100 GeV y de 1 GeV
# hasta 400 GeV, más los bordes exactos de los intervalos de la referencia
# (HEPData ins2601282, Tabla 10) y un segundo juego de bordes, de modo que
# cualquiera de esos intervalos se obtiene sumando intervalos finos enteros.
BORDES_PT_ATLAS = [
    0.31, 0.407, 0.5, 0.575, 0.66, 0.755, 0.86, 0.999, 1.13, 1.3, 1.5, 1.7,
    1.95, 2.25, 2.57, 2.95, 3.35, 3.87, 4.45, 5.1, 5.85, 6.7, 7.65, 8.8, 10,
    11.5, 13.2, 15.1, 17.3, 20, 23, 26, 30, 37.5, 47.5, 60, 75, 95, 120, 150,
    190, 240, 300,
]  # fmt: skip
BORDES_PT_ADICIONALES = [
    0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 3.2, 4.0,
    4.8, 5.6, 6.4, 7.2, 9.6, 12.0, 14.4, 19.2, 24.0, 28.8, 35.2, 41.6, 48.0,
    60.8, 73.6, 86.4, 103.6, 120.8, 140.0, 165.0, 250.0, 400.0,
]  # fmt: skip
PT_FINO = np.unique(
    np.round(
        np.concatenate(
            [
                np.arange(30, 1000) / 100.0,  # 0.30-9.99 GeV, paso 0.01
                np.arange(100, 1000) / 10.0,  # 10.0-99.9 GeV, paso 0.1
                np.arange(100, 401) * 1.0,  # 100-400 GeV, paso 1
                BORDES_PT_ATLAS,
                BORDES_PT_ADICIONALES,
            ]
        ),
        4,
    )
)
# |eta|: franjas de 0.2 (la última, de 0.1), como las tablas de HEPData.
ETA_FINO = np.array(
    [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4, 2.5]
)
# Centralidad: intervalos de 1 %: [0, 1), [1, 2), ..., [100, 101).
CENT_FINO = np.arange(0, 102)
N_PT = len(PT_FINO) - 1
N_ETA = len(ETA_FINO) - 1
N_CENT = len(CENT_FINO) - 1


def leer_lista(ruta=LISTA_ARCHIVOS):
    """Devuelve la tabla de archivos (``archivo``, ``run``, ``url``...)."""
    return pd.read_csv(ruta)


def nuevo_acumulador():
    """Crea los histogramas vacíos de un archivo.

    ``H_sin`` y ``H_con`` son los histogramas de trazas [centralidad, |eta|,
    pT] sin y con cortes de calidad; ``Nevt_sin`` y ``Nevt_con``, los eventos
    por intervalo de 1 % de centralidad (``con``: con vértice primario dentro
    de |z| < 150 mm). ``fcal_sum`` y ``fcal_sum2`` acumulan la energía
    transversa de los calorímetros delanteros [MeV] y su cuadrado, como
    control de la calibración de la centralidad.
    """
    return {
        "H_sin": np.zeros((N_CENT, N_ETA, N_PT), dtype=np.int64),
        "H_con": np.zeros((N_CENT, N_ETA, N_PT), dtype=np.int64),
        "Nevt_sin": np.zeros(N_CENT, dtype=np.int64),
        "Nevt_con": np.zeros(N_CENT, dtype=np.int64),
        "fcal_sum": np.zeros(N_CENT, dtype=np.float64),
        "fcal_sum2": np.zeros(N_CENT, dtype=np.float64),
        "cent_hist": np.zeros(101, dtype=np.int64),
        "n_eventos": np.zeros(1, dtype=np.int64),
    }


def _plano(arreglo):
    """Aplana un arreglo irregular (una lista por evento) a NumPy."""
    return ak.to_numpy(ak.flatten(arreglo, axis=None))


def _llenar(histograma, i_cent, i_eta, i_pt, mascara):
    """Suma al histograma 3D las trazas seleccionadas por ``mascara``."""
    indice = (i_cent[mascara] * N_ETA + i_eta[mascara]) * N_PT + i_pt[mascara]
    cuentas = np.bincount(indice, minlength=N_CENT * N_ETA * N_PT)
    histograma += cuentas.reshape(N_CENT, N_ETA, N_PT)


def centralidad(cent_min, cent_max):
    """Centralidad de cada evento [%]: punto medio de su intervalo.

    Los archivos dan, por evento, los bordes del intervalo de centralidad
    (de 1 % de ancho; de 0.1 % en los eventos más centrales). En los eventos
    del intervalo 0-0.1 % (alrededor del 0.09 % de los eventos de los
    archivos), los de mayor energía transversa en los calorímetros
    delanteros, el borde inferior viene como 80 en lugar de 0
    (CentralityMin = 80, CentralityMax = 0.1). Sin corregirlo, su punto
    medio sería 40.05 % y esos eventos, los de mayor multiplicidad, se
    contarían en la clase 40-50 %. Se reconocen porque el máximo es menor
    que el mínimo, y se les asigna el borde inferior correcto, 0.
    """
    cent_min = np.where(cent_max < cent_min, 0.0, cent_min)
    return 0.5 * (cent_min + cent_max)


def procesar_fragmento(arr, acc):
    """Añade al acumulador ``acc`` los eventos y trazas de un fragmento."""
    qop = arr[RAMAS["qop"]]
    n_trazas = ak.to_numpy(ak.num(qop, axis=1))
    cent = centralidad(
        ak.to_numpy(arr[RAMAS["cmin"]]).astype(float),
        ak.to_numpy(arr[RAMAS["cmax"]]).astype(float),
    )
    acc["n_eventos"][0] += len(cent)
    acc["cent_hist"] += np.histogram(cent, bins=np.arange(0, 102) - 0.5)[0]

    # Vértice primario del evento y corte en su posición longitudinal
    z_vertices = arr[RAMAS["pvz"]]
    z_vertices = z_vertices[arr[RAMAS["vtype"]] == TIPO_VERTICE_PRIMARIO]
    z_pv = ak.to_numpy(ak.fill_none(ak.firsts(z_vertices), np.nan))
    z_pv = z_pv.astype(float)
    with np.errstate(invalid="ignore"):
        vertice_ok = np.abs(z_pv) < Z_VERTICE_MAX

    # Eventos y energía de los calorímetros delanteros por 1 % de centralidad
    i_cent_evt = np.floor(cent).astype(int)
    evt_ok = (i_cent_evt >= 0) & (i_cent_evt < N_CENT)
    acc["Nevt_sin"] += np.bincount(i_cent_evt[evt_ok], minlength=N_CENT)
    acc["Nevt_con"] += np.bincount(
        i_cent_evt[evt_ok & vertice_ok], minlength=N_CENT
    )
    et_fcal = ak.to_numpy(arr[RAMAS["fcal_a"]]).astype(float) + ak.to_numpy(
        arr[RAMAS["fcal_c"]]
    ).astype(float)
    acc["fcal_sum"] += np.bincount(
        i_cent_evt[evt_ok], weights=et_fcal[evt_ok], minlength=N_CENT
    )
    acc["fcal_sum2"] += np.bincount(
        i_cent_evt[evt_ok], weights=et_fcal[evt_ok] ** 2, minlength=N_CENT
    )

    # Cinemática de las trazas: pT = sin(theta) / |q/p|  (q/p en MeV^-1)
    q = _plano(qop).astype(float)
    theta = _plano(arr[RAMAS["theta"]]).astype(float)
    with np.errstate(divide="ignore", invalid="ignore"):
        pt = np.sin(theta) / np.abs(q) / 1000.0
        eta = -np.log(np.tan(theta / 2.0))
        abs_eta = np.abs(eta)
        base = (
            np.isfinite(pt)
            & np.isfinite(eta)
            & (q != 0)
            & (abs_eta < ETA_MAX)
            & (pt >= PT_FINO[0])
            & (pt < PT_FINO[-1])
        )

    # Cortes de calidad de las trazas
    calidad = _plano(arr[RAMAS["hitight"]]).astype(int) == 1
    calidad &= np.abs(_plano(arr[RAMAS["d0"]]).astype(float)) < D0_MAX
    z0_pv = (
        _plano(arr[RAMAS["z0"]]).astype(float)
        + _plano(arr[RAMAS["vz"]]).astype(float)
        - np.repeat(z_pv, n_trazas)
    )
    with np.errstate(invalid="ignore"):
        calidad &= np.abs(z0_pv * np.sin(theta)) < Z0_SIN_THETA_MAX

    # Índices de cada traza en las rejillas finas
    i_cent = np.repeat(i_cent_evt, n_trazas)
    vertice_ok_traza = np.repeat(vertice_ok, n_trazas)
    m = base & (i_cent >= 0) & (i_cent < N_CENT)
    i_eta = np.clip(
        np.searchsorted(ETA_FINO, np.where(m, abs_eta, 0.0), side="right") - 1,
        0,
        N_ETA - 1,
    )
    i_pt = np.clip(
        np.searchsorted(PT_FINO, np.where(m, pt, PT_FINO[0]), side="right")
        - 1,
        0,
        N_PT - 1,
    )
    i_cent = np.where(m, i_cent, 0)
    _llenar(acc["H_sin"], i_cent, i_eta, i_pt, m)
    _llenar(acc["H_con"], i_cent, i_eta, i_pt, m & calidad & vertice_ok_traza)


def nombre_archivo(url):
    """Nombre del archivo ROOT (última parte de su dirección)."""
    return url.split("/")[-1]


def ruta_cache(url):
    """Ruta del ``.npz`` con los histogramas de un archivo."""
    return os.path.join(DIR_CACHE, nombre_archivo(url) + ".npz")


def leer_archivo(url, avisar_cada=5):
    """Lee un archivo completo y guarda sus histogramas en la caché.

    Devuelve ``True`` si se leyó (o ya estaba en la caché) y ``False`` si
    fallaron todos los intentos. El ``.npz`` se escribe con un nombre
    temporal y después se renombra, para que una interrupción no deje un
    archivo incompleto en la caché.
    """
    destino = ruta_cache(url)
    nombre = nombre_archivo(url)
    if os.path.exists(destino):
        print("Ya procesado:", nombre, flush=True)
        return True
    os.makedirs(DIR_CACHE, exist_ok=True)
    ramas = sorted(RAMAS.values())
    for intento in range(1, N_INTENTOS + 1):
        acc = nuevo_acumulador()
        t0 = time.time()
        try:
            fragmentos = uproot.iterate(
                {url: ARBOL},
                ramas,
                step_size=TAMANO_FRAGMENTO,
                library="ak",
                timeout=TIEMPO_ESPERA,
            )
            for n_frag, arr in enumerate(fragmentos, start=1):
                procesar_fragmento(arr, acc)
                if n_frag % avisar_cada == 0:
                    print(
                        f"   {nombre}: {acc['n_eventos'][0]:,} eventos, "
                        f"{time.time() - t0:,.0f} s",
                        flush=True,
                    )
            temporal = destino[:-4] + ".parcial.npz"
            np.savez_compressed(
                temporal, tiempo_s=np.array([time.time() - t0]), **acc
            )
            os.replace(temporal, destino)
            print(
                f"OK {nombre}: {acc['n_eventos'][0]:,} eventos en "
                f"{time.time() - t0:,.0f} s",
                flush=True,
            )
            return True
        except Exception as error:  # errores de red: se reintenta
            mensaje = str(error).splitlines()[0] if str(error) else repr(error)
            print(
                f"Intento {intento} falló en {nombre}: {mensaje}", flush=True
            )
            time.sleep(PAUSA_REINTENTO)
    return False


def leer_archivos(lista):
    """Lee los archivos de ``lista`` que falten en la caché.

    Devuelve los nombres de los archivos que no se pudieron leer.
    """
    fallidos = []
    for url in lista.url:
        if not leer_archivo(url):
            fallidos.append(nombre_archivo(url))
            print("*** No se pudo leer", nombre_archivo(url), "***")
    return fallidos


def sumar_cache(lista, destino=ARCHIVO_TOTALES):
    """Suma los histogramas por archivo y guarda los totales en ``destino``.

    Solo entran los archivos de ``lista`` presentes en la caché. Devuelve el
    diccionario de totales, con la clave adicional ``tiempos_s`` (duración
    de la lectura de cada archivo).
    """
    totales = nuevo_acumulador()
    tiempos = []
    for url in lista.url:
        if not os.path.exists(ruta_cache(url)):
            continue
        with np.load(ruta_cache(url)) as datos:
            for clave in totales:
                totales[clave] += datos[clave]
            tiempos.append(float(datos["tiempo_s"][0]))
    totales["tiempos_s"] = np.array(tiempos)
    os.makedirs(os.path.dirname(destino), exist_ok=True)
    np.savez_compressed(
        destino,
        PT_FINO=PT_FINO,
        ETA_FINO=ETA_FINO,
        CENT_FINO=CENT_FINO,
        **totales,
    )
    return totales


def comparar_corridas(lista, clases, regiones_pt, eta_max=1.0):
    """Compara el rendimiento por evento de cada corrida con el total.

    Para cada corrida (``run``) y clase de centralidad se calcula el número
    de trazas con cortes de calidad por evento en |eta| < ``eta_max`` y en
    cada región de pT, dividido por el mismo cociente con todos los
    archivos. Equivale al cociente de los R_AA, porque la referencia pp y
    <T_AA> son los mismos. El error es el de Poisson de una submuestra
    frente al total que la contiene: r * sqrt(1/N_corrida - 1/N_total).
    También se dan la fracción de eventos de cada clase respecto a 0-80 % y
    la energía transversa media de los calorímetros delanteros, que
    controlan la estabilidad de la centralidad.
    """
    claves = ("H_con", "Nevt_con", "Nevt_sin", "fcal_sum")
    por_archivo = {}
    for fila in lista.itertuples():
        with np.load(ruta_cache(fila.url)) as datos:
            por_archivo[fila.archivo] = {k: datos[k] for k in claves}

    def sumar(archivos):
        return {k: sum(por_archivo[a][k] for a in archivos) for k in claves}

    grupos = {str(r): list(g.archivo) for r, g in lista.groupby("run")}
    grupos[f"{len(lista)} archivos"] = list(lista.archivo)
    sumas = {nombre: sumar(archivos) for nombre, archivos in grupos.items()}
    total = sumas[f"{len(lista)} archivos"]
    i_eta = np.searchsorted(ETA_FINO, eta_max)

    filas = []
    for nombre, s in sumas.items():
        for a, b in clases:
            fila = dict(
                run=nombre,
                archivos=len(grupos[nombre]),
                clase=f"{a}-{b}%",
                Nevt=int(s["Nevt_con"][a:b].sum()),
                frac_eventos=s["Nevt_sin"][a:b].sum()
                / s["Nevt_sin"][:80].sum(),
                fcal_TeV=s["fcal_sum"][a:b].sum()
                / s["Nevt_sin"][a:b].sum()
                / 1e6,
            )
            for lo, hi in regiones_pt:
                i0 = np.searchsorted(PT_FINO, lo)
                i1 = np.searchsorted(PT_FINO, hi)
                n = s["H_con"][a:b, :i_eta, i0:i1].sum()
                n_tot = total["H_con"][a:b, :i_eta, i0:i1].sum()
                y = n / s["Nevt_con"][a:b].sum()
                y_tot = n_tot / total["Nevt_con"][a:b].sum()
                r = y / y_tot
                fila[f"r_{lo:g}_{hi:g}"] = r
                fila[f"e_{lo:g}_{hi:g}"] = (
                    r * np.sqrt(max(1 / n - 1 / n_tot, 0)) if n > 0 else np.nan
                )
            filas.append(fila)
    return pd.DataFrame(filas)


def main():
    """Lee desde la terminal una parte de los archivos de la lista."""
    if len(sys.argv) != 3:
        sys.exit("Uso: python lectura_trazas.py <k> <n>")
    k, n = int(sys.argv[1]), int(sys.argv[2])
    lista = leer_lista().iloc[k::n]
    print(f"Proceso {k} de {n}: {len(lista)} archivos", flush=True)
    fallidos = leer_archivos(lista)
    print(f"Proceso {k} de {n}: terminado; fallidos: {fallidos}", flush=True)


if __name__ == "__main__":
    main()
