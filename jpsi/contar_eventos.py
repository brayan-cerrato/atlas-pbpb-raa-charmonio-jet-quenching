"""Cuenta los eventos de los archivos DAOD_HION14 por clase de centralidad.

El rendimiento por evento del J/psi se normaliza con el número de colisiones
de sesgo mínimo analizadas, N_evt, en la clase de centralidad de la
medición. Ese número no se puede obtener de las tablas de muones (solo
contienen los eventos con al menos un muón): hay que contar todos los
eventos de cada archivo ROOT.

Para cada archivo se guarda una fila con estas columnas:

- ``archivo``: dirección XRootD del archivo;
- ``n_entries``: eventos del archivo;
- ``n_cent_0_80``, ``n_cent_ge_80``: eventos con centralidad menor que
  80 % y mayor o igual que 80 %;
- ``num_entries_tree``: entradas del árbol (comprobación; coincide con
  ``n_entries``);
- ``n_cent_0_10``, ..., ``n_cent_60_80``: eventos por clase de centralidad.

La centralidad de un evento es el punto medio del intervalo que da el
archivo (ramas ``CentralityMin`` y ``CentralityMax``).

El notebook ``01_extraccion_muones.ipynb`` usa ``fila_eventos`` para
escribir ``datos/eventos_por_archivo.csv`` mientras extrae los muones. Este
archivo también se puede ejecutar por separado para contar (o volver a
contar) los eventos sin repetir la extracción, porque solo lee las dos
ramas de centralidad::

    python contar_eventos.py LISTA SALIDA.csv

``LISTA`` es un archivo de texto con una dirección por línea o un CSV con
la columna ``archivo``. Por ejemplo, para comprobar la tabla del
repositorio::

    python contar_eventos.py datos/eventos_por_archivo.csv recuento.csv

El recuento de los 1802 archivos de la tabla tarda alrededor de una hora y
media con seis procesos. Es reanudable: los resultados parciales se guardan
en ``SALIDA.csv.parcial`` y se reutilizan si se vuelve a ejecutar.
"""

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
import uproot

ARBOL = "CollectionTree"
RAMA_CENT_MIN = "EventInfoAuxDyn.CentralityMin"
RAMA_CENT_MAX = "EventInfoAuxDyn.CentralityMax"

CENTRALIDAD_MAX = 80  # %, límite de la clase 0-80 %
CLASES = [(0, 10), (10, 20), (20, 40), (40, 60), (60, 80)]  # %

N_PROCESOS = 6
N_INTENTOS = 5
PAUSA_REINTENTO = 10  # s; se multiplica por el número de intento
TIEMPO_ESPERA = 120  # s, tiempo máximo de espera de XRootD


def fila_eventos(url, arbol):
    """Devuelve la fila de recuento de un archivo ya abierto.

    ``arbol`` es el árbol ``CollectionTree`` del archivo (objeto de uproot).
    """
    cent_min = arbol[RAMA_CENT_MIN].array(library="np")
    cent_max = arbol[RAMA_CENT_MAX].array(library="np")
    cent = 0.5 * (cent_min + cent_max)
    fila = {
        "archivo": url,
        "n_entries": int(len(cent)),
        "n_cent_0_80": int(np.sum(cent < CENTRALIDAD_MAX)),
        "n_cent_ge_80": int(np.sum(cent >= CENTRALIDAD_MAX)),
        "num_entries_tree": int(arbol.num_entries),
    }
    for lo, hi in CLASES:
        fila[f"n_cent_{lo}_{hi}"] = int(np.sum((cent >= lo) & (cent < hi)))
    return fila


def contar_archivo(url):
    """Abre un archivo por XRootD y cuenta sus eventos.

    Reintenta ante errores de red. Si fallan todos los intentos devuelve
    ``{"archivo": url, "error": mensaje}``.
    """
    os.environ.setdefault("XRD_REQUESTTIMEOUT", "300")
    os.environ.setdefault("XRD_TIMEOUT", "300")
    error = None
    for intento in range(1, N_INTENTOS + 1):
        try:
            with uproot.open(url, timeout=TIEMPO_ESPERA) as archivo:
                return fila_eventos(url, archivo[ARBOL])
        except Exception as excepcion:  # error de red: se reintenta
            error = repr(excepcion)
            time.sleep(PAUSA_REINTENTO * intento)
    return {"archivo": url, "error": error}


def leer_lista(ruta):
    """Lee las direcciones de un archivo de texto o de un CSV."""
    with open(ruta, encoding="utf-8") as f:
        primera = f.readline()
    if "archivo" in primera.strip().split(","):
        return list(pd.read_csv(ruta)["archivo"])
    with open(ruta, encoding="utf-8") as f:
        lineas = [linea.strip() for linea in f]
    return [x for x in lineas if x and not x.startswith("#")]


def _leer_parciales(ruta):
    """Filas ya contadas en una ejecución anterior (sin las de error)."""
    filas = {}
    if os.path.exists(ruta):
        with open(ruta, encoding="utf-8") as f:
            for linea in f:
                fila = json.loads(linea)
                if "error" not in fila:
                    filas[fila["archivo"]] = fila
    return filas


def contar_lista(urls, ruta_salida, n_procesos=N_PROCESOS):
    """Cuenta los eventos de ``urls`` en paralelo y escribe el CSV.

    Devuelve la tabla, o ``None`` si algún archivo no se pudo leer; en ese
    caso basta volver a ejecutar para completar los que faltan.
    """
    ruta_parcial = ruta_salida + ".parcial"
    hechas = _leer_parciales(ruta_parcial)
    pendientes = [u for u in urls if u not in hechas]
    print(f"Ya contados: {len(hechas)} | pendientes: {len(pendientes)}")
    t0 = time.time()
    with (
        ProcessPoolExecutor(n_procesos) as procesos,
        open(ruta_parcial, "a", encoding="utf-8") as parcial,
    ):
        tareas = [procesos.submit(contar_archivo, u) for u in pendientes]
        for n, tarea in enumerate(as_completed(tareas), start=1):
            fila = tarea.result()
            parcial.write(json.dumps(fila) + "\n")
            parcial.flush()
            if "error" in fila:
                nombre = fila["archivo"].split("/")[-1]
                print("ERROR:", nombre, fila["error"][:200], flush=True)
            else:
                hechas[fila["archivo"]] = fila
            if n % 25 == 0 or n == len(pendientes):
                print(
                    f"{n}/{len(pendientes)}  {time.time() - t0:.0f} s",
                    flush=True,
                )
    faltan = [u for u in urls if u not in hechas]
    if faltan:
        print(f"Faltan {len(faltan)} archivos; vuelva a ejecutar:")
        for url in faltan:
            print("  ", url)
        return None
    tabla = pd.DataFrame([hechas[u] for u in urls])
    tabla.to_csv(ruta_salida, index=False)
    os.remove(ruta_parcial)
    return tabla


def main():
    """Cuenta desde la terminal los eventos de una lista de archivos."""
    if len(sys.argv) != 3:
        sys.exit("Uso: python contar_eventos.py LISTA SALIDA.csv")
    urls = leer_lista(sys.argv[1])
    print(f"Archivos: {len(urls)}", flush=True)
    tabla = contar_lista(urls, sys.argv[2])
    if tabla is None:
        sys.exit(1)
    print("Eventos (todos):", tabla["n_entries"].sum())
    print("Eventos (0-80 %):", tabla["n_cent_0_80"].sum())
    for lo, hi in CLASES:
        print(f"Eventos ({lo}-{hi} %):", tabla[f"n_cent_{lo}_{hi}"].sum())
    print("Eventos (>= 80 %):", tabla["n_cent_ge_80"].sum())
    print("Guardado:", sys.argv[2])


if __name__ == "__main__":
    main()
