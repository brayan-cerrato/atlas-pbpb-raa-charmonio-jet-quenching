"""Prepara las tablas de referencia de ATLAS a partir de HEPData.

A partir de los CSV originales del registro HEPData ins2601282, versión 2
(carpeta ``originales/``), escribe en esta carpeta:

- ``referencia_pp_ATLAS_eta25.csv``: sección eficaz pp en |eta| < 2.5
  (Tabla 10);
- ``referencia_pp_ATLAS_eta1.csv``: sección eficaz pp en |eta| < 1, promedio
  de las cinco franjas de ancho 0.2 (Tablas 275, 284, 293, 302 y 311);
- ``RAA_ATLAS_publicado_<clase>.csv``: R_AA publicado en |eta| < 2.5 para
  cada clase de centralidad (Tablas 36-43).

En todas las tablas se separan la incertidumbre estadística, la sistemática
punto a punto (suma en cuadratura de las fuentes de HEPData) y las
incertidumbres globales (luminosidad pp y <T_AA>), que son comunes a todos
los puntos. Como comprobación, se verifica que el cociente entre los
espectros Pb+Pb / <T_AA> (Tablas 11-18) y la referencia pp (Tabla 10)
reproduce el R_AA publicado.

Uso::

    python preparar_referencia.py
"""

import csv
import math
import os

AQUI = os.path.dirname(os.path.abspath(__file__))
DIR_TABLAS_HEPDATA = os.path.join(AQUI, "originales")

TABLA_PP_ETA25 = 10
TABLAS_PP_FRANJAS_ETA1 = {
    275: "0.0-0.2",
    284: "0.2-0.4",
    293: "0.4-0.6",
    302: "0.6-0.8",
    311: "0.8-1.0",
}
CLASES = ["0-5", "5-10", "10-20", "20-30", "30-40", "40-50", "50-60", "60-80"]
PRIMERA_TABLA_RAA = 36  # Tablas 36-43, una por clase
PRIMERA_TABLA_ESPECTRO_PBPB = 11  # Tablas 11-18, una por clase

CABECERA_PP = [
    "pt_lo_GeV",
    "pt_hi_GeV",
    "pt_centro_GeV",
    "valor_mb_GeV2",
    "stat_mb_GeV2",
    "sys_mb_GeV2",
    "lumi_mb_GeV2",
    "sys_total_con_lumi_mb_GeV2",
]
CABECERA_RAA = [
    "pt_lo_GeV",
    "pt_hi_GeV",
    "pt_centro_GeV",
    "RAA",
    "stat",
    "sys",
    "lumi_pp",
    "TAA",
    "sys_total",
]
COMENTARIOS_PP = [
    "Fuente: ATLAS, JHEP 07 (2023) 074, arXiv:2211.15257; HEPData "
    "ins2601282 v2 (doi:10.17182/hepdata.135676.v2).",
    "Observable: (1/(2 pi pT)) d2sigma_pp/dpT deta, colisiones pp "
    "inelásticas a sqrt(s) = 5.02 TeV, hadrones cargados. Unidades: "
    "mb/GeV^2 (pT en GeV).",
    "stat = estadística; sys = suma en cuadratura de todas las fuentes "
    "sistemáticas de HEPData excepto la luminosidad;",
    "lumi = incertidumbre de la luminosidad pp (1.9 %), totalmente "
    "correlacionada en pT; sys_total_con_lumi = sys (+) lumi.",
    "Todas las incertidumbres son absolutas y simétricas.",
]


def leer_tabla(n):
    """Lee la tabla ``n`` de HEPData.

    Devuelve ``(meta, cabecera, filas)``: los calificadores de la cabecera
    del archivo (centralidad, |eta|, observable...), los nombres de las
    columnas y las filas de datos como listas de texto.
    """
    ruta = os.path.join(DIR_TABLAS_HEPDATA, f"ins2601282_v2_Table{n}.csv")
    with open(ruta, encoding="utf-8") as f:
        lineas = f.read().splitlines()
    meta = {}
    for linea in lineas:
        if not linea.startswith("#: "):
            continue
        partes = linea[3:].split(",,,")
        if len(partes) == 2:
            # Algunos intervalos vienen como "0.0 - 0.2" y otros como
            # "0.0-0.2": se unifican a la forma sin espacios.
            valor = partes[1].strip().replace(" - ", "-")
            meta[partes[0].strip()] = valor
        elif ":" in linea[3:]:
            clave, valor = linea[3:].split(":", 1)
            meta[clave.strip()] = valor.strip()
    inicio = [k for k, x in enumerate(lineas) if x.startswith("PT [GeV]")][0]
    lector = csv.reader(lineas[inicio:])
    cabecera = next(lector)
    filas = []
    for fila in lector:
        if not fila or fila[0].startswith("#"):
            break
        filas.append(fila)
    return meta, cabecera, filas


def desglosar(cabecera, fila):
    """Devuelve el valor, su error estadístico y sus sistemáticas.

    Las sistemáticas se devuelven en un diccionario {fuente: valor}. Se
    comprueba que todas las incertidumbres de HEPData son simétricas.
    """
    valor = float(fila[3])
    stat = float(fila[4])
    assert abs(stat + float(fila[5])) <= 1e-6 * max(1, abs(stat))
    sistematicas = {}
    for j in range(6, len(cabecera), 2):
        fuente = cabecera[j].replace("syst, ", "").rstrip(" +")
        mas, menos = float(fila[j]), float(fila[j + 1])
        assert abs(mas + menos) <= 1e-6 * max(abs(mas), 1e-300) + 1e-300, (
            fuente,
            mas,
            menos,
        )
        sistematicas[fuente] = abs(mas)
    return valor, abs(stat), sistematicas


def cuadratura(*valores):
    """Suma en cuadratura."""
    return math.sqrt(sum(x * x for x in valores))


def escribir_csv(nombre, cabecera, filas, comentarios):
    """Escribe una tabla con sus comentarios (líneas que empiezan por #)."""
    ruta = os.path.join(AQUI, nombre)
    with open(ruta, "w", newline="", encoding="utf-8") as f:
        for comentario in comentarios:
            f.write("# " + comentario + "\n")
        escritor = csv.writer(f)
        escritor.writerow(cabecera)
        for fila in filas:
            escritor.writerow(
                [x if isinstance(x, str) else f"{x:.6g}" for x in fila]
            )
    print("Escrita:", nombre)


def preparar_pp_eta25():
    """Referencia pp en |eta| < 2.5 (Tabla 10)."""
    meta, cabecera, filas = leer_tabla(TABLA_PP_ETA25)
    assert meta["ABS(ETA)"] == "0.0-2.5", meta
    salida = []
    for fila in filas:
        valor, stat, sistematicas = desglosar(cabecera, fila)
        lumi = sistematicas.pop("luminosity")
        sis = cuadratura(*sistematicas.values())
        salida.append(
            [
                float(fila[1]),
                float(fila[2]),
                float(fila[0]),
                valor,
                stat,
                sis,
                lumi,
                cuadratura(sis, lumi),
            ]
        )
    comentarios = [
        "Referencia pp en |eta| < 2.5: Tabla 10 de HEPData (calificador "
        f"ABS(ETA) = 0.0-2.5), table_doi {meta['table_doi']}."
    ]
    escribir_csv(
        "referencia_pp_ATLAS_eta25.csv",
        CABECERA_PP,
        salida,
        comentarios + COMENTARIOS_PP,
    )
    return salida


def preparar_pp_eta1():
    """Referencia pp en |eta| < 1: promedio de cinco franjas de |eta|.

    Como las franjas tienen el mismo ancho, el promedio aritmético de
    d2sigma/dpT deta es exactamente su valor en |eta| < 1. La estadística
    de las franjas es independiente (cuadratura / 5); la sistemática se
    supone totalmente correlacionada entre franjas (promedio lineal), y la
    luminosidad es común (promedio lineal).
    """
    tablas = {}
    for n, eta in TABLAS_PP_FRANJAS_ETA1.items():
        meta, cabecera, filas = leer_tabla(n)
        assert meta["ABS(ETA)"] == eta, (n, meta)
        assert meta["RE"] == "P P --> CHARGED X", (n, meta)
        tablas[n] = (cabecera, filas)
    numeros = list(tablas)
    filas_ref = tablas[numeros[0]][1]
    for n in numeros:
        bordes = [(fila[1], fila[2]) for fila in tablas[n][1]]
        assert bordes == [(fila[1], fila[2]) for fila in filas_ref], n
    n_franjas = len(numeros)
    salida = []
    for k, fila_ref in enumerate(filas_ref):
        valores, stats, sis, lumis = [], [], [], []
        for n in numeros:
            cabecera, filas = tablas[n]
            valor, stat, sistematicas = desglosar(cabecera, filas[k])
            lumis.append(sistematicas.pop("luminosity"))
            valores.append(valor)
            stats.append(stat)
            sis.append(cuadratura(*sistematicas.values()))
        sis_media = sum(sis) / n_franjas
        lumi_media = sum(lumis) / n_franjas
        salida.append(
            [
                float(fila_ref[1]),
                float(fila_ref[2]),
                float(fila_ref[0]),
                sum(valores) / n_franjas,
                cuadratura(*stats) / n_franjas,
                sis_media,
                lumi_media,
                cuadratura(sis_media, lumi_media),
            ]
        )
    comentarios = [
        "Referencia pp en |eta| < 1: promedio aritmético de las 5 franjas "
        "de ancho 0.2 (Tablas 275, 284, 293, 302 y 311 de HEPData).",
        "Como las franjas tienen el mismo ancho, el promedio es exactamente "
        "d2sigma/dpT deta en |eta| < 1.",
        "stat: suma en cuadratura / 5 (franjas independientes). sys: "
        "promedio lineal (correlacionada entre franjas). lumi: promedio "
        "lineal (común a todas las franjas).",
    ]
    escribir_csv(
        "referencia_pp_ATLAS_eta1.csv",
        CABECERA_PP,
        salida,
        comentarios + COMENTARIOS_PP,
    )
    return salida


def preparar_raa_publicado(pp_eta25):
    """R_AA publicado en |eta| < 2.5 (Tablas 36-43) y comprobación.

    La comprobación imprime, para cada clase, la máxima diferencia relativa
    entre el R_AA publicado y el cociente de los espectros Pb+Pb / <T_AA>
    (Tablas 11-18) con la referencia pp (Tabla 10).
    """
    pp = {(fila[0], fila[1]): fila[3] for fila in pp_eta25}
    for i, clase in enumerate(CLASES):
        n_raa = PRIMERA_TABLA_RAA + i
        meta, cabecera, filas = leer_tabla(n_raa)
        assert meta["CENTRALITY [pct]"] == clase, (n_raa, meta)
        assert meta["ABS(ETA)"] == "0.0-2.5", (n_raa, meta)
        assert meta["keyword observables"] == "RAA", (n_raa, meta)
        salida = []
        for fila in filas:
            valor, stat, sistematicas = desglosar(cabecera, fila)
            lumi = sistematicas.pop("luminosity")
            taa = sistematicas.pop("TAA")
            sis = cuadratura(*sistematicas.values())
            salida.append(
                [
                    float(fila[1]),
                    float(fila[2]),
                    float(fila[0]),
                    valor,
                    stat,
                    sis,
                    lumi,
                    taa,
                    cuadratura(sis, lumi, taa),
                ]
            )

        meta_pbpb, _, filas_pbpb = leer_tabla(PRIMERA_TABLA_ESPECTRO_PBPB + i)
        assert meta_pbpb["CENTRALITY [pct]"] == clase, meta_pbpb
        assert meta_pbpb["ABS(ETA)"] == "0.0-2.5", meta_pbpb
        espectro = {
            (float(fila[1]), float(fila[2])): float(fila[3])
            for fila in filas_pbpb
        }
        comunes = [
            fila
            for fila in salida
            if (fila[0], fila[1]) in pp and (fila[0], fila[1]) in espectro
        ]
        diferencia = max(
            abs(espectro[(f[0], f[1])] / pp[(f[0], f[1])] / f[3] - 1)
            for f in comunes
        )
        print(
            f"  {clase} %: {len(salida)} intervalos, "
            f"pT {salida[0][0]:.3g}-{salida[-1][1]:.3g} GeV; "
            f"(Pb+Pb/<T_AA>)/pp frente a R_AA: máx. dif. = {diferencia:.1e}"
        )
        comentarios = [
            "R_AA de hadrones cargados publicado por ATLAS, Pb+Pb "
            f"sqrt(s_NN) = 5.02 TeV, centralidad {clase} %, |eta| < 2.5.",
            f"Fuente: HEPData ins2601282 v2, Tabla {n_raa} (table_doi "
            f"{meta['table_doi']}); calificadores ABS(ETA) = "
            f"{meta['ABS(ETA)']}, CENTRALITY = {meta['CENTRALITY [pct]']}.",
            "Artículo: ATLAS, JHEP 07 (2023) 074, Fig. 12. Incertidumbres "
            "absolutas y simétricas.",
            "sys = cuadratura de todas las fuentes salvo la luminosidad pp "
            "y <T_AA>; lumi_pp = 1.9 %; TAA = incertidumbre de <T_AA> de "
            "la clase;",
            "sys_total = sys (+) lumi_pp (+) TAA. lumi_pp y TAA son "
            "globales (correlacionadas en pT).",
        ]
        nombre = f"RAA_ATLAS_publicado_{clase.replace('-', '_')}.csv"
        escribir_csv(nombre, CABECERA_RAA, salida, comentarios)


def main():
    """Genera todas las tablas de referencia."""
    pp_eta25 = preparar_pp_eta25()
    preparar_pp_eta1()
    preparar_raa_publicado(pp_eta25)


if __name__ == "__main__":
    main()
