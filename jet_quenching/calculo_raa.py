"""R_AA de hadrones cargados con la referencia pp de ATLAS.

Entradas
    histogramas/histogramas_finos_totales.npz
        Histogramas de trazas (ver ``lectura_trazas.py``).
    hepdata/referencia_pp_ATLAS_eta25.csv
        Referencia pp en |eta| < 2.5 (HEPData ins2601282, Tabla 10).
    hepdata/referencia_pp_ATLAS_eta1.csv
        Referencia pp en |eta| < 1 (promedio de las Tablas 275, 284, 293,
        302 y 311).
    hepdata/TAA_ATLAS.csv
        <T_AA> por clase de centralidad (Tabla 2 del artículo).
    hepdata/RAA_ATLAS_publicado_<clase>.csv
        R_AA publicado en |eta| < 2.5 (Tablas 36-43).
    hepdata/originales/ins2601282_v2_Table<N>.csv
        Espectros Pb+Pb divididos por <T_AA> (Tablas 11-18 y, por franja de
        |eta|, 276-319).

Fórmulas
    Rendimiento por evento [GeV^-2]:

        Y = N / (N_evt 2 pi pT_centro Delta_eta Delta_pT)

    con pT_centro el punto medio del intervalo, la misma convención que usa
    HEPData en la referencia pp y en los espectros Pb+Pb; así el factor
    1/(2 pi pT) se cancela exactamente en el cociente.

        R_AA = Y / (<T_AA> E d3sigma_pp/dp3)

    con <T_AA> en mb^-1 y la referencia en mb GeV^-2.

Incertidumbres
    estadística: Poisson(N) (+) estadística de la referencia pp;
    sistemática pp: punto a punto de la referencia, sin luminosidad;
    global: <T_AA> (+) luminosidad pp (1.9 %), común a todos los puntos;
    trazas falsas: unilateral, hacia abajo (``agregar_sistematica_falsas``).

Referencia: ATLAS Collaboration, JHEP 07 (2023) 074; HEPData ins2601282.
"""

import os

import numpy as np
import pandas as pd

from histogramas_finos import HistogramasFinos

AQUI = os.path.dirname(os.path.abspath(__file__))
DIR_HEPDATA = os.path.join(AQUI, "hepdata")

# Clases de centralidad [%] de la medición de ATLAS
CLASES = [
    (0, 5),
    (5, 10),
    (10, 20),
    (20, 30),
    (30, 40),
    (40, 50),
    (50, 60),
    (60, 80),
]
# Regiones de |eta|: etiqueta -> (|eta| mínimo, |eta| máximo, referencia pp)
RANGOS_ETA = {
    "|eta|<2.5": (0.0, 2.5, "referencia_pp_ATLAS_eta25.csv"),
    "|eta|<1": (0.0, 1.0, "referencia_pp_ATLAS_eta1.csv"),
}
# Tablas de HEPData con los espectros Pb+Pb / <T_AA>
TABLA_ESPECTRO_PBPB = {cl: 11 + i for i, cl in enumerate(CLASES)}
FRANJAS_ETA_1 = ["0.0-0.2", "0.2-0.4", "0.4-0.6", "0.6-0.8", "0.8-1.0"]
PRIMERA_TABLA_FRANJAS = 276  # franja k, clase i: tabla 276 + 9 k + i

# Sistemática por trazas falsas
PT_AJUSTE_FALSAS = 47.5  # GeV; por encima se ajusta la componente de falsas
INCERT_REL_FALSAS = 0.5  # incertidumbre relativa de esa componente

# Rango válido
PT_MIN_VALIDO = 0.575  # GeV; ver ``rango_valido``
PT_MIN_CRITERIOS = 4.45  # GeV; el límite superior se busca desde aquí
FRAC_FALSAS_MAX = 0.25  # fracción máxima admitida de trazas falsas
EXCESO_MIN = 0.20  # exceso relativo mínimo sobre el R_AA publicado
N_SIGMA_EXCESO = 3.0  # significancia mínima de ese exceso
N_ESPERADAS_MIN = 10.0  # partículas reales esperadas, como mínimo


def leer_csv(nombre):
    """Lee una tabla de ``hepdata/`` (las líneas con ``#`` son comentarios)."""
    return pd.read_csv(os.path.join(DIR_HEPDATA, nombre), comment="#")


def leer_taa():
    """Devuelve <T_AA> [mb^-1] y su incertidumbre por clase de centralidad."""
    tabla = leer_csv("TAA_ATLAS.csv")
    taa = {}
    for _, r in tabla.iterrows():
        clase = r["clase_centralidad"].replace("%", "").split("-")
        lo, hi = (int(x) for x in clase)
        taa[(lo, hi)] = dict(
            TAA=float(r["TAA_mb-1"]),
            err_rel=float(r["error_rel_HEPData"]),
            err_art=float(r["error_mb-1"]),
        )
    return taa


def leer_raa_publicado(cl):
    """R_AA publicado por ATLAS en |eta| < 2.5 para la clase ``cl``.

    Añade la columna ``err_pp``: error punto a punto (estadístico (+)
    sistemático, sin luminosidad ni <T_AA>).
    """
    d = leer_csv(f"RAA_ATLAS_publicado_{cl[0]}_{cl[1]}.csv")
    d["err_pp"] = np.hypot(d.stat, d.sys)
    return d


def _leer_tabla_pbpb(n, cl, eta_txt):
    """Lee una tabla original de HEPData con un espectro Pb+Pb / <T_AA>.

    Comprueba en la cabecera que la tabla ``n`` corresponde a la clase de
    centralidad y a la franja de |eta| esperadas.
    """
    ruta = os.path.join(
        DIR_HEPDATA, "originales", f"ins2601282_v2_Table{n}.csv"
    )
    with open(ruta, encoding="utf-8") as f:
        texto = f.read().replace(" - ", "-")
    assert f"CENTRALITY [pct],,,{cl[0]}-{cl[1]}" in texto, (n, cl)
    assert f"ABS(ETA),,,{eta_txt}" in texto, (n, eta_txt)
    d = pd.read_csv(ruta, comment="#")
    cols_sys = [
        c
        for c in d.columns
        if c.startswith("syst") and c.endswith("+") and "TAA" not in c
    ]
    return pd.DataFrame(
        dict(
            pt_lo=d.iloc[:, 1].round(4),
            pt_hi=d.iloc[:, 2].round(4),
            v=d.iloc[:, 3],
            stat=d.iloc[:, 4],
            sys=np.sqrt((d[cols_sys] ** 2).sum(axis=1)),
        )
    )


def leer_espectro_pbpb(cl, eta_hi=2.5):
    """Espectro Pb+Pb de ATLAS dividido por <T_AA> [mb GeV^-2].

    Devuelve el valor y su error punto a punto (estadístico (+) sistemático,
    sin <T_AA>), indexados por los bordes del intervalo de pT.

    En |eta| < 2.5 se leen las Tablas 11-18. En |eta| < 1 se promedian las
    cinco franjas de ancho 0.2: la estadística se combina en cuadratura
    (franjas independientes) y la sistemática con un promedio lineal
    (correlacionada entre franjas), igual que en la referencia pp.
    """
    i = CLASES.index(cl)
    if np.isclose(eta_hi, 2.5):
        d = _leer_tabla_pbpb(TABLA_ESPECTRO_PBPB[cl], cl, "0.0-2.5")
        d["err"] = np.hypot(d.stat, d.sys)
        d = d.set_index(["pt_lo", "pt_hi"])[["v", "err"]]
        return d.rename(columns={"v": "Y_sobre_TAA"})
    franjas = [
        _leer_tabla_pbpb(PRIMERA_TABLA_FRANJAS + 9 * k + i, cl, eta_txt)
        .set_index(["pt_lo", "pt_hi"])
        for k, eta_txt in enumerate(FRANJAS_ETA_1)
    ]  # fmt: skip
    comunes = franjas[0].index
    for d in franjas[1:]:
        comunes = comunes.intersection(d.index)
    v = sum(d.loc[comunes, "v"] for d in franjas) / 5
    stat = np.sqrt(sum(d.loc[comunes, "stat"] ** 2 for d in franjas)) / 5
    sis = sum(d.loc[comunes, "sys"] for d in franjas) / 5
    return pd.DataFrame(
        dict(Y_sobre_TAA=v, err=np.hypot(stat, sis)), index=comunes
    )


def calcular(archivo_npz=None):
    """Calcula el rendimiento y el R_AA en todos los intervalos.

    Devuelve una tabla con una fila por región de |eta|, clase de
    centralidad, selección (``sin_calidad`` o ``con_calidad``) e intervalo
    de pT de la referencia. Incluye, como comparación, el R_AA publicado
    por ATLAS (|eta| < 2.5) y el R_AA de ATLAS construido en la misma
    región de |eta| con sus espectros publicados (``RAA_ATLAS_mismo_eta``).
    """
    if archivo_npz:
        finos = HistogramasFinos(archivo_npz)
    else:
        finos = HistogramasFinos()
    taa = leer_taa()
    filas = []
    for etiqueta_eta, (e_lo, e_hi, archivo_pp) in RANGOS_ETA.items():
        pp = leer_csv(archivo_pp)
        bordes = np.r_[pp.pt_lo_GeV.values, pp.pt_hi_GeV.values[-1]]
        assert np.allclose(bordes[1:-1], pp.pt_hi_GeV.values[:-1]), (
            "Intervalos pp no contiguos"
        )
        dpt = np.diff(bordes)
        deta = 2 * (e_hi - e_lo)
        y_pp = pp.valor_mb_GeV2.values
        ptc = 0.5 * (bordes[:-1] + bordes[1:])
        for cl in CLASES:
            raa_pub = leer_raa_publicado(cl)
            raa_pub = raa_pub.set_index(["pt_lo_GeV", "pt_hi_GeV"])
            espectro = leer_espectro_pbpb(cl, e_hi)
            t = taa[cl]
            for version in ("sin", "con"):
                n, s = finos.trazas(
                    cl[0],
                    cl[1],
                    bordes,
                    version=version,
                    eta_lo=e_lo,
                    eta_hi=e_hi,
                )
                nevt = finos.nevt(cl[0], cl[1], version)
                norm = nevt * 2 * np.pi * deta * dpt
                y = n / (norm * ptc)
                nan = np.full_like(y, np.nan)
                rel_poisson = np.divide(
                    1.0, np.sqrt(n), out=nan.copy(), where=n > 0
                )
                y_stat = np.divide(y, np.sqrt(n), out=nan.copy(), where=n > 0)
                inv_pt = np.divide(s, n, out=nan.copy(), where=n > 0)
                raa = y / (t["TAA"] * y_pp)
                raa_stat = raa * np.hypot(
                    rel_poisson, pp.stat_mb_GeV2.values / y_pp
                )
                raa_sys = raa * pp.sys_mb_GeV2.values / y_pp
                for j in range(len(dpt)):
                    k = (round(bordes[j], 4), round(bordes[j + 1], 4))
                    rp = raa_pub.loc[k] if k in raa_pub.index else None
                    ep = espectro.loc[k] if k in espectro.index else None
                    r_pub = float(rp.RAA) if rp is not None else np.nan
                    # Partículas reales esperadas si el R_AA fuera el
                    # publicado por ATLAS (|eta| < 2.5)
                    y_esperado = t["TAA"] * y_pp[j] * r_pub
                    n_esperadas = y_esperado * norm[j] * ptc[j]
                    filas.append(
                        dict(
                            eta=etiqueta_eta,
                            clase=f"{cl[0]}-{cl[1]}%",
                            version=f"{version}_calidad",
                            pt_lo=bordes[j],
                            pt_hi=bordes[j + 1],
                            N=int(n[j]),
                            Nevt=nevt,
                            inv_pt_medio=inv_pt[j],
                            inv_pt_centro=2.0 / (bordes[j] + bordes[j + 1]),
                            Y=y[j],
                            Y_stat=y_stat[j],
                            Y_pp_mb=y_pp[j],
                            TAA_mb=t["TAA"],
                            Y_ATLAS_PbPb=(t["TAA"] * float(ep.Y_sobre_TAA))
                            if ep is not None
                            else np.nan,
                            Y_ATLAS_PbPb_err=(t["TAA"] * float(ep.err))
                            if ep is not None
                            else np.nan,
                            N_esperadas_ATLAS=n_esperadas,
                            RAA=raa[j],
                            RAA_stat=raa_stat[j],
                            RAA_sys_pp=raa_sys[j],
                            RAA_ATLAS_pub=r_pub,
                            RAA_ATLAS_pub_err=float(rp.err_pp)
                            if rp is not None
                            else np.nan,
                            # R_AA de ATLAS en la misma región de |eta|,
                            # con sus espectros publicados (control)
                            RAA_ATLAS_mismo_eta=(
                                float(ep.Y_sobre_TAA) / y_pp[j]
                            )
                            if ep is not None
                            else np.nan,
                            global_TAA=t["err_rel"],
                            global_lumi=float(
                                pp.lumi_mb_GeV2.values[j] / y_pp[j]
                            ),
                        )
                    )
    tabla = pd.DataFrame(filas)
    tabla["cociente_vs_ATLAS"] = tabla.RAA / tabla.RAA_ATLAS_pub
    return agregar_sistematica_falsas(tabla)


def agregar_sistematica_falsas(tabla):
    """Estima la contaminación por trazas falsas y su sistemática.

    A pT alto, la mala reconstrucción de trazas de bajo momento produce
    trazas falsas con una distribución aproximadamente plana en q/p, es
    decir, un número por intervalo proporcional a 1/pT_lo - 1/pT_hi. Como
    el espectro real cae muy rápido, esa componente domina a pT alto. Su
    normalización ``C_falsas`` se ajusta por encima de ``PT_AJUSTE_FALSAS``
    como el exceso de trazas observadas sobre las partículas reales
    esperadas según el R_AA publicado, y se extrapola hacia abajo.

    Columnas añadidas: ``C_falsas``; ``frac_falsas``, fracción estimada de
    trazas falsas en cada intervalo; y ``sys_dn_falsas``, sistemática
    unilateral hacia abajo del R_AA, igual a la corrección más su
    incertidumbre: (1 + INCERT_REL_FALSAS) * frac_falsas * R_AA. El valor
    central del R_AA no se corrige.
    """
    tabla = tabla.copy()
    tabla["C_falsas"] = np.nan
    tabla["frac_falsas"] = 0.0
    tabla["sys_dn_falsas"] = 0.0
    for _, g in tabla.groupby(["eta", "clase", "version"]):
        g = g.sort_values("pt_lo")
        d_inv = 1 / g.pt_lo.values - 1 / g.pt_hi.values
        alto = (g.pt_lo.values >= PT_AJUSTE_FALSAS - 1e-9) & np.isfinite(
            g.N_esperadas_ATLAS.values
        )
        exceso = g.N.values[alto] - g.N_esperadas_ATLAS.values[alto]
        c_falsas = max(exceso.sum() / d_inv[alto].sum(), 0.0)
        n = g.N.values.astype(float)
        frac = np.clip(
            np.divide(c_falsas * d_inv, n, out=np.zeros_like(n), where=n > 0),
            0,
            1,
        )
        tabla.loc[g.index, "C_falsas"] = c_falsas
        tabla.loc[g.index, "frac_falsas"] = frac
        tabla.loc[g.index, "sys_dn_falsas"] = (
            (1 + INCERT_REL_FALSAS) * frac * g.RAA.values
        )
    return tabla


def rango_valido(tabla, eta="|eta|<2.5", version="con_calidad"):
    """Rango de pT en el que el R_AA de cada clase es fiable.

    Límite inferior, ``PT_MIN_VALIDO``: los archivos solo guardan trazas con
    pT > 0.5 GeV y el intervalo 0.5-0.575 GeV queda afectado por ese umbral.

    Límite superior: el último intervalo (desde ``PT_MIN_CRITERIOS``) antes
    del primero que cumpla alguna de estas condiciones:

    (a) la fracción estimada de trazas falsas supera ``FRAC_FALSAS_MAX``;
    (b) tras restar las trazas falsas, el R_AA supera al publicado en más
        de ``EXCESO_MIN`` y con más de ``N_SIGMA_EXCESO`` desviaciones:

            q1 = R_AA (1 - f) / R_AA(publ.),    q = R_AA / R_AA(publ.)
            sigma1^2 = (q1 estad./R_AA)^2 + (q1 err. publ./R_AA publ.)^2
                       + (INCERT_REL_FALSAS f q)^2

        El último término es la incertidumbre de la resta de falsas. No se
        incluye la sistemática de la referencia pp porque es la misma
        medición que usa el R_AA publicado y se cancela en el cociente;
    (c) se esperan menos de ``N_ESPERADAS_MIN`` partículas reales.
    """
    filas = []
    seleccion = tabla[(tabla.eta == eta) & (tabla.version == version)]
    for clase, g in seleccion.groupby("clase", sort=False):
        g = g.sort_values("pt_lo")
        pt_max, motivo = None, ""
        for _, r in g[g.pt_lo >= PT_MIN_CRITERIOS].iterrows():
            intervalo = f"{r.pt_lo:g}-{r.pt_hi:g} GeV"
            if not (r.N_esperadas_ATLAS >= N_ESPERADAS_MIN):
                motivo = (
                    f"N esperadas = {r.N_esperadas_ATLAS:.1f} < "
                    f"{N_ESPERADAS_MIN:g} en {intervalo}"
                )
                break
            if r.frac_falsas > FRAC_FALSAS_MAX:
                motivo = f"falsas {100 * r.frac_falsas:.0f} % en {intervalo}"
                break
            q = r.cociente_vs_ATLAS
            q1 = q * (1 - r.frac_falsas)
            rel_stat = r.RAA_stat / r.RAA if r.RAA > 0 else 1.0
            sigma1 = np.sqrt(
                (q1 * rel_stat) ** 2
                + (q1 * r.RAA_ATLAS_pub_err / r.RAA_ATLAS_pub) ** 2
                + (INCERT_REL_FALSAS * r.frac_falsas * q) ** 2
            )
            if q1 - 1 > EXCESO_MIN and (q1 - 1) > N_SIGMA_EXCESO * sigma1:
                motivo = (
                    f"exceso {100 * (q1 - 1):+.0f} % tras restar falsas "
                    f"({(q1 - 1) / sigma1:.1f} sigma) en {intervalo}"
                )
                break
            pt_max = r.pt_hi
        filas.append(
            dict(
                eta=eta,
                clase=clase,
                pt_min=PT_MIN_VALIDO,
                pt_max=pt_max,
                primer_intervalo_excluido=motivo,
            )
        )
    return pd.DataFrame(filas)


def cociente_medio(tabla, regiones, eta="|eta|<2.5", version="con_calidad"):
    """Cociente medio R_AA / R_AA(ATLAS publ.) por clase y región de pT."""
    t = tabla[(tabla.eta == eta) & (tabla.version == version)]
    columnas = {}
    for lo, hi in regiones:
        s = t[(t.pt_lo >= lo - 1e-9) & (t.pt_hi <= hi + 1e-9)]
        media = s.groupby("clase", sort=False)["cociente_vs_ATLAS"].mean()
        columnas[f"{lo:g}-{hi:g}"] = media
    return pd.DataFrame(columnas)
