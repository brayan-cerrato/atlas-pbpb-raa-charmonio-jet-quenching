"""Reagrupación de los histogramas finos de trazas.

El archivo ``histogramas/histogramas_finos_totales.npz`` (generado por
``lectura_trazas.py``) contiene:

- ``H_sin``, ``H_con``: trazas [centralidad 1 %, franja de |eta|, pT fino],
  sin y con cortes de calidad;
- ``Nevt_sin``, ``Nevt_con``: eventos por intervalo de 1 % de centralidad
  (``con``: con vértice primario dentro de |z| < 150 mm);
- ``PT_FINO``, ``ETA_FINO``, ``CENT_FINO``: bordes de las rejillas.

La clase ``HistogramasFinos`` devuelve, para una clase de centralidad
[lo, hi) y un rango de |eta|, el número de eventos y el número de trazas en
los intervalos de pT pedidos, cuyos bordes deben pertenecer a la rejilla
fina.
"""

import os

import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
ARCHIVO_TOTALES = os.path.join(
    AQUI, "histogramas", "histogramas_finos_totales.npz"
)


class HistogramasFinos:
    """Acceso a los histogramas finos sumados sobre todos los archivos."""

    def __init__(self, archivo=ARCHIVO_TOTALES):
        with np.load(archivo) as datos:
            self.d = {clave: datos[clave] for clave in datos.files}
        self.pt = self.d["PT_FINO"]
        self.eta = self.d["ETA_FINO"]
        self.pt_centro = 0.5 * (self.pt[:-1] + self.pt[1:])

    def _indices_pt(self, bordes):
        """Índices de los bordes pedidos en la rejilla fina de pT."""
        idx = np.searchsorted(self.pt, bordes)
        en_rejilla = (idx < len(self.pt)) & np.isclose(
            self.pt[np.clip(idx, 0, len(self.pt) - 1)], bordes, atol=1e-6
        )
        assert en_rejilla.all(), (
            "Bordes de pT fuera de la rejilla fina: "
            f"{np.asarray(bordes)[~en_rejilla]}"
        )
        return idx

    def _indices_eta(self, eta_lo, eta_hi):
        """Índices de los bordes de |eta| en la rejilla de franjas."""
        i0 = int(np.argmin(abs(self.eta - eta_lo)))
        i1 = int(np.argmin(abs(self.eta - eta_hi)))
        assert np.isclose(self.eta[i0], eta_lo), "|eta| fuera de la rejilla"
        assert np.isclose(self.eta[i1], eta_hi), "|eta| fuera de la rejilla"
        return i0, i1

    def nevt(self, lo, hi, version="con"):
        """Número de eventos con centralidad en [lo, hi) %."""
        return int(self.d[f"Nevt_{version}"][lo:hi].sum())

    def trazas(self, lo, hi, bordes_pt, version="con", eta_lo=0.0, eta_hi=2.5):
        """Trazas por intervalo de pT en una clase y un rango de |eta|.

        Devuelve ``(n, suma_inv_pt)``: el número de trazas y la suma de 1/pT
        (con el centro de cada intervalo fino), que permite calcular <1/pT>
        en cada intervalo.
        """
        h3 = self.d[f"H_{version}"]
        e0, e1 = self._indices_eta(eta_lo, eta_hi)
        h = h3[lo:hi, e0:e1, :].sum(axis=(0, 1)).astype(float)
        idx = self._indices_pt(np.asarray(bordes_pt, float))
        n = np.add.reduceat(h, idx[:-1])[: len(idx) - 1]
        s = np.add.reduceat(h / self.pt_centro, idx[:-1])[: len(idx) - 1]
        # reduceat suma cada tramo hasta el índice siguiente y el último
        # hasta el final del arreglo: ese se calcula hasta su borde superior.
        n[-1] = h[idx[-2] : idx[-1]].sum()
        s[-1] = (h / self.pt_centro)[idx[-2] : idx[-1]].sum()
        return n, s
