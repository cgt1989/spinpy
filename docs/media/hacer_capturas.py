# -*- coding: utf-8 -*-
"""Capturas estaticas de la interfaz para la web del proyecto (docs/index.html).

LO QUE SE VE ES LO QUE EL PROGRAMA HACE
  Igual que `hacer_medios.py`, las imagenes no son dibujos: se abre el visor
  de verdad, se le carga un VOI, se pulsan sus propios botones y se captura la
  ventana. Si la interfaz cambia, se vuelve a ejecutar.

Escribe en `docs/assets/img/` (los nombres de `docs/figs_guia/` se dejan como
estan: son las capturas que usa el manual). El sufijo es el idioma:

    app_ajustado_<idioma>.png            ventana principal tras ajustar y medir
    app_panel_<idioma>.png               el panel izquierdo completo, de arriba abajo
    app_metodos_comparativa_<idioma>.png "Ajustar con todos los metodos", con
                                         una pestana por familia
    app_todas_<idioma>.png               modo "Todas": el VOI y las tres
                                         familias ajustadas, en la misma ventana

Usa el VOI porcino de `datos/porcino_koria2020/` (CC BY 4.0), que esta en el
repositorio, para que se puedan regenerar sin datos externos.

Uso (raiz del repositorio; en un servidor sin pantalla, bajo Xvfb con GLX):

    xvfb-run -a -s "-screen 0 1920x1200x24 +extension GLX" \\
        python docs/media/hacer_capturas.py [--idioma es|en] [--voi ruta.mat] \\
            [--solo ajustado|panel|metodos|todas]
"""
from pathlib import Path
import argparse
import sys
import time

import pyvista as pv
from PIL import Image

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[1]
SALIDA = RAIZ / "docs" / "assets" / "img"
VOI_DEFECTO = RAIZ / "datos" / "porcino_koria2020" / "VOI_C1.mat"
sys.path.insert(0, str(RAIZ))


def _a_pil(pix):
    from PyQt5 import QtCore
    buf = QtCore.QBuffer()
    buf.open(QtCore.QIODevice.WriteOnly)
    pix.save(buf, "PNG")
    import io
    return Image.open(io.BytesIO(bytes(buf.data()))).convert("RGB")


class Captura:
    def __init__(self, voi, idioma="en", ancho=1600, alto=940):
        from PyQt5 import QtWidgets
        import visor
        pv.set_plot_theme("document")
        self.QtWidgets = QtWidgets
        self.app = QtWidgets.QApplication.instance() or \
            QtWidgets.QApplication(sys.argv)
        v = visor.Visor()
        v.cambiar_idioma(idioma, guardar=False)
        v._mostrar = lambda d: (None if callable(d) else d.deleteLater())
        v._confirmar_orientacion = lambda: True
        v.resize(ancho, alto)
        v.move(0, 0)
        v.show()
        v.raise_()
        v.activateWindow()
        self.v, self.voi, self.idioma = v, str(voi), idioma
        self.esperar(2.0)

    def esperar(self, minimo=0.2):
        t0 = time.time()
        while ((self.v.hilo is not None and self.v.hilo.isRunning())
               or time.time() - t0 < minimo):
            self.app.processEvents()
            time.sleep(0.02)
        for _ in range(5):
            self.app.processEvents()

    def ventana(self, w=None):
        w = w or self.v
        return _a_pil(self.app.primaryScreen().grabWindow(int(w.winId())))

    def preparar(self):
        """Carga el VOI, ajusta (metodo completo) y mide."""
        v = self.v
        v.cargar_voi(self.voi)
        self.esperar(1.0)
        v.ajustar()
        t0 = time.time()
        while v.hilo is not None and v.hilo.isRunning():
            self.esperar(0.2)
        self.esperar(1.0)
        v.medir()
        self.esperar(1.0)
        print(f"ajuste y medida: {time.time() - t0:.0f} s")

    def ajustado(self):
        self.ventana().save(SALIDA / f"app_ajustado_{self.idioma}.png", optimize=True)

    def panel(self):
        """El contenido del panel de mandos, sin recortar por el desplazamiento."""
        sa = self.v.findChild(self.QtWidgets.QScrollArea)
        w = sa.widget()
        w.adjustSize()
        self.esperar(0.3)
        _a_pil(w.grab()).save(SALIDA / f"app_panel_{self.idioma}.png", optimize=True)

    def metodos(self, claves=None, espera_max=5400):
        """Abre `Fit with ALL methods` con las familias activas y captura la
        comparativa cuando termina el ultimo metodo."""
        from PyQt5 import QtCore
        import dialogo_metodos
        v = self.v
        hecho = {"d": None}
        # Modo «Todas»: una pestana de comparativa por familia.
        v.cmb_familia.setCurrentIndex(3)
        self.esperar(3.0)

        def exec_(d):
            d.resize(1700, 900)
            d.show()
            d.raise_()
            t0 = time.time()
            while (d.pila.currentIndex() != 1
                   and time.time() - t0 < espera_max):
                self.app.processEvents()
                time.sleep(0.05)
            self.esperar(3.0)
            hecho["d"] = d
            self.ventana(d).save(SALIDA / f"app_metodos_comparativa_{self.idioma}.png",
                                 optimize=True)
            return self.QtWidgets.QDialog.Rejected     # no se elige nada

        dialogo_metodos.DialogoMetodos.exec_ = exec_
        v.ajustar_todos()
        d = hecho["d"]
        if d is not None:
            print({f: list(r) for f, r in d.resultados.items()})
        return d


    def todas(self):
        """Modo «Todas»: se ajustan las tres familias al mismo VOI y se miden;
        la ventana ensena el VOI y los tres candidatos, con una columna de la
        tabla por familia."""
        v = self.v
        v.cargar_voi(self.voi)
        self.esperar(1.0)
        v.cmb_familia.setCurrentIndex(3)
        self.esperar(3.0)
        t0 = time.time()
        v.ajustar()
        while v.hilo is not None and v.hilo.isRunning():
            self.esperar(0.2)
        self.esperar(1.0)
        v.medir()
        self.esperar(2.0)
        print(f"ajuste de las tres familias y medida: {time.time() - t0:.0f} s")
        self.ventana().save(SALIDA / f"app_todas_{self.idioma}.png",
                            optimize=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--voi", default=str(VOI_DEFECTO))
    ap.add_argument("--idioma", choices=["es", "en"], default="en")
    ap.add_argument("--solo", choices=["ajustado", "panel", "metodos", "todas"],
                    default=None)
    a = ap.parse_args()
    SALIDA.mkdir(parents=True, exist_ok=True)
    if a.solo != "todas":
        c = Captura(a.voi, a.idioma)
        try:
            if a.solo in (None, "ajustado", "panel"):
                c.preparar()
                c.ajustado()
                c.panel()
            if a.solo in (None, "metodos"):
                if a.solo == "metodos":
                    c.v.cargar_voi(c.voi)
                    c.esperar(1.0)
                c.metodos()
        finally:
            c.v.close()
    if a.solo in (None, "todas"):
        c = Captura(a.voi, a.idioma, ancho=1900, alto=1000)
        try:
            c.todas()
        finally:
            c.v.close()


if __name__ == "__main__":
    main()
