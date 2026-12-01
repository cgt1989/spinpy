# -*- coding: utf-8 -*-
"""
dialogo_instalar.py — Ventana «Instalar librerías…»: la familia level-set foam
                      y los motores FEM opcionales, con un clic.

Que hace: lista el catalogo de `spinpy.instalar`, dice cuales estan instaladas
y lanza `python -m pip install` (con el MISMO interprete que corre spinpy, para
que las librerias queden donde spinpy y sus procesos hijos las ven), mostrando
la salida de pip en directo. Al terminar avisa a la ventana principal con la
senal `instaladas`, que refresca el selector de familia y la lista de motores
sin reiniciar.

Decisiones:
  * Un proceso de pip POR libreria, uno detras de otro, y no una sola orden con
    todas: si una falla (SfePy compila desde el codigo fuente y sin compilador
    no puede), las demas se instalan igual.
  * QProcess y no un hilo con subprocess: la salida llega por senales, la
    ventana sigue respondiendo y «Detener» termina el proceso de verdad.
  * morphoGen es GPL-3.0-or-later y el nucleo de spinpy es MIT. Antes de
    instalarlo se pide confirmacion explicita: quien redistribuya spinpy junto
    con ella queda sujeto a la GPL sobre la obra combinada.
  * En el ejecutable empaquetado no hay pip: la ventana lista el estado y
    explica como instalar desde el codigo fuente, sin ofrecer un boton que no
    puede funcionar.
"""
from __future__ import annotations

import sys
from pathlib import Path

from PyQt5 import QtCore, QtGui, QtWidgets

sys.path.insert(0, str(Path(__file__).resolve().parent))
from spinpy import instalar                                  # noqa: E402
from spinpy.idioma import _                                  # noqa: E402
from spinpy.pantalla import DialogoAjustable                 # noqa: E402

_COL_MARCA, _COL_NOMBRE, _COL_USO, _COL_LIC, _COL_ESTADO = range(5)


class DialogoInstalar(DialogoAjustable):
    """Instala las librerias opcionales. Emite `instaladas(list)` con las
    claves que quedaron instaladas en esta sesion."""

    instaladas = QtCore.pyqtSignal(list)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle(_("Instalar librerías"))
        self.resize(940, 640)
        self._proc = None
        self._cola = []
        self._salida = ""
        self._nuevas = []
        self._fallidas = []
        self._cancelado = False
        self._reiniciar = False
        self._actual = None

        lay = QtWidgets.QVBoxLayout(self)
        intro = QtWidgets.QLabel(_(
            "Librerías opcionales de spinpy. Sin ellas la aplicación funciona "
            "igual, pero la familia level-set foam sale desactivada y solo "
            "aparece el motor FEM de la app. Marque las que quiera y pulse "
            "«Instalar»."))
        intro.setWordWrap(True)
        lay.addWidget(intro)

        self.tabla = QtWidgets.QTableWidget(len(instalar.PAQUETES), 5)
        self.tabla.setHorizontalHeaderLabels(
            ["", _("Librería"), _("Para qué sirve"), _("Licencia"),
             _("Estado")])
        self.tabla.verticalHeader().setVisible(False)
        self.tabla.setSelectionMode(QtWidgets.QAbstractItemView.NoSelection)
        self.tabla.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.tabla.setWordWrap(True)
        h = self.tabla.horizontalHeader()
        h.setSectionResizeMode(_COL_MARCA, QtWidgets.QHeaderView.ResizeToContents)
        h.setSectionResizeMode(_COL_NOMBRE, QtWidgets.QHeaderView.ResizeToContents)
        h.setSectionResizeMode(_COL_USO, QtWidgets.QHeaderView.Stretch)
        h.setSectionResizeMode(_COL_LIC, QtWidgets.QHeaderView.ResizeToContents)
        h.setSectionResizeMode(_COL_ESTADO, QtWidgets.QHeaderView.ResizeToContents)
        self._marcas = {}
        for i, p in enumerate(instalar.PAQUETES):
            cb = QtWidgets.QCheckBox()
            cb.stateChanged.connect(self._actualizar_botones)
            contenedor = QtWidgets.QWidget()
            cl = QtWidgets.QHBoxLayout(contenedor)
            cl.setContentsMargins(8, 0, 4, 0)
            cl.addWidget(cb)
            self.tabla.setCellWidget(i, _COL_MARCA, contenedor)
            self._marcas[p.clave] = cb
            self.tabla.setItem(i, _COL_NOMBRE,
                               QtWidgets.QTableWidgetItem(p.etiqueta))
            it = QtWidgets.QTableWidgetItem(_(p.para_que))
            it.setToolTip(_(p.para_que))
            self.tabla.setItem(i, _COL_USO, it)
            self.tabla.setItem(i, _COL_LIC, QtWidgets.QTableWidgetItem(p.licencia))
            self.tabla.setItem(i, _COL_ESTADO, QtWidgets.QTableWidgetItem(""))
        lay.addWidget(self.tabla, 2)

        self.lab_entorno = QtWidgets.QLabel()
        self.lab_entorno.setWordWrap(True)
        self.lab_entorno.setStyleSheet("color:#666; font-size:10px;")
        lay.addWidget(self.lab_entorno)

        self.registro = QtWidgets.QPlainTextEdit()
        self.registro.setReadOnly(True)
        self.registro.setMaximumBlockCount(5000)
        f = QtGui.QFontDatabase.systemFont(QtGui.QFontDatabase.FixedFont)
        f.setPointSize(max(8, f.pointSize() - 1))
        self.registro.setFont(f)
        self.registro.setPlaceholderText(_("La salida de pip aparece aquí."))
        lay.addWidget(self.registro, 3)

        self.barra = QtWidgets.QProgressBar()
        self.barra.setRange(0, 1)
        self.barra.setTextVisible(False)
        self.barra.setMaximumHeight(8)
        lay.addWidget(self.barra)

        pie = QtWidgets.QHBoxLayout()
        self.btn_cerrar = QtWidgets.QPushButton(_("Cerrar"))
        self.btn_cerrar.clicked.connect(self.close)
        pie.addWidget(self.btn_cerrar)
        pie.addStretch(1)
        self.btn_detener = QtWidgets.QPushButton(_("Detener"))
        self.btn_detener.clicked.connect(self._detener)
        self.btn_detener.setEnabled(False)
        pie.addWidget(self.btn_detener)
        self.btn_instalar = QtWidgets.QPushButton(_("Instalar lo marcado"))
        self.btn_instalar.setStyleSheet("font-weight:bold; padding:6px;")
        self.btn_instalar.clicked.connect(self._instalar)
        pie.addWidget(self.btn_instalar)
        lay.addLayout(pie)

        self._refrescar_tabla()

    # -- estado ---------------------------------------------------------------

    def _refrescar_tabla(self):
        """Reescribe la columna de estado y habilita las casillas posibles."""
        for i, p in enumerate(instalar.PAQUETES):
            ya = instalar.instalado(p)
            motivo = None if ya else instalar.motivo_no_instalable(p)
            if ya:
                v = instalar.version(p)
                texto = _("Instalada") + (" (%s)" % v if v else "")
                color = "#1a7f37"
            elif motivo:
                texto = _("No instalable aquí")
                color = "#9a6700"
            else:
                texto = _("No instalada")
                color = "#b62324"
            it = self.tabla.item(i, _COL_ESTADO)
            it.setText(texto)
            it.setForeground(QtGui.QBrush(QtGui.QColor(color)))
            it.setToolTip(motivo or "")
            cb = self._marcas[p.clave]
            posible = (not ya) and motivo is None
            cb.setEnabled(posible)
            if not posible:
                cb.setChecked(False)
            cb.setToolTip("" if posible else
                          (_("Ya está instalada.") if ya else motivo))
        self.tabla.resizeRowsToContents()

        if instalar.empaquetado():
            self.lab_entorno.setText(_(
                "Está usando el ejecutable de spinpy: no puede instalar "
                "librerías. NGSolve y scikit-fem ya vienen incluidos; para "
                "level-set foam o SfePy instale spinpy desde el código "
                "fuente con Python: pip install \"spinpy[todo]\"."))
        else:
            self.lab_entorno.setText(
                _("Se instalará en el Python que ejecuta spinpy: {py} "
                  "(Python {v}).").format(
                    py=sys.executable,
                    v="%d.%d.%d" % sys.version_info[:3]))
        self._actualizar_botones()

    def _marcadas(self):
        return [p.clave for p in instalar.PAQUETES
                if self._marcas[p.clave].isChecked()]

    def _actualizar_botones(self, *_a):
        ocupado = self._proc is not None
        self.btn_instalar.setEnabled(bool(self._marcadas()) and not ocupado)
        self.btn_detener.setEnabled(ocupado)
        for cb in self._marcas.values():
            if ocupado:
                cb.setEnabled(False)

    # -- instalacion ----------------------------------------------------------

    def _instalar(self):
        marcadas = self._marcadas()
        if not marcadas or self._proc is not None:
            return
        for c in marcadas:
            p = instalar.POR_CLAVE[c]
            if p.copyleft and not self._confirmar_licencia(p):
                return
            if p.compila and not self._confirmar_compilacion(p):
                return
        self._cola = list(marcadas)
        self._nuevas, self._fallidas, self._cancelado = [], [], False
        self.registro.clear()
        self.barra.setRange(0, 0)           # indeterminada mientras corre
        self._siguiente()

    def _confirmar_licencia(self, p):
        r = QtWidgets.QMessageBox.question(
            self, _("Licencia de {n}").format(n=p.etiqueta),
            _("{n} se distribuye con licencia {lic}, con copyleft. El núcleo "
              "de spinpy es MIT y no la importa salvo que se elija la "
              "familia, pero quien redistribuya spinpy junto con {n} queda "
              "sujeto a esa licencia sobre la obra combinada.\n\n"
              "¿Instalarla?").format(n=p.etiqueta, lic=p.licencia),
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        return r == QtWidgets.QMessageBox.Yes

    def _confirmar_compilacion(self, p):
        r = QtWidgets.QMessageBox.question(
            self, _("Compilación de {n}").format(n=p.etiqueta),
            _("{n} no siempre tiene ruedas precompiladas: si no las hay para "
              "este Python, pip lo compila desde el código fuente y necesita "
              "un compilador de C/C++ instalado. Puede tardar varios minutos "
              "o fallar.\n\n¿Continuar?").format(n=p.etiqueta),
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        return r == QtWidgets.QMessageBox.Yes

    def _siguiente(self):
        if self._cancelado or not self._cola:
            self._terminar()
            return
        clave = self._cola.pop(0)
        self._actual = clave
        self._salida = ""
        orden = instalar.orden_pip([clave])
        self._escribir("\n$ " + " ".join(orden) + "\n")
        self._proc = QtCore.QProcess(self)
        self._proc.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        env = QtCore.QProcessEnvironment()
        for k, v in instalar.entorno_pip().items():
            env.insert(k, v)
        self._proc.setProcessEnvironment(env)
        self._proc.readyReadStandardOutput.connect(self._leer)
        self._proc.finished.connect(self._fin_proceso)
        self._proc.errorOccurred.connect(self._error_proceso)
        self._proc.start(orden[0], orden[1:])
        self._actualizar_botones()

    def _leer(self):
        if self._proc is None:
            return
        txt = bytes(self._proc.readAllStandardOutput()).decode(
            "utf-8", errors="replace")
        self._salida += txt
        self._escribir(txt)

    def _escribir(self, txt):
        self.registro.moveCursor(QtGui.QTextCursor.End)
        self.registro.insertPlainText(txt)
        self.registro.moveCursor(QtGui.QTextCursor.End)

    def _error_proceso(self, err):
        # `finished` no se emite si el proceso ni siquiera arranco.
        if err == QtCore.QProcess.FailedToStart and self._proc is not None:
            self._escribir(_("\nNo se pudo ejecutar Python para instalar.\n"))
            self._fallidas.append(self._actual)
            self._proc.deleteLater()
            self._proc = None
            self._siguiente()

    def _fin_proceso(self, codigo, _estado):
        self._leer()
        p = instalar.POR_CLAVE[self._actual]
        instalar.refrescar()
        if codigo == 0 and instalar.instalado(p):
            self._nuevas.append(p.clave)
            self._escribir("\n" + _("{n}: instalada.").format(n=p.etiqueta) + "\n")
        else:
            self._fallidas.append(p.clave)
            self._escribir("\n" + _("{n}: no se pudo instalar.").format(
                n=p.etiqueta) + "\n")
        self._reiniciar = (self._reiniciar
                           or instalar.reiniciar_recomendado(self._salida))
        self._proc.deleteLater()
        self._proc = None
        self._siguiente()

    def _detener(self):
        self._cancelado = True
        self._cola = []
        if self._proc is not None:
            self._escribir("\n" + _("Deteniendo…") + "\n")
            self._proc.terminate()
            QtCore.QTimer.singleShot(
                3000, lambda: self._proc is not None and self._proc.kill())

    def _terminar(self):
        self.barra.setRange(0, 1)
        self.barra.setValue(0)
        self._refrescar_tabla()
        if self._nuevas:
            self.instaladas.emit(list(self._nuevas))
        etiquetas = lambda cs: ", ".join(instalar.POR_CLAVE[c].etiqueta for c in cs)
        partes = []
        if self._nuevas:
            partes.append(_("Instaladas: {l}.").format(l=etiquetas(self._nuevas)))
        if self._fallidas:
            partes.append(_("Con error (vea el registro): {l}.").format(
                l=etiquetas(self._fallidas)))
        if self._cancelado:
            partes.append(_("Instalación detenida."))
        if self._nuevas and self._reiniciar:
            partes.append(_(
                "pip cambió paquetes que spinpy ya tenía cargados: reinicie "
                "la aplicación para evitar comportamientos raros."))
        elif self._nuevas:
            partes.append(_("Ya puede usarlas, sin reiniciar."))
        self._escribir("\n" + " ".join(partes) + "\n")
        self._reiniciar = False

    def closeEvent(self, ev):
        if self._proc is not None:
            r = QtWidgets.QMessageBox.question(
                self, _("Instalación en curso"),
                _("Hay una instalación en curso. ¿Detenerla y cerrar?"),
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
                QtWidgets.QMessageBox.No)
            if r != QtWidgets.QMessageBox.Yes:
                ev.ignore()
                return
            self._cancelado = True
            self._cola = []
            proc = self._proc
            proc.kill()
            proc.waitForFinished(3000)
        super().closeEvent(ev)
