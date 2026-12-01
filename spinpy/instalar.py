# -*- coding: utf-8 -*-
"""
instalar.py — Librerias opcionales de spinpy y como instalarlas con pip.

Que resuelve: la tercera familia (level-set foam, morphoGen) y los motores FEM
distintos de la app (NGSolve, scikit-fem, SfePy, FEniCSx) son dependencias
OPCIONALES. Sin ellas spinpy funciona, pero la familia sale desactivada y los
motores no aparecen. Este modulo sabe cuales son, si estan instaladas, si se
pueden instalar desde donde corre el programa y con que orden de pip. La
ventana (`dialogo_instalar.py`) solo lo presenta y lanza el proceso.

No importa Qt ni ninguna de las librerias que cataloga: detectarlas con
`importlib.util.find_spec` y leer su version de los metadatos evita cargar sus
DLL junto a las de VTK y Qt en el proceso de la interfaz (ver
`spinpy.motores.version`).

DONDE NO SE PUEDE INSTALAR
--------------------------
  * Ejecutable empaquetado (PyInstaller): `sys.executable` es el propio
    programa, no un Python, y no hay `pip` al que llamar. NGSolve y
    scikit-fem ya viajan dentro; el resto exige instalar spinpy desde el
    codigo fuente. `puede_instalar()` lo dice con la razon.
  * FEniCSx: solo se distribuye por conda-forge. Se lista, con su orden de
    conda, pero no se instala desde aqui.
"""

from __future__ import annotations

import importlib
import importlib.util
import os
import re
import site
import subprocess
import sys
from typing import NamedTuple, Optional

from .idioma import _


class Paquete(NamedTuple):
    """Ficha de una libreria opcional."""
    clave: str                 # nombre corto, estable
    etiqueta: str              # como se muestra
    grupo: str                 # 'familia' o 'motor'
    para_que: str              # una linea, en espanol (se traduce en la ventana)
    modulo: str                # modulo cuya presencia delata la instalacion
    distribucion: str          # nombre en PyPI (o en conda-forge si no hay pip)
    requisito: Optional[str]   # especificacion que se pasa a pip; None = no es de pip
    licencia: str
    copyleft: bool = False     # True: hay que avisar antes de instalar
    python_minimo: tuple = (3, 10)
    compila: bool = False      # sin ruedas precompiladas: necesita compilador
    conda: Optional[str] = None


#: Mismos requisitos que `pyproject.toml` (extras `level-set` y `fem`). La
#: prueba `test_39_instalar` comprueba que no se desvian.
PAQUETES = (
    Paquete("level-set", "morphoGen (level-set foam)", "familia",
            "Tercera familia de microestructura: espuma de celda abierta como "
            "conjunto de nivel de campos de distancia de elipsoides.",
            "morphogen", "morphogen", "morphogen>=1.1", "GPL-3.0-or-later",
            copyleft=True, python_minimo=(3, 12)),
    Paquete("ngsolve", "NGSolve", "motor",
            "Motor FEM recomendado: malla de ladrillos y TET10, lineal y no "
            "lineal, con Cholesky propio (no necesita MKL).",
            "ngsolve", "ngsolve", "ngsolve>=6.2.2601", "LGPL-2.1"),
    Paquete("skfem", "scikit-fem", "motor",
            "Motor FEM en Python puro: ladrillos y TET10, lineal y no lineal "
            "(lento en no lineal).",
            "skfem", "scikit-fem", "scikit-fem>=11", "BSD-3-Clause"),
    Paquete("sfepy", "SfePy", "motor",
            "Motor FEM: ladrillos y TET10 lineal; no lineal solo con SVK. "
            "Sin ruedas precompiladas en muchas plataformas: pip lo compila.",
            "sfepy", "sfepy", "sfepy", "BSD-3-Clause", compila=True),
    Paquete("fenicsx", "FEniCSx", "motor",
            "Motor FEM: ladrillos y TET10, lineal y no lineal. Solo se "
            "distribuye por conda-forge; no se instala con pip.",
            "dolfinx", "fenics-dolfinx", None, "LGPL-3.0-or-later",
            conda="conda install -c conda-forge fenics-dolfinx"),
)

POR_CLAVE = {p.clave: p for p in PAQUETES}

# Paquetes que la interfaz ya tiene cargados en memoria: si pip los cambia por
# otra version, el proceso en marcha sigue con la antigua y conviene reiniciar.
CARGADOS_POR_LA_INTERFAZ = frozenset({
    "numpy", "scipy", "scikit-image", "pyvista", "vtk", "pyqt5", "pyqt5-qt5",
    "pyqt5-sip", "pyvistaqt", "matplotlib", "pyamg", "pandas", "joblib",
})


def empaquetado():
    """True si corre el ejecutable de PyInstaller y no un Python con pip."""
    return bool(getattr(sys, "frozen", False))


def instalado(paquete):
    """True si la libreria esta en este entorno, sin importarla."""
    p = POR_CLAVE[paquete] if isinstance(paquete, str) else paquete
    importlib.invalidate_caches()
    try:
        return importlib.util.find_spec(p.modulo) is not None
    except (ImportError, ValueError):
        return False


def version(paquete):
    """Version instalada, de los metadatos del paquete; None si no se sabe."""
    p = POR_CLAVE[paquete] if isinstance(paquete, str) else paquete
    try:
        from importlib.metadata import version as _v
        return _v(p.distribucion)
    except Exception:
        return None


def pip_disponible():
    """True si `python -m pip` existe en el interprete que corre spinpy."""
    return importlib.util.find_spec("pip") is not None


def motivo_no_instalable(paquete):
    """Por que `paquete` no se puede instalar aqui, o None si se puede.

    El texto sale ya en el idioma de la interfaz.
    """
    p = POR_CLAVE[paquete] if isinstance(paquete, str) else paquete
    if p.requisito is None:
        if p.conda:
            return _("No se instala con pip. Con conda: {c}").format(c=p.conda)
        return _("No se instala con pip.")
    if empaquetado():
        return _("El ejecutable no puede instalar librerías. Instale spinpy "
                 "desde el código fuente (pip install \"spinpy[todo]\").")
    if sys.version_info < p.python_minimo:
        return _("Necesita Python >= {m} y esto corre con Python {a}.").format(
            m="%d.%d" % p.python_minimo, a="%d.%d" % sys.version_info[:2])
    if not pip_disponible():
        return _("Este Python no tiene pip (python -m ensurepip lo instala).")
    return None


def puede_instalar(paquete):
    return motivo_no_instalable(paquete) is None


def _en_entorno_virtual():
    return (getattr(sys, "base_prefix", sys.prefix) != sys.prefix
            or hasattr(sys, "real_prefix"))


def _site_escribible():
    """True si pip puede escribir en el site-packages del interprete."""
    try:
        rutas = site.getsitepackages()
    except Exception:
        return True
    return any(os.access(r, os.W_OK) for r in rutas if os.path.isdir(r))


def orden_pip(paquetes):
    """Orden completa (lista de argumentos) para instalar `paquetes` con pip.

    Usa el mismo interprete que corre spinpy (`sys.executable -m pip`), de modo
    que las librerias quedan donde spinpy y sus procesos hijos las ven. Si no
    es un entorno virtual y el sitio global no es escribible, anade `--user`
    para no fallar por permisos.
    """
    reqs = []
    for c in paquetes:
        p = POR_CLAVE[c]
        if p.requisito is None:
            raise ValueError("%s no se instala con pip" % p.etiqueta)
        reqs.append(p.requisito)
    if not reqs:
        raise ValueError("No hay nada que instalar")
    orden = [sys.executable, "-m", "pip", "install",
             "--disable-pip-version-check", "--no-input",
             "--progress-bar", "off"]
    if not _en_entorno_virtual() and not _site_escribible():
        orden.append("--user")
    return orden + reqs


def entorno_pip():
    """Variables de entorno del proceso de pip: salida sin buffer y sin
    preguntas, y sin heredar un PYTHONHOME ajeno."""
    env = dict(os.environ)
    env["PYTHONUNBUFFERED"] = "1"
    env["PIP_NO_INPUT"] = "1"
    env.pop("PYTHONHOME", None)
    return env


_INSTALADOS = re.compile(r"^Successfully installed\s+(.*)$", re.M)


def reiniciar_recomendado(salida_pip):
    """True si pip cambio un paquete que la interfaz ya tenia cargado.

    Lee la linea «Successfully installed a-1.0 b-2.0» de pip. Instalar una
    libreria nueva no afecta a lo ya cargado, pero si arrastra una version
    distinta de numpy o scipy, el proceso en marcha sigue con la anterior.
    """
    for m in _INSTALADOS.finditer(salida_pip or ""):
        for tok in m.group(1).split():
            nombre = tok.rsplit("-", 1)[0].lower().replace("_", "-")
            if nombre in CARGADOS_POR_LA_INTERFAZ:
                return True
    return False


def refrescar():
    """Hace visibles las librerias recien instaladas en este proceso."""
    importlib.invalidate_caches()


def estado():
    """[(Paquete, instalado, version)] de todo el catalogo."""
    return [(p, instalado(p), version(p) if instalado(p) else None)
            for p in PAQUETES]


def instalar_ahora(paquetes, tiempo_max=1800):
    """Instala bloqueando. Para scripts y pruebas; la interfaz usa QProcess.

    Devuelve (codigo_de_salida, salida_de_pip).
    """
    r = subprocess.run(orden_pip(paquetes), capture_output=True, text=True,
                       env=entorno_pip(), timeout=tiempo_max)
    refrescar()
    return r.returncode, (r.stdout or "") + (r.stderr or "")
