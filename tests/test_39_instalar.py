"""
Bloque 39: instalacion de librerias opcionales (`spinpy.instalar`).

No instala nada de verdad ni necesita red: lo que se comprueba es el catalogo,
la deteccion y la orden de pip que se lanzaria. La ventana
(`dialogo_instalar.py`) solo presenta esto y lanza el proceso.

Criterios declarados antes de medir:
  * el catalogo no puede desviarse de `pyproject.toml` (extras `level-set` y
    `fem`) ni de `spinpy.motores`: si uno cambia y el otro no, el boton
    instalaria una version distinta de la que declara el paquete;
  * detectar una libreria NO la importa (los motores se cargan solo en el
    proceso hijo que resuelve, y morphoGen solo si se elige la familia);
  * la orden usa el mismo interprete que corre spinpy.
"""

import re
import subprocess
import sys
from pathlib import Path

import pytest

from spinpy import instalar
from spinpy import motores

RAIZ = Path(__file__).resolve().parents[1]


def _extra(nombre):
    """Requisitos de un extra de pyproject.toml, tal como estan escritos."""
    txt = (RAIZ / "pyproject.toml").read_text(encoding="utf-8")
    m = re.search(r"^%s\s*=\s*\[(.*?)\]" % re.escape(nombre), txt, re.M | re.S)
    assert m, "no hay extra %s en pyproject.toml" % nombre
    return re.findall(r'"([^"]+)"', m.group(1))


def test_catalogo_coincide_con_pyproject():
    fem = set(_extra("fem"))
    nivel = _extra("level-set")
    assert len(nivel) == 1
    # el marcador de entorno de pyproject lo cubre `python_minimo`
    assert nivel[0].split(";")[0].strip() == instalar.POR_CLAVE["level-set"].requisito
    assert instalar.POR_CLAVE["level-set"].python_minimo >= (3, 12)
    for clave in ("ngsolve", "skfem"):
        assert instalar.POR_CLAVE[clave].requisito in fem, clave


def test_catalogo_coincide_con_los_motores():
    sondas = {m.clave: (m.sonda, m.distribucion) for m in motores.REGISTRO}
    for p in instalar.PAQUETES:
        if p.grupo != "motor":
            continue
        assert sondas[p.clave] == (p.modulo, p.distribucion), p.clave
    # cada motor externo de spinpy esta en el catalogo
    externos = {m.clave for m in motores.REGISTRO if m.sonda}
    assert externos == {p.clave for p in instalar.PAQUETES if p.grupo == "motor"}


def test_claves_unicas_y_fichas_completas():
    claves = [p.clave for p in instalar.PAQUETES]
    assert len(set(claves)) == len(claves)
    for p in instalar.PAQUETES:
        assert p.grupo in ("familia", "motor")
        assert p.para_que and p.licencia and p.modulo and p.distribucion
        assert (p.requisito is None) == (p.conda is not None), (
            "o se instala con pip o con conda: %s" % p.clave)


def test_morphogen_avisa_del_copyleft():
    p = instalar.POR_CLAVE["level-set"]
    assert p.copyleft and "GPL" in p.licencia
    assert not any(q.copyleft for q in instalar.PAQUETES if q.clave != "level-set"
                   and "GPL" in q.licencia and "LGPL" not in q.licencia)


def test_detectar_no_importa_la_libreria():
    codigo = (
        "import sys\n"
        "from spinpy import instalar\n"
        "instalar.estado()\n"
        "malos = [m for m in ('morphogen', 'ngsolve', 'skfem', 'sfepy', 'dolfinx')"
        " if m in sys.modules]\n"
        "assert not malos, malos\n")
    r = subprocess.run([sys.executable, "-c", codigo], capture_output=True,
                       text=True, cwd=str(RAIZ))
    assert r.returncode == 0, r.stderr


def test_estado_coherente_con_find_spec():
    import importlib.util
    for p, ya, ver in instalar.estado():
        assert ya == (importlib.util.find_spec(p.modulo) is not None)
        assert (ver is None) or ya


def test_orden_pip_usa_el_interprete_actual():
    o = instalar.orden_pip(["skfem", "ngsolve"])
    assert o[:4] == [sys.executable, "-m", "pip", "install"]
    assert "scikit-fem>=11" in o and "ngsolve>=6.2.2601" in o
    assert "--no-input" in o
    # nunca pide confirmacion ni muestra barras que ensucien el registro
    assert o[o.index("--progress-bar") + 1] == "off"


def test_orden_pip_rechaza_lo_que_no_es_de_pip_y_lo_vacio():
    with pytest.raises(ValueError):
        instalar.orden_pip(["fenicsx"])
    with pytest.raises(ValueError):
        instalar.orden_pip([])
    with pytest.raises(KeyError):
        instalar.orden_pip(["no-existe"])


def test_fenicsx_no_es_instalable_y_dice_como(monkeypatch):
    msg = instalar.motivo_no_instalable("fenicsx")
    assert msg and "conda install -c conda-forge" in msg
    assert not instalar.puede_instalar("fenicsx")


def test_ejecutable_empaquetado_no_instala(monkeypatch):
    monkeypatch.setattr(sys, "frozen", True, raising=False)
    assert instalar.empaquetado()
    for c in ("level-set", "ngsolve", "skfem", "sfepy"):
        assert not instalar.puede_instalar(c)
        assert "código fuente" in instalar.motivo_no_instalable(c)


def test_python_demasiado_viejo_se_explica():
    p = instalar.POR_CLAVE["level-set"]._replace(python_minimo=(99, 0))
    msg = instalar.motivo_no_instalable(p)
    assert msg and "99.0" in msg


def test_sin_pip_se_explica(monkeypatch):
    monkeypatch.setattr(instalar, "pip_disponible", lambda: False)
    assert "pip" in instalar.motivo_no_instalable("ngsolve")


def test_user_solo_si_no_hay_entorno_virtual_ni_permiso(monkeypatch):
    monkeypatch.setattr(instalar, "_en_entorno_virtual", lambda: False)
    monkeypatch.setattr(instalar, "_site_escribible", lambda: False)
    assert "--user" in instalar.orden_pip(["skfem"])
    monkeypatch.setattr(instalar, "_site_escribible", lambda: True)
    assert "--user" not in instalar.orden_pip(["skfem"])
    monkeypatch.setattr(instalar, "_site_escribible", lambda: False)
    monkeypatch.setattr(instalar, "_en_entorno_virtual", lambda: True)
    assert "--user" not in instalar.orden_pip(["skfem"])


def test_reiniciar_solo_si_cambia_algo_cargado():
    nuevo = "Collecting x\nSuccessfully installed morphogen-1.2.0 scikit-fem-12.0.2\n"
    assert not instalar.reiniciar_recomendado(nuevo)
    tocado = "Successfully installed numpy-2.3.1 ngsolve-6.2.2608\n"
    assert instalar.reiniciar_recomendado(tocado)
    assert instalar.reiniciar_recomendado(
        "Successfully installed scikit_image-0.25.0\n")
    assert not instalar.reiniciar_recomendado("")
    assert not instalar.reiniciar_recomendado(None)


def test_instalar_ahora_devuelve_codigo_y_salida(monkeypatch):
    """Con una orden de mentira: comprueba el cauce, no a pip."""
    falsa = [sys.executable, "-c",
             "print('Successfully installed scikit-fem-12.0.2')"]
    monkeypatch.setattr(instalar, "orden_pip", lambda cs: falsa)
    codigo, salida = instalar.instalar_ahora(["skfem"])
    assert codigo == 0 and "Successfully installed" in salida
