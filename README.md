<p align="right">
  🌐 <b>Español</b> · <a href="README.en.md">English</a> · 🔗 <a href="https://cgt1989.github.io/spinpy/">Sitio web (en inglés)</a>
</p>

<p align="center">
  <img src="docs/media/banner.png" alt="spinpy — microestructuras sintéticas ajustadas a hueso trabecular de micro-CT" width="100%">
</p>

<p align="center">
  <img alt="versión V2.7.0" src="https://img.shields.io/badge/versi%C3%B3n-V2.7.0-e8a33d">
  <img alt="Python 3.10+" src="https://img.shields.io/badge/python-3.10%2B-3776ab?logo=python&logoColor=white">
  <img alt="Windows" src="https://img.shields.io/badge/ejecutable-Windows%2064%20bits-0078d6?logo=windows&logoColor=white">
  <img alt="Código MIT" src="https://img.shields.io/badge/c%C3%B3digo-MIT-2ea44f">
  <img alt="Ejecutable GPL-3.0" src="https://img.shields.io/badge/ejecutable-GPL--3.0-8a8a8a">
  <img alt="Verificación: 38 bloques" src="https://img.shields.io/badge/verificaci%C3%B3n-38%20bloques-5b6b7f">
  <img alt="Interfaz ES/EN" src="https://img.shields.io/badge/interfaz-ES%20%7C%20EN-5b6b7f">
  <img alt="Desarrollado con Claude (vibecoding)" src="https://img.shields.io/badge/desarrollado%20con-Claude%20(vibecoding)-d97757?logo=claude&logoColor=white">
</p>

<p align="center">
  <b>Del micro-CT al modelo mecánico, diciendo cuánto vale cada número.</b><br>
  <a href="#familias-de-microestructura">Familias</a> ·
  <a href="#qué-hace">Qué hace</a> ·
  <a href="#la-aplicación-en-movimiento">Demo</a> ·
  <a href="#instalación">Instalación</a> ·
  <a href="#uso">Uso</a> ·
  <a href="#validación-contra-los-resultados-publicados">Validación</a> ·
  <a href="#citar">Citar</a>
</p>

---

**spinpy** ajusta microestructuras sintéticas de tres familias
(**espinodoide**, *dual-lattice* y *level-set foam*) a
volúmenes de interés de **hueso trabecular** obtenidos por microtomografía, y
después los mide y los ensaya: morfometría, homogeneización elástica, ensayo
de compresión por elementos finitos e informe listo para publicación. Es el
port a Python de la mitad numérica de `AppFinal_V2.m`, verificado contra
soluciones analíticas y contra la implementación MATLAB original.

Desarrollado sobre huesos sesamoideos equinos escaneados a 51,489 µm, con
soporte también para volúmenes porcinos, de vértebra de ratón y de fémur.

> **Primer paso del análisis: recortar el volumen.** Basta con cargar una
> **carpeta de rebanadas TIFF** de micro-CT para recortar, sobre una vista 3D
> del hueso, un **cubo** (por su lado o por su volumen absoluto) o un
> **cilindro** (por su radio y su altura, con el eje a lo largo de PC1, PC2 o
> PC3). La forma se desplaza por el hueso y se ve su BV/TV, tres cortes y el
> perfil de BV/TV antes de confirmar. El cubo habilita todo el flujo
> posterior; con el cilindro se obtiene la morfometría básica restringida a su
> dominio. Se ve en funcionamiento en [La aplicación en movimiento](#la-aplicación-en-movimiento).

> *In English:* spinpy fits surrogate microstructures of three families
> (spinodoid, dual-lattice and level-set foam) to trabecular-bone VOIs from micro-CT, then measures them
> (BV/TV, Tb.Th, DA, Conn.D, SMI, Ellipsoid Factor…), homogenizes their
> elastic tensor and runs FE compression tests. The GUI is available in
> Spanish and English. **[Read this README in English →](README.en.md)**

<table>
<tr>
<td>

```
carpeta de TIFF de micro-CT
 → segmentación, encuadre PCA
 → recorte del VOI
     cubo o cilindro
 → morfometría
     BV/TV, Tb.Th, DA, Conn.D,
     SMI, Ellipsoid Factor
 → ajuste: spinodoide,
     dual-lattice o level-set foam
 → homogeneización elástica
 → ensayo de compresión FE
     von Mises, Pistoia
 → informe y exportación
     PDF, STL, VTU, Abaqus, ANSYS, FEBio
```

</td>
<td align="center">
<img src="docs/media/giro.gif" alt="Spinodoide ajustado girando" width="300">
</td>
</tr>
</table>

---

## Familias de microestructura

spinpy ajusta a un VOI real microestructuras sintéticas de **tres familias**.
No hay una que sirva para todo: con el mismo BV/TV, el mismo Tb.Th y la misma
anisotropía, cada una reproduce mejor unos aspectos del hueso que otros. Por
eso la aplicación las ajusta con una misma búsqueda escalonada y las compara
con el VOI en una sola tabla, con el mismo material y la misma resolución. El
selector de la barra de herramientas trabaja con una familia o con **Todas**,
que muestra a la vez el VOI y las tres candidatas, en cuatro vistas.

| Familia | Qué es | Referencia | Librería |
|---|---|---|---|
| **Spinodoide** | Conjunto de nivel de un campo aleatorio gaussiano | Kumar et al. 2020 | spinpy, a partir de `spinodoid.m` de GIBBON |
| **Dual-lattice** | Red dual de una teselación de Delaunay, con cuatro puntales por nudo | Vafaeefar et al. 2022 | spinpy (`scipy.spatial`) |
| **Level-set foam** | Espuma de celda abierta como conjunto de nivel de campos de distancia de elipsoides empaquetados | Sonon et al. 2015; Kilingar et al. 2019 | **morphoGen** (Dirrenberger 2026), opcional |

**Spinodoide.** Es una suma de ondas planas cuyas direcciones se restringen a
conos alrededor de los ejes; los semiángulos de cono fijan la anisotropía y el
umbral fija la densidad. Está porque es la familia con la que nació el
proyecto (los metamateriales espinodoides de diseño inverso de Kumar et al.)
y la que tiene la verificación más amplia contra MATLAB y la literatura. Su
límite conocido es que una sola longitud característica da un espesor
trabecular uniforme: ajustado a BV/TV, Tb.Th y DA puede quedar bastante más
blando que el hueso (véase [Limitaciones](#limitaciones-que-conviene-conocer)).

**Dual-lattice.** El centroide de cada tetraedro de la teselación se une a los
de sus cuatro caras y el esqueleto resultante se engrosa hasta la densidad
pedida; un estiramiento por eje da la anisotropía. Está porque Vafaeefar et
al. la propusieron como modelo de hueso trabecular y, según ese trabajo,
reproduce la rigidez del hueso al que se calibra mejor que el giroide y el
espinodoide con los que la compararon. Su espesor es casi uniforme, lo que
limita lo que puede igualar de la forma de la trabécula.

**Level-set foam.** Los puntales siguen las aristas de la teselación de las
semillas elipsoidales y su sección se controla con la curvatura (convexa o
cóncava, como los bordes de Plateau) y con el engrosamiento hacia los nodos;
el espesor se resuelve para la densidad pedida, que es por tanto exacta. Está
porque, sobre cuatro VOI porcinos, con la densidad fijada al BV/TV medido y un
objetivo que incluye tamaño de poro, variación del espesor, curvatura y
Conn.D, reproduce mejor que el dual-lattice lo que el ajuste **no** optimiza
(SMI y número de poros en los cuatro VOI, rigidez elástica periódica en los
cuatro a 32³) y tiene el menor error ampliado. La evidencia completa, con sus
límites (un solo tipo de hueso, mecánica poco resuelta), está en
[`docs/familias/LEVEL_SET_FOAM.md`](docs/familias/LEVEL_SET_FOAM.md). No
admite rotación: la orientación la da el estiramiento por eje, y el ajuste la
resuelve permutando los ejes hasta parecerse a la fábrica del VOI.

> **Level-set foam es opcional.** Necesita la librería
> [morphoGen](https://github.com/jdirr/morphoGen) (Python ≥ 3.12, licencia
> GPL-3.0-or-later): `pip install "spinpy[level-set]"`. Sin ella, la
> aplicación funciona igual con las otras dos familias y esta aparece
> desactivada. El núcleo de spinpy sigue siendo MIT porque no la importa salvo
> que se elija la familia; quien redistribuya spinpy junto con morphoGen queda
> sujeto a la GPL sobre la obra combinada, como ya ocurre con PyQt5. Los
> ejecutables publicados todavía no la incluyen. En macOS con procesador Intel
> su instalación falló en la integración continua (el `numba` más reciente
> exige `llvmlite` 0.50, que no tiene rueda para esa plataforma), así que allí
> la familia queda sin probar.
>
> De las referencias de morphoGen se comprobaron (con registro completo y DOI)
> Sonon, François y Massart (2015) y Kilingar et al. (2019). La documentación de
> morphoGen cita además a Sonon et al. (2012) y a Degdeg y Dirrenberger (2026),
> que no se localizaron en ninguna base bibliográfica consultada y por eso no se
> citan aquí.

---

## La aplicación en movimiento

Las animaciones son capturas de la propia interfaz pulsando sus botones, y se
regeneran con `python docs/media/hacer_medios.py`: no son maquetas. Las imágenes fijas de esta
sección salen de `python docs/media/hacer_capturas.py --idioma es`. Las dos
usan el VOI porcino del repositorio (`datos/porcino_koria2020/`).

### 1 · Cargar una carpeta de TIFF y recortar el VOI

Es el primer paso del análisis. Se indica la carpeta de rebanadas de micro-CT y
su tamaño de voxel, y la aplicación orienta el hueso por PCA y muestra, sobre
una vista 3D, un **cubo** (por su lado o por su volumen absoluto) o un
**cilindro** (por su radio y su altura, con el eje a lo largo de PC1, PC2 o
PC3). La forma se desplaza por el hueso y, antes de confirmar, se ven su BV/TV,
tres cortes con escala y el perfil de BV/TV a lo largo del eje. La animación
usa el VOI porcino real de `datos/porcino_koria2020/` escrito como rebanadas
TIFF.

<p align="center"><img src="docs/media/00_recorte.gif" alt="Carga de una carpeta de TIFF y recorte de un cubo y de un cilindro" width="100%"></p>

### 2 · Explorar el espacio de diseño

La densidad, el número de onda y los tres ángulos de cono definen la
estructura. Cada cambio se regenera al momento, de la clase isótropa a la
columnar, la lamelar o la ajustada a un hueso real.

<p align="center"><img src="docs/media/01_explorar.gif" alt="Explorando clases de spinodoide en el visor" width="100%"></p>

### 3 · Ajustar al VOI de micro-CT

Se carga el VOI (`.vtk`, `.mat`, carpeta de rebanadas TIFF o TIFF
multipágina), se ajusta la microestructura por búsqueda escalonada y la tabla
compara métrica a métrica el hueso con su candidato. Las dos vistas giran
sincronizadas.

<p align="center"><img src="docs/media/02_ajuste.gif" alt="Ajuste de un spinodoide a un VOI porcino" width="100%"></p>

La misma ventana al terminar el ajuste y la medida (VOI porcino `VOI_C1`, 16 µm por vóxel). La tabla compara hueso y candidato métrica a métrica.

<p align="center"><img src="docs/assets/img/app_ajustado_es.png" alt="Ventana principal tras un ajuste: el VOI a la izquierda, el spinodoide ajustado a la derecha y la tabla de métricas" width="100%"></p>

**Ajustar con TODOS los métodos…** corre cada método de ajuste de las familias elegidas y los muestra lado a lado, con una pestaña por familia: la estructura en 3D, las métricas frente al VOI y el error de cada uno. Se conserva un método por familia y el resto se descarta. El error no es comparable entre métodos que usan distinto número de términos.

<p align="center"><img src="docs/assets/img/app_metodos_comparativa_es.png" alt="Ventana que compara los métodos de ajuste lado a lado, con la estructura, las métricas y el error de cada uno" width="100%"></p>

Con el selector de familia en **Todas**, el VOI y los tres candidatos ajustados están a la vista a la vez, con una columna de la tabla por familia.

<p align="center"><img src="docs/assets/img/app_todas_es.png" alt="Ventana principal en modo Todas: el VOI y los candidatos spinodoide, dual-lattice y level-set foam ajustados a él" width="100%"></p>

<details>
<summary>El panel de mandos completo, de arriba abajo</summary>

<p align="center"><img src="docs/assets/img/app_panel_es.png" alt="Panel de mandos de la aplicación, del VOI de referencia a la sección de lotes" width="330"></p>

</details>

### 4 · Ensayar a compresión

Ensayo de elementos finitos en X, Y, Z o los tres ejes, con campo de
deformación efectiva y de tensión de von Mises, **en la misma escala de color
para el hueso y el candidato**, y carga de fallo por el criterio de Pistoia.

<p align="center"><img src="docs/media/03_mecanica.gif" alt="Campo de von Mises del ensayo de compresión" width="100%"></p>

### 5 · Elegir las cargas con el ratón

**Cargas con el ratón…** (sección de análisis mecánico) abre el cubo del hueso y
deja decidir cómo se carga. Con un clic sobre el cubo o sobre la superficie del
hueso se elige la región donde se apoya o donde actúa una carga: una cara del
cubo, un parche esférico (con filtro por la normal, para no recoger el otro
lado de una trabécula) o nodos sueltos. La dirección se fija con un vector,
con azimut y elevación, con la normal de las caras o arrastrando una esfera
en la punta de la flecha. Hay fuerzas, presiones, momentos y desplazamientos
impuestos, tantos como se quiera a la vez, apoyos empotrados, deslizantes o
con los grados de libertad que se elijan, plantillas de partida (compresión,
tracción, cizalla, flexión, torsión, carga puntual) y deshacer y rehacer.

El mismo caso se resuelve sobre el VOI del hueso, el espinodoide, el
*dual-lattice* o el *level-set foam*, a elección, o sobre las tres familias a
la vez con una tabla comparativa. Se ve
el campo elegido (von Mises, deformación efectiva, desplazamientos, tensiones
principales, cortante, componentes) sobre la superficie y en tres cortes, con
deformada amplificada y corte opcional, y se obtienen las reacciones, el
equilibrio de fuerzas y momentos, la rigidez en N/mm y el factor de Pistoia.
El **barrido de ángulo** gira una carga en un plano y dibuja la rigidez y la
tensión en función de la dirección, con dos resoluciones en lugar de una por
ángulo. Se puede exportar a imagen, VTK (ParaView), CSV y JSON, y añadir el
caso al informe de publicación, que lo declara completo.

---

## Qué hace

| Etapa | Qué incluye |
|---|---|
| **Lee** | VOIs `.vtk` y `.mat`, y pilas TIFF de micro-CT (carpeta de rebanadas o multipágina) con la escala leída del *log* SkyScan. Umbraliza, encuadra por PCA y recorta sobre una vista 3D del hueso un **cubo** (por su lado o por su volumen absoluto, µm, µm³) o un **cilindro** (por su radio y su altura, con el eje a lo largo de PC1, PC2 o PC3). La forma se desplaza por el hueso con mandos o arrastrándola, y se ve su BV/TV, tres cortes con escala y el perfil de BV/TV a lo largo del eje antes de confirmar. Con un cilindro la medida se restringe a su dominio (el exterior de su caja no cuenta como poro) y solo se calcula la morfometría básica; el ajuste y el ensayo FE necesitan un cubo. |
| **Genera** | Espinodales por campo aleatorio gaussiano (Kumar et al. 2020), con las dos convenciones de muestreo de ondas de la literatura, *dual-lattice* (Vafaeefar et al. 2022) y *level-set foam* (Sonon et al. 2015; Kilingar et al. 2019, con la librería opcional morphoGen). Véase [Familias de microestructura](#familias-de-microestructura). |
| **Mide** | BV/TV, BS/BV, BS/PV, Tb.Th, Tb.Sp, Tb.N, tensor MIL y DA, Conn.D, SMI, espesor local, tamaño de poro, **Ellipsoid Factor** y curvaturas principales de la interfaz. |
| **Ajusta** | Los parámetros que mejor reproducen un VOI real: búsqueda escalonada, réplicas con semillas nuevas, suelo de ruido autoconsistente y desempate mecánico opcional. |
| **Homogeneiza** | El tensor elástico por celda unidad periódica sobre la rejilla de vóxeles, con multigrid algebraico y comprobación del residuo. |
| **Ensaya** | Cargas y apoyos elegidos con el ratón (fuerzas, presiones, momentos, desplazamientos; barrido de ángulo; mismo caso sobre el VOI y sobre cada familia). Compresión en X, Y o Z con campos de von Mises, deformación efectiva y desplazamiento; fallo por Pistoia; estudio de convergencia de malla. Con ladrillos o con malla suave de tetraedros cuadráticos, en lineal o no lineal, con motores FEM internos (la app, NGSolve y, si están instalados, FEniCSx, scikit-fem y SfePy), uno o varios a la vez. E y p99 **corregidos de los artefactos de borde** (plato rígido y medida en el núcleo del VOI), validados frente al mismo hueso embebido en hueso. |
| **Simula** | Pérdida ósea *in silico* (adelgazamiento, trabéculas finas, desuso, recuperación) y fallo progresivo sobre el gemelo digital del VOI. |
| **Informa** | Un informe para publicación en español e inglés (Markdown y PDF): métodos redactados con los valores usados, figuras a 600 ppp, tabla de citabilidad, lista de chequeo de reporte (Bouxsein et al. 2010 para micro-TC, Erdemir et al. 2012 para elementos finitos) y huella SHA-256 para reproducir cada máscara. |
| **Exporta** | Sólido hexaédrico o TET10 a Abaqus, ANSYS APDL, VTU y STL, y el ensayo de compresión completo a FEBio 4 (`.feb`). |
| **Procesa lotes** | Descompone la varianza entre y dentro de especímenes, con ICC, N efectivo y equivalencia por TOST. |

Todo con interfaz gráfica (`visor.py`) o desde Python.

---

## Qué lo distingue

La mayoría de las herramientas de morfometría ósea dan un número. Esta
además dice **cuánto vale ese número**:

- **Verificación contra soluciones manufacturadas**, no solo contra otro
  programa: esferas, cilindros y láminas de respuesta analítica conocida, el
  promedio de Backus para el tensor elástico y el tensor MIL contra geometrías
  de anisotropía exacta.
- **Los sesgos están medidos y se reportan pegados al número.** El espesor
  local subestima un ~30 % a 3-4 vóxeles; el SMI arrastra un −15 % de
  discretización y se confunde con la concavidad; el MIL tiene un suelo de
  ruido de DA ≈ 1,07. La interfaz lo muestra donde se lee el valor.
- **Lo que no es citable, se dice.** El máximo de un campo de von Mises no
  converge con la malla, así que el informe cita el p99 de la capa de
  superficie y marca cada valor como *citable*, *con reservas* o *no citable*.
- **El generador es estocástico y eso se mide**, no se supone: la misma
  parametrización con K semillas da el suelo de ruido por debajo del cual
  ninguna diferencia significa nada.
- **Las réplicas no inflan el N.** El módulo estadístico calcula el N efectivo
  y lo pone por delante del número de filas, porque tratar K réplicas como K
  especímenes es pseudorreplicación.
- **Cada número guardado lleva su procedencia**: versión, familia, esquema,
  semilla y el número de onda con sus dos lecturas (y, en *level-set foam*, la
  versión de morphoGen), para que un resultado exportado se pueda regenerar bit
  a bit.

---

## Instalación

### Sin Python: ejecutable de Windows

Para quien solo quiere **usar** la aplicación hay un ejecutable de 64 bits que
no necesita Python ni ninguna dependencia. Se instala en la carpeta del
usuario y **no pide contraseña de administrador**, que es lo que hace falta en
un equipo de universidad.

| Ejecutable | |
|---|---|
| Instalado | ~650 MB |
| Instalador / zip | ~220-300 MB |
| Guarda en | `Documentos\spinpy` (no se borra al desinstalar) |
| Licencia | **GPL-3.0** (ver abajo) |

Si algo no funciona en ese equipo, el menú de inicio trae un acceso directo
**«spinpy - autocomprobación»**: ejercita uno por uno todos los caminos de
cálculo y deja un informe en `Documentos/spinpy/autocomprobacion.txt`. Es lo
que hay que enviar para diagnosticar. También se lanza desde la consola:

```
spinpy.exe --autocomprobacion
```

Para reconstruirlo, `instalador/construir.ps1` hace el proceso entero, y
`instalador/LEEME_DESARROLLO.md` explica las trampas del empaquetado.

### Versión de prueba para macOS (Apple Silicon e Intel)

Desde la V2.1.3 cada release adjunta además `spinpy-V*-macos-arm64-PRUEBA.zip`
con `spinpy.app`, para Mac con chip Apple Silicon (M1 o posterior). El
repositorio construye también `spinpy-V*-macos-x86_64-PRUEBA.zip` para Mac con
procesador Intel, con la misma receta en un equipo Intel; solo existirá como
archivo de release desde la V2.3.0. **Es una
versión de prueba:** se construye y supera la autocomprobación del `.app` en un
equipo Apple Silicon de GitHub Actions (incluidos los tres motores FEM
internos), pero la interfaz gráfica no se ha probado a mano en un Mac con
pantalla. No está firmada ni notarizada: la primera vez, clic derecho sobre
`spinpy.app` y «Abrir» (o `xattr -dr com.apple.quarantine spinpy.app`). Usa
Qt 5.15.17 en lugar de la 5.15.2 de Windows, que no existe para Apple Silicon.
Instrucciones en
`instalador/LEEME_MAC.txt`; para reconstruirla, `instalador/construir_mac.sh`.

### Versión de prueba para Linux (x86_64)

Desde la V2.2.1 cada release adjunta también `spinpy-V*-linux-x86_64.tar.gz`:
una carpeta autónoma con el ejecutable `spinpy`, sin instalador. **Es una
versión de prueba:** se construye y supera `--autocomprobacion` en un equipo
Ubuntu de GitHub Actions, pero la interfaz no se ha probado a mano en un
escritorio Linux. Necesita algunas bibliotecas del sistema para Qt (lista en
`instalador/LEEME_LINUX.txt`); para reconstruirla, `instalador/construir_linux.sh`.

### Con Python: como biblioteca

```
pip install -e .
```

El núcleo solo necesita `numpy`, `scipy`, `scikit-image` y `pyvista`. Los
extras se instalan según haga falta:

```
pip install -e ".[elastico]"   # multigrid: homogeneización y ensayo FE
pip install -e ".[malla]"      # mallado TET10
pip install -e ".[lote]"       # lote y estadística
pip install -e ".[gui]"        # interfaz gráfica
pip install -e ".[informe]"    # PDF y figuras del informe
pip install -e ".[level-set]"  # tercera familia (morphoGen: Python >= 3.12, GPL)
pip install -e ".[todo]"       # todo
```

`pyamg` figura como extra, pero no es opcional en la práctica: sin él, el
solver cae a gradiente conjugado con Jacobi, que con el contraste de 10⁻⁶
entre hueso y vacío no converge.

**Desde la propia interfaz.** El botón **Instalar librerías…** de la barra
superior instala con `pip`, en el mismo Python que ejecuta spinpy, la familia
level-set foam (morphoGen) y los motores FEM NGSolve, scikit-fem y SfePy, y
deja el resultado disponible sin reiniciar. Pide confirmación antes de
instalar morphoGen por su licencia GPL y avisa si SfePy tendría que
compilarse. FEniCSx solo se distribuye por conda-forge, así que se lista con
su orden de `conda` pero no se instala desde ahí. El ejecutable de Windows no
puede instalar librerías (no hay `pip` dentro): trae NGSolve y scikit-fem, y
para el resto hay que instalar spinpy con Python.

---

## Uso

Interfaz gráfica:

```
python visor.py
```

Los paneles siguen el orden del trabajo: VOI de referencia, microestructura,
visualización, morfometría, ajuste, análisis mecánico, simulaciones *in
silico*, exportación y lote. El botón **«Informe para publicación (auto)…»**
encadena todas las etapas y estima de antemano cuánto va a tardar.

### Idioma

La interfaz está en **español e inglés** y se cambia desde el menú *Idioma*
sin reconstruir la ventana: el VOI cargado, las métricas y los campos se
conservan. No se traducen, a propósito, los nombres de métrica (BV/TV, Tb.Th,
DA, SMI…), que son notación internacional (Bouxsein et al. 2010).

Después de tocar cualquier texto hay que pasar el comprobador del diccionario:

```
python idioma_revisar.py
```

### Desde Python

```python
from spinpy import leer_voi, morfometria, ajustar_spinodoide

VOI, spacing = leer_voi("VOI_medio_cubico.vtk")
m = morfometria(VOI, spacing, extra=True)
print(m["BVTV"], m["TbTh"], m["DA"], m["ConnD"])

r = ajustar_spinodoide(VOI, spacing, modo="completo")
print(r["parametros"], r["error"])
```

### Línea de comandos

```
spinpy-lote carpeta_con_VOIs --replicas 20 --salida resultados
spinpy-informe resultados_sesion.json        # rehace el informe desde un JSON
spinpy-validar-exp predicciones.csv          # contraste con ensayos físicos
```

### Inicio rápido con datos abiertos

El repositorio incluye diez VOIs de hueso subcondral porcino en
[`datos/porcino_koria2020/`](datos/porcino_koria2020/) (C1 a C5 y V1 a V5; cubo
de 3,0 mm, 188³ vóxeles de 16 µm; Koria, Mengoni y Brockett 2020,
[doi:10.5518/787](https://doi.org/10.5518/787), CC BY 4.0). Con ellos se
comprueba la instalación sin datos propios. Cada archivo tiene su huella en
`SHA256SUMS.txt`.

```
python ejemplos/inicio_rapido.py                    # VOI_V1, cubo central de 64³
python ejemplos/inicio_rapido.py --voi C3 --lado 96
python ejemplos/inicio_rapido.py --voi V1 --lado 187   # VOI completo
```

El guion verifica la huella del archivo, mide la morfometría y ensaya a
compresión en z (apoyo deslizante, E_s = 20 GPa, 1 MPa), y reporta el módulo
aparente y la carga de fallo de Pistoia. Con el cubo de 40³ (`--rapido`) tarda
unos segundos. El recorte central sirve para aprender el flujo y verificar la
instalación; para citar valores debe usarse el VOI completo.

---

## Validación contra los resultados publicados

El método que implementa `spinpy` **no es nuestro**: es el de Kumar et al.
(2020). La carpeta `Test/` existe para demostrarlo, poniendo la figura
publicada al lado de la misma figura regenerada con este código, y evaluando
predicciones falsables de cada artículo:

| Guion | Qué comprueba |
|---|---|
| `replicar_kumar2020.py` | El método: unión de conos, conjunto de nivel y las cuatro clases. |
| `replicar_zheng2021.py` | Cotas: cada superficie elástica dentro de Voigt y Hashin-Shtrikman, y la curva de ρ ≥ 0,3. |
| `replicar_guo2024.py` | Curvatura: el perfil (κ₁, κ₂) frente a una superficie nodal de curvaturas exactas. |

Se abren desde la aplicación en el menú **Validación**, o desde la consola:

```
python Test/replicar_kumar2020.py            # completo, ~7 min
python Test/replicar_kumar2020.py --rapido   # ~1,5 min
```

> Kumar, S., Tan, S., Zheng, L., & Kochmann, D. M. (2020). Inverse-designed
> spinodoid metamaterials. *npj Computational Materials, 6*, 73.
> https://doi.org/10.1038/s41524-020-0341-6 — acceso abierto bajo
> CC BY 4.0, que es lo que permite reproducir aquí su figura con atribución.
> Procedencia de cada figura de referencia en `Test/referencia/FUENTES.md`.

---

## Verificación

```
python -m pytest tests/ -q
```

La suite se ejecuta en cada pull request y en cada cambio a `main`
(`.github/workflows/pruebas.yml`: Linux con Python 3.11 y 3.13, Windows y
macOS con 3.13), y la construcción del instalador exige que pase. Cada
ejecución guarda como artefacto el registro de tolerancias y el entorno exacto
(`pip freeze`) con que se midió.

38 bloques con tolerancias **declaradas antes de medir**: topología, SMI,
espesor, mecánica, Pistoia, pilas TIFF, curvatura, Ellipsoid Factor,
*dual-lattice*, *level-set foam*, procedencia, función objetivo, muestreo MIL, informe, capa de
superficie de von Mises, cargas y apoyos a elegir… Un fallo aquí es un hallazgo, no un error de la
suite. Los dos hallazgos ya documentados (la losa del bloque 04 sale un vóxel
más gruesa y el exponente de Gibson-Ashby del bloque 05 sale ≈ 3,9) están
marcados como `xfail` estricto: la suite queda en verde, el registro los sigue
anotando como fallidos y, si alguno empezara a pasar, la suite fallaría para
obligar a revisar su documentación.

Contra la implementación MATLAB original (`validacion/validar_*.py`, salidas de
referencia en `resultados/`):

| Qué se comprueba | Resultado |
|---|---|
| Morfometría sobre VOIs reales | 5,9 × 10⁻¹⁴ % en lo que no pasa por marching cubes |
| Tensor elástico frente al promedio de Backus | 2,7 × 10⁻¹⁵ de diferencia relativa |
| Función de error, sobre 1173 pares | 3,55 × 10⁻¹⁶ |
| Rejillas de búsqueda del ajuste | exactas |
| von Mises en estado uniaxial | 1,000000000000 |

---

## Comparación con BoneJ

Contrastado con BoneJ 7.2.2 sobre los mismos volúmenes:

- **BV/TV coincide a precisión de máquina**: las dos herramientas ven la misma
  máscara.
- **BS difiere hasta un 46 %, y es una diferencia de convención**: BoneJ
  cierra la superficie contra el borde del volumen y spinpy no, porque las
  caras del cubo son el corte artificial del VOI. Igualando la convención, la
  diferencia baja a ±6 %.
- **DA usa escalas distintas** en las dos herramientas, aunque ambas coinciden
  en la ordenación de los especímenes.
- **SMI no se puede comparar**: BoneJ lo retiró en su versión 2, por la misma
  crítica de confusión con la concavidad que spinpy documenta.

Y algo que cambia cómo leer todo lo anterior: **la incertidumbre de
segmentación es un orden de magnitud mayor que las diferencias entre
implementaciones.** Mover el umbral un ±15 % mueve Tb.Th un 62 %, frente al
±6 % que separa a las dos herramientas.

---

## Comparación con FEBio

> Validación hecha con la V1.0.x. Desde la V2.0.1 la aplicación ya no usa
> FEBio (ver «Motores FEM internos» más abajo); estas campañas siguen siendo la
> validación externa del resolvedor de la app, y la comparativa de motores
> reprodujo sus cifras de la cavidad con ladrillos a 10⁻⁸.

Cada análisis mecánico de la aplicación se ha resuelto otra vez, de forma
independiente, con **FEBio 4.5** (Maas et al. 2012), el programa de elementos
finitos de referencia en biomecánica. Dos campañas:

| | estructuras | qué se contrastó | informe |
|---|---|---|---|
| **H4 equino** | 3 VOIs (BV/TV 0,28–0,77) a 32³ y 48³ + un espinodoide | el ensayo de compresión | [`comparativa_febio/INFORME.pdf`](comparativa_febio/INFORME.pdf) |
| **Porcino V1** | el VOI y **los dos candidatos ajustados a él** en una misma sesión (spinodoide y *dual-lattice*) | **todos** los análisis mecánicos de la app | [`comparativa_febio/porcino/INFORME.pdf`](comparativa_febio/porcino/INFORME.pdf) |

### El mismo problema, dos programas

Para que la comparación mida algo, los dos programas tienen que resolver
**el mismo problema discreto**, no uno parecido. El exportador de la app
(`escribe.escribir_febio`) escribe la misma malla —un hexaedro por vóxel
portante, nodo a nodo—, el mismo apoyo, la misma carga sobre la sección bruta
y el mismo material; FEBio la resuelve con Newton y factorización directa
(Pardiso), y spinpy con multigrid algebraico y gradiente conjugado. Las
cantidades derivadas (p99 de von Mises en la capa superficial, factor de
Pistoia) se calculan con las **mismas funciones de spinpy** sobre los dos
campos.

FEBio es no lineal geométricamente; spinpy, lineal. El problema lineal se
contrasta extrapolando FEBio a carga nula, `u = 2·u(1 kPa) − u(2 kPa)`, que
cancela el término no lineal de primer orden. Y se aprovecha la diferencia:
FEBio se corre además **a la carga del ensayo y a la carga de fallo**, lo que
mide hasta dónde vale la hipótesis lineal de la app.

### VOI porcino y sus dos candidatos: todos los análisis

Hueso subcondral del astrágalo porcino (espécimen V1 de Koria, Mengoni y
Brockett 2020, [doi:10.5518/787](https://doi.org/10.5518/787), CC BY 4.0;
188³ vóxeles de 16 µm, BV/TV 0,40). Las tres estructuras son **las de la
sesión del informe automático**: el VOI se comprueba por SHA-256 y cada
candidato se regenera desde `reproduccion.json` y se exige su huella bit a
bit.

| análisis de la app | configuración | peor diferencia spinpy/FEBio |
|---|---|---|
| Ensayo de compresión + Pistoia | 40³, deslizante, 20 GPa, 1 MPa | 4·10⁻⁸ |
| Análisis comparado (Tapia et al.) | 40³, empotrado, 18 GPa, 100 N | 4·10⁻⁸ |
| Tensor elástico periódico | 32³, 6 casos de carga | 2·10⁻¹⁰ |
| Convergencia de malla | 22, 28, 34 y 40³ | 2·10⁻⁹ |
| Fallo progresivo | 32³, 10 pasos, bucle completo con FEBio como solver | **0 vóxeles distintos** en 33 pasos |

<p align="center"><img src="comparativa_febio/porcino/figs/es/fig_coincidencia.png" alt="Diferencia relativa entre spinpy y FEBio en cada magnitud y análisis" width="80%"></p>

Todas las diferencias están entre 10⁻¹¹ y 10⁻⁷, dentro de las tolerancias
declaradas antes de la primera comparación con FEBio. Tres detalles que hacen
el resultado más fuerte de lo que parece:

- **El tensor periódico también.** FEBio no trae condiciones periódicas para
  una malla de vóxeles; se escribieron con sus restricciones lineales
  (`u(x') = u(x) + E·(x' − x)`, eliminadas del sistema, no penalizadas), y la
  rigidez sale en FEBio por **otra vía** —promedio de volumen de la tensión—
  que en spinpy —energía de la celda—.
- **El fallo progresivo se repitió entero.** No se comparó paso a paso sobre
  el daño de spinpy: FEBio decide en cada paso qué tejido rompe a partir de su
  propio campo y construye el siguiente paso sobre su propio daño. En las tres
  estructuras y los 33 pasos, los dos bucles rompen **exactamente los mismos
  elementos**, aunque la regla de rotura compara cada elemento con un
  percentil y un error pequeño en el lugar equivocado habría separado las dos
  historias para siempre.
- **La sesión se reproduce.** Las estructuras regeneradas dan los números que
  guardó el informe automático con diferencias ≤ 3·10⁻¹¹.

#### Los mapas de color

Los mapas se pintan con la misma receta que la figura 8 del informe de la app
y con **una sola escala de color** para app y FEBio. Columnas: la app; FEBio
lineal; su diferencia (escala logarítmica); FEBio **no lineal** a la carga del
ensayo; y su diferencia con la app.

<p align="center"><img src="comparativa_febio/porcino/figs/es/mapa_vm_comparado.png" alt="Von Mises de la app y de FEBio en el VOI, el spinodoide y el dual-lattice, protocolo de Tapia, 100 N" width="100%"></p>

Las dos primeras columnas son la misma imagen: la diferencia no pasa de
3·10⁻⁷ del p99 en ningún elemento (el techo lo pone el guardado en `float32`;
en doble precisión es 2·10⁻⁸). La quinta es la única que cambia: allí FEBio
deja que la pieza se deforme de verdad, y lo que aparece en rojo son
trabéculas de la cara cargada del spinodoide que se doblan más de lo que un
cálculo lineal predice.

<p align="center"><img src="comparativa_febio/porcino/figs/es/mapa_desp_comparado.png" alt="Deformación total de la app y de FEBio en las tres estructuras" width="100%"></p>

<p align="center">
  <img src="comparativa_febio/porcino/figs/es/fig_paridad_comparado.png" alt="Von Mises por elemento, spinpy frente a FEBio" width="100%">
  <img src="comparativa_febio/porcino/figs/es/fig_colas_superficie.png" alt="Distribución de von Mises en la capa superficial, spinpy y FEBio" width="100%">
</p>

#### Tensor, convergencia y fallo progresivo

<p align="center"><img src="comparativa_febio/porcino/figs/es/fig_tensor.png" alt="Constantes de ingeniería del tensor periódico, spinpy y FEBio" width="85%"></p>

<p align="center">
  <img src="comparativa_febio/porcino/figs/es/fig_convergencia.png" alt="Convergencia de malla de E_app en spinpy y FEBio" width="55%">
</p>
<p align="center">
  <img src="comparativa_febio/porcino/figs/es/fig_fallo.png" alt="Fallo progresivo con spinpy y con FEBio como solver" width="100%">
</p>

#### Hasta dónde vale lo lineal

| estructura | E_app de la app (MPa) | desvío no lineal a 1 MPa | carga de fallo de Pistoia (MPa) | desvío no lineal a esa carga | E_app con plato rígido / con fuerza |
|---|---|---|---|---|---|
| VOI | 4021 | −0,07 % | 21,8 | −1,6 % | 1,06 |
| Spinodoide | 1725 | −0,70 % | 12,5 | **−8,0 %** | **1,69** |
| Dual-lattice | 2699 | −0,22 % | 15,4 | −3,4 % | 1,23 |

<p align="center"><img src="comparativa_febio/porcino/figs/es/fig_rigidez.png" alt="Módulo aparente en spinpy y FEBio, lineal, no lineal y con plato rígido" width="85%"></p>

- **En el VOI, el ensayo lineal de la app vale hasta su carga de fallo**
  (−1,6 %; el criterio de Pistoia se cumple al 2,07 % del tejido en lugar del
  2 %).
- **En el spinodoide, no del todo.** Cerca de su carga de fallo pierde un 8 %
  de rigidez y su p99 de superficie sube un 8,7 %; con los 100 N del protocolo
  de Tapia (11 MPa sobre 3 mm de lado), el p99 lineal queda un 7,7 % corto.
- **La causa es la condición de carga, igual que en H4.** Con fuerza impuesta
  sobre el hueso del techo, las trabéculas cortadas por la cara cargada
  trabajan como voladizos. Un plato rígido reduce el desvío del spinodoide a
  −2,6 % y sube su módulo lineal un 69 %.

#### Lo que la comparación dice de los candidatos

Con los dos programas de acuerdo, las diferencias entre estructuras son de
las estructuras. Con BV/TV igualado a menos del 1 %, **el *dual-lattice* tiene
0,67 veces la rigidez del VOI y el spinodoide 0,43**; el spinodoide duplica el
p99 de superficie del hueso y pierde el 78 % de su rigidez al romperse el
primer 2 % del tejido (el VOI, el 24 %). Y un aviso que la app no daba: **los
candidatos no convergen en malla como el VOI** —entre 34³ y 40³ el VOI se
mueve un −0,8 %, el *dual-lattice* un −1,9 % y el spinodoide un −5,5 %—, así
que su rigidez a 40³ debe citarse con reservas.

### VOIs equinos de H4

El ensayo de compresión sobre tres VOIs de hueso (BV/TV 0,28 a 0,77, a 32³ y
48³) y un espinodoide ajustado:

- **El cálculo coincide en siete u ocho cifras**, dentro de tolerancias
  declaradas antes de medir.
- **En el VOI más poroso (BV/TV 0,28) la respuesta no lineal a 1 MPa se
  aparta un 16 % a 32³ y un 48 % a 48³**; en los de BV/TV 0,55 y 0,77, un
  0,06 %. Con un plato rígido el desvío baja al 0,8 %, y el propio módulo
  lineal es 2,1 veces mayor. Los tres VOIs son de un solo espécimen: es un
  caso medido, no una tasa general. En VOIs muy porosos, el módulo aparente y
  la carga de fallo deben citarse declarando la condición de carga.

### Lo que esta comparación no demuestra

Coincidir con FEBio prueba que spinpy **resuelve bien los problemas que
plantea**, no que esos problemas representen el hueso real. La malla de
vóxeles, el tejido homogéneo e isótropo, las condiciones de contorno y el
criterio de Pistoia son supuestos que los dos programas comparten; eso solo lo
contrasta un ensayo físico.

### Reproducir

```
python comparativa_febio/comparar_febio.py          # H4, ~90 min
python comparativa_febio/porcino/validar_porcino.py # porcino, todos los análisis, ~2 h
python comparativa_febio/porcino/figuras_porcino.py # figuras, solo lee resultados
python -m pytest tests/test_25_febio.py             # versión pequeña, ~10 s
```

Necesita FEBio 4.5 (FEBio Studio 2). Los resultados quedan en
`comparativa_febio/**/resultados/*.jsonl` con su bloque de procedencia; los
`.feb` y las salidas de FEBio se regeneran y no se versionan.
`tests/test_25_febio.py` se salta si FEBio no está instalado.

> Maas, S. A., Ellis, B. J., Ateshian, G. A., & Weiss, J. A. (2012). FEBio:
> finite elements for biomechanics. *Journal of Biomechanical Engineering,
> 134*(1), 011005. https://doi.org/10.1115/1.4005694

---

## Motores FEM internos: sin programas externos

Desde la V2.0.1 todos los ensayos se resuelven **dentro de spinpy**. FEBio ya
no se usa ni se busca; la exportación a `.feb` se conserva como formato de
intercambio. En **Análisis mecánico**, «Motor FEM» elige quién resuelve, y
«Malla» y «Análisis» qué se resuelve:

| motor | mallas | análisis | en el instalador de Windows |
|---|---|---|---|
| **App (spinpy)** | ladrillos (hex8) | lineal | sí (resolvedor de siempre, validado) |
| **NGSolve** (recomendado) | hex8 y TET10 | lineal y no lineal (St. Venant-Kirchhoff, neo-Hookeano) | sí |
| scikit-fem | hex8 y TET10 | lineal y no lineal | sí |
| FEniCSx | hex8 y TET10 | lineal y no lineal | no (solo conda-forge; compila C al ejecutarse) |
| SfePy | hex8 y TET10 | lineal; no lineal solo SVK | no (sin ruedas para Windows) |

«Comparar motores…» (panel) e **«Informe FEM (Auto)…»** (barra superior)
resuelven la misma malla con **varios motores a la vez** y dan una tabla
comparativa entre motores y frente a la app, que pasa también al informe de
publicación. El informe automático tiene su propia fila «Motores FEM (tabla
comparativa)». Cada resolución corre en un proceso hijo: «Detener» lo corta y
un fallo de memoria no cierra la ventana. El mismo cálculo corre desde la
línea de comandos:

```bash
python -m spinpy.fem VOI.vtk --protocolo app tapia2026 --malla hex8 tet10 --motores app ngsolve
```

### Informe: comparación de los motores

📄 **[Informe completo en PDF](comparativa_motores/INFORME.pdf)** ·
[versión Markdown](comparativa_motores/INFORME.md) ·
[tablas](comparativa_motores/tablas.md) ·
[datos](comparativa_motores/resultados/)

| resultado | valor |
|---|---|
| bloque macizo, E_app = E_s (hex8 y TET10, los cinco motores) | ≤ 10⁻¹¹ |
| compresión no lineal hasta el 20 %, frente a la solución cerrada | ≤ 4·10⁻¹² |
| cavidad con ladrillos, motores frente a FEBio 4.5 (E_app, p99) | 7,7·10⁻⁹ · 1,7·10⁻⁹ |
| espinodoide, desplazamientos entre motores (directos) | 10⁻¹³ a 10⁻¹¹ |
| TET10 a 790 599 GDL: NGSolve (Cholesky) · FEniCSx (MUMPS) · scikit-fem · SfePy | 45 s · 22 s · 905 s · 1010 s |
| NGSolve: Cholesky propio frente a PARDISO de MKL | 1,4-1,6× más rápido, 2,3-2,8× menos memoria |

<p align="center"><img src="comparativa_motores/figs/fig3_tiempo_tet10.png" alt="Tiempo de resolución del espinodoide con malla suave TET10 frente a los grados de libertad, por motor y resolvedor" width="90%"></p>

Tres hallazgos de fiabilidad, medidos, que decidieron la configuración: la
tangente de St. Venant-Kirchhoff de SfePy no es la derivada de su residuo
(error de 37 %, Newton lineal); el CG + GAMG de FEniCSx diverge en la malla
TET10 de un espinodoide real; y el CG + pyamg de scikit-fem se detiene en un
residuo de 10⁻¹⁰ con un error de desplazamiento de hasta 0,9 % en esas
mallas. Por eso NGSolve resuelve la malla suave con BDDC o con su Cholesky,
no con un multigrid algebraico genérico. El trabajo encontró y corrigió
además dos fallos del mallado TET10 de la app (tetraedros planos sobre las
caras del cubo que abortaban la malla, y nodos intermedios fuera del punto
medio tras el ajuste a los planos).

### Antecedente: malla suave (TET10) frente a ladrillos, con FEBio

📄 [Informe en PDF](comparativa_febio_tet/INFORME.pdf) ·
[versión Markdown](comparativa_febio_tet/INFORME.md) ·
[datos](comparativa_febio_tet/resultados/cavidad.jsonl)

Con FEBio 4.5 (V1.0.x) se estableció que la malla suave no hace converger el
pico de von Mises en la cavidad esférica (la rigidez sí es estable) y que en
hueso real a 32³ los puntales de dos vóxeles salen demasiado blandos: la
comparación útil es a 48³ o más. Esas conclusiones son de la malla, no del
programa, y siguen valiendo con los motores internos.

## Tiempos de cómputo y protocolo de Tapia en cada motor

📄 **[Informe completo en PDF](comparativa_motores/INFORME_TIEMPOS_Y_TAPIA.pdf)** ·
[tiempos (Markdown)](comparativa_motores/tiempos_sesion/INFORME_TIEMPOS.md) ·
[protocolo de Tapia (Markdown)](comparativa_motores/tapia/INFORME_TAPIA_SOLVERS.md) ·
[datos de tiempos](comparativa_motores/tiempos_sesion/) ·
[datos del protocolo de Tapia](comparativa_motores/tapia/resultados/tapia.jsonl)

### Tiempo de ejecución de cada motor

Se repitió la campaña de la comparativa de motores (95 corridas, 4 hilos, un
proceso hijo por corrida, una sola repetición por combinación) en un Xeon a
2,10 GHz de 4 CPU y 15 GB. Tiempo total del motor, en segundos:

| problema | GDL | App | NGSolve | FEniCSx | scikit-fem | SfePy |
|---|---:|---:|---:|---:|---:|---:|
| espinodoide hex8 64³, directo | 365 655 | 47,5 (CG + AMG) | 9,2 | 9,9 | n/d | n/d |
| espinodoide hex8 64³, iterativo | 365 655 | 47,5 | 50,9 | 43,3 | 130,0 | 55,1 |
| espinodoide TET10 48³, directo | 790 599 | n/d | 32,0 | 18,5 | n/d | n/d |
| espinodoide TET10 48³, iterativo | 790 599 | n/d | 43,1 | 225,0 | 672,7 | 806,1 |
| espinodoide 24³ no lineal (SVK) | 30 672 | n/d | 6,3 | 3,2 | 110,4 | fallo |

n/d: no ejecutado o no resuelto por ese motor (la app no resuelve TET10; los
directos de scikit-fem y SfePy no se ejecutaron por encima de 1,5·10⁵ GDL).
La ordenación entre motores coincide con la de la campaña publicada; los
tiempos de esta sesión fueron menores (mediana 0,73 veces los publicados,
n = 46 pares). NGSolve usó su Cholesky propio, no PARDISO, porque la versión de
PyPI ya no incluye MKL.

<p align="center"><img src="comparativa_motores/tiempos_sesion/t_escala_hex.png" alt="Tiempo frente a grados de libertad en el espinodoide con hexaedros, por motor y resolvedor" width="90%"></p>

### Protocolo de Tapia et al. (2026) resuelto con cada motor

Se aplicó el protocolo (malla de ladrillos a 40³, base empotrada, E_s = 18 GPa,
ν = 0,3, 100 N axiales, elasticidad lineal) a dos VOI porcinos reales de
micro-TC (C2 y C4) y a su spinodoide y su dual-lattice ajustados, seis
estructuras en total, con los cinco motores. Lo que se replica es el protocolo
de ensayo y el tipo de salida, no el estudio original (vértebras de cérvidos,
tetraedros de 0,05 mm en ANSYS): los valores absolutos no son comparables con
los publicados, y sí lo son entre motores.

| estructura | E_app (MPa) | p99 von Mises (MPa) | máx. von Mises (MPa) | ‖u‖ máx. (mm) |
|---|---:|---:|---:|---:|
| C2 · VOI | 3219,6 | 91,2 | 203,1 | 0,0272 |
| C2 · spinodoide | 1361,4 | 162,6 | 874,7 | 0,1214 |
| C2 · dual-lattice | 2571,0 | 109,1 | 509,9 | 0,1453 |
| C4 · VOI | 3017,6 | 94,6 | 275,4 | 0,0408 |
| C4 · spinodoide | 857,6 | 231,9 | 482,9 | 0,1260 |
| C4 · dual-lattice | 2392,6 | 117,3 | 270,8 | 0,0323 |

Los cinco motores dieron estas mismas cifras. Elemento a elemento, la mayor
diferencia de von Mises frente a NGSolve con resolvedor directo (como fracción
del p99) fue de 3,7·10⁻⁹ a 9,1·10⁻⁹ con la app, de 3,7·10⁻¹¹ a 1,4·10⁻¹⁰ con
scikit-fem y SfePy, de 2,8·10⁻¹² a 2,2·10⁻¹¹ con FEniCSx y de 4,3·10⁻¹⁴ a
1,5·10⁻¹³ con NGSolve (que usa el mismo algoritmo que la referencia, así que
solo mide redondeo). El orden coincide con el de las tolerancias de los
resolvedores. La deformación total da diferencias de magnitud similar. Los
mapas de los cinco motores son indistinguibles a simple vista.

<p align="center"><img src="comparativa_motores/tapia/figs/mapa_vm_solvers.png" alt="Tensión de von Mises de cada motor en las seis estructuras, protocolo de Tapia" width="100%"></p>

<p align="center"><img src="comparativa_motores/tapia/figs/mapa_u_solvers.png" alt="Deformación total de cada motor en las seis estructuras, protocolo de Tapia" width="100%"></p>

<p align="center"><img src="comparativa_motores/tapia/figs/resumen_diferencias.png" alt="Mayor diferencia por elemento de cada motor frente a NGSolve directo" width="100%"></p>

Con una malla común y resolvedores convergidos, la elección del motor no
cambia los campos del protocolo; las diferencias entre estructuras superan en
varios órdenes de magnitud a las diferencias entre motores. Límites: dos VOI de
cuatro, un ajuste y una semilla por VOI y familia, solo hexaedros a 40³, sin
no linealidad ni convergencia de malla, y tolerancias de resolvedor sin igualar.
Los VOI no se distribuyen con el repositorio.

---

## Documentación

La validación mecánica frente a FEBio está en
[`comparativa_febio/porcino/INFORME.pdf`](comparativa_febio/porcino/INFORME.pdf),
y la comparación de los motores FEM internos en
[`comparativa_motores/INFORME.pdf`](comparativa_motores/INFORME.pdf).

`docs/MANUAL_spinpy.pdf` documenta cada módulo y cada función, y se genera
del propio código (`python docs/generar_manual.py`). Los docstrings de este
proyecto no son un resumen: llevan las decisiones de diseño, los sesgos
medidos y las trampas que costó encontrar.

La evidencia con la que se incorporó la familia *level-set foam* (protocolo,
resultados y límites) está en
[`docs/familias/LEVEL_SET_FOAM.md`](docs/familias/LEVEL_SET_FOAM.md), con los
scripts para repetirla en [`docs/familias/experimento/`](docs/familias/experimento/LEEME.md).

---

## Probar el código y contribuir

- **Sin instalar nada**: abre
  [`ejemplos/spinpy_inicio.ipynb`](ejemplos/spinpy_inicio.ipynb) en Colab
  ([![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/cgt1989/spinpy/blob/main/ejemplos/spinpy_inicio.ipynb)),
  o «Reabrir en contenedor» en VS Code o GitHub Codespaces
  (`.devcontainer/`).
- **Mapa del código**: [`docs/ARQUITECTURA.md`](docs/ARQUITECTURA.md).
- **Cómo contribuir**: [`CONTRIBUTING.md`](CONTRIBUTING.md). Quien sabe de
  elementos finitos puede añadir un motor con un archivo y una fila de una
  tabla: [`docs/AGREGAR_UN_MOTOR_FEM.md`](docs/AGREGAR_UN_MOTOR_FEM.md).
- **Errores**: un *issue* con el formulario «Error» (pide un VOI mínimo y la
  autocomprobación).

---

## Validación experimental: estado y procedimiento

**Estado actual.** Los valores mecánicos absolutos de spinpy (módulo aparente,
carga de fallo, tensiones) son resultados de simulación verificados
numéricamente frente a soluciones analíticas, FEBio y cinco motores de
elementos finitos. **No han sido contrastados con ensayos mecánicos del hueso
al que corresponden los VOIs.** Hasta que exista ese contraste, deben leerse
como comparaciones relativas entre estructuras bajo una misma condición de
carga, y no como predicciones de la resistencia o la rigidez de un espécimen
real. La morfometría, en cambio, está contrastada con soluciones
manufacturadas y con BoneJ (sección anterior).

**Procedimiento disponible.** `spinpy.validacion_exp` (y la orden
`spinpy-validar-exp`) compara lo predicho con lo medido para una o varias
magnitudes y calcula: error cuadrático medio, error relativo medio absoluto y
sesgo; coeficiente de concordancia de Lin con su intervalo de confianza; regresión con
intervalos de confianza de pendiente e intercepto; Bland-Altman en escala logarítmica (la
razón medido/predicho, porque el error de la mecánica trabecular es
multiplicativo); correlación de Spearman; y calibración del módulo del tejido
E_s con validación cruzada dejando uno fuera, que separa un error de escala
(E_s mal supuesto, corregible) de un error de forma (la geometría no explica
las diferencias entre especímenes).

```
python ejemplos/predecir_para_ensayo.py --salida predicciones.csv   # columna 'medido' vacía
# se completa 'medido' con el ensayo físico del mismo espécimen
spinpy-validar-exp predicciones.csv --ccc-min 0.9 --mape-max 0.25 \
    --pendiente-delta 0.15 --Es-usado 20000 --json contraste.json
```

Reglas de uso. Los criterios de aceptación se declaran **antes** de ver los
datos medidos; sin criterios el veredicto es «no evaluado», y un criterio que
no se puede calcular da «no evaluable», nunca «no cumple» en silencio. El
criterio del CCC compara el límite inferior de su intervalo, y el de la
pendiente exige **equivalencia** (el intervalo entero dentro de 1 ± δ), porque
un intervalo ancho por pocos datos no demuestra acuerdo. Los mismos criterios
se aplican a todas las magnitudes del CSV. Las
condiciones del ensayo (módulo del tejido, apoyo, región ensayada) deben
reproducirse en la predicción. Con varios VOIs por animal los pares no son
independientes y los intervalos salen demasiado estrechos: conviene una pareja
por animal o un modelo mixto. Con menos de 8 parejas el módulo avisa de que
los intervalos no permiten concluir equivalencia. La plantilla está en
[`datos/porcino_koria2020/ensayos_experimentales_PLANTILLA.csv`](datos/porcino_koria2020/ensayos_experimentales_PLANTILLA.csv).

---

## Limitaciones que conviene conocer

- **Sin validación experimental de los valores mecánicos absolutos** (ver la
  sección anterior).
- **Cargas con el ratón.** El solver se comprueba contra soluciones cerradas
  (compresión, expansión lateral, torsión y flexión de una barra), contra el
  ensayo de compresión de la aplicación y por equilibrio de fuerzas y
  momentos; no contra ensayos físicos. El factor de Pistoia se calibró con
  compresión de radio distal: con una fuerza concentrada o un desplazamiento
  impuesto es un índice relativo, no una carga de rotura, y el máximo de von
  Mises bajo una carga puntual depende de la malla (el percentil 99 es más
  estable). Los apoyos del barrido de ángulo no giran con la carga. Las
  regiones elegidas con el ratón se resuelven sobre la malla de vóxeles; el
  cilindro recortado no se admite, como en el resto del análisis mecánico.
- **Medida sobre malla en macOS con Apple Silicon.** En la verificación
  automática, `tests/test_07_malla.py::test_losa_tapas_excluidas` falla en
  macOS (BS +2,34 % frente a la tolerancia del 1 %) y pasa en Linux y Windows.
  En una losa simétrica, dos de las cuatro caras pierden área de tapa solo en
  ARM, lo que apunta a la reparación de la malla (PyMeshFix) o al recorte de
  VTK. Hasta aclararlo, no use el modo de malla en macOS para valores que vaya
  a citar; el modo de vóxeles no está afectado.
- **La segmentación es un umbral global.** Es la mayor fuente de
  incertidumbre de todo el proceso, y por eso la aplicación declara cuál se
  aplicó en vez de esconderlo.
- **La familia espinodal tiene un límite propio**: una sola longitud
  característica da un espesor trabecular uniforme, y el hueso no lo es. Un
  spinodoide que iguala BV/TV, Tb.Th y DA puede ser bastante más blando que el
  hueso al que se ajustó; spinpy lo mide y lo dice.
- **Level-set foam está validado solo sobre hueso subcondral porcino.** Cuatro
  VOI del mismo conjunto de datos, una sola realización mecánica por VOI y sin
  una referencia mecánica externa: no dice nada todavía sobre el sesamoideo
  equino. Su ajuste es una primera pasada, menos calibrada que el de las otras
  dos familias, y los parámetros de forma ganadores cambian de un VOI a otro.
- Los optimizadores de Pareto, bayesiano y MOBO siguen solo en MATLAB.
- Por debajo de ρ ≈ 0,25 (clase isótropa) la homogeneización periódica no
  alcanza la tolerancia declarada: es una propiedad del régimen cercano al
  umbral de rigidez, y la aplicación lo reporta.

---

## Citar

Si usas este software, cítalo con los metadatos de [`CITATION.cff`](CITATION.cff).

**Autores:** Carlos González-Torres
([ORCID](https://orcid.org/0000-0002-7765-6388)), David Ortiz-Puerta
([ORCID](https://orcid.org/0000-0001-6285-3066)) y Mauricio A.
Sarabia-Vallejos ([ORCID](https://orcid.org/0000-0001-5128-796X)) —
Universidad de Valparaíso.

Métodos implementados: Kumar et al. 2020 (generador espinodal), Vafaeefar et
al. 2022 (*dual-lattice*), Sonon et al. 2015 y Kilingar et al. 2019 (*level-set
foam*, con la librería morphoGen de Dirrenberger, 2026), Andreassen & Andreasen 2014 (homogeneización),
Harrigan & Mann 1984 (tensor MIL), Pistoia et al. 2002 (criterio de fallo),
Odgaard & Gundersen 1993 (Conn.D), Hildebrand & Rüegsegger 1997 (espesor local
y SMI), Doube 2015 (Ellipsoid Factor), Parfitt (modelo de placas).

## Licencia

**El código fuente es MIT.** Ver [`LICENSE`](LICENSE). Quien importe el
paquete `spinpy` desde un script o un cuaderno no arrastra ninguna obligación
de copyleft: el núcleo no depende de Qt.

**El ejecutable de Windows es GPL-3.0**, porque incluye PyQt5, que es GPL v3.
Es una obra combinada y su redistribución queda sujeta a esa licencia; el uso,
en cambio, no tiene restricción alguna, y lo que produzcas con él es tuyo. El
detalle, con la lista de componentes de terceros, está en
`instalador/LICENCIA_BINARIO.txt`.

Migrar la interfaz a PySide6 (LGPL) no bastaría por sí solo para tener un
binario sin copyleft: `pymeshfix` es GPL v3 y `tetgen` deriva de código AGPL.

**morphoGen (familia *level-set foam*) es GPL-3.0-or-later** y es una
dependencia opcional (`spinpy[level-set]`): el núcleo MIT no la importa salvo que
se elija esa familia. Quien redistribuya spinpy junto con ella queda sujeto a la
GPL sobre la obra combinada.
