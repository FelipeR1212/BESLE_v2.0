# Configuración de simulaciones sin recompilar

BESLE puede leer los parámetros que antes estaban escritos dentro de
`src/Set_parameters.f90` desde el archivo externo `BESLE.nml`. El ejecutable se
compila una sola vez. Después se puede editar el archivo, guardarlo y ejecutar
de nuevo la simulación sin recompilar Fortran.

Esta rama incorpora 29 parámetros en el programa en desarrollo para Windows
2.1.1. Los proyectos anteriores pueden seguir usando sus 18 parámetros.
El ejecutable publicado de la versión 2.1.0 no reconoce los nuevos nombres.
Para usarlos se necesita una compilación de esta rama.

## Uso en Windows

1. Abra BESLE desde el acceso directo.
2. Elija `2. Skip the test and create the simulation folder`.
3. Entre a la carpeta del proyecto indicada por el lanzador. En este punto no
   se ha ejecutado ningún cálculo ni se han generado archivos VTK.
4. Abra directamente `BESLE.nml` con el Bloc de notas o con otro editor de
   texto plano.
5. Cambie únicamente los valores necesarios y guarde el archivo.
6. Ejecute `run-this-simulation.cmd` dentro de la misma carpeta.

La opción 1 del lanzador es únicamente una prueba opcional de un paso para la
primera instalación o para verificar posteriormente que BESLE y Microsoft MPI
funcionan. El lanzador nunca inicia automáticamente el caso predeterminado de
200 pasos.

El lanzador conserva el archivo que usted editó en `BESLE-used.nml`. El
solver escribe en `Results/run_parameters.txt` los 29 valores que aplicará,
incluidos los que completó al leer un proyecto antiguo. También registra
el compilador, la cantidad activa de procesos, la carpeta de salida, los
pasos programados y la opción de OpenBLAS. La consola y `BESLE.log` muestran
los parámetros. El registro se escribe al inicio. Compruebe que la ejecución
terminó correctamente antes de usar los resultados.

Al repetir la simulación, el lanzador guarda `Results`, `OOC`, el archivo
de entrada usado y el registro anterior en una subcarpeta fechada de
`history`. Si se cambia `fileplace_results`, cree previamente el directorio.
El lanzador verifica allí los resultados y deja esa carpeta personalizada
fuera del archivo automático. Guarde sus salidas antes de repetir el caso.

Los proyectos se crean de forma predeterminada en
`Documentos\BESLE\2.1.1\runs`. Los archivos instalados se conservan bajo
`Program Files`.

### Cantidad de procesos MPI

La simulación principal permite elegir la cantidad de procesos en el mismo
`BESLE.nml`, dentro de `&BESLE_CONFIG`:

```fortran
    mpi_processes = 4
```

Guarde el archivo y ejecute `run-this-simulation.cmd`. El lanzador de Windows
lee ese valor antes de iniciar `mpiexec`. No se añaden opciones al menú ni
archivos de configuración adicionales. El valor inicial es `2`; si un proyecto
anterior no contiene esta línea, también se usan `2` procesos.

El valor debe ser un entero mayor o igual a `2`, escrito una sola vez. Un valor
inválido se rechaza antes de iniciar MPI o trasladar los resultados anteriores
a `history`. `BESLE.log` registra la cantidad realmente activa. Cada proceso
mantiene las bibliotecas numéricas limitadas a un hilo; procesos MPI, núcleos
físicos y pasos temporales no son la misma cosa. Una cantidad mayor no garantiza
un cálculo más rápido: también depende del tamaño del problema y de la memoria
y CPU disponibles. Este parámetro no cambia el paralelismo de los generadores
auxiliares.

Alcance de las pruebas del caso publicado: Linux valida 2, 4 y 8 procesos;
Windows valida 2 y 4. En la máquina de prueba Windows, 8 procesos se iniciaron
correctamente, pero MUMPS no pudo reservar memoria (`INFOG(1) = -13`), por lo
que esa cantidad no está certificada allí. La prueba conserva este diagnóstico
por separado; no lo considera una simulación aprobada ni reduce la cantidad
elegida automáticamente. Otras cantidades y otros casos requieren validación
en el equipo del usuario. Consulte el [registro de la prueba de 8 procesos](https://github.com/FelipeR1212/BESLE_v2.0/actions/runs/35394062936)
y la definición del error en la [guía oficial de MUMPS](https://mumps-solver.org/doc/userguide_5.9.1.pdf).

En un transitorio configurado con `time_steps = 1`, el solver conserva el nombre
histórico `Results.vtk`. Con varios pasos produce archivos numerados como
`Results_1.vtk`, `Results_2.vtk`, etc. El lanzador acepta ambas formas.

## Herramientas auxiliares en Windows

La carpeta de simulación también incluye los generadores auxiliares de
materiales, malla general y malla policristalina. Cada herramienta usa dos
archivos con responsabilidades diferentes:

| Carpeta | Archivo editable | Archivo para ejecutar |
|---|---|---|
| `Material` | `Material.nml` | `run-material.cmd` |
| `Mesh\General` | `General.nml` | `run-general.cmd` |
| `Mesh\Polycrystal` | `Polycrystal.nml` | `run-polycrystal.cmd` |

El archivo `.nml` es la única fuente de parámetros y debe conservarse. El
archivo `.cmd` no contiene una segunda configuración ni abre un editor: solo
lee el `.nml` de su misma carpeta y ejecuta el generador instalado. Por tanto,
el flujo es siempre el mismo:

1. Abra directamente el archivo `.nml` con el Bloc de notas.
2. Cambie y guarde los valores necesarios.
3. Ejecute el archivo `.cmd` de la misma fila de la tabla.

No se modifica ni se recompila ningún `.f90`, `.c` o `.cc`. Después de cada
ejecución se guarda una copia de la configuración efectiva como
`Material-used.nml`, `General-used.nml` o `Polycrystal-used.nml`, junto con el
registro correspondiente. Si ya había resultados, se conservan bajo
`history` antes de producir los nuevos.

### Material

`Material.nml` permite seleccionar las rutas de salida, el tipo y la red del
material, la cantidad de materiales, `E`, `nu`, los 21 coeficientes
independientes de la matriz elástica y los ángulos de rotación. La
configuración incluida reproduce el archivo histórico
`Data\Isotropic\Material_9.dat`.

### General

`General.nml` controla los archivos de entrada y salida, el tipo de análisis,
el número de pasos, la precisión y hasta 1000 condiciones de frontera. Para
cada condición se pueden definir dirección, tipo, función y parámetros
estáticos, lineales, cuadráticos o sinusoidales. Las expresiones internas de
las funciones personalizadas `custom_1`, `custom_2` y `custom_3` siguen siendo
código Fortran; cambiar sus fórmulas, a diferencia de seleccionar y
parametrizar las funciones disponibles, sí requiere recompilar.

### Polycrystal

`Polycrystal.nml` permite cambiar la cantidad de granos en `x`, `y` y `z`, las
dimensiones máximas, el modo regular o aleatorio de los centros y la densidad
de triangulación `dm`. `run-polycrystal.cmd` ejecuta en orden la generación de
la estructura y de la malla, y deja `Export\Mesh.dat` y `Export\Mesh.vtk`.

Los valores predeterminados de los tres archivos `.nml` reproducen exactamente
las salidas de los códigos auxiliares publicados. Una configuración inválida
se detiene antes de generar una salida nueva.

## Uso en Linux

Después de compilar BESLE por el procedimiento habitual, edite
`BESLE_ROOT/BESLE.nml` y ejecute desde `BESLE_ROOT`:

```bash
mpirun -np 2 ./BESLE
```

Con la compilación CMake, el ejecutable normalmente está en
`../build/bin/BESLE`. También se puede indicar otro archivo sin moverlo:

```bash
BESLE_CONFIG_FILE=/ruta/al/caso/BESLE.nml mpirun -np 2 ../build/bin/BESLE
```

La versión en desarrollo requiere el archivo de configuración. Si se define
`BESLE_CONFIG_FILE`, se utiliza esa ruta. En su ausencia se busca `BESLE.nml`
en la carpeta de trabajo. Si falta el archivo seleccionado, la ejecución
devuelve un código de error. En una ejecución manual, cree antes las carpetas
`OOC` y `Results` o el directorio de resultados que haya configurado.

En Linux y en ejecuciones manuales, el número de procesos se elige antes de
iniciar BESLE, mediante `mpirun -np N` o `mpiexec -n N`. Para un archivo con
`mpi_processes = 4`, utilice, por ejemplo, `mpirun -np 4 ./BESLE`. El solver no
puede crear procesos retroactivamente: si la cantidad lanzada difiere de la
configuración, muestra un aviso y conserva la cantidad indicada al comando MPI.

## Parámetros disponibles

| Parámetro | Función | Valor de referencia |
|---|---|---:|
| `mpi_processes` | Procesos MPI solicitados al lanzador Windows (mínimo 2) | `2` |
| `mesh_file` | Nombre del archivo de malla, sin `.dat` | `'Transient'` |
| `fileplace_mesh` | Carpeta de la malla | `'Mesh/Box/'` |
| `scale_size_1` | Factor de escala geométrica | `1.0000000474974513d-3` |
| `material_coefficients_file` | Archivo de coeficientes, sin `.dat` | `'Material_9'` |
| `fileplace_material` | Carpeta del material | `'Material/Data/Isotropic/'` |
| `scale_prop_mat` | Factor de escala de propiedades | `1.0d6` |
| `n_materials` | Un valor positivo activa la asignación por región | `0` |
| `material_coefficients_database` | Subcarpeta con la lista y los coeficientes | `''` |
| `int_type` | Subdivisiones para la integración no singular | `4` |
| `transient` | Activa (`1`) o desactiva (`0`) el análisis transitorio | `1` |
| `quasi_static` | Activa el análisis estático con incrementos de carga | `0` |
| `static_steps` | Incrementos estáticos, con un mínimo efectivo de uno en estático | `0` |
| `time_steps` | Pasos del transitorio | `200` |
| `dt` | Tamaño del paso temporal | `9.9999999747524271d-7` |
| `density` | Densidad del material | `7850.0d0` |
| `load_profile` | Perfil de carga | `'harmonic'` |
| `omega` | Frecuencia angular del perfil armónico | `78493.78125d0` |
| `phase` | Fase del perfil armónico | `0.0d0` |
| `bc_groups` | Número de grupos de elementos | `0` |
| `fileplace_BCs` | Carpeta con los archivos de los grupos | `''` |
| `box_face_1` | Y mínima | `6*-1.0d0` |
| `box_face_2` | X máxima | Tracción de 100 MPa en X con el perfil elegido |
| `box_face_3` | Y máxima | `6*-1.0d0` |
| `box_face_4` | X mínima | Desplazamiento cero en X, Y y Z |
| `box_face_5` | Z mínima | `6*-1.0d0` |
| `box_face_6` | Z máxima | `6*-1.0d0` |
| `results_file` | Prefijo de los archivos VTK | `'Results'` |
| `fileplace_results` | Carpeta de salida | `'Results/'` |

### Elegir el tipo de análisis

Para aplicar una carga constante en un solo paso, edite las líneas de la
[plantilla](../BESLE_ROOT/BESLE.nml) dentro de `&BESLE_CONFIG`. Conserve el
resto del archivo y evite repetir asignaciones.

```fortran
    transient = 0
    quasi_static = 1
    static_steps = 1
    load_profile = 'Heaviside'
```

Con `quasi_static = 1`, omitir `transient` equivale a desactivarlo. Activar
ambas opciones explícitamente produce un error. Si ambas valen cero, el
programa selecciona el análisis estático y avisa. Si en estático faltan los
incrementos o su número es menor de uno, usa uno y lo indica en el registro.
En transitorio se requieren `time_steps`, `dt` y `density` positivos.

En condiciones por cara, `Heaviside` aplica la carga completa y `ramp`
la incrementa linealmente hasta el último paso. El perfil predeterminado
`harmonic` usa `dt`, `omega` y `phase` para modular la carga incluso si se
selecciona un análisis estático. Para una carga estática constante elija
`Heaviside` explícitamente.

### Prescribir valores en las seis caras

Cada vector contiene `valor_x, tipo_x, valor_y, tipo_y, valor_z, tipo_z`.
El tipo `0` prescribe desplazamiento en metros y el tipo `1` prescribe
tracción en pascales. Si la segunda entrada es `-1`, se desactiva toda la
cara. La expresión Fortran `6*-1.0d0` repite ese valor seis veces. Las caras
2 y 4 conservan sus condiciones originales si se omiten. Para liberarlas,
desactívelas explícitamente.

Para impedir el desplazamiento en Z en las dos caras perpendiculares a ese
eje, manteniendo nulas las tracciones en X y en Y, use estas líneas junto
con los apoyos y la carga del modelo.

```fortran
    box_face_5 = 0.d0,1.d0, 0.d0,1.d0, 0.d0,0.d0
    box_face_6 = 0.d0,1.d0, 0.d0,1.d0, 0.d0,0.d0
```

Consulte los casos de [tracción uniaxial](../tests/solver/config/P1A.nml) y
[deformación plana](../tests/solver/config/P1B.nml). Ambos necesitan
`Model.dat` en `Mesh/Custom/` e `Iso_nu03.dat` en `Material/Data/Isotropic/`.
Los dos archivos se incluyen en [config](../tests/solver/config).

### Cortante con traslación libre en Z

En el ensayo de cortante original, las condiciones de frontera permiten
desplazar todo el sólido en Z sin deformarlo. Para poder comparar soluciones,
BESLE fija en cero la media de los desplazamientos en Z de los puntos de
colocación antes de recuperar las tensiones. Esta referencia deja libre
cada punto y no impone un apoyo físico. La media de las filas del VTK puede
diferir levemente por la interpolación de los vértices.

El modo automático usa las condiciones efectivas de los elementos. Requiere
una región, un incremento estático lineal, condiciones por caras, tracción
nula en Z y los otros cinco movimientos rígidos restringidos. Si hay un
desplazamiento prescrito en Z, el cálculo conserva ese apoyo y sigue la
ruta habitual. Los transitorios, los modelos con grupos o varias regiones,
las grietas, la falla, las restricciones puntuales y las fuerzas de cuerpo
quedan fuera del modo automático.

En este cálculo de una región, si Z queda libre y hay tracción vertical
o algún otro movimiento rígido libre, revise las condiciones de frontera.
BESLE detiene el cálculo y registra `BESLE DATUM ERROR`. También comprueba
que la matriz admita la traslación y rechaza una corrección relativa del
vector de carga discreto superior a `1e-5`. Este límite es adimensional.

El registro `BESLE.log` muestra `Static datum: mean-z (auto)`, la fracción
proyectada y los residuos relativos frente al vector original y al proyectado.
La proyección elimina solo la componente incompatible con la matriz discreta.
Conserve los dos residuos. La coordenada absoluta en Z depende de la referencia.

Para diagnósticos con el motor directo, la variable de entorno
`BESLE_STATIC_DATUM` admite `auto` (predeterminado), `mean-z` (exige que
el caso sea admisible) y `legacy` (reproduce la resolución anterior).
El control histórico puede tener una traslación arbitraria. Para volver al
modo automático, elimine la variable del entorno antes de la siguiente
ejecución. Se conserva el formato de `BESLE.nml`.

### Orientación de los triángulos y comprobación de P2

En los análisis estáticos lineales de una sola región sin grietas, si el
orden de los vértices se opone al sentido exterior de la cara, BESLE invierte
la normal deformada completa. El registro muestra `Static recovery: full normal orientation`.
Esto mantiene la perpendicularidad con las aristas deformadas al calcular
las tensiones y deformaciones. El ajuste se aplica después de resolver
los desplazamientos, también cuando hay apoyos prescritos en Z. Los modelos
de varias regiones, los transitorios, los casos con grietas o falla y el
modo de diagnóstico `BESLE_STATIC_DATUM=legacy` conservan la orientación anterior.

Para el cubo original de P2, con escala de visualización unitaria, recupere
la posición inicial con `POINTS - Disp`. En la cara inicial x = 10 mm, el VTK
contiene 144 filas repartidas entre 25 vértices. El promedio de esas filas,
la integral dividida por el área de los 32 triángulos cargados y el máximo
son medidas distintas. Desde la raíz del repositorio, ejecute
`python tests/solver/p2_sampling.py Results/Results.vtk` con la ruta de su
archivo. El programa solo lee el VTK y devuelve el código 1 cuando la media
de las filas difiere de 4,926 µm en más del 0,5 %. Esa cifra sigue en revisión.

### Grupos y materiales por región

Si `bc_groups` es positivo, las condiciones de los archivos de grupo tienen
prioridad sobre todas las caras. El programa lo avisa. Indique en
`fileplace_BCs` la carpeta de `BCs_1.dat` hasta `BCs_N.dat`. Cada archivo
debe contener una fila de carga por incremento. En el [ejemplo P3](../tests/solver/config/P3.nml)
se ejecuta primero `Mesh/General/run-general.cmd` con `General.nml` sin
cambios. Así se generan la malla y los dos grupos con 50 filas cada uno.

Con `n_materials = 0` se usa `material_coefficients_file`. Con un valor
positivo, `material_coefficients_database` selecciona una subcarpeta de
`fileplace_material`. Allí, `List_Mat.dat` proporciona un identificador por
región en el orden de la malla. Cada identificador remite a un archivo
`Mat_<id>.dat`. Varias regiones pueden compartir el mismo material. Por
ejemplo, P3 indica 57 regiones y utiliza `Mat_0.dat` y `Mat_1.dat`.

### Integración

Los valores admitidos de `int_type` son `1`, `4`, `8` y `16`. Ajustan la
subdivisión de la integración no singular disponible en el solver.
La integración adaptativa casi singular para placas delgadas queda pendiente.

## Formato y reproducibilidad

`BESLE.nml` usa el formato estándar Fortran NAMELIST. Los números reales pueden
escribirse con exponente `d`, por ejemplo `5.0d7`. No elimine la línea inicial
`&BESLE_CONFIG` ni la barra `/` final.

La precisión de la plantilla conserva las conversiones numéricas del caso
publicado. Para repetir un experimento, guarde la malla, los coeficientes, las
condiciones de contorno, la versión del programa, el registro y los dos
archivos de configuración. Puede copiar el bloque de `run_parameters.txt` a
un archivo `.nml` en la carpeta del caso. Las líneas que comienzan por `!`
son comentarios. Si la corrida original se limitó con `BESLE_MAX_STEPS=1`,
repita el mismo límite para ejecutar solo el primer paso. Conserve también la
selección de OpenBLAS. El valor `automatic` permite que la biblioteca elija
según el procesador.

## Diagnóstico de errores

- Si aparece `BESLE CONFIGURATION ERROR`, revise el nombre del parámetro o
  la ruta indicada. El proceso 0 verifica los datos de la malla, los índices,
  el reparto por regiones y los coeficientes de cada material utilizado.
- Para los grupos se comprueban el tamaño, los elementos, los tipos y las
  filas de carga necesarias para los pasos programados. Un elemento repetido
  entre grupos crea una asignación ambigua y se rechaza.
- Si aparece `MUMPS ERROR`, localice `INFOG(1)` y `INFOG(2)` en el registro.
  Con `-10` revise las restricciones que impiden el movimiento rígido. Con
  `-13` revise la RAM disponible. Empiece con dos procesos y aumente la
  cantidad solo si el equipo tiene suficiente memoria. Un mensaje
  `COMPLETED!` de una etapa anterior no confirma que se resolvió el sistema.

En el archivo VTK, cada componente de `Disp` conserva el desplazamiento
impuesto en los vértices compartidos. El programa promedia los componentes
libres dentro de cada región. Los puntos se muestran en la posición deformada.
Con la escala de salida predeterminada, reste `Disp` de `POINTS` para seleccionar
una cara de la geometría original.

### Cálculo regional y recuperación de tensiones

En los transitorios lineales con varias regiones se resuelve
`M F = G That - H Uhat` en el proceso cero. Ambos perfiles acumulan cada
producto en orden creciente del índice interno. La opción estándar usa
pivoteo parcial y un orden fijo de operaciones para resolver por la derecha.
OpenBLAS selecciona el núcleo de CPU de forma automática en un entorno limpio.

En Windows, `run-reproducible.cmd` fija el núcleo Sandybridge y conserva
la misma resolución regional de orden fijo que el perfil estándar. En Linux
x64 con AVX, configure un hilo de BLAS, `OPENBLAS_CORETYPE=Sandybridge`,
`BESLE_STRESS_RECOVERY=balanced` y `BESLE_DRM_MASS=ordered` para reproducir
este perfil. Los lanzadores reproducibles anteriores usaban la resolución
transpuesta con LAPACK. Para contrastarla, ejecute directamente el motor
con `BESLE_DRM_MASS=solve`. Verifique el método registrado en cada prueba.

El cálculo directo requiere memoria automática y regiones de hasta 2048
incógnitas, sin falla, grietas ni fuerzas de cuerpo. En los demás casos se
conserva la ruta de inversión distribuida. El registro de Windows indica
cuántas regiones emplearon resolución directa en `drm_mass_solves` y cuántas
usaron el orden fijo en `drm_ordered_solves`.

Con la falla desactivada, los transitorios y los casos cuasiestáticos de
varias regiones con grupos de elementos resuelven por defecto el sistema
local de tensiones y gradientes con escalado y pivoteo. Para cotejar el
método anterior, ejecute el motor directamente con
`BESLE_STRESS_RECOVERY=legacy` y `BESLE_DRM_MASS=inverse`. El lanzador de
Windows selecciona la ruta regional según el perfil elegido.
