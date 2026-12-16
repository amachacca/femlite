# FemLite 0.5.0

Paquete educativo de elementos finitos para elasticidad lineal bidimensional con pequeñas deformaciones. Incluye el triángulo de tres nodos CST (Constant Strain Triangle), formulado en coordenadas cartesianas, y el triángulo cuadrático isoparamétrico T6 (LST).

## Aplicación de escritorio

Instala el motor, Gmsh y la interfaz Qt:

```bash
python -m pip install -e ".[app]"
python -m femlite_app --json models/muros_acoplados.json
```

También se puede ejecutar `femlite-app --json models/muros_acoplados.json` desde la consola. Sin argumentos se abre el modelo de referencia si se ejecuta desde la raíz del repositorio, o se solicita un archivo JSON.

La aplicación usa PySide6 (Qt 6) y un único lienzo Matplotlib. En Linux puede requerir las bibliotecas de sistema de Gmsh, como libGLU. La dependencia Qt se instala con el extra `[app]`.

El motor puede instalarse de forma independiente mediante `python -m pip install .`. NumPy, SciPy y Matplotlib son las dependencias base. Opcionalmente, con SuiteSparse/CHOLMOD instalado, usa `python -m pip install ".[cholmod]"` para el solucionador de alto rendimiento.

### Flujo de uso

1. Abrir un modelo JSON. Se muestra la geometría, apoyos y cargas.
2. En **Modelo**, elegir la familia triangular o cuadrilateral, el algoritmo Gmsh, los tamaños mínimo y máximo de referencia y las iteraciones de suavizado (deslizador y campo numérico sincronizados).
3. Elegir un elemento finito compatible mediante los botones de selección. Solo se muestran elementos cuya formulación y adaptador gráfico estén registrados.
4. El **Mallado automático** viene activado: la malla se regenera en segundo plano 300 ms después del último cambio. Los tamaños iniciales se calculan a partir de la geometría y se pueden ajustar con deslizadores o con los campos numéricos adyacentes. Si se desactiva el modo automático, pulsa **Generar malla**. La conectividad de las aristas conserva las condiciones de frontera independientemente de la discretización.
5. Pulsar **Ejecutar análisis**, arriba a la derecha. Se ensambla y resuelve usando FEMLite y se habilita la pestaña **Resultados**.
6. Elegir **Modelo** o un resultado (selección exclusiva). La casilla **Mostrar en estado deformado** cambia la geometría representada, no los valores calculados. Ajusta la escala de deformada si lo necesitas. Zoom con la rueda, pan arrastrando y doble clic para ajustar la vista. El centro y el zoom se conservan al cambiar de resultado.

Los elementos CST y T6 están disponibles para el análisis triangular. Seleccionar T6 genera una malla de segundo orden con seis nodos por elemento. Las mallas cuadriláteras se pueden generar e inspeccionar, pero el análisis correspondiente permanece deshabilitado hasta implementar Q4 u otro elemento compatible. Los tamaños Gmsh son objetivos de discretización, no garantías estrictas del tamaño final de cada celda; la recombinación y subdivisión pueden reducirlos.

### Archivo JSON de referencia

`models/muros_acoplados.json` contiene puntos geométricos, aristas orientadas, contorno exterior y huecos, material, espesor, estado plano, apoyos y cargas. Los apoyos se asocian a aristas. Las fuerzas de borde son resultantes totales (N), que se distribuyen con las integrales de las funciones de forma de línea. El peso propio se define como fuerza de volumen (N/m³). Las dimensiones, propiedades y fuerzas del ejemplo son ilustrativas.

El esquema actual admite una superficie plana con huecos poligonales rectos y un material homogéneo. El archivo permanece igual al cambiar tamaño de malla o familia de elemento.

## Ejemplo mínimo

```python
from femlite import model

model.new(ndm=2, ndf=2)

model.node(1, 0.0, 0.0)
model.node(2, 1.0, 0.0)
model.node(3, 1.0, 1.0)
model.node(4, 0.0, 1.0)

E, nu, t = 210e9, 0.3, 0.01

model.cst(1, 1, 2, 3, E, nu, t, mode="plane_stress")
model.cst(2, 1, 3, 4, E, nu, t, mode="plane_stress")

model.fix(1, 1, 1)
model.fix(4, 1, 1)

model.load(2, 1000, 0)
model.load(3, 1000, 0)

model.solve()

print(model.disp(2))
print(model.reaction(1))
print(model.result(1)["stress"])
print(model.result(1)["strain"])

model.view()
```

Puede crearse más de un modelo independiente mediante `from femlite import Model; m = Model()`.

## API

| Método | Descripción |
|---|---|
| `new(ndm=2, ndf=2)` | Reinicia el modelo. Admite dimensiones y GDL configurables; el CST requiere 2D y dos GDL de traslación. |
| `add(kind, tag, nodes, *args, **kwargs)` | Crea un elemento registrado. |
| `node(tag, x, y)` | Agrega un nodo cartesiano. |
| `cst(tag, n1, n2, n3, E, nu, t=1, mode="plane_stress")` | Crea un triángulo CST. Alternativa: `mode="plane_strain"`. |
| `fix(tag, ux, uy)` | 1 restringe el GDL, 0 lo libera. |
| `sp(tag, dof, value)` | Prescribe desplazamiento; GDL 1 = x, GDL 2 = y. |
| `load(tag, fx=0, fy=0)` | Agrega fuerzas concentradas. |
| `body(element_tag, bx=0, by=0)` | Agrega fuerzas constantes por unidad de volumen. |
| `traction(element_tag, n1, n2, tx=0, ty=0, end=None)` | Agrega tracción de borde por unidad de área. Si end=(tx2,ty2), varía linealmente entre los nodos. |
| `element_load(tag, vector)` | Agrega un vector de cargas equivalentes en el orden local del elemento. |
| `assemble()` | Devuelve K en CSC y F; conserva el ensamblaje COO en model.K_coo. |
| `solve(backend="auto")` | Devuelve U. Prueba CHOLMOD si está instalado; en caso contrario utiliza Cholesky integrado. También acepta "python" o "cholmod". |
| `disp(node_tag)` | Desplazamiento [ux, uy]. |
| `nodal_force(node_tag)` | Fuerza externa ensamblada, incluidas cargas equivalentes. |
| `reaction(node_tag)` | Residuo nodal KU − F; corresponde a reacciones en GDL restringidos. |
| `result(element_tag)` | Resultados elementales: para T6, campos en el centroide y fuerzas/energía integradas. |
| `field(element_tag, xi, eta)` | Campos puntuales del T6 evaluados en coordenadas naturales. |
| `t6(tag, n1, n2, n3, n4, n5, n6, E, nu, t=1, mode="plane_stress", order=6)` | Triángulo cuadrático isoparamétrico; nodos intermedios 12, 23, 31. |
| `plot(what, component=None, **kwargs)` | Crea una figura independiente y devuelve figure y axes. |
| `view(scale=1, show=True)` | Abre el visualizador interactivo en una ventana. |
| `plot_all(show=True, **kwargs)` | Alias de view; abre un visualizador único. |
| `export_plots(directory, **kwargs)` | Exporta los resultados a PNG secuencialmente con una sola figura. |
| `show()` | Muestra las figuras abiertas. |

Las cargas se acumulan. Cualquier modificación del modelo invalida la solución anterior. Los identificadores de los nodos no necesitan ser consecutivos. El orden global de GDL sigue el orden de creación de nodos.

Las unidades son libres, pero deben ser coherentes. Por ejemplo, N-m-Pa. El espesor multiplica las integrales de área y borde; para deformación plana puede usarse espesor unitario.

## Formulación

El vector elemental es d = [u1,v1,u2,v2,u3,v3]ᵀ. Las funciones de forma son lineales en x,y. El área geométrica es positiva, mientras que las derivadas usan el determinante con signo, por lo que se admite numeración horaria o antihoraria.

- N_i(x,y) = (a_i + b_i x + c_i y)/(2A_s), con A_s área con signo.
- B = dN/dx,dN/dy en notación de deformaciones de ingeniería.
- K_e = t A Bᵀ D B.
- ε = B d.
- σ = D ε.
- f_int = t A Bᵀ σ.
- f_end = f_int − f_distribuida.
- R = K U − F.

La matriz D se selecciona según tensión plana o deformación plana. El esfuerzo equivalente de von Mises incluye σ_z para deformación plana. La deformación cortante almacenada es γ_xy = 2 ε_xy.

El ensamblador usa el mapa de GDL de cada elemento. Para el CST, cada matriz elemental de 6×6 aporta 36 entradas al formato COO. Al convertir a CSC, se suman las entradas repetidas. Se eliminan los GDL prescritos mediante partición del sistema:

K_ff U_f = F_f − K_fc U_c.

Solo se factoriza K_ff, que debe ser definida positiva. Los mecanismos, estructuras libres y restricciones insuficientes pueden producir una excepción. No se utiliza sustitución por LU ni conversión de toda la matriz a formato denso.

## Resultados elementales

`model.result(tag)` devuelve:

- `strain`: [ε_x, ε_y, γ_xy].
- `stress`: [σ_x, σ_y, τ_xy].
- `sigma_z`, `epsilon_z`: componentes fuera del plano.
- `von_mises`: esfuerzo equivalente.
- `internal_force`: fuerzas nodales internas del elemento (6 componentes).
- `equivalent_load`: fuerzas nodales equivalentes a las cargas distribuidas del elemento.
- `end_force`: fuerza interna menos carga distribuida equivalente.
- `energy`: energía de deformación total del elemento.

También se pueden consultar las matrices mediante `model.elements[tag].getB()`, `.getD()`, `.getK()` y `.getN(x,y)`.

## Postprocesamiento

```python
model.solve()
model.view(scale=100)
```

El visualizador independiente de la API `model.view()` usa Tkinter y un único lienzo de Matplotlib. La casilla **Modelo** reúne geometría, malla, restricciones y cargas externas. Puede activarse junto a un resultado. La geometría de referencia permanece sin deformar cuando se superpone con la deformada. Las cargas concentradas y las cargas distribuidas equivalentes se distinguen por color; sus flechas utilizan escalas gráficas independientes.

Las demás casillas son mutuamente excluyentes: al activar un resultado se desactiva el anterior. Se incluyen las dos componentes de desplazamiento, la forma deformada, las cuatro componentes de esfuerzo, las cuatro de deformación, von Mises, energía, reacciones y fuerzas internas/de extremo. La interfaz clara tiene un panel lateral plegable, barra de estado con coordenadas cartesianas en tiempo real, y un lienzo sin ejes ni marco. La barra de color horizontal muestra los valores encima. Usa la rueda del ratón para hacer zoom centrado en el cursor, arrastra con el botón izquierdo o central para desplazar la vista y pulsa dos veces o usa Ajustar vista para encuadrar el dominio completo. Las reacciones conservan el encuadre del modelo incluso si se oculta la malla. Se conserva la escala geométrica en ambas direcciones al cambiar el tamaño de la ventana. También permite ajustar la escala de la deformada y guardar la vista como PNG.

Se mantiene una sola figura y se recuperan las respuestas elementales bajo demanda, una vez por sesión. Las tensiones, deformaciones, von Mises y energía elemental del CST tienen un único color por triángulo, sin promediado nodal. Los desplazamientos son lineales dentro de cada CST: se evalúa directamente u(x,y) = N(x,y)d en el centro de pequeñas subdivisiones gráficas, sin suavizado de colores ni promediado entre elementos. Los colores de esas subdivisiones son muestras del campo, no nuevos elementos finitos. Las fuerzas y reacciones se muestran como vectores nodales.

`model.plot_all()` abre el mismo visualizador. La API `model.plot("stress", "xx")` se conserva para generar una figura individual programáticamente. Para exportar sin abrir ventanas:

```python
model.export_plots("resultados", scale=100)
```

## Arquitectura

```text
femlite/
    model.py                API y estado del modelo
    elements/
        base.py             Contrato común Element
        registry.py         Registro de clases
        cst.py              Geometría, N, B, K y cargas CST
    materials/
        elastic.py          Matriz D y respuesta plana
    analysis/
        dofs.py             Numeración global de GDL
        assembly.py         Ensamblaje COO -> CSC
        static.py           Restricciones y análisis lineal
        cholesky.py         Factorización dispersa
    post/
        registry.py         Registro de adaptadores gráficos
        cst.py              Visualización específica del CST
        session.py          Sesión de figura única y caché de resultados
        model_layer.py      Malla, apoyos y cargas
        viewer.py           Interfaz de escritorio Tkinter
        viewport.py         Encuadre, zoom, pan y coordenadas
        __init__.py         Despacho, view y exportación
femlite_app/
    document.py         Lectura y validación JSON
    meshing.py          Gmsh e identificación de aristas
    elements.py         Correspondencia de tipos de elemento
    analysis.py         Conversión a modelo FEMLite
    controller.py       Estado de mallado y análisis
    preview.py          Geometría y malla sin resolver
    controls.py         Tema y controles Qt reutilizables
    settings.py         Tamaños iniciales según la geometría
    window.py           Interfaz Qt con pestañas
    __main__.py         Entrada de consola
models/
    muros_acoplados.json  Modelo de referencia
tests/
    test_femlite.py         Formulación y resolución
    test_extension.py       Extensibilidad y figura única
```

Los módulos cst.py y solver.py en la raíz conservan las importaciones anteriores.

## Cómo agregar un elemento

1. Crear una subclase de `Element` en un archivo nuevo, con atributos de clase `ndm`, `ndf` y `node_count`. El constructor recibe `(tag, nodes, xy, *args, **kwargs)` y debe guardar `tag` y `nodes`.
2. Implementar `getK()` y `response(d)`. La respuesta debe incluir `internal_force` en el orden local. Opcionalmente implementar `body()` y `traction()`, y redefinir `dof_keys` si el elemento usa un subconjunto de GDL del modelo.
3. Registrar la clase con `registry.register("nombre", Clase)` y usar `model.add("nombre", tag, conectividad, ...)`. El ensamblador y el análisis no necesitan modificaciones.
4. Implementar un adaptador gráfico con la interpolación apropiada y registrarlo mediante `femlite.post.plot_registry.register(Clase, renderer, cantidades)`. El renderizador recibe el modelo, el nombre del resultado y su componente, más opciones. Debe devolver (figura, ejes). Para el visualizador, implementar también draw(model, figure, what, component, **kwargs) y registrarlo con draw=draw; debe reutilizar la figura entregada. Las cantidades son pares (nombre, componente). Para familias mixtas se registra un adaptador explícito con una tupla de clases.

`tests/test_extension.py` contiene un resorte unidimensional de prueba (dos GDL elementales), que demuestra que el núcleo puede resolver otro tipo de elemento sin modificar el ensamblaje.

## Caso de referencia

El modelo de muros acoplados se encuentra en `models/muros_acoplados.json`. No necesita un script de ejemplo por cada formulación. La malla de Gmsh conserva las aristas de apoyo y carga; la resultante horizontal total es 150 kN y la vertical total aplicada, incluyendo peso propio, es −350.28 kN.

Para incorporar otro elemento a la aplicación registra su formulación en el motor y su adaptador de resultados, y declara su familia, orden y tipo Gmsh en `femlite_app/elements.py`. El selector se habilita únicamente cuando ambas implementaciones existen. La conversión presupone la convención de conectividad de Gmsh y el constructor de material plano usados por los adaptadores actuales; para un elemento con convenciones diferentes será necesario extender el adaptador de conversión.

## Pruebas

```bash
python -m unittest discover -s tests -v
```

Se verifican lectura JSON, mallado Gmsh triangular y cuadrilateral, orden superior, conservación de cargas y análisis CST para distintos tamaños de malla. También se verifican campos lineales en ambos estados planos, equilibrio, Cholesky, mecanismos, valores constantes en cada triángulo, modelos independientes, ensamblaje de un elemento de tamaño distinto y una figura reutilizada para todos los resultados, encuadre completo, barra horizontal y navegación del lienzo.

Alcance de esta versión: análisis estático lineal, material homogéneo e isótropo por elemento, espesor constante por elemento y condiciones de frontera cartesianas. Se distribuyen CST y T6 como elementos de producción. Todavía no incluye plasticidad, grandes deformaciones ni dinámica. La visualización de familias mixtas requiere un adaptador específico.





## Elemento T6

El elemento utiliza seis funciones cuadráticas de Lagrange y doce grados de libertad. El jacobiano se calcula en cada punto y se verifica su signo sobre el dominio triangular. Se admiten geometrías afines y no afines con contorno simple. La rigidez y las cargas volumétricas se integran mediante cuadratura Gauss-Legendre con transformación de Duffy (orden 6 por defecto, configurable por elemento); la tracción usa cuadratura unidimensional sobre la arista cuadrática. Gmsh genera aristas rectas en el esquema JSON actual. La fuerza volumétrica constante en un T6 afín actúa, de forma consistente, sobre los tres nodos intermedios.

La API ofrece `getN(xi,eta)`, `getJ(xi,eta)`, `getB(xi,eta)`, `getC(xi,eta)`, `getH(xi,eta)` (derivadas cartesianas xx, xy, yy), `getD()`, `getK()` y `getM(rho,lumped=False)`. La masa es elemental; el análisis global sigue siendo estático.

El postprocesador evalúa N y B directamente en los centroides de subdivisiones gráficas en el dominio natural. La geometría de esas subdivisiones utiliza las funciones cuadráticas, incluso en la vista deformada. No hay promediado nodal ni suavizado de esfuerzos. La densidad de energía se evalúa puntualmente; la energía total se muestra por elemento. El campo gráfico es una aproximación por muestras, no una interpolación de esfuerzos nodales.
