# FemLite 0.2.0

Paquete educativo de elementos finitos para elasticidad lineal bidimensional con pequeñas deformaciones. Incluye el triángulo de tres nodos CST (Constant Strain Triangle), formulado en coordenadas cartesianas.

## Instalación

Desde la carpeta que contiene este archivo:

```bash
python -m pip install .
```

Dependencias: NumPy, SciPy y Matplotlib. Python 3.10 o superior.

Si se dispone de SuiteSparse/CHOLMOD y las herramientas de compilación necesarias, puede instalarse el backend opcional:

```bash
python -m pip install ".[cholmod]"
```

No es necesario para usar el paquete. El backend integrado implementa Cholesky disperso LLᵀ con permutación Reverse Cuthill–McKee, almacenamiento CSC y resolución triangular de SciPy. Es apropiado para modelos pequeños y medianos. Para mallas grandes se recomienda CHOLMOD.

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

model.plot("stress", "xx", show=True)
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
| `result(element_tag)` | Diccionario de resultados del CST. |
| `plot(what, component=None, **kwargs)` | Crea una figura independiente y devuelve figure y axes. |
| `plot_all(show=False, **kwargs)` | Crea una figura independiente por cada resultado disponible. |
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
model.plot("mesh")
model.plot("deformed", scale=100)
model.plot("displacement", "x")
model.plot("displacement", "y")
model.plot("stress", "xx")
model.plot("stress", "yy")
model.plot("stress", "xy")
model.plot("stress", "zz")
model.plot("strain", "xx")
model.plot("strain", "yy")
model.plot("strain", "xy")
model.plot("strain", "zz")
model.plot("von_mises")
model.plot("energy")
model.plot("forces")
model.plot("reaction")
model.plot("internal_force")
model.plot("end_force")
model.plot("equivalent_load")
model.show()
```

Las cantidades elementales se representan con un único color por triángulo usando `facecolors` y `shading="flat"`. No hay promediado nodal ni suavizado de tensiones o deformaciones entre elementos. Las componentes de desplazamiento se visualizan con gradación de color entre los valores nodales, siguiendo el campo lineal del CST.

Cada llamada a `plot` crea una figura independiente con su propio título. En un backend gráfico de Matplotlib, cada figura tiene su propia ventana. `show=True` en un gráfico individual muestra las figuras sin bloquear el script; usa `model.show()` al final para mantener las ventanas abiertas. Los IDE que capturan gráficos internamente pueden mostrarlos en su visor; ejecuta el ejemplo desde una terminal con un backend GUI (por ejemplo TkAgg o QtAgg) para obtener ventanas del sistema operativo.

Para generar todos los gráficos de una vez:

```python
model.plot_all(scale=100, show=True)
```

`plot_all()` crea 19 figuras y devuelve un diccionario con pares (figura, ejes). Opciones: `deform=True`, `scale=100`, `cmap="turbo"`, `edges=False`, `colorbar=False`. El parámetro `ax` se eliminó para garantizar figuras independientes.

Las flechas de fuerzas muestran vectores nodales, no un campo continuo de esfuerzo. La escala de flechas es gráfica y no corresponde a una escala geométrica de desplazamiento.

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
        __init__.py         Despacho y plot_all
examples/
    plate.py                Placa en voladizo en ambos estados planos
tests/
    test_femlite.py         Formulación y resolución
    test_extension.py       Extensibilidad y figuras independientes
```

Los módulos cst.py y solver.py en la raíz conservan las importaciones anteriores.

## Cómo agregar un elemento

1. Crear una subclase de `Element` en un archivo nuevo, con atributos de clase `ndm`, `ndf` y `node_count`. El constructor recibe `(tag, nodes, xy, *args, **kwargs)` y debe guardar `tag` y `nodes`.
2. Implementar `getK()` y `response(d)`. La respuesta debe incluir `internal_force` en el orden local. Opcionalmente implementar `body()` y `traction()`, y redefinir `dof_keys` si el elemento usa un subconjunto de GDL del modelo.
3. Registrar la clase con `registry.register("nombre", Clase)` y usar `model.add("nombre", tag, conectividad, ...)`. El ensamblador y el análisis no necesitan modificaciones.
4. Implementar un adaptador gráfico con la interpolación apropiada y registrarlo mediante `femlite.post.plot_registry.register(Clase, renderer, cantidades)`. El renderizador recibe el modelo, el nombre del resultado y su componente, más opciones. Debe devolver (figura, ejes) y crear una figura propia. Las cantidades son pares (nombre, componente). Para familias mixtas se registra un adaptador explícito con una tupla de clases.

`tests/test_extension.py` contiene un resorte unidimensional de prueba (dos GDL elementales), que demuestra que el núcleo puede resolver otro tipo de elemento sin modificar el ensamblaje.

## Ejemplos

Después de instalar:

```bash
python examples/plate.py --mode plane_stress
python examples/plate.py --mode plane_strain
```

En cada ejecución se resuelve una placa con 192 CST, se muestran todos los resultados nodales (desplazamientos, reacciones, fuerzas) y elementales (esfuerzos, deformaciones, fuerzas y energía) en la terminal y se crean 19 ventanas individuales. Se pueden guardar las figuras por separado sin abrir ventanas:

```bash
python examples/plate.py --mode plane_stress --no-show --output resultados_tension
python examples/plate.py --mode plane_strain --no-show --output resultados_deformacion
```

En un servidor sin interfaz gráfica se puede establecer MPLBACKEND=Agg.

## Pruebas

```bash
python -m unittest discover -s tests -v
```

Se verifican campos lineales en ambos estados planos, equilibrio, Cholesky, mecanismos, valores constantes en cada triángulo, modelos independientes, ensamblaje de un elemento de tamaño distinto y 19 figuras independientes.

Alcance de esta versión: análisis estático lineal, material homogéneo e isótropo por elemento, espesor constante por elemento y condiciones de frontera cartesianas. Solo se distribuye CST como elemento de producción. Todavía no incluye plasticidad, grandes deformaciones ni dinámica. La visualización de familias mixtas requiere un adaptador específico.
