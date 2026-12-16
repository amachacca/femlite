"""Ejemplo FemLite 0.2.0: dos muros acoplados de dos niveles mediante CST.

Geometría y cargas ilustrativas, adoptadas a partir de la imagen de referencia.
Unidades: N, m, Pa. Análisis estático lineal con bases empotradas.
Ejecutar: python cst_muros_acoplados.py
Opciones: --mode plane_strain --mesh-size 0.20 --no-show --output resultados
Requiere el paquete femlite 0.2.0 instalado.
"""
import argparse
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from femlite import Model


# Geometría (m)
WALL_WIDTH = 1.50
CLEAR_SPAN = 1.60
STORY_HEIGHT = 3.00
BEAM_DEPTH = 0.90
THICKNESS = 0.25

# Material elástico isótropo y cargas de ejemplo
E = 25e9
NU = 0.20
UNIT_WEIGHT = 24e3           # N/m³
FLOOR_FORCES_X = (50e3, 100e3)   # Fuerzas horizontales hacia +x (N)
FLOOR_FORCES_Y = (-75e3, -150e3) # Fuerzas verticales hacia abajo (N)


def subdivide(breaks, mesh_size):
    """Malla por intervalos, conservando todas las fronteras geométricas."""
    points = [breaks[0]]
    for a, b in zip(breaks[:-1], breaks[1:]):
        n = max(1, int(np.ceil((b - a) / mesh_size)))
        points.extend(np.linspace(a, b, n + 1)[1:])
    return np.asarray(points)


def build(mode="plane_stress", mesh_size=0.25):
    if not np.isfinite(mesh_size) or mesh_size <= 0:
        raise ValueError("mesh-size debe ser positivo y finito.")

    model = Model(ndm=2, ndf=2)
    w, s, h, d, t = WALL_WIDTH, CLEAR_SPAN, STORY_HEIGHT, BEAM_DEPTH, THICKNESS

    # Coordenadas que coinciden con las caras de muros y vigas.
    x = subdivide([0, w, w + s, 2*w + s], mesh_size)
    y = subdivide([0, h-d, h, 2*h-d, 2*h], mesh_size)
    node_ids = {}

    def node(i, j):
        key = (i, j)
        if key not in node_ids:
            tag = len(node_ids) + 1
            model.node(tag, x[i], y[j])
            node_ids[key] = tag
            if j == 0:
                model.fix(tag, 1, 1)
        return node_ids[key]

    tag = 1
    for j in range(len(y) - 1):
        for i in range(len(x) - 1):
            xc = (x[i] + x[i+1])/2
            yc = (y[j] + y[j+1])/2

            in_wall = xc < w or xc > w+s
            in_beam = (h-d < yc < h) or (2*h-d < yc < 2*h)
            if not (in_wall or in_beam):
                continue  # Los vanos quedan libres de elementos y nodos aislados.

            a, b = node(i, j), node(i+1, j)
            c, e = node(i+1, j+1), node(i, j+1)
            # Dos CST antihorarios por celda: nodos compartidos en las uniones.
            model.cst(tag, a, b, c, E, NU, t, mode=mode)
            model.cst(tag+1, a, c, e, E, NU, t, mode=mode)

            # Peso propio como fuerza volumétrica uniforme.
            model.body(tag, by=-UNIT_WEIGHT)
            model.body(tag+1, by=-UNIT_WEIGHT)

            tag += 2

    # Cargas nodales en los bordes superiores: primer nivel sobre la
    # viga expuesta y segundo nivel sobre todo el coronamiento.
    # El reparto por longitud tributaria conserva las fuerzas totales
    # de cada nivel incluso cuando se modifica el tamaño de la malla.
    for level, (fx, fy) in enumerate(zip(FLOOR_FORCES_X, FLOOR_FORCES_Y), 1):
        j = int(np.flatnonzero(np.isclose(y, level*h, rtol=0, atol=1e-10))[0])
        length = s if level == 1 else 2*w+s
        for i in range(len(x)-1):
            xc = (x[i]+x[i+1])/2
            if level == 1 and not (w < xc < w+s):
                continue
            weight = (x[i+1]-x[i])/(2*length)
            for k in (i, i+1):
                model.load(node_ids[k, j], fx*weight, fy*weight)

    return model


def report(model):
    print(f"Nodos: {len(model.nodes)} | CST: {len(model.elements)}")
    print(f"Solver: {model.solver_used}")
    print("Cargas horizontales por nivel (N):", FLOOR_FORCES_X)
    print("Cargas verticales por nivel (N):", FLOOR_FORCES_Y)
    print("Fuerza aplicada total, incluido peso propio (N):", model.F.reshape(-1, 2).sum(axis=0))
    print("Reacción total (N):", model.R.reshape(-1, 2).sum(axis=0))
    print("Desplazamiento máximo (m):",
          np.linalg.norm(model.U.reshape(-1, 2), axis=1).max())

    print("\n--- RESULTADOS NODALES ---")
    for n in model.nodes:
        print(f"Nodo {n}: U={model.disp(n)}, "
              f"F={model.nodal_force(n)}, R={model.reaction(n)}")

    print("\n--- RESULTADOS ELEMENTALES ---")
    for e in model.elements:
        print(f"CST {e}: {model.result(e)}")

    print("\nEnergía total de deformación (J):",
          sum(model.result(e)["energy"] for e in model.elements))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("plane_stress", "plane_strain"),
                        default="plane_stress")
    parser.add_argument("--mesh-size", type=float, default=0.25)
    parser.add_argument("--scale", type=float, default=None,
                        help="Factor de amplificación de la deformada.")
    parser.add_argument("--no-show", action="store_true")
    parser.add_argument("--output", type=Path, help="Carpeta para guardar los PNG.")
    args = parser.parse_args()

    model = build(args.mode, args.mesh_size)
    model.solve()
    report(model)

    # Amplificación automática para que la deformada sea visible.
    umax = np.linalg.norm(model.U.reshape(-1, 2), axis=1).max()
    scale = args.scale if args.scale is not None else (
        0.05 * 2*STORY_HEIGHT / umax if umax > 0 else 1.0)
    print(f"Factor de amplificación de la deformada: {scale:.2f}")

    # 19 figuras independientes, con esfuerzos y deformaciones constantes.
    figures = model.plot_all(scale=scale, show=False)

    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        for name, (fig, ax) in figures.items():
            fig.savefig(args.output / f"{name}.png", dpi=150)

    if args.no_show:
        plt.close("all")
    else:
        model.show()


if __name__ == "__main__":
    main()
