"""Gmsh geometry and mesh conversion. No GUI or stiffness calculation."""
from dataclasses import dataclass
import numpy as np
from .document import validate


ALGORITHMS = {
    "triangle": {"Frontal-Delaunay": 6, "Delaunay": 5, "MeshAdapt": 1},
    "quad": {"Frontal-Delaunay para cuadriláteros": 8, "Delaunay + recombinación": 5},
}


@dataclass(frozen=True)
class MeshConfig:
    family: str = "triangle"
    min_size: float = .15
    max_size: float = .25
    algorithm: str = "Frontal-Delaunay"
    smoothing: int = 5
    order: int = 1
    incomplete: bool = False

    def validate(self):
        if self.family not in ALGORITHMS or self.algorithm not in ALGORITHMS[self.family]:
            raise ValueError("Algoritmo incompatible con la familia de malla.")
        if not np.isfinite([self.min_size, self.max_size]).all() or not 0 < self.min_size <= self.max_size:
            raise ValueError("Se requiere 0 < tamaño mínimo ≤ tamaño máximo.")
        if not isinstance(self.smoothing, int) or self.smoothing < 0:
            raise ValueError("Suavizado: entero no negativo.")
        if self.order not in (1, 2):
            raise ValueError("Orden de malla no compatible.")


@dataclass
class Mesh:
    nodes: dict
    cells: list  # (element tag, gmsh type, node tags)
    edges: dict  # geometric edge name -> tuple of line connectivities
    config: MeshConfig


def generate(doc, config):
    validate(doc)
    config.validate()
    try:
        import gmsh
    except (ImportError, OSError) as exc:
        raise RuntimeError("Instala Gmsh con python -m pip install gmsh; verifica sus bibliotecas del sistema.") from exc
    if gmsh.isInitialized():
        raise RuntimeError("La sesión Gmsh ya está inicializada.")
    gmsh.initialize(readConfigFiles=False, interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("femlite")
        geo = gmsh.model.geo
        pts = {k: geo.addPoint(*xy, 0, config.max_size) for k, xy in doc["points"].items()}
        lines = {k: geo.addLine(pts[a], pts[b]) for k, (a,b) in doc["edges"].items()}
        loops = [doc["surface"]["outer"], *doc["surface"].get("holes", [])]
        surface = geo.addPlaneSurface([geo.addCurveLoop([lines[k] for k in loop]) for loop in loops])
        geo.synchronize()
        opt = gmsh.option.setNumber
        opt("Mesh.MeshSizeMin", config.min_size)
        opt("Mesh.MeshSizeMax", config.max_size)
        opt("Mesh.Algorithm", ALGORITHMS[config.family][config.algorithm])
        opt("Mesh.Smoothing", config.smoothing)
        if config.family == "quad":
            gmsh.model.mesh.setRecombine(2, surface)
            # Subdivision converts any leftover triangles to quads.
            opt("Mesh.SubdivisionAlgorithm", 1)
        gmsh.model.mesh.generate(2)
        if config.order == 2:
            opt("Mesh.SecondOrderIncomplete", int(config.incomplete))
            gmsh.model.mesh.setOrder(2)
        ids, xyz, _ = gmsh.model.mesh.getNodes()
        all_nodes = {int(i): np.array(xy[:2]) for i, xy in zip(ids, xyz.reshape(-1, 3))}
        types, tags, conn = gmsh.model.mesh.getElements(2, surface)
        expected = ({2} if config.order == 1 else {9}) if config.family == "triangle" else (
            {3} if config.order == 1 else ({16} if config.incomplete else {10}))
        cells = []
        for typ, etags, flat in zip(types, tags, conn):
            if int(typ) not in expected:
                raise ValueError(f"Gmsh devolvió un tipo de elemento inesperado: {typ}.")
            n = gmsh.model.mesh.getElementProperties(typ)[3]
            for tag, row in zip(etags, flat.reshape(-1,n)):
                cells.append((int(tag), int(typ), tuple(map(int,row))))
        if not cells:
            raise ValueError("Gmsh no generó elementos de superficie.")
        used = {n for _, _, row in cells for n in row}
        nodes = {n: all_nodes[n] for n in sorted(used)}
        boundary = {}
        for k, line in lines.items():
            rows = []
            ts, _, cs = gmsh.model.mesh.getElements(1, line)
            for typ, flat in zip(ts, cs):
                n = gmsh.model.mesh.getElementProperties(typ)[3]
                rows.extend(tuple(map(int,row)) for row in flat.reshape(-1,n))
            if not rows or any(n not in nodes for row in rows for n in row):
                raise ValueError(f"Malla no conforme en arista {k}.")
            boundary[k] = tuple(rows)
        return Mesh(nodes, cells, boundary, config)
    finally:
        gmsh.finalize()

