"""Convert the selected discretization to a FEMLite model and solve it."""
import numpy as np
from femlite import Model


def build_model(doc, mesh, option):
    if not option.available:
        raise ValueError("El elemento aún no tiene formulación y visualización implementadas.")
    if option.family != mesh.config.family or option.order != mesh.config.order:
        raise ValueError("La malla no corresponde al elemento.")
    model = Model(2, 2)
    for tag, xy in mesh.nodes.items():
        model.node(tag, *xy)
    mat = doc["material"]
    for tag, typ, row in mesh.cells:
        if typ != option.gmsh_type:
            raise ValueError("Conectividad incompatible con el elemento.")
        model.add(option.key, tag, row, mat["E"], mat["nu"], mat["thickness"], mat["mode"])
        body = doc.get("loads", {}).get("body", [0, 0])
        if any(body):
            model.body(tag, *body)
    # Merge support constraints at shared vertices.
    masks = {}
    for sup in doc.get("supports", []):
        for edge in sup["edges"]:
            for row in mesh.edges[edge]:
                for n in row:
                    masks[n] = np.maximum(masks.get(n, [0,0]), sup["fix"])
    for n, flags in masks.items():
        model.fix(n, *flags)
    # Uniform resultant along a straight geometric edge. Consistent line
    # shape integrals: L/2 each for linear, L/6,L/6,2L/3 for quadratic (Gmsh order).
    for load in doc.get("loads", {}).get("edge_resultants", []):
        rows = mesh.edges[load["edge"]]
        lengths = [np.linalg.norm(mesh.nodes[row[1]]-mesh.nodes[row[0]]) for row in rows]
        total = sum(lengths)
        if total <= 0:
            raise ValueError("Longitud de carga nula.")
        for row, length in zip(rows, lengths):
            weights = {2: (1/2,1/2), 3: (1/6,1/6,2/3)}.get(len(row))
            if weights is None:
                raise NotImplementedError("Orden de carga de borde no disponible.")
            for n, w in zip(row, weights):
                model.load(n, *(np.asarray(load["force"])*(length/total)*w))
    return model


def solve(doc, mesh, option, backend="auto"):
    model = build_model(doc, mesh, option)
    model.solve(backend)
    return model
