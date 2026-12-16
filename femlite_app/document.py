"""JSON geometric model, independent of mesh and FE node numbering."""
import json
from pathlib import Path
import numpy as np


def read_document(path):
    with Path(path).open(encoding="utf-8") as f:
        doc = json.load(f)
    validate(doc)
    return doc


def vector(value, size, label):
    a = np.asarray(value, dtype=float)
    if a.shape != (size,) or not np.isfinite(a).all():
        raise ValueError(f"{label}: se requieren {size} números finitos.")
    return a


def validate(doc):
    if doc.get("schema_version") != 1:
        raise ValueError("Versión JSON no compatible.")
    points, edges = doc["points"], doc["edges"]
    if not points or not edges:
        raise ValueError("Geometría vacía.")
    for key, val in points.items():
        vector(val, 2, key)
    for key, (a, b) in edges.items():
        if a == b or a not in points or b not in points or np.array_equal(points[a], points[b]):
            raise ValueError(f"Arista inválida: {key}")
    loops = [doc["surface"]["outer"], *doc["surface"].get("holes", [])]
    used = []
    for loop in loops:
        if len(loop) < 3 or any(e not in edges for e in loop):
            raise ValueError("Contorno inválido.")
        for i, e in enumerate(loop):
            if edges[e][1] != edges[loop[(i+1)%len(loop)]][0]:
                raise ValueError("Las aristas del contorno deben estar orientadas y conectadas.")
        used.extend(loop)
    if len(set(used)) != len(used) or set(used) != set(edges):
        raise ValueError("Cada arista debe pertenecer a un único contorno.")
    mat = doc["material"]
    from femlite.materials import ElasticPlane
    ElasticPlane(float(mat["E"]), float(mat["nu"]), mat["mode"])
    if not np.isfinite(mat["thickness"]) or mat["thickness"] <= 0:
        raise ValueError("Espesor inválido.")
    for support in doc.get("supports", []):
        if len(support["fix"]) != 2 or any(v not in (0, 1) for v in support["fix"]):
            raise ValueError("Restricción inválida.")
        if not support["edges"] or any(e not in edges for e in support["edges"]):
            raise ValueError("Arista de apoyo inexistente.")
    loads = doc.get("loads", {})
    vector(loads.get("body", [0,0]), 2, "Fuerza volumétrica")
    for load in loads.get("edge_resultants", []):
        if load["edge"] not in edges:
            raise ValueError("Arista de carga inexistente.")
        vector(load["force"], 2, "Fuerza de borde")
    return doc
