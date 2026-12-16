"""Application adapters: link mesh family, Gmsh connectivity and FEMLite types."""
from dataclasses import dataclass
from femlite.elements import registry
from femlite.post import plot_registry


@dataclass(frozen=True)
class ElementOption:
    key: str
    label: str
    family: str
    gmsh_type: int
    order: int
    nodes: int

    @property
    def available(self):
        try:
            cls = registry.get(self.key)
        except ValueError:
            return False
        return cls.node_count == self.nodes and plot_registry.has_draw(cls)


# Only options with both an FE implementation and an embedded renderer are enabled.
OPTIONS = (
    ElementOption("cst", "CST · 3 nodos", "triangle", 2, 1, 3),
    ElementOption("t6", "T6 · 6 nodos", "triangle", 9, 2, 6),
    ElementOption("q4", "Q4 · 4 nodos", "quad", 3, 1, 4),
    ElementOption("q8", "Q8 · 8 nodos", "quad", 16, 2, 8),
    ElementOption("q9", "Q9 · 9 nodos", "quad", 10, 2, 9),
)
