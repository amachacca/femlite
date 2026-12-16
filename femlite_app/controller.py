"""State transitions for a single model document, mesh and linear solution."""
from dataclasses import replace
from .meshing import MeshConfig, generate
from .elements import OPTIONS
from .analysis import solve


class Controller:
    def __init__(self, document):
        self.document = document
        self.mesh = None
        self.model = None

    def invalidate(self):
        self.mesh = None
        self.model = None

    def mesh_model(self, config, option=None):
        self.invalidate()
        if option is not None:
            if not option.available or option.family != config.family:
                raise ValueError("Elemento no disponible para esta malla.")
            config = replace(config, order=option.order, incomplete=option.key=="q8")
        self.mesh = generate(self.document, config)
        return self.mesh

    def can_solve(self, option):
        return bool(self.mesh is not None and option is not None and option.available
                    and option.family == self.mesh.config.family
                    and all(typ == option.gmsh_type for _,typ,_ in self.mesh.cells))

    def run(self, option, backend="auto"):
        self.model = None
        if not self.can_solve(option):
            raise ValueError("Genera una malla compatible con un elemento implementado.")
        self.model = solve(self.document, self.mesh, option, backend)
        return self.model
