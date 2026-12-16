"""FemLite: a modular finite element package."""
from .model import Model
from .elements import CST, T6, Element, registry
from .materials import ElasticPlane

model = Model()
__all__ = ["model", "Model", "CST", "T6", "Element", "registry", "ElasticPlane"]
__version__ = "0.5.0"




