"""Element factories, independent of global assembly."""
from .base import Element


class ElementRegistry:
    def __init__(self):
        self._types = {}

    def register(self, name, cls):
        name = name.lower()
        if not issubclass(cls, Element):
            raise TypeError("Element must implement Element.")
        if name in self._types:
            raise ValueError(f"Element type already registered: {name}")
        self._types[name] = cls

    def get(self, name):
        try:
            return self._types[name.lower()]
        except KeyError:
            raise ValueError(f"Unknown element type: {name}") from None

    def names(self):
        return tuple(self._types)
