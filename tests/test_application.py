"""Integration tests for the JSON -> Gmsh -> FEMLite workflow."""
import copy
from pathlib import Path
import unittest
import numpy as np
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg
from femlite_app.document import read_document, validate
from femlite_app.elements import OPTIONS
from femlite_app.meshing import MeshConfig, generate
from femlite_app.controller import Controller
from femlite_app.preview import draw_preview
from femlite.post.session import PlotSession

MODEL = Path(__file__).resolve().parents[1]/"models"/"muros_acoplados.json"
CST = OPTIONS[0]
try:
    import gmsh
except (ImportError, OSError):
    gmsh = None


class TestDocument(unittest.TestCase):
    def test_validation_and_preview(self):
        doc = read_document(MODEL)
        invalid = copy.deepcopy(doc)
        invalid["supports"][0]["edges"] = ["unknown"]
        with self.assertRaises(ValueError):
            validate(invalid)
        figure = Figure()
        FigureCanvasAgg(figure)
        ax = draw_preview(figure,doc)
        figure.canvas.draw()
        self.assertGreaterEqual(ax.get_ylim()[1],6)
        self.assertFalse(ax.axison)
        self.assertTrue(CST.available)
        self.assertTrue(OPTIONS[1].available)
        self.assertTrue(all(not o.available for o in OPTIONS[2:]))


@unittest.skipIf(gmsh is None, "Install femlite[app] to test Gmsh.")
class TestMeshAnalysis(unittest.TestCase):
    def setUp(self):
        self.doc=read_document(MODEL)

    def test_triangular_analysis_and_mesh_independent_loads(self):
        c=Controller(self.doc)
        for size in (.25,.4):
            mesh=c.mesh_model(MeshConfig(max_size=size),CST)
            self.assertTrue(c.can_solve(CST))
            self.assertEqual({typ for _,typ,_ in mesh.cells},{2})
            for mode in ("plane_stress","plane_strain"):
                self.doc["material"]["mode"]=mode
                model=c.run(CST,"python")
                self.assertAlmostEqual(sum(e.A for e in model.elements.values()),20.88,places=8)
                np.testing.assert_allclose(sum(model._loads.values()),[150000,-225000],atol=1e-8)
                np.testing.assert_allclose(model.F.reshape(-1,2).sum(0),[150000,-350280],atol=1e-6)
                np.testing.assert_allclose((model.F+model.R).reshape(-1,2).sum(0),[0,0],atol=1e-5)
                for node,xy in model.nodes.items():
                    if np.isclose(xy[1],0):
                        np.testing.assert_allclose(model.disp(node),0,atol=1e-12)
            fig=Figure()
            FigureCanvasAgg(fig)
            session=PlotSession(model,figure=fig)
            for q in [None,("stress","xx"),("reaction",None)]:
                self.assertIs(session.render(q,False if q else True)[0],fig)
                fig.canvas.draw()
        c.invalidate()
        self.assertFalse(c.can_solve(CST))
        self.assertIsNone(c.model)

    def test_quad_preview_without_unsupported_analysis(self):
        c=Controller(self.doc)
        m=c.mesh_model(MeshConfig("quad",.3,.5,"Frontal-Delaunay para cuadriláteros"))
        self.assertEqual({typ for _,typ,_ in m.cells},{3})
        self.assertFalse(c.can_solve(OPTIONS[2]))
        with self.assertRaises(ValueError):
            c.run(OPTIONS[2])
        fig=Figure()
        FigureCanvasAgg(fig)
        ax=draw_preview(fig,self.doc,m)
        fig.canvas.draw()
        self.assertGreaterEqual(ax.get_ylim()[1],6)

    def test_higher_order_mesh(self):
        m=generate(self.doc,MeshConfig(max_size=.5,order=2))
        self.assertEqual({typ for _,typ,_ in m.cells},{9})
        self.assertTrue(all(len(row)==3 for rows in m.edges.values() for row in rows))


    def test_t6_analysis(self):
        c=Controller(self.doc)
        mesh=c.mesh_model(MeshConfig(max_size=.5),OPTIONS[1])
        self.assertTrue(c.can_solve(OPTIONS[1]))
        self.assertEqual({typ for _,typ,_ in mesh.cells},{9})
        for mode in ("plane_stress","plane_strain"):
            self.doc["material"]["mode"]=mode
            model=c.run(OPTIONS[1],"python")
            self.assertAlmostEqual(sum(e.A for e in model.elements.values()),20.88,places=8)
            np.testing.assert_allclose(model.F.reshape(-1,2).sum(0),[150000,-350280],atol=1e-6)
            np.testing.assert_allclose((model.F+model.R).reshape(-1,2).sum(0),0,atol=1e-5)
            for n,xy in model.nodes.items():
                if np.isclose(xy[1],0):
                    np.testing.assert_allclose(model.disp(n),0,atol=1e-12)
        session=PlotSession(model)
        for q in (None,*session.options):
            session.render(q,q is None,deform=True)
            session.figure.canvas.draw()
