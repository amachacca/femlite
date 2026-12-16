import unittest
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from femlite import Model, Element, registry


class Spring1D(Element):
    """Test-only custom element: confirms engine has no CST-size assumptions."""
    ndm = ndf = 1
    node_count = 2

    def __init__(self, tag, nodes, xy, k):
        self.tag, self.nodes, self.k = tag, nodes, k

    def getK(self):
        return self.k*np.array([[1., -1.], [-1., 1.]])

    def response(self, d):
        return {"internal_force": self.getK()@d}


class TestExtension(unittest.TestCase):
    def test_generic_element_size(self):
        registry.register("test_spring", Spring1D)
        m = Model(1,1)
        m.node(10,0).node(42,1).node(99,2)
        m.add("test_spring",1,(10,42),10)
        m.add("test_spring",2,(42,99),10)
        m.fix(10,1).load(99,5)
        m.solve("python")
        np.testing.assert_allclose(m.U,[0,.5,1])
        np.testing.assert_allclose(m.result(2)["internal_force"],[-5,5])
        self.assertEqual(m.K_coo.nnz,8)
        with self.assertRaises(NotImplementedError):
            m.plot("stress")

    def test_separate_figures_and_all_quantities(self):
        m = Model()
        m.node(1,0,0).node(2,1,0).node(3,0,1)
        m.cst(1,1,2,3,1000,.25)
        m.fix(1,1,1).fix(2,0,1).fix(3,1,0)
        m.load(2,1,0).solve("python")
        figs = m.plot_all()
        self.assertEqual(len(figs),19)
        self.assertEqual(len({f.number for f,a in figs.values()}),19)
        self.assertTrue(all(a.figure is f for f,a in figs.values()))
        self.assertIn("equivalent_load",figs)
        plt.close("all")

    def test_independent_models(self):
        a,b=Model(),Model()
        a.node(1,0,0)
        self.assertFalse(b.nodes)

if __name__ == "__main__":
    unittest.main()
