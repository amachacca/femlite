import unittest
from types import SimpleNamespace
import numpy as np
from femlite import Model
from femlite.post.session import PlotSession
from femlite.post.viewport import Navigation


class TestViewport(unittest.TestCase):
    def setUp(self):
        m = Model()
        m.node(1,0,0).node(2,2,0).node(3,0,6)
        m.cst(1,1,2,3,1000,.25)
        m.fix(1,1,1).fix(2,0,1).fix(3,1,0)
        m.load(3,0,-10).solve("python")
        self.session = PlotSession(m)

    def test_full_domain_reaction(self):
        fig, ax = self.session.render(("reaction", None), False)
        fig.canvas.draw()
        self.assertFalse(ax.axison)
        self.assertGreaterEqual(ax.get_ylim()[1], 6)
        self.assertLessEqual(ax.get_ylim()[0], 0)
        self.assertGreaterEqual(ax.get_xlim()[1], 2)
        self.assertEqual(ax.get_position().x0, 0)
        self.assertEqual(ax.get_position().width, 1)
        cax = fig.axes[1]
        self.assertGreater(cax.get_position().width, .9)
        self.assertEqual(cax.xaxis.get_ticks_position(), "top")
        self.assertFalse(any(s.get_visible() for s in cax.spines.values()))
        x, y = ax.get_xlim(), ax.get_ylim()
        self.assertAlmostEqual((x[1]-x[0])/ax.bbox.width,
                               (y[1]-y[0])/ax.bbox.height, places=12)

    def test_zoom_pan_resize(self):
        fig, ax = self.session.render(("displacement", "y"), False)
        nav = Navigation(fig.canvas)
        nav.attach(ax)
        p = np.array([1,3])
        pixel = ax.transData.transform(p)
        old = np.diff(ax.get_xlim())[0]
        nav.zoom(SimpleNamespace(inaxes=ax,xdata=1,ydata=3,step=1))
        self.assertLess(np.diff(ax.get_xlim())[0],old)
        np.testing.assert_allclose(ax.transData.transform(p),pixel)
        nav.press(SimpleNamespace(inaxes=ax, button=1,dblclick=False,x=100,y=100))
        before = ax.get_xlim()
        nav.motion(SimpleNamespace(inaxes=ax,x=120,y=100))
        self.assertLess(ax.get_xlim()[0],before[0])
        nav.release(None)
        center = np.mean(ax.get_xlim())
        scale = np.diff(ax.get_xlim())[0]/ax.bbox.width
        fig.set_size_inches(10,5)
        nav.resize()
        self.assertAlmostEqual(np.mean(ax.get_xlim()),center)
        self.assertAlmostEqual(np.diff(ax.get_xlim())[0]/ax.bbox.width,scale)
        nav.fit()
        self.assertGreaterEqual(ax.get_ylim()[1],6)
