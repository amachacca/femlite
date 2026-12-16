"""Qt application tests: background mesh, exclusive results, deformation geometry."""
import copy
import os
import time
import unittest
from types import SimpleNamespace
from pathlib import Path
import numpy as np
from femlite_app.document import read_document
from femlite_app.settings import mesh_sizes

MODEL = Path(__file__).resolve().parents[1] / "models" / "muros_acoplados.json"

try:
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    import gmsh
    from PySide6.QtCore import Qt, QPoint, QPointF
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QApplication
    from femlite_app.window import Application
except (ImportError, OSError):
    QApplication = None


class TestSizes(unittest.TestCase):
    def test_geometric_defaults(self):
        doc = read_document(MODEL)
        lo, hi, lower, upper = mesh_sizes(doc)
        self.assertTrue(0 < lower < lo <= hi < upper)
        scaled = copy.deepcopy(doc)
        scaled["points"] = {k: [10*x for x in xy] for k, xy in doc["points"].items()}
        np.testing.assert_allclose(mesh_sizes(scaled), 10*np.array(mesh_sizes(doc)))


@unittest.skipIf(QApplication is None, "Install femlite[app] for Qt tests.")
class TestDesktop(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.app = QApplication.instance() or QApplication([])

    def setUp(self):
        self.w = Application(read_document(MODEL))
        self.w.show()

    def tearDown(self):
        self.w.close()
        self.w._executor.shutdown(wait=True)
        self.app.processEvents()

    def wait_for(self, predicate, timeout=20):
        deadline = time.monotonic()+timeout
        while not predicate() and time.monotonic()<deadline:
            self.app.processEvents()
            time.sleep(.02)
        self.assertTrue(predicate(), self.w.status.text())

    def test_workflow(self):
        w = self.w
        self.assertTrue(w.auto_mesh.isChecked())
        self.assertEqual(set(w.radios), {"cst","t6"})
        self.wait_for(lambda: w.run_button.isEnabled())
        self.assertEqual(w.model_tab.verticalScrollBarPolicy(), Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.assertFalse(w.model_tab.verticalScrollBar().isVisible())
        self.assertFalse(w.windowIcon().isNull())
        for control in (w.size_min, w.size_max, w.smoothing):
            self.assertLess(control.slider.geometry().right(), control.number.geometry().left())
            self.assertLess(abs(control.slider.geometry().center().y()-control.number.geometry().center().y()),3)
        w.resize(900, 480)
        self.app.processEvents()
        bar = w.model_tab.verticalScrollBar()
        self.assertGreater(bar.maximum(), 0)
        viewport = w.model_tab.viewport()
        wheel = QWheelEvent(QPointF(10, 10), QPointF(viewport.mapToGlobal(QPoint(10, 10))),
                            QPoint(0, 0), QPoint(0, -120), Qt.MouseButton.NoButton,
                            Qt.KeyboardModifier.NoModifier, Qt.ScrollPhase.NoScrollPhase, False)
        QApplication.sendEvent(viewport, wheel)
        self.assertGreater(bar.value(), 0)
        w.resize(1250, 820)
        old = w.controller.mesh
        # Multiple edits during and before background generation commit only the latest.
        w.size_max.set_value(.31)
        self.wait_for(lambda: w.busy)
        w.size_max.set_value(.38)
        w.size_max.set_value(.4)
        self.wait_for(lambda: w.run_button.isEnabled())
        self.assertIsNot(w.controller.mesh, old)
        self.assertAlmostEqual(w.controller.mesh.config.max_size, .4)
        w.smoothing.slider.setValue(8)
        self.assertEqual(w.smoothing.number.value(),8)
        w.smoothing.number.setValue(12)
        self.assertEqual(w.smoothing.slider.value(),12)
        self.wait_for(lambda: w.run_button.isEnabled())
        self.assertEqual(w.controller.mesh.config.smoothing,12)
        w.auto_mesh.setChecked(False)
        w.size_max.set_value(.45)
        self.assertIsNone(w.controller.mesh)
        self.assertFalse(w._debounce.isActive())
        self.assertFalse(w.run_button.isEnabled())
        w.mesh_button.click()
        self.wait_for(lambda: w.run_button.isEnabled())
        self.assertAlmostEqual(w.controller.mesh.config.max_size, .45)
        w.families["quad"].click()
        self.assertEqual(w.radios, {})
        w.mesh_button.click()
        self.wait_for(lambda: w.controller.mesh is not None)
        self.assertEqual({typ for _,typ,_ in w.controller.mesh.cells}, {3})
        self.assertFalse(w.run_button.isEnabled())
        w.families["triangle"].click()
        w.auto_mesh.setChecked(True)
        self.wait_for(lambda: w.run_button.isEnabled())
        w.run_button.click()
        self.wait_for(lambda: w.session is not None and w.tabs.currentIndex()==1)
        self.assertFalse(w.result_tab.verticalScrollBar().isVisible())
        stress = next(b for b,q in w.result_options.items() if q==("stress","xx"))
        model = next(b for b,q in w.result_options.items() if q is None)
        self.assertTrue(model.isChecked())
        # From full model and from a manually zoomed/panned viewport:
        # switching even between differently rendered quantities preserves limits.
        def limits():
            ax = w.navigation.ax
            return np.array([ax.get_xlim(),ax.get_ylim()])
        before = limits()
        for button in w.result_options:
            button.click()
            self.app.processEvents()
            np.testing.assert_allclose(limits(),before,atol=1e-10)
        ax = w.navigation.ax
        w.navigation.zoom(SimpleNamespace(inaxes=ax,xdata=2,ydata=3,step=3))
        w.navigation.press(SimpleNamespace(inaxes=ax,button=1,dblclick=False,x=100,y=100))
        w.navigation.motion(SimpleNamespace(inaxes=ax,x=135,y=120))
        w.navigation.release(None)
        before = limits()
        for button in w.result_options:
            button.click()
            self.app.processEvents()
            np.testing.assert_allclose(limits(),before,atol=1e-10)
        stress.click()
        np.testing.assert_allclose(limits(),before,atol=1e-10)
        self.assertFalse(model.isChecked())
        self.assertFalse(w.session.model_visible)
        field = w.figure.axes[0].collections[0]
        initial = field.get_paths()[0].vertices.copy()
        values = field.get_array().copy()
        w.deformed.click()
        field = w.figure.axes[0].collections[0]
        self.assertFalse(np.allclose(initial, field.get_paths()[0].vertices))
        np.testing.assert_array_equal(values, field.get_array())
        w.deformed.click()
        np.testing.assert_allclose(initial, w.figure.axes[0].collections[0].get_paths()[0].vertices)
        w.toggle.click()
        self.assertTrue(w.panel.isHidden())
        w.toggle.click()
        self.assertFalse(w.panel.isHidden())
        w.tabs.setCurrentIndex(0)
        w.size_max.set_value(.5)
        self.assertFalse(w.tabs.isTabEnabled(1))
        self.assertIsNone(w.session)

    def test_t6_selection_and_results(self):
        w=self.w
        w.size_max.set_value(.5)
        w.radios["t6"].click()
        self.wait_for(lambda:w.run_button.isEnabled())
        self.assertEqual(w.controller.mesh.config.order,2)
        self.assertEqual({typ for _,typ,_ in w.controller.mesh.cells},{9})
        w.run_button.click()
        self.wait_for(lambda:w.session is not None and w.tabs.currentIndex()==1)
        stress=next(b for b,q in w.result_options.items() if q==("stress","xx"))
        stress.click()
        field=w.figure.axes[0].collections[0]
        self.assertGreater(len(field.get_array()),len(w.session.model.elements))
        values=field.get_array().copy()
        view=w.navigation.snapshot()
        w.deformed.click()
        np.testing.assert_allclose(w.figure.axes[0].collections[0].get_array(),values)
        np.testing.assert_allclose(w.navigation.snapshot()[0],view[0])
        self.assertAlmostEqual(w.navigation.snapshot()[1],view[1])
