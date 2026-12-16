import unittest
import numpy as np
from scipy.sparse import csc_matrix, coo_matrix
from femlite import Model, CST
from femlite.solver import sparse_cholesky, solve_spd


class TestCST(unittest.TestCase):
    def test_geometry_and_linear_field(self):
        for xy in ([[1, 2], [4, 2], [2, 6]], [[1, 2], [2, 6], [4, 2]]):
            for mode in ("plane_stress", "plane_strain"):
                e = CST(1, (1, 2, 3), xy, 100, .25, 2, mode)
                np.testing.assert_allclose([e.shape(*p) for p in xy], np.eye(3), atol=1e-14)
                d = np.array([[2+3*x+4*y, 1+5*x+6*y] for x, y in xy]).ravel()
                np.testing.assert_allclose(e.response(d)["strain"], [3, 6, 9])
                k = e.getK()
                np.testing.assert_allclose(k, k.T, atol=1e-12)
                self.assertEqual(np.linalg.matrix_rank(k), 3)
                np.testing.assert_allclose(k @ np.tile([1., 2.], 3), 0, atol=1e-12)
                self.assertAlmostEqual(e.A, 6)
                np.testing.assert_allclose(e.body(2, 3).reshape(3, 2).sum(0), [24, 36])
        with self.assertRaises(ValueError):
            CST(1, (1, 2, 3), [[0,0], [1,1], [2,2]], 1, .3)

    def test_patch(self):
        for mode in ("plane_stress", "plane_strain"):
            m = Model()
            points = [(0,0), (2,0), (2,1), (0,1), (.7,.4)]
            for i, (x,y) in enumerate(points, 1):
                m.node(i*10,x,y)
                if i < 5:
                    m.sp(i*10,1,.01*x+.03*y)
                    m.sp(i*10,2,-.02*x+.04*y)
            for i, (a,b,c) in enumerate([(10,20,50),(20,30,50),(30,40,50),(40,10,50)],1):
                m.cst(i,a,b,c,1000,.25,mode=mode)
            m.solve("python")
            np.testing.assert_allclose(m.disp(50), [.019,.002], atol=1e-13)
            for tag in m.elements:
                np.testing.assert_allclose(m.result(tag)["strain"], [.01,.04,.01], atol=1e-13)
            self.assertIsInstance(m.K_coo,coo_matrix)
            self.assertIsInstance(m.K,csc_matrix)
            np.testing.assert_allclose(m.reaction(50),0,atol=1e-12)

    def test_traction_and_equilibrium(self):
        m=Model()
        m.node(1,0,0).node(2,1,0).node(3,0,1)
        m.cst(1,1,2,3,1000,.25,2)
        m.fix(1,1,1).fix(2,0,1).fix(3,1,0)
        m.traction(1,1,2,tx=3,end=(9,0))
        np.testing.assert_allclose(m.elements[1].traction(1,2,3,0,(9,0)), [5,0,7,0,0,0])
        m.body(1,0,-4)
        m.solve("python")
        np.testing.assert_allclose((m.F+m.R).reshape(-1,2).sum(0),0,atol=1e-12)
        m.load(2,1,0)
        with self.assertRaises(RuntimeError):
            m.disp(2)

    def test_cholesky(self):
        rng=np.random.default_rng(3)
        M=rng.normal(size=(20,20))
        M[np.abs(M)<1.2]=0
        A=csc_matrix(M@M.T+np.eye(20))
        b=rng.normal(size=20)
        L,p=sparse_cholesky(A)
        np.testing.assert_allclose((L@L.T).toarray(),A[p,:][:,p].toarray(),atol=1e-12)
        x,_=solve_spd(A,b,"python")
        np.testing.assert_allclose(A@x,b,atol=1e-12)
        with self.assertRaises(np.linalg.LinAlgError):
            solve_spd(csc_matrix([[1.,2.],[2.,1.]]),[1,1],"python")

    def test_plot_constant_faces(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        m=Model()
        m.node(1,0,0).node(2,1,0).node(3,0,1).node(4,1,1)
        m.cst(1,1,2,3,1000,.25).cst(2,2,4,3,2000,.25)
        for n,(x,y) in m.nodes.items():
            m.sp(n,1,.02*x)
            m.sp(n,2,0)
        m.solve("python")
        fig,ax=m.plot("stress","xx", colorbar=False)
        values=ax.collections[0].get_array()
        self.assertEqual(len(values),2)
        np.testing.assert_allclose(values,[m.result(1)["stress"][0],m.result(2)["stress"][0]])
        plt.close(fig)

    def test_unrestrained(self):
        m=Model()
        m.node(1,0,0).node(2,1,0).node(3,0,1).cst(1,1,2,3,1000,.3)
        with self.assertRaises(np.linalg.LinAlgError):
            m.solve("python")

if __name__=="__main__":
    unittest.main()
