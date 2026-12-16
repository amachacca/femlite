import unittest
import numpy as np
from femlite import Model,T6
from femlite.post.session import PlotSession


class TestT6(unittest.TestCase):
    def element(self,mode="plane_stress",curved=False):
        xy=T6.reference @ np.array([[2.,.4],[.3,1.7]])+np.array([3.,4.])
        if curved: xy[3]+=[0.,-.12]
        return T6(1,tuple(range(1,7)),xy,2000,.25,.3,mode)

    def test_shape_and_hessian(self):
        for curved in (False,True):
            e=self.element(curved=curved)
            np.testing.assert_allclose(e.shape(*e.reference.T),np.eye(6))
            r,s=.23,.31
            np.testing.assert_allclose(e.gradient(r,s)@e.xy,np.eye(2),atol=1e-12)
            np.testing.assert_allclose(e.getH(r,s)@e.xy,0,atol=1e-12)
            # Differentiate Cartesian gradients in natural coordinates, then transform.
            h=1e-5
            derivatives=np.stack(((e.gradient(r+h,s)-e.gradient(r-h,s))/(2*h),
                                  (e.gradient(r,s+h)-e.gradient(r,s-h))/(2*h)))
            physical=np.einsum("ij,jkl->ikl",np.linalg.inv(e.getJ(r,s)),derivatives)
            np.testing.assert_allclose(e.getH(r,s),physical[[0,0,1],[0,1,1]],atol=1e-8)
            K=e.getK()
            self.assertEqual(np.linalg.matrix_rank(K),9)
            np.testing.assert_allclose(K,K.T)
            np.testing.assert_allclose(K@np.tile([1.,-2.],6),0,atol=1e-10)
            np.testing.assert_allclose(K@np.column_stack((-e.xy[:,1],e.xy[:,0])).ravel(),0,atol=1e-10)

    def test_quadratic_field_and_loads(self):
        for mode in ("plane_stress","plane_strain"):
            e=self.element(mode)
            x,y=e.xy.T
            d=np.column_stack((.02*x*x+.03*x*y,.04*y*y-.01*x*y)).ravel()
            r,s=np.array([.1,.3,.2]),np.array([.2,.4,.6])
            x,y=e.map(r,s).T
            field=e.field(r,s,d)
            expected=np.column_stack((.04*x+.03*y,.08*y-.01*x,.03*x-.01*y))
            np.testing.assert_allclose(field["strain"],expected,atol=1e-12)
            np.testing.assert_allclose(field["stress"],expected@e.D.T,atol=1e-10)
            np.testing.assert_allclose(field["displacement"],np.column_stack((.02*x*x+.03*x*y,.04*y*y-.01*x*y)))
            np.testing.assert_allclose(e.body(2,-3).reshape(6,2),
                     e.t*e.A/3*np.array([[0,0]]*3+[[2,-3]]*3),atol=1e-12)
            L=np.linalg.norm(e.xy[1]-e.xy[0])
            np.testing.assert_allclose(e.traction(1,2,2,3).reshape(6,2),
                    e.t*L/6*np.array([[2,3],[2,3],[0,0],[8,12],[0,0],[0,0]]),atol=1e-12)
            np.testing.assert_allclose(e.traction(1,2,2,3,end=(4,5)).reshape(6,2),
                    e.t*L/6*np.array([[2,3],[4,5],[0,0],[12,16],[0,0],[0,0]]),atol=1e-12)
            for lump in (True,False):
                M=e.getM(7,lump)
                self.assertGreater(np.linalg.eigvalsh(M).min(),0)
                self.assertAlmostEqual(M[::2,::2].sum(),7*e.t*e.A)
            self.assertAlmostEqual(e.response(d)["energy"],.5*d@e.getK()@d)

    def test_curved_and_invalid(self):
        e=self.element(curved=True)
        f=e.body(5,-6).reshape(6,2)
        np.testing.assert_allclose(f.sum(0),e.A*e.t*np.array([5,-6]))
        d=np.column_stack((.02*e.xy[:,0],.03*e.xy[:,1])).ravel()
        np.testing.assert_allclose(e.field(.1,.7,d)["strain"],[.02,.03,0],atol=1e-12)
        xy=T6.reference.copy();xy[3]=[1.5,0]
        with self.assertRaises(ValueError): T6(1,range(6),xy,1000,.3)

    def test_patch_and_plot(self):
        e=self.element(curved=True)
        m=Model()
        for n,(x,y) in zip(e.nodes,e.xy):
            m.node(n,x,y).sp(n,1,.02*x).sp(n,2,.03*y)
        m.t6(1,*e.nodes,2000,.25,.3)
        m.solve("python")
        np.testing.assert_allclose(m.field(1,.2,.4)["strain"],[.02,.03,0],atol=1e-12)
        s=PlotSession(m,scale=2,displacement_subdivisions=4)
        for q in (None,*s.options):
            s.render(q,q is None,deform=False)
            s.figure.canvas.draw()
        _,ax=s.render(("stress","xx"),False,deform=False)
        field=ax.collections[0]
        values=field.get_array().copy()
        verts=field.get_paths()[0].vertices.copy()
        self.assertEqual(len(values),16)
        _,ax=s.render(("stress","xx"),False,deform=True)
        np.testing.assert_array_equal(ax.collections[0].get_array(),values)
        self.assertFalse(np.allclose(ax.collections[0].get_paths()[0].vertices,verts))
        from femlite.post.t6 import reference_patches
        centers=reference_patches(4).mean(1)
        np.testing.assert_allclose(values,m.field(1,*centers.T)["stress"][:,0])

    def test_two_element_patch_with_free_interior_node(self):
        # Two triangles share their diagonal midpoint (node 7).
        xy=[(0,0),(2,0),(2,1),(0,1),(1,0),(2,.5),(1,.5),(1,1),(0,.5)]
        for mode in ("plane_stress","plane_strain"):
            m=Model()
            for n,(x,y) in enumerate(xy,1):
                m.node(n,x,y)
                if n!=7:
                    m.sp(n,1,.01*x+.02*y).sp(n,2,-.03*x+.04*y)
            m.t6(1,1,2,3,5,6,7,1000,.25,mode=mode)
            m.t6(2,1,3,4,7,8,9,1000,.25,mode=mode)
            m.solve("python")
            np.testing.assert_allclose(m.disp(7),[.02,-.01],atol=1e-12)
            for tag in m.elements:
                np.testing.assert_allclose(m.field(tag,.2,.3)["strain"],[.01,.04,-.01],atol=1e-12)
