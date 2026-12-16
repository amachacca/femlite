"""Quadratic isoparametric triangle: vertices 1,2,3; midsides 12,23,31."""
from functools import lru_cache
from typing import ClassVar
import numpy as np
from .base import Element
from ..materials import ElasticPlane


@lru_cache(maxsize=None)
def triangle_rule(order):
    """Product Gauss-Legendre rule with Duffy mapping; weights sum to 1/2."""
    if not isinstance(order, int) or order < 3:
        raise ValueError("Triangle quadrature order must be an integer >= 3.")
    p,w = np.polynomial.legendre.leggauss(order)
    p,w = (p+1)/2,w/2
    r,s = np.meshgrid(p,p,indexing="ij")
    weights = (w[:,None]*w[None,:]*(1-r)).ravel()
    return r.ravel(), ((1-r)*s).ravel(), weights


class T6(Element):
    ndm: ClassVar[int] = 2
    ndf: ClassVar[int] = 2
    node_count: ClassVar[int] = 6
    reference = np.array([[0,0],[1,0],[0,1],[.5,0],[.5,.5],[0,.5]])
    natural_hessian = np.array([[4,4,0,-8,0,0],[4,0,0,-4,4,-4],[4,0,4,0,0,-8]],float)

    def __init__(self, tag, nodes, xy, E, nu, t=1., mode="plane_stress", order=6):
        self.tag, self.nodes = tag, tuple(nodes)
        self.xy = np.asarray(xy,dtype=float).copy()
        self.E,self.nu,self.t = map(float,(E,nu,t))
        self.mode = mode
        if self.xy.shape != (6,2) or not np.isfinite(self.xy).all():
            raise ValueError("T6 requires six finite Cartesian points.")
        if not np.isfinite(self.t) or self.t<=0:
            raise ValueError("Invalid thickness.")
        self.material = ElasticPlane(self.E,self.nu,mode)
        self.D = self.material.getD()
        self.order = order
        self._validate_geometry()
        r,s,w = triangle_rule(order)
        self._q = r,s,w
        self._B = self.getB(r,s)
        self._dv = w*abs(np.linalg.det(self.getJ(r,s)))*self.t
        self.A = float(self._dv.sum()/self.t)
        self._K = np.einsum("q,qai,ab,qbj->ij",self._dv,self._B,self.D,self._B,optimize=True)
        self._K = (self._K+self._K.T)/2

    @staticmethod
    def shape(r,s):
        r,s = np.broadcast_arrays(r,s)
        a = 1-r-s
        return np.stack((a*(2*a-1),r*(2*r-1),s*(2*s-1),4*a*r,4*r*s,4*s*a),axis=-1)

    @staticmethod
    def natural_gradient(r,s):
        r,s = np.broadcast_arrays(r,s)
        z = np.zeros_like(r)
        return np.stack((np.stack((4*r+4*s-3,4*r-1,z,4-8*r-4*s,4*s,-4*s),axis=-1),
                         np.stack((4*r+4*s-3,z,4*s-1,-4*r,4*r,4-4*r-8*s),axis=-1)),axis=-2)

    def getN(self,r,s):
        n = self.shape(r,s)
        N = np.zeros(n.shape[:-1]+(2,12))
        N[...,0,0::2] = N[...,1,1::2] = n
        return N

    def getJ(self,r,s):
        return self.natural_gradient(r,s) @ (self.xy-self.xy[0])

    def gradient(self,r,s):
        return np.linalg.solve(self.getJ(r,s),self.natural_gradient(r,s))

    def getC(self,r,s):
        J = self.getJ(r,s)
        a,b,c,d = J[...,0,0],J[...,0,1],J[...,1,0],J[...,1,1]
        return np.stack((np.stack((a*a,2*a*b,b*b),axis=-1),
                         np.stack((a*c,a*d+b*c,b*d),axis=-1),
                         np.stack((c*c,2*c*d,d*d),axis=-1)),axis=-2)

    def getH(self,r,s):
        """Cartesian second derivatives, rows xx,xy,yy (including curvature)."""
        Q = self.natural_hessian @ (self.xy-self.xy[0])
        return np.linalg.solve(self.getC(r,s),self.natural_hessian-Q@self.gradient(r,s))

    def getB(self,r,s):
        g = self.gradient(r,s)
        B = np.zeros(g.shape[:-2]+(3,12))
        B[...,0,0::2] = B[...,2,1::2] = g[...,0,:]
        B[...,1,1::2] = B[...,2,0::2] = g[...,1,:]
        return B

    def _validate_geometry(self):
        # det J is quadratic: exact extrema on triangle edges and interior.
        p = self.reference
        det = np.linalg.det(self.getJ(*p.T))
        a,b,c,d,e,f = np.linalg.solve(np.column_stack((np.ones(6),p,p[:,0]**2,p[:,0]*p[:,1],p[:,1]**2)),det)
        candidates = [*p[:3]]
        for start,end in ((p[0],p[1]),(p[1],p[2]),(p[2],p[0])):
            v = end-start
            u = start
            q2 = d*v[0]**2+e*v[0]*v[1]+f*v[1]**2
            q1 = (b+2*d*u[0]+e*u[1])*v[0]+(c+e*u[0]+2*f*u[1])*v[1]
            if q2 != 0:
                k = -q1/(2*q2)
                if 0<k<1: candidates.append(u+k*v)
        try:
            x = np.linalg.solve([[2*d,e],[e,2*f]],[-b,-c])
            if min(x)>0 and sum(x)<1: candidates.append(x)
        except np.linalg.LinAlgError:
            pass
        vals = np.linalg.det(self.getJ(*np.array(candidates).T))
        tol = 64*np.finfo(float).eps*np.ptp(self.xy,axis=0).max()**2
        if not (np.all(vals>tol) or np.all(vals<-tol)):
            raise ValueError(f"T6 {self.tag}: singular or folded mapping.")
        # A constant-sign Jacobian ensures local validity; callers must supply
        # a simple, non-self-intersecting element boundary.

    def getD(self):
        return self.D.copy()

    def getK(self):
        return self._K.copy()

    def getM(self,rho,lumped=False):
        if not np.isfinite(rho) or rho<=0:
            raise ValueError("Density must be positive.")
        r,s,_ = self._q
        N = self.shape(r,s)
        scalar = rho*np.einsum("q,qi,qj->ij",self._dv,N,N)
        if lumped:
            diagonal = np.diag(scalar)
            scalar = np.diag(diagonal*(rho*self.t*self.A/diagonal.sum()))
        return np.kron(scalar,np.eye(2))

    def map(self,r,s):
        return self.shape(r,s) @ self.xy

    def displacement(self,r,s,d):
        return self.shape(r,s) @ np.asarray(d,dtype=float).reshape(6,2)

    def field(self,r,s,d):
        """Direct pointwise response, vectorized over arbitrary natural points."""
        d = np.asarray(d,dtype=float).reshape(12)
        strain = self.getB(r,s) @ d
        stress = strain @ self.D.T
        sx,sy,tau = np.moveaxis(stress,-1,0)
        sz = np.zeros_like(sx) if self.mode=="plane_stress" else self.nu*(sx+sy)
        ez = -self.nu/self.E*(sx+sy) if self.mode=="plane_stress" else np.zeros_like(sx)
        vm = np.sqrt(((sx-sy)**2+(sy-sz)**2+(sz-sx)**2)/2+3*tau*tau)
        return dict(displacement=self.displacement(r,s,d),strain=strain,stress=stress,
                    sigma_z=sz,epsilon_z=ez,von_mises=vm,
                    energy_density=.5*np.sum(strain*stress,axis=-1))

    def response(self,d):
        """Centroid fields for compatibility; integrated forces and energy."""
        d = np.asarray(d,dtype=float).reshape(12)
        ans = self.field(1/3,1/3,d)
        ans.update(internal_force=self._K@d,energy=float(.5*d@self._K@d))
        return ans

    def body(self,bx=0.,by=0.):
        """Constant or Cartesian callable components of force per volume."""
        r,s,_ = self._q
        x,y = self.map(r,s).T
        b = np.column_stack([np.broadcast_to(v(x,y) if callable(v) else v,x.shape) for v in (bx,by)])
        return np.einsum("q,qi,qj->ij",self._dv,self.shape(r,s),b).ravel()

    def traction(self,n1,n2,tx=0.,ty=0.,end=None,mid=None):
        """Surface traction along an edge; optional endpoint/midside variation."""
        i,j = self.nodes.index(n1),self.nodes.index(n2)
        m = {(0,1):3,(1,2):4,(0,2):5}.get(tuple(sorted((i,j))))
        if m is None: raise ValueError("T6 traction requires two corner nodes of an edge.")
        a = np.asarray([tx,ty],float)
        b = a if end is None else np.asarray(end,float)
        c = (a+b)/2 if mid is None else np.asarray(mid,float)
        s,w = np.polynomial.legendre.leggauss(self.order)
        N = np.stack((s*(s-1)/2,s*(s+1)/2,1-s*s),axis=-1)
        G = np.stack((s-.5,s+.5,-2*s),axis=-1)
        ids = [i,j,m]
        jac = np.linalg.norm(G @ (self.xy[ids]-self.xy[i]),axis=1)
        q = N @ np.array([a,b,c])
        out = np.zeros((6,2))
        out[ids] = self.t*np.einsum("q,qi,qj->ij",w*jac,N,q)
        return out.ravel()

    def point_load(self,r,s,px,py):
        return self.getN(r,s).T @ np.array([px,py])
