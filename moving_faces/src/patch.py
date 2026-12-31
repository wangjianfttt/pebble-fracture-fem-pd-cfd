"""Normal contact of smooth convex ends. No reference force or radius is input.
Lengths in micrometres, force in newtons. All solid states in driver.py are SI.
"""
import numpy as np
from scipy.optimize import brentq
from math import sqrt,pi,atan2
from numpy.linalg import norm

def moments(verts):
    """Area and first moments of intersection with unit disk via signed sectors."""
    tot=np.zeros(3)
    for a,b in zip(verts,np.roll(verts,-1,axis=0)):
        edge=b-a
        d=edge@edge
        t=-(a@edge)/d
        r2=1.-np.sum((a+t*edge)**2)
        dx=sqrt(max(0.,r2)/d) if r2>1.e-13 else 0.
        roots=[0.]+[z for z in (t-dx,t+dx) if 0.<z<1.]+[1.]
        for lo,hi in zip(roots,roots[1:]):
            p,q=a+lo*edge,a+hi*edge
            cross=p[0]*q[1]-p[1]*q[0]
            if abs(cross)<1.e-16: continue
            if np.sum((p+q)**2)<=4.+1e-14:
                tot+=.5*cross*np.r_[1.,(p+q)/3]
            else:
                ang=atan2(cross,p@q)
                v=q/norm(q)-p/norm(p)
                tot+=np.array([ang/2,v[1]/3,-v[0]/3])
    return tot*np.sign(tot[0])

def project_disk(pd,outer,pitch,fe,cap,triangles,B):
    """Normalized uniform disk transfer. Coordinates on the undeformed tangent plane."""
    p=np.zeros(len(pd));f=np.zeros(len(fe))
    offsets=.5*pitch*np.array([[-1.,-1.],[1.,-1.],[1.,1.],[-1.,1.]])
    for k in outer:
        p[k]=moments((pd[k,:2]+offsets)/B)[0]/pi
    t=triangles[cap[triangles].all(1)]
    assert len(t)==28
    for idx in t:
        xy=fe[idx,:2]/B
        f[idx]+=np.linalg.solve(np.vstack((np.ones(3),xy.T)),moments(xy)/pi)
    for w,x in [(p,pd),(f,fe)]:
        w[abs(w)<2e-14]=0.
        assert w.min()>-1.e-13 and abs(w.sum()-1)<2.e-12,(w.min(),w.sum())
        assert norm((x[:,:2]*w[:,None]).sum(0))<1.e-10*B
    return p,f

# Integral of the Boussinesq kernel with normalized pressure w on the unit disk.
# D = (1/pi) integral_0^inf |Fourier(w)(k)|^2 dk.  Parabolic and uniform, respectively.
D=2048/(315*pi**2)
D0=16/(3*pi**2)
class Patch:
    def __init__(self,R,E,nu,B):
        self.R=R;self.E=E/(2*(1-nu**2));self.B=B
        self.C=D0/(self.E*B)
        q,W=np.polynomial.legendre.leggauss(12)
        self.t=(q+1)/2
        self.w=W*(1-self.t)
        assert np.isclose(self.w.sum(),1.)
        ds=[self.profile(a)[0] for a in np.linspace(0,B,401)]
        assert np.min(np.diff(ds))>0
        self.limit=ds[-1]
    def profile(self,a):
        # t = r^2/a^2; mean exact spherical separation, and its derivative.
        root=np.sqrt(self.R**2-a*a*self.t)
        g=2*a*a*np.sum(self.w*self.t/(self.R+root))
        gp=2*a*np.sum(self.w*self.t/root)
        force=2*self.E*a*a*gp/D
        compression=g+2*a*gp-self.C*force
        return compression,force,g
    def response(self,z):
        if z<=0:return 0.,0.,0.,0.
        assert z<self.limit,(z,self.limit)
        a=brentq(lambda q:self.profile(q)[0]-z,0.,self.B,xtol=1e-13)
        d,F,g=self.profile(a)
        energy=F*(d-g)-.5*F**2*(D/(self.E*a)-self.C)
        return F,a,energy,g
