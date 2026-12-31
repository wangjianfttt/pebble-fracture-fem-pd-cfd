"""Axial elastic contact for the original PD sphere against either FEM flat.
Only this normal contact law replaces the point-triangle law. Both neighbours
and the fluid keep their original geometry. SI externally, um-N internally.
"""
from pathlib import Path
import sys
import numpy as np
from math import pi,cos
from scipy.spatial import cKDTree
import fe
from patch import Patch,D,moments
R=250.
B=70.*cos(pi/7)
class Flat(Patch):
 def profile(self,a):
    z,f,g=super().profile(a)
    return z*.5,f*.5,g*.5
 def local(self,z):
    if z<=0:return (0.,0.,0.)
    if z<self.limit:
        f,a,W,g=self.response(z)
    else:
        # Constrained minimum when the unconstrained radius reaches the disk.
        a=self.B
        _,_,g=self.profile(a)
        f=(z-g)/(D/(self.E*a)-self.C)
        W=.5*f*(z-g)
    return f,a,W
law=Flat(R,.09,.25,B)
def clip(p,axis,v,sign):
    q=[]
    for a,b in zip(p,np.roll(p,-1,axis=0)):
        ha=(a[axis]-v)*sign;hb=(b[axis]-v)*sign
        if ha>=0:q.append(a)
        if (ha>0 and hb<0) or (ha<0 and hb>0):q.append(a+(b-a)*(ha/(ha-hb)))
    if len(q)<3:return []
    q=np.array(q)
    return q[np.linalg.norm(q-np.roll(q,1,axis=0),axis=1)>1.e-11]
def prepare():
    global xx,ids,nodes,w,A
    xx=np.load('solid.npz')['x']
    ids=[np.flatnonzero(np.abs(s*xx[:,2]*1.e6-237.5)<1.e-7) for s in (1,-1)]
    ids[1]=ids[1][cKDTree(xx[ids[1],:2]).query(xx[ids[0],:2])[1]]
    assert len(ids[0])==32 and np.allclose(xx[ids[0],:2],xx[ids[1],:2])
    nodes=np.flatnonzero(np.abs(fe.x[:,2]*1.e6-240)<1.e-7)
    xy=xx[ids[0],:2]*1.e6
    xyF=fe.x[nodes,:2]*1.e6
    faces=np.sort(np.concatenate([np.delete(fe.t,j,axis=1) for j in range(4)]),axis=1)
    faces=faces[np.isin(faces,nodes).all(axis=1)]
    faces=np.searchsorted(nodes,faces)
    assert len(faces) in [7,28]
    P=np.zeros((len(xy),len(nodes)))
    base=np.zeros(len(nodes))
    for j in faces:
        tri=xyF[j]
        M=np.vstack([np.ones(3),tri.T/B])
        base[j]+=np.linalg.solve(M,moments(tri/B)/pi)
        for k,p in enumerate(xy):
            v=tri
            for ax in [0,1]:
                for sg in [-1,1]:
                    if len(v)>=3:v=clip(v,ax,p[ax]-sg*12.5,sg)
            if len(v)>=3:P[k,j]+=np.linalg.solve(M,moments(v/B)/pi)
    assert np.min(P)>-2e-14
    P[P<1e-15]=0.
    w=P.sum(1);A=P/w[:,None]
    assert np.min(w)>0 and abs(w.sum()-1)<1e-13 and np.max(abs(base-P.sum(0)))<1e-13
    for p,c in zip(xy,w):
        q=p+np.array([[-1,-1],[1,-1],[1,1],[-1,1]])*12.5
        assert abs(moments(q/B)[0]/pi-c)<2e-14
    assert max(abs(w@xy))<1e-11 and max(abs(w@A@xyF))<1e-11
prepare()
def transfer(z0,z1):
    a0=np.maximum(z0,0.);a1=np.maximum(z1,0.)
    u0=w@a0;u1=w@a1
    F0,r0,W0=law.local(u0);F1,r1,W1=law.local(u1)
    # Divided difference of the contact energy and of each positive part.
    f=(W1-W0)/(u1-u0) if abs(u1-u0)>1e-7*max(u1,u0) else .5*(F0+F1)
    eta=np.where(z0==z1,(z0>0).astype(float),(a1-a0)/np.where(z0==z1,1.,z1-z0))
    return f*w*eta,u1,r1,W1,W0,eta
call=0
diag=[None,None]
fields='side effective_um radius_um U_uJ participation force_N imbalance_N heat_W work_error_J torque_Nm reference_torque_Nm max_slide_um min_z_um max_z_um wet'.split()
def contact(y,T,z,u,vel,h,force,Q,stiff,dy,dz):
    global call
    side=call%2;call+=1
    ix=ids[side]
    # Measure both closures from initial tangency. Absolute coordinates never enter the local curvature.
    m=(y[ix,2]-237.5e-6)-A@(z[nodes,2]-250e-6)
    d=dy[ix,2]-A@dz[nodes,2]
    z0=(m-.5*d)*1.e6;z1=(m+.5*d)*1.e6
    f,eu,a,W1,W0,eta=transfer(z0,z1)
    F=np.zeros_like(z);q=np.zeros(len(z))
    F[nodes,2]=A.T@f;force[ix,2]-=f
    H=1.e-5*np.sqrt(f/.1)*(A@u[nodes]-T[ix])
    Q[ix]+=H;q[nodes]=-A.T@H
    pdiff=f@d-(W1-W0)*1e-6
    db=F[nodes,2].sum()-f.sum()
    heat=q[nodes].sum()+H.sum()
    tor=np.linalg.norm(f@y[ix,:2]-F[nodes,2]@z[nodes,:2])
    rt=np.linalg.norm(f@xx[ix,:2]-F[nodes,2]@fe.x[nodes,:2])
    slide=y[ix,:2]-xx[ix,:2]-A@(z[nodes,:2]-fe.x[nodes,:2])
    slip=np.linalg.norm(slide,axis=1)[f>0].max(initial=0.)*1.e6
    assert min(f)>=0. and abs(db)<1e-11 and abs(heat)<1e-13 and abs(pdiff)<1e-16
    diag[side]=(side,eu,a,W1,w@eta,f.sum(),db,heat,pdiff,tor,rt,slip,z1.min(),z1.max(),np.count_nonzero(f))
    return F,q,1.e-6*eu
