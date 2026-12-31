"""Static coupled FEM-PD calculation at the R103 mesh levels. Contact surface
uses the smooth nominal gap. Import only the R103 material and elastic operators."""
from pathlib import Path
import sys, os, csv, time
import numpy as np
from patch import Patch,project_disk

import refined as e
assert e.N==10488 and e.m in (1,2,4)
B=70.*np.cos(np.pi/7)
nu=(3*e.K-2*e.G)/(2*(3*e.K+e.G)); Young=2*e.G*(1+nu)
law=Patch(e.R/e.mic,Young*e.mic**2,nu,B)
pd,fe=project_disk(e.x,e.outer,e.h/e.m,e.X,e.raw['x'][:,2]<240.001*e.mic,e.midcontact.faces,B*e.mic)
vload=np.zeros((e.n+e.fe.n,3));vload[:e.n,2]=-pd;vload[e.n:,2]=fe
direction=vload.ravel()
assert abs(np.sum(direction))<1e-12
def grad(u,d,check=False):
    y=e.x+u[:3*e.n].reshape(e.n,3)
    f=np.zeros_like(y)
    peak=e.internal(*e.args,e.ptr(y),e.ptr(e.T),0.,e.ptr(f))
    rb=np.r_[-f.ravel(),e.fe.K@u[3*e.n:]]
    sep=d-e.dot(direction,u)/e.mic
    F,a,energy,g=law.response(sep)
    gr=e.project(rb-direction*F)
    if not check:return gr,F
    assert e.norm(gr)<2e-8*F and F>0
    p=e.dot(direction[:3*e.n],u[:3*e.n])/e.mic
    h=e.dot(direction[3*e.n:],u[3*e.n:])/e.mic
    loc=sep+law.C*F
    assert p>0 and h>0 and abs(d-(loc+p+h-law.C*F))<1e-12
    row=dict(m=e.m,pitch_um=25/e.m,d_um=d,F_N=F,a_um=a,g_um=g,patch_energy_uJ=energy,PD_um=p,FE_um=h,local_um=loc,disk_um=law.C*F,bulk_net_um=p+h-law.C*F,peak=peak,residual=e.norm(gr)/F,area_ratio=(a/B)**2)
    print(d,'force',F,'radius',a,'bulk',p,h,law.C*F,'resid',row['residual'],'peak',peak,flush=True)
    return row
# Reuse the constrained quasi-Newton solver unchanged, with both bodies in equilibrium.
e.grad=grad
def run():
    start=time.time()
    name=f'patch{e.m}'
    src=Path(__file__).resolve().parent/('input_'+e.tag+'.csv')
    samples=np.genfromtxt(src,names=True,delimiter=',')['d_um']
    print('loaded weights, centroid check',np.count_nonzero(pd),np.count_nonzero(fe),B,law.C,law.limit)
    hist=[];u=np.zeros_like(direction); d0=0
    with open(name+'.csv','x') as out:
        for d in samples:
            u,k=e.equilibrium(u*(d/d0 if d0 else 1.),d)
            row=grad(u,d,True);row['iterations']=k
            if not d0:writer=csv.DictWriter(out,fieldnames=list(row));writer.writeheader()
            writer.writerow(row);out.flush()
            hist.append(u.copy()); d0=d
    np.savez_compressed(name+'_state.npz',u=np.array(hist),pd=pd,fe=fe,d=samples)
    print('time',time.time()-start)
if __name__=='__main__':
    run()
    e.tmp.cleanup()
