import numpy as np,ctypes as ct,fe,midcontact as surface86
from pathlib import Path
from scipy.spatial import cKDTree
from xml.etree.ElementTree import fromstring
dt=6.25e-11
P=ct.c_void_p
damage=ct.CDLL(str(Path('midbond.so').resolve())).advance134
damage.argtypes=[ct.c_int,P,P,P,P,P,P,P,ct.c_double,P,P,ct.c_int,ct.c_double,P,P,P,P,P]
damage.restype=ct.c_double
q=np.load('solid.npz');x=q['x'];n=len(x);V=q['volume'][0]
assert np.ptp(q['volume'])==0
cfg={p.get('name'):p.get('value') for p in fromstring(str(q['xml'])).iter('Parameter')}
K,G,alpha,crit,hor=[float(cfg[k]) for k in ('Bulk Modulus','Shear Modulus','Thermal Expansion Coefficient','Critical Stretch','Horizon')]
assert 3*K==5*G and cfg['Apply Shear Correction Factor']=='false'
i,j=cKDTree(x).query_pairs(hor,output_type='ndarray').T
assert len(i)==q['count']
D=x[j]-x[i];L=np.linalg.norm(D,axis=1);N=D/L[:,None]
C=15*G*V/(np.bincount(i,L**2,minlength=n)+np.bincount(j,L**2,minlength=n))
w=C[i]+C[j]
def ptr(a):
 assert a.flags.c_contiguous and a.dtype in (np.int32,np.float64)
 return P(a.ctypes.data)
ii=i.astype(np.int32);jj=j.astype(np.int32)
args=[len(i),ptr(ii),ptr(jj),ptr(L),ptr(w),ptr(C)]
h=2.5e-05
ia,ja=i[L<1.01*h],j[L<1.01*h]
sign=np.array([[1.,1.,1.],[1.,1.,-1.]])[:,None,:]
mass=2350*V

import os
amp=int(os.environ['HALF_UM'])
assert amp>=7
def feed(k):
 t=k*.0625
 if t<=1200:return float(str(amp)+"e-6")*np.sin(.5*np.pi*k*.0625/1200)**2
 return amp*1.e-6*np.sin(.5*np.pi*max(0.,1.-(t-1200)/700))**2
class Base:
 def __init__(self):
  self.k=1
  self.y=x.copy();self.vel=np.zeros_like(x);self.T=np.full(n,.53)
  self.U=np.zeros((2,fe.n,3));self.V=self.U.copy()
  self.U[:,fe.end,2]=-feed(1)
  self.temp=np.full((2,fe.n),.39);self.temp[:,fe.end]=0
 def pos(self):return np.vstack([self.y,((fe.x+[0,0,1e-5]+self.U)*sign).reshape(-1,3)])
 def temps(self):return np.r_[self.T,self.temp.ravel()]+600
 def advance(self,load,s,end):
  self.y=.5*(s.y+end.y);self.U=.5*(s.U+end.U)
  assert self.k<=48001
  f=load[:n,:3].copy();q=load[:n,3].copy()+V*1e7
  qij=(self.T[ja]-self.T[ia])*2.5*h
  self.channels(f,q,qij)
  powers=[];forces=[]
  for b in (0,1):
   sg=sign[b,0];fc=np.zeros_like(f)
   z=fe.x+[0,0,1e-5]+self.U[b]
   ff,qf,_=surface86.contact(self.y*sg,self.T,z,self.temp[b],self.V[b],h,fc,q,640000.0,(end.y-s.y)*sg,end.U[b]-s.U[b])
   f+=fc*sg;forces.append(ff[:,2].sum());powers.append(qf.sum())
   gas=load[n+fe.n*b:n+fe.n*(b+1)]
   a=ff+gas[:,:3]*sg+(fe.L@self.temp[b]-fe.K@self.U[b].ravel()).reshape(-1,3)
   self.V[b]+=dt*a/fe.mass[:,None];self.V[b,fe.end]=0
   self.temp[b]+=dt*(qf+gas[:,3]+fe.v*1e7-fe.H@self.temp[b])/(fe.mass*1000)
   self.temp[b,fe.end]=0
  self.T+=dt*q/(mass*1000)
  force,maxs=self.bonds(s,end)
  self.vel+=dt*(force+f)/mass
  self.y=s.y+.5*dt*(s.vel+self.vel)
  self.k+=1
  self.U=s.U+.5*dt*(s.V+self.V)
  self.U[:,fe.end,2]=-feed(self.k)
  return [*forces,*powers,maxs]

class Damaged(Base):
 def __init__(self):
  super().__init__()
  self.broken=np.zeros((len(i),2),np.int32);self.event=np.empty(self.broken.size,np.int32)
  self.num=np.zeros(1,np.int32);self.loss=np.zeros(1);self.pairs=set()
  self.adj=np.flatnonzero(L<1.01*h);self.live=np.ones(len(self.adj),bool)
  self.degree=np.zeros(n,int)
 def bonds(self,s,end):
  f=np.zeros_like(self.y)
  peak=damage(*args,ptr(self.y),ptr(self.T),alpha,ptr(f),ptr(self.broken),self.k,crit,ptr(self.event),ptr(self.num),ptr(self.loss),ptr(s.y),ptr(end.y))
  if self.num[0]:
   ids=self.event[:self.num[0]]//2
   for a in ids:
    if a not in self.pairs:
     self.pairs.add(a);self.degree[i[a]]+=1;self.degree[j[a]]+=1
   self.live=~self.broken[self.adj].any(1)
  return f,peak
 def channels(self,f,q,qij):
  if self.pairs:
   qij[~self.live]=0
   if np.max(np.linalg.norm(self.y-x,axis=1))<.2*h:
    a,b=ia[~self.live],ja[~self.live]
   else:
    a,b=cKDTree(self.y).query_pairs(.985*h,output_type='ndarray').T
    if not hasattr(self,'link'):
     self.link=np.full((n,n),-1,np.int32);self.link[i,j]=np.arange(len(i))
    t=self.link[a,b];ok=(t<0)|self.broken[t].any(1);a,b=a[ok],b[ok]
   r=self.y[a]-self.y[b];dist=np.linalg.norm(r,axis=1);ok=dist<.985*h
   a,b,r,dist=a[ok],b[ok],r[ok],dist[ok]
   if len(a):
    force=r*((.985*h-dist)*3e5/np.maximum(dist,1e-14))[:,None]
    heat=(self.T[b]-self.T[a])*1e-5
    np.add.at(f,a,force);np.add.at(f,b,-force)
    np.add.at(q,a,heat);np.add.at(q,b,-heat)
  q+=np.bincount(ia,qij,n)-np.bincount(ja,qij,n)

Base=Damaged
a={'z0':fe.x+[0,0,1e-5]}
