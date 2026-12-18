
from pathlib import Path
import numpy as np,ctypes as ct,os,csv
from scipy.spatial import cKDTree
root=Path(__file__).resolve().parent
c=ct.CDLL(str(root/'cell.so'))
pt=ct.c_void_p;D=ct.c_double
c.create.restype=pt
def ptr(a):assert a.flags.c_contiguous;return pt(a.ctypes.data)
def boxes(lo,hi,ids):
 a=np.zeros((len(ids),7))
 a[:,:3]=lo;a[:,3:6]=hi;a.view(np.int32)[:,12]=ids
 return a
class Gas:
 def __init__(self,n,ns,sub=1,test=0,merge=.45):
  self.n=n;self.dx=dx=.001/n;self.sub=sub;self.test=test;self.merge=merge
  self.size=np.array([n,n*3//4,n*7//4])
  self.x=(np.indices(tuple(self.size[::-1]))[::-1].reshape(3,-1).T+.5-self.size/2)*dx
  self.s=pt(c.create(*map(int,self.size),D(dx),ns))
  self.y=self.x[:,1]
  self.probe=np.argmin(np.linalg.norm(self.x-np.array([-10.41666667,-72.9166667,-10.41666667])*1e-6,axis=1))
  self.core=np.all(abs(self.x)<125e-6,axis=1)
  self.i=0
 def init(self,b,u):
  v=np.array(u,float);c.init(self.s,ptr(b),len(b),ptr(v))
 def solve(self,b,w,dt):
  r=np.zeros_like(w);g=np.zeros((len(self.x),8));L=np.zeros(61+len(w))
  code=c.step(self.s,ptr(b),len(b),ptr(w),D(dt),ptr(r),ptr(g),ptr(L),self.sub,self.test,D(self.merge))
  if code:raise ValueError(self.i,code)
  self.dw=L[61:];return r,g,L[:61]
 def finish(self):c.release(self.s)
