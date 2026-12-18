import solid as b
from gas import boxes,ptr
from types import SimpleNamespace
import numpy as np
from scipy.spatial import cKDTree
from symmetric import apply
def geom(G,y,z,U,sign,h):

 dx=G.dx
 a=y/dx+G.size/2+1e-8
 b=boxes(a-h/(2*dx),a+h/(2*dx),np.arange(len(y)))
 apply(G,y,h,b)
 if not hasattr(G,'tiles'):
  q=np.load(__import__('pathlib').Path(__file__).resolve().parent/'caps.npz')
  G.tiles=q['tiles'];G.corner=q['corner']
  G.id=[]
  for k,s in enumerate(sign):
   G.id.append(cKDTree(z[k]-U[k]).query(G.corner)[1])
 blocks=[b]
 for k,s in enumerate(sign):
  j=G.id[k]
  lo=(G.tiles[:,:3]+U[k,j])*s;hi=(G.tiles[:,3:]+U[k,j])*s
  blocks.append(boxes(np.minimum(lo,hi)/dx+G.size/2+1e-8,np.maximum(lo,hi)/dx+G.size/2+1e-8,len(y)+len(z[k])*k+j))
 return np.vstack(blocks)

N=b.n;h=b.h;g=SimpleNamespace(dx=.001/32,size=np.array([32, 24, 56]))
def base(s):return geom(g,s.y,b.a['z0']+s.U,s.U,b.sign[:,0],h)
dirs=np.repeat(np.eye(3),2,axis=0)*np.tile([-1.,1.],3)[:,None]
near=cKDTree(b.x).query(b.x[:,None,:]+dirs*h,distance_upper_bound=1.e-8)[1].astype(np.int32)
idx=np.full((N,6),-1,np.int32)
edge=b.L<1.01*h
for i,j in [(b.i,b.j),(b.j,b.i)]:
 u=i[edge];v=j[edge];r,k=np.where(near[u]==v[:,None]);idx[u[r],k]=np.flatnonzero(edge)[r]
assert np.array_equal(idx<0,near>=N)
def breaks(s):
 z=s.broken[s.adj]
 r=np.full(idx.shape,np.iinfo(np.int32).max,np.int32)
 r[idx>=0]=np.minimum.reduce(np.where(z,z,np.iinfo(np.int32).max),axis=1)[np.searchsorted(s.adj,idx[idx>=0])]
 return r

base(b.Base())
