import numpy as np,csv,os
from scipy.spatial import cKDTree
def share(G,y,h,b):
 if not hasattr(G,'near'):
  i,j=cKDTree(y).query_pairs(1.01*h,output_type='ndarray').T
  d=np.argmax(abs(y[i]-y[j]),axis=1)
  G.near=np.where(y[i,d]<y[j,d],i,j),np.where(y[i,d]<y[j,d],j,i),d
 i,j,d=G.near
 a=G.alive(i,j)
 i,j,d=i[a],j[a],d[a]
 # Bound the face by the neighbouring intact edge displacements.
 q=y/G.dx
 jump=np.abs(q[i]-q[j]);jump[np.arange(len(d)),d]=0
 reach=np.zeros_like(y)
 np.maximum.at(reach,i,jump)
 np.maximum.at(reach,j,jump)
 extra=.5*np.maximum(reach[i,d],reach[j,d])
 mid=.5*(b[i,d+3]+b[j,d])
 b[i,d+3]=np.maximum(b[i,d+3],mid+extra)
 b[j,d]=np.minimum(b[j,d],mid-extra)
 assert np.all(b[:len(y),3:6]>b[:len(y),:3])
