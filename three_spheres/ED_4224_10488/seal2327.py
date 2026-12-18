"""Enforce the common interface of still joined neighbours. No gap cutoff on broken pairs."""
import numpy as np
def edges(near):
 i,d=np.where(near[:,1::2]<len(near))
 return i,near[i,2*d+1],d
def seal(C,adj,until,k):
 i,j,d=adj
 gap=C[j,d]-C[i,d+3]
 a=np.flatnonzero((gap>0)&(until[i,2*d+1]>=k))
 if not a.size:return 0,0.
 peak=gap[a].max()
 if peak>1.e-10:raise ArithmeticError(('unexpected separation of intact neighbours',peak))
 u,v,l=i[a],j[a],d[a]
 mid=.5*(C[u,l+3]+C[v,l])
 C[u,l+3]=mid;C[v,l]=mid
 return len(a),peak
