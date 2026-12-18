import numpy as np
from scipy.optimize import brentq
from shell import skin
from types import SimpleNamespace
def volume(b):
 cuts=[np.unique(np.r_[b[:,j],b[:,j+3]]) for j in range(3)]
 mask=np.zeros(tuple(len(t)-1 for t in cuts),bool)
 ids=np.array([np.searchsorted(cuts[j%3],b[:,j]) for j in range(6)]).T
 for i,j,k,l,m,n in ids:mask[i:l,j:m,k:n]=1
 return np.einsum('ijk,i,j,k->',mask,*map(np.diff,cuts))
def shape(y,h):
 lo=np.c_[y/h-.5,y/h+.5]
 count=np.zeros(len(y));add=np.zeros_like(lo);outer=np.zeros_like(lo)
 for axis in range(3):
  s=SimpleNamespace(dx=h)
  skin(s,y,h,lo.copy(),axis)
  i,j,q=s.trim
  count[i]+=1;add[i,j]=q;outer[i,j]=np.sign(y[i,axis])
 add/=np.maximum(1,count[:,None])
 def diff(a):
  b=lo+add+a*outer
  return volume(b)-4*np.pi*(250e-6/h)**3/3
 offset=brentq(diff,-.1,.1)
 return add+outer*offset
def apply(G,y,h,b):
 if not hasattr(G,'cor'):G.cor=shape(y,h)*h/G.dx
 b[:len(y),:6]+=G.cor
