import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import eigsh,spsolve
from pathlib import Path
root=Path(__file__).resolve().parent
import os
mesh_file=root/'fem.npz'
m=np.load(mesh_file,allow_pickle=False)
x,t,v=[m[k] for k in ('x','t','v')]
n=len(x)
A=np.concatenate([np.ones((len(t),4,1)),x[t]],axis=2)
G=np.linalg.inv(A)[:,1:,:];V=abs(np.linalg.det(A))/6
def matrix(L,idx):
 return coo_matrix((L.ravel(),(np.repeat(idx,idx.shape[1],axis=1).ravel(),np.tile(idx,(1,idx.shape[1])).ravel()))).tocsr()
B=np.zeros((len(V),6,12))
for k in range(3):
 B[:,k,k::3]=G[:,k]
 j=(k+1)%3
 B[:,3+k,k::3]=G[:,j]
 B[:,3+k,j::3]=G[:,k]
D=36e9*np.diag([2.,2,2,1,1,1]);D[:3,:3]+=36e9
idx=(3*t[:,:,None]+np.arange(3)).reshape(-1,12)
Bt=B.transpose(0,2,1)@D*V[:,None,None]
K=matrix(Bt@B,idx)
H=matrix(2.5*V[:,None,None]*(G.transpose(0,2,1)@G),t)
L=coo_matrix((np.repeat((Bt[:,:,:3].sum(2)*1e-5/4).ravel(),4),(np.repeat(idx.ravel(),4),np.tile(t,(1,12)).ravel())),shape=(3*n,n)).tocsr()
end=x[:,2]>.71999e-3
mass=v*2350
free=~end.repeat(3)
