import numpy as np, pandas as pd,sys,time
from scipy.linalg import solve_banded

from midpoint import run,old
ref=np.load(old/'ref0.npy')
def modal(L):
 # Exact convolution of linear hats in the lumped fixed-free eigenbasis
 theta=(np.arange(L)+.5)*np.pi/L
 om=2*L*np.sin(theta/2)
 coeff=2*L*np.sin(theta)*(-1.)**np.arange(L)
 h=1/3200
 kernel=(coeff*h*np.sinc(om*h/(2*np.pi))**2/om)@np.sin(np.outer(om,ref[:,0]))
 # force at observation time contributes on the left half hat
 half=np.sum(coeff*(1-np.sinc(om*h/np.pi))/om**2)
 assert ref[0,7]==0
 return np.convolve(kernel,ref[:,7])[:len(ref)]+half*ref[:,7]
def replay(N,L,mid):
 h=1/N; q=(h*L/2)**2
 mat=np.full((3,L),-q);mat[1]=1+2*q;mat[2,-2]=-2*q
 U=np.zeros(L+1);V=U.copy()
 C=ref[::3200//N,7];R=np.zeros_like(C)
 for k in range(len(C)-1):
  a=U[2:]+U[:-2]-2*U[1:-1]
  if mid:
   rhs=h*V[1:];rhs[:-1]+=2*q*a;rhs[-1]+=4*q*(U[-2]-U[-1])-L*h*h*(C[k]+C[k+1])/4
   d=solve_banded((1,1),mat,rhs,check_finite=False)
   V[1:]=2*d/h-V[1:];U[1:]+=d
  else:
   V[1:-1]+=h*L*L*a;V[-1]+=h*L*(2*L*(U[-2]-U[-1])-C[k]);U+=h*V
  R[k+1]=-2*L*U[1]
 return R
rows=[]
for L in [80,20,40,160,320,640]:
 m=modal(L)
 for N in ([100,200,400,800,1600,3200] if L==80 else [3200]):
  R=ref[::3200//N,3];M=m[::3200//N];norm=lambda x:np.linalg.norm(x)/np.linalg.norm(R)
  for mid in [False,True]:
   a=replay(N,L,mid)
   rows.append([N,L,int(mid),norm(M-R),norm(a-M),norm(a-R),2*np.sum((M-R)*(a-M))/sum(R**2)])
df=pd.DataFrame(rows,columns='N L mid space time_input total cross'.split());print(df)
df.to_csv('rod.csv',index=False)
