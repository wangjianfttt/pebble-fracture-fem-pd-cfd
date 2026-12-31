from scipy.optimize import brentq
import numpy as np, pandas as pd
from pathlib import Path
from scipy.linalg import solve_banded
old=Path(__file__).resolve().parents[2]/'rod'
def run(N,L,f,mode,counts=None):
 h=1/N; z=.15; M=N//4
 a=np.full(M,.5); b=a.copy()
 U=np.zeros(L+1);V=U.copy()
 i=.002;j=vi=vj=Ii=Ij=0.;E0=.25/(2*z)+9*i*i
 data=np.zeros((7*N//4+1,15))
 rod=mode.startswith(('mid','rod'));mid=mode.startswith(('mid','point'));half=mode.startswith('half')
 lag=mode.startswith('lag')
 start=mode.endswith('start')
 q=(h*L/2)**2
 mat=np.full((3,L),-q);mat[1]=1+2*q;mat[2,-2]=-2*q
 D=solve_banded((1,1),mat,np.r_[np.zeros(L-1),-L*h*h/2])
 itmax=0;gi=gj=0
 for k in range(len(data)):
  X=i if f else max(i,(i+j)/2); s=U[-1]-i
  c=32*max(s,0);r=-2*L*U[1]
  E=9*(i-j)**2+.05*(vi**2+vj**2)+c*c/64+L*np.sum(np.diff(U)**2)+(V@V-.5*V[-1]**2)/L+(a@a+b@b)/(N*z)
  data[k,:10]=[k*h,X,vi if f or i>=j else .5*(vi+vj),r,Ii,Ij,E-E0,c,i,j]
  if k==len(data)-1:break
  if rod:
   rhs=h*V[1:];rhs[:-1]+=2*q*(U[2:]+U[:-2]-2*U[1:-1]);rhs[-1]+=4*q*(U[-2]-U[-1])
   free=solve_banded((1,1),mat,rhs,check_finite=False)
  alpha=.5 if mid or half else 1.
  B=18*(j-i)
  di=h*(vi+alpha*10*h*(B+c+gi));dj=h*(vj+alpha*10*h*(-B+gj))
  u=i-j
  def step(wfix=None):
   nonlocal di,dj,c,B
   if wfix is not None:di,dj,c,B=seed
   for it in range(40):
    if mid:
     B=18*(j-i+.5*(dj-di))
     y=s+(free[-1]+D[-1]*c if rod else h*(V[-1]+h*L*(2*L*(U[-2]-U[-1])-c)))-di
     c=16*(max(s,0)+max(y,0)) if s*y>=0 else 16*(max(y,0)**2-max(s,0)**2)/(y-s)
    v=u+(di-dj)
    exact=1. if f or u>=0 else .5
    if not(f or start) and (u>=0)!=(v>=0):
     exact=.5+.5*max(u,v)/abs(di-dj)
    w=exact if wfix is None else wfix
    dx=di if f else .5*(di+dj+(max(v,0)-max(u,0)))
    p=2*b[0]+z*dx/h
    gi=-p*w;gj=-p*(1-w)
    ni=h*(vi+alpha*10*h*(B+c+gi));nj=h*(vj+alpha*10*h*(-B+gj))
    residual=max(abs(ni-di),abs(nj-dj))
    if lag or residual<=(5e-15*h if wfix is None else 0.):
     return (w-exact,w,dx,p,gi,gj,it+1)
    di,dj=ni,nj
   if wfix is not None:
    if residual>5e-15*h:raise ArithmeticError((mode,N,L,k,residual))
    return (w-exact,w,dx,p,gi,gj,it+1)
  seed=(di,dj,c,B)
  if mode=='mid_instant':
   # Each pure branch must solve the equations AND yield its own sample at h/2.
   feasible=[]
   qmid=[]
   for test in [1.,.5]:
    trial=step(test)
    gap=-u+.5*(dj-di)
    qmid.append(gap)
    if (1. if f or gap<=0 else .5)==test:
     feasible.append((trial,di,dj,c,B))
   if counts is not None:counts.append((k,*qmid,len(feasible),i,j,vi,vj,s,free[-1],D[-1],b[0]))
   if len(feasible)!=1: return None,k
   sol,di,dj,c,B=feasible[0]
  else:
   sol=step()
  if sol is None:
   root=brentq(lambda t:step(t)[0],.5,1,xtol=5e-15)
   sol=step(root)
   assert abs(sol[0])<1e-10,sol
   itmax=41
  _,w,dx,p,gi,gj,it=sol
  itmax=max(itmax,it)
  right=b[0]+z*dx/h;left=a[-1]
  a[1:]=a[:-1];b[:-1]=b[1:];a[0]=right;b[-1]=left
  Ii+=h*gi;Ij+=h*gj
  vi+=10*h*(B+c+gi);vj+=10*h*(-B+gj)
  if rod:
   du=free+D*c;U[1:]+=du;V[1:]=2*du/h-V[1:]
  else:
   V[1:-1]+=h*L*L*(U[2:]+U[:-2]-2*U[1:-1])
   V[-1]+=h*L*(2*L*(U[-2]-U[-1])-c)
   U+=h*V
  i+=di;j+=dj
  data[k,10:]=[w,p,dx/h,gi*di+gj*dj+p*dx,-p*dx]
 return data,itmax
def assess(a,N,L,f,k,it):
 ref=np.load(old/f'ref{f}.npy')[::3200//N]
 row=dict(N=N,elements=L,fixed=f,method=k,it=it)
 for l,key in zip([1,2,3,4,5,7],['X','V','R','I','J','C']):
  if f and l==5:continue
  row[key]=np.linalg.norm(a[:,l]-ref[:,l])/np.linalg.norm(ref[:,l])
 row['energy_drift']=abs(a[:,6]).max()/(.25/.30+9*.002**2)
 row['work_error']=sum(abs(a[:,13]))/sum(abs(a[:,14]))
 row['Jj']=a[-1,5];row['switches']=np.count_nonzero(np.diff(a[:,8]>=a[:,9]))
 return row
