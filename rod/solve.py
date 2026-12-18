import ctypes as ct,numpy as np,csv,time
from pathlib import Path as P
lib=ct.CDLL('./transfer.so');flow=lib.flow;flow.argtypes=[ct.c_double]*4+[ct.c_int,ct.POINTER(ct.c_double)];flow.restype=None
def run(N,L,fix,mode):
 h=1/N;dz=1/L;z=.15;M=N//4
 a=np.full(M,.5);b=a.copy()
 U=np.zeros(L+1);V=U.copy()
 i=.002;j=vi=vj=0.;g=0.;E0=.25/(2*z)+9*i*i
 data=np.zeros((7*N//4+1,15));y=(ct.c_double*3)()
 work=defect=Ii=Ij=0.
 for k in range(len(data)):
  X=i if fix else max(i,(i+j)/2)
  c=32*max(U[-1]-i,0)
  r=-2*L*U[1]
  E=9*(i-j)**2+.05*(vi**2+vj**2)+c*c/64+L*np.sum(np.diff(U)**2)+(V@V-.5*V[-1]**2)/L+(a@a+b@b)/(N*z)
  data[k,:10]=[k*h,X,vi if fix or i>=j else .5*(vi+vj),r,Ii,Ij,E-E0,c,i,j]
  if k==len(data)-1:break
  A=c+18*(j-i);B=18*(i-j)
  di=h*(vi+10*h*(A+g));dj=h*(vj+10*h*(B+oldj if k else B))
  flow(i,j,di,dj,fix,y);dx,w,t=y
  assert abs(dx-((i+di if fix else max(i+di,(i+di+j+dj)/2))-X))<1e-13 and abs(w+t-1)<1e-12
  if mode=='one':w=1.
  if mode=='start':w=1. if fix or i>=j else .5
  vel=dx/h;p=2*b[0]+z*vel
  right=b[0]+z*vel;left=a[-1]
  a[1:]=a[:-1];b[:-1]=b[1:];a[0]=right;b[-1]=left
  g=-p*w;oldj=-p*(1-w)
  Ii+=h*g;Ij+=h*oldj
  vi+=10*h*(A+g);vj+=10*h*(B+oldj)
  V[1:-1]+=h*L*L*(U[2:]+U[:-2]-2*U[1:-1])
  V[-1]+=h*L*(2*L*(U[-2]-U[-1])-c)
  U+=h*V
  i+=di;j+=dj
  err=g*di+oldj*dj+p*dx
  work+=abs(p*dx);defect+=abs(err)
  data[k,10:]=[w,p,vel,err,-p*dx]
 assert np.isfinite(data).all()
 name=f'{fix}_{mode}_{N}_{L}'
 np.save('runs/'+name,data)
 return [fix,mode,N,L,defect/work,work,abs(data[:,6]).max()/E0,abs(data[:,3]).max(),*data[-1,4:6],np.count_nonzero(np.diff(data[:,8]>=data[:,9]))]
if __name__=='__main__':
 P('runs').mkdir(exist_ok=True)
 with open('metrics.csv','w') as f:
  out=csv.writer(f);out.writerow('fixed method N elements work_error work energy_drift max_R Ji Jj switches'.split())
  for fix in (0,1):
   for N,L in [(n,80) for n in [100,200,400,800,1600,3200]]+[(3200,m) for m in [20,40,160,320,640]]:
    for mode in ('one','start','duration'):
     out.writerow(run(N,L,fix,mode));f.flush()
