"""Static two-body equilibrium. SI units internally. Run in this directory, one mesh per process."""
import os, sys, csv, ctypes as ct, time, inspect, tempfile, hashlib
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import bmat,csc_matrix
from scipy.sparse.linalg import splu
from scipy.optimize import brentq
from xml.etree.ElementTree import fromstring
from numpy.linalg import norm
np.seterr(divide='raise',invalid='raise',over='raise')
def dot(a,b):
 return np.einsum('i,i->',a,b)
def mv(a,b):
 return np.einsum('ij,j->i',a,b)
N=int(sys.argv[1]); geom=sys.argv[2]; assert geom in ('round','flat')
tag=geom+str(N)
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.resolve()))
tmp=tempfile.TemporaryDirectory()
mic=1e-6; R=250*mic; h=25*mic; kc=640000.
raw=np.load(base/'fem.npz')
t=raw['t']; X=raw['x'].copy()
def det(X):return np.linalg.det(X[t[:,1:]]-X[t[:,:1]])
det0=det(X)
q=np.load(base/'solid.npz')
x=q['x'].copy();V=q['volume'][0];n=len(x)
cfg={a.get('name'):a.get('value') for a in fromstring(str(q['xml'])).iter('Parameter')}
G,hor,K,crit=[float(cfg[k]) for k in ('Shear Modulus','Horizon','Bulk Modulus','Critical Stretch')]
assert 3*K==5*G and G==36e9 and len(t)==N and n==4224 and np.ptp(q['volume'])==0
def poles(pos,z0,cap,radius):
 z=pos[:,2]-z0; m=abs(abs(z)-cap)<1.e-12
 pos[m,2]=z0+np.sign(z[m])*np.sqrt(radius**2-np.sum(pos[m,:2]**2,axis=1))
 return m.sum()
if geom=='round':
 print('cap nodes/points',poles(X,480*mic,240*mic,R),poles(x,0,R-h/2,R-h/2))
assert min(det(X)/det0)>0
v=np.bincount(t.ravel(),np.repeat(abs(det(X))/24,4));assert np.allclose(v,raw['v'],rtol=1e-8,atol=1e-27) or geom=='round'
mesh=Path(tmp.name)/'fem.npz';np.savez(mesh,x=X,t=t,v=v)
os.environ['FEM_MESH75']=str(mesh.resolve())
import shutil
shutil.copyfile(base/"fe.py",Path(tmp.name)/"fe.py")
sys.path.insert(0,tmp.name)
import fe,midcontact
assert np.array_equal(fe.x,X)
# Instrument a separate copy for the initial gap and an exhaustive check.
source=inspect.getsource(midcontact.contact)
env=vars(midcontact).copy()
exec(source.split(' # Freeze')[0]+' return D,sel\n',env)
gaps=env['contact']
exec(source.replace('k=8','k=len(faces)').replace('y[:,2]>.25e-3-h','y[:,2]>.25e-3-2*h'),env)
exhaustive=env['contact']
axis=np.array([0.,0.,1.]); z=X+axis*(20 if geom=='round' else 10)*mic
def clearance(g):
 D,_=gaps(x,None,z-axis*g*mic,None,None,h,None,None,kc,None,None)
 return (min(D)-h/2)/mic
offset=brentq(clearance,-3,8,xtol=1e-12)
z=z-offset*mic*axis
i,j=cKDTree(x).query_pairs(hor,output_type='ndarray').T
if geom=='flat':assert len(i)==q['count']
L=norm(x[j]-x[i],axis=1)
C=15*G*V/(np.bincount(i,L**2,minlength=n)+np.bincount(j,L**2,minlength=n))
w=C[i]+C[j]
# Diagonal preconditioner for PD and exact constrained inverse for the FE block.
M=1./((np.bincount(i,w,minlength=n)+np.bincount(j,w,minlength=n))/3)
def constraints(pos,mass):
 r=(pos-np.average(pos,weights=mass,axis=0))/R
 A=np.concatenate([np.tile(np.eye(3),(len(pos),1,1)),np.cross(np.eye(3),r[:,None,:])],axis=1)
 return np.linalg.qr((mass[:,None,None]*A).transpose(0,2,1).reshape(-1,6))[0]
Q=constraints(x,np.ones(n)); B=constraints(X,v)
S=csc_matrix(B*1e6)
inv=splu(bmat([[fe.K,S],[S.T,None]],format='csc'),permc_spec='MMD_AT_PLUS_A')
P=ct.c_void_p;internal=ct.CDLL(str(Path('static.so').resolve())).internal
internal.argtypes=[ct.c_int,P,P,P,P,P,P,P,ct.c_double,P];internal.restype=ct.c_double
def ptr(a):
 assert a.flags.c_contiguous
 return P(a.ctypes.data)
ii=i.astype('int32');jj=j.astype('int32')
args=[len(i),ptr(ii),ptr(jj),ptr(L),ptr(w),ptr(C)]
T=np.zeros(n);U=np.zeros(len(z));dy=np.zeros_like(x);dz=np.zeros_like(z)
def project(a):
 p,f=a[:3*n],a[3*n:]
 return np.r_[p-mv(Q,mv(Q.T,p)),f-mv(B,mv(B.T,f))]
def pre(a):
 p=M.repeat(3)*a[:3*n]; f=inv.solve(np.r_[a[3*n:],np.zeros(6)])[:-6]
 return np.r_[p-mv(Q,mv(Q.T,p)),f]
def both(y,Z,fn):
 fc=np.zeros_like(y)
 ff,_,pen=fn(y,T,Z,U,dz,h,fc,T.copy(),kc,dy,dz)
 return fc,ff,pen
def grad(u,d,check=False):
 y=x+u[:3*n].reshape(n,3); Z=z-d*mic*axis+u[3*n:].reshape(-1,3)
 fc,ff,pen=both(y,Z,midcontact.contact)
 f=np.zeros_like(y)
 peak=internal(*args,ptr(y),ptr(T),0.,ptr(f))
 g=project(np.r_[-(f+fc).ravel(),fe.K@u[3*n:]-ff.ravel()])
 F=ff[:,2].sum()
 assert np.isfinite(g).all() and np.isfinite(F)
 if check:
  dc,df,_=both(y,Z,exhaustive)
  fn=norm(fc,axis=1); active=fn>1e-10
  fh=(4./3)*48e9*np.sqrt(R/2)*(d*mic)**1.5
  dh=(F/(4./3*48e9*np.sqrt(R/2)))**(2./3)/mic
  pz=np.average(u[:3*n].reshape(n,3),axis=0)
  fz=np.average(u[3*n:].reshape(-1,3),axis=0,weights=v)
  print('state',d, 'F',round(F,7),'H',round(fh,6),'pts',active.sum(),'res',norm(g)/F,'max stretch',peak,flush=True)
  assert F>0 and np.isfinite(peak) and norm(g)<2e-8*F
  return dict(geometry=geom,elements=N,bonds=len(i),gap_um=offset,d_um=d,F_N=F,Hertz_N=fh,force_err_pct=100*(F/fh-1),Hertz_d_um=dh,d_err_pct=100*(d/dh-1),a_um=np.sqrt(125*d),points=active.sum(),max_pen_um=pen/mic,max_stretch=peak,residual=norm(g)/F,balance_N=norm(fc.sum(0)+ff.sum(0)),search_N=max(norm(fc-dc),norm(ff-df)),centre_error_m=norm(pz-fz),tangential_N=norm(ff.sum(0)[:2]),avg_pen_um=dot(fn,fn)/(kc*mic*F),pd_um=np.sum(fc*u[:3*n].reshape(-1,3))/(mic*F),fe_um=np.sum(ff*u[3*n:].reshape(-1,3))/(mic*F))
 return g,F
if os.environ.get("SAVE_STATES"): Path("states").mkdir(exist_ok=True)
print(tag,'gap um',offset, 'bonds',len(i),'V',V,'horizon',hor,'crit',crit,flush=True)
def equilibrium(u,d):
 # Limited-memory BFGS on the admissible displacements. Directional line search.
 hist=[];g,F=grad(u,d)
 for it in range(400):
  if norm(g)<2e-8*F: return u,it
  r=g.copy();ab=[]
  for s,y,rho in reversed(hist):
   a=rho*(dot(s,r));ab.append(a);r-=a*y
  p=pre(r)
  for (s,y,rho),a in zip(hist,reversed(ab)):
   p+=(a-rho*(dot(y,p)))*s
  p=-p; df=dot(g,p)
  assert df<0
  a=1.
  for k in range(16):
   un=project(u+a*p);gn,Fn=grad(un,d)
   if dot(gn,p) < -.65*df:break
   a*=min(.85,max(.05,-df/(dot(gn-g,p))))
  s=un-u;y=gn-g
  if dot(s,y)>1e-25:hist=(hist+[(s,y,1./(dot(s,y)))])[-16:]
  u,g,F=un,gn,Fn
  if it%100==99:print('iter',d,it,F,norm(g),flush=True)
 raise ValueError(('no equilibrium',d,F,norm(g)))
if __name__=='__main__':
 ts=time.time()
 with open(tag+'.csv','w') as out:
  u=np.zeros(3*(len(x)+len(z))); d0=0
  for d in [.05,.1,.25,.5,.75,1,1.5,2,2.5,3,3.5,4,4.5,5,5.5,6,6.5,7]:
   u,it=equilibrium(u*(d/d0 if d0 else 1),d)
   if os.environ.get('SAVE_STATES'): np.save('states/'+tag+'_'+str(d),u)
   row=grad(u,d,True);row['iterations']=it
   if not d0:writer=csv.DictWriter(out,fieldnames=list(row));writer.writeheader()
   writer.writerow(row);out.flush()
   d0=d
 print('seconds',time.time()-ts)
