from pathlib import Path
import ctypes as ct, numpy as np, csv, copy, os, sys, tempfile
import geometry as r,gas
from local import share
from types import SimpleNamespace
dt=r.b.dt
D=.001/32
m=SimpleNamespace(outer=gas)
if not __debug__:
 raise RuntimeError('Enable Python assertions before running the solver.')

def end_energy(s,t,F,flux,work):
 fe=r.b.fe
 reactions=[];heats=[]
 for side in [0,1]:
  load=F[7208:].reshape(2,fe.n,4)[side]
  force=(fe.L@s.temp[side]-fe.K@s.U[side].ravel()).reshape(-1,3)+load[:,:3]*r.b.sign[side]
  heat=-fe.H@s.temp[side]+load[:,3]+1e7*fe.v
  reactions.append(-force[fe.end,2].sum())
  heats.append(-heat[fe.end].sum())
 dz=r.b.feed(s.k)-r.b.feed(t.k)
 return [t.k,*reactions,sum(reactions)*dz,sum(heats)*dt,F[:,3].sum()*dt,flux[4],t.loss[0],work]

def init(tag):
 s=r.b.Base()
 assert s.k==1 and not s.pairs and not s.broken.any()
 assert np.allclose(s.T,.53) and np.isclose(r.b.dt,6.25e-11,rtol=1e-10,atol=0)
 B=r.base(s)
 r.g.alive=lambda i,j:np.ones_like(i,dtype=bool)
 share(r.g,s.y,r.h,B)
 g=gas.Gas(32,39338,merge=.2)
 Q=np.empty((43008,7))
 try:
  g.init(B,[.5,0,0]);gas.c.export178(g.s,r.ptr(Q),0)
 finally:g.finish()
 assert np.allclose(Q[:,0],.8*Q[:,5]) and np.allclose(Q[:,1],.5*Q[:,0])
 return s,B,Q,np.zeros((39338,4))

import hashlib
fingerprint=hashlib.sha256()
for array in [r.b.x,r.b.i,r.b.j,r.b.fe.x,r.b.fe.t]:
 fingerprint.update(np.ascontiguousarray(array).tobytes())
fingerprint.update(Path(__file__).with_name('inputs.json').read_bytes())
mesh_id=fingerprint.hexdigest()
def checkpoint(output,name,tag,s,B,Q,L):
 fields='y vel T U V temp broken degree live loss'.split()
 np.savez_compressed(output/'pending.npz',law=tag,mesh_id=mesh_id,**{k:getattr(s,k) for k in fields},k=s.k,B=B,Q=Q,L=L)
 os.replace(output/'pending.npz',output/name)

def begin(tag):
 if resume is None:
  return *init(tag),[],[]
 with np.load(resume) as q:
  if 'law' in q and str(q['law'])!=tag:
   raise ValueError('The saved pressure model differs from the selected model.')
  if 'mesh_id' in q and q['mesh_id'].item()!=mesh_id:
   raise ValueError('The checkpoint mesh or pair order differs.')
  if q['y'].shape!=r.b.x.shape or q['broken'].shape!=(len(r.b.i),2):
   raise ValueError('The checkpoint dimensions differ.')
  s=r.b.Base()
  for k in 'y vel T U V temp broken degree live loss'.split():setattr(s,k,q[k].copy(order='C'))
  s.k=int(q['k']);s.pairs=set(np.flatnonzero(s.broken.any(1)))
  assert np.array_equal(s.live,~s.broken.any(1)[s.adj])
  return s,q['B'].copy(),q['Q'].copy(),q['L'].copy(),[],[]
def clone(state):
 out=copy.copy(state)
 for key,v in vars(state).items():
  if key=='link':
   v.flags.writeable=False
  elif isinstance(v,(np.ndarray,set)):
   setattr(out,key,v.copy())
  elif not isinstance(v,(int,np.integer)):
   raise TypeError(key)
 return out

from seal2327 import edges,seal
adj=edges(r.near)
def run(tag,n):
 c=m.outer.c=ct.CDLL(str(Path(__file__).resolve().parent/(tag+'.so')));c.create.restype=ct.c_void_p
 c.make178.restype=ct.c_double;c.export178.restype=c.setMask.restype=c.export1409.restype=None
 if tag=='wave':c.sample1588.restype=None
 s,B,Q,L,rows,events=begin(tag)
 import csv
 root=Path.cwd()
 output=Path(dest).resolve();output.mkdir(exist_ok=False)
 hotfile=open(output/'hot.csv','x',buffering=1)
 hotwriter=csv.writer(hotfile)
 hotwriter.writerow('k id alpha ux uy uz rho T P group mass_kg energy_J'.split())
 checks=open(output/'shared.csv','x',buffering=1)
 checks.write('k,count,max_gap_dx\n')
 logvac=open(output/f'void_{tag}_{s.k}.csv','x',buffering=1)
 vac=csv.writer(logvac);vac.writerow(['k','ns','empty','m3','ids...'])
 fout=output/f'history_{tag}.csv'
 energy=open(output/f'energy_{tag}.csv','x',buffering=1)
 writer=csv.writer(energy)
 writer.writerow('k upper_N lower_N work_end_J heat_end_J heat_solid_J boundary_J fracture_J work_gas_on_solid_J'.split())
 table=open(fout,'x',buffering=1)
 history=csv.writer(table);history.writerow('k ns passes correction_m bonds top bottom fe pd wall cell still moving vmax dm dx dy dz dE work_J correction_J impulse_Ns ix iy iz alpha ux uy uz rho T P vol Tmin Tmax rms_mass'.split())
 print('start',tag,s.k,np.linalg.norm(Q[Q[:,0]>0,1:4]/Q[Q[:,0]>0,:1],axis=1).max(),flush=True)
 with tempfile.TemporaryDirectory() as dr:
  os.chdir(dr)
  try:
   for j in range(len(rows),n):
    old=r.base(s)[:7208,:6].copy();x=s.pos().copy()
    guess=L
    for it in range(8):
     t=clone(s);contact=t.advance(guess)
     d=t.pos()-x;w=np.c_[d/dt,t.temps()]
     C=r.base(t);change=np.zeros_like(old)
     br=r.breaks(t)
     tau=(br>=s.k).astype(float)
     residual_geometry=c.make178(*map(r.ptr,(r.near,tau,s.y,d,old,change)),ct.c_double(D))
     assert residual_geometry<1e-12
     C[:7208,:6]=B[:7208,:6]+change
     count,peak=seal(C,adj,br,s.k)
     if count:checks.write(f'{t.k},{count},{peak}\n')
     mask=np.where(r.near==7208,0,1+(br>=t.k)).astype(np.int32);c.setMask(r.ptr(mask))
     g=m.outer.Gas(32,39338,merge=.2);Y=np.zeros_like(Q)
     try:
      g.init(B,[.5,0,0]);c.export178(g.s,r.ptr(Y),0)
      np.testing.assert_allclose(Y[:,5],Q[:,5],rtol=0,atol=1e-11)
      c.export178(g.s,r.ptr(Q),1)
      F,y,z=g.solve(C,w,dt)
      c.export178(g.s,r.ptr(Y),0)
      flux=np.zeros(5);c.export1409(r.ptr(flux))
      diag=np.zeros(16)
      if tag=='wave':c.sample1588(r.ptr(diag))
     finally:g.finish()
     # Explicit partitioned step. The predicted coordinates define the swept geometry.
     # Re-evaluate the original solid kick using this step's gas impulse and heat.
     correct=clone(s)
     contact=correct.advance(F)
     if not np.array_equal(correct.broken,t.broken):
      for edge,side in np.argwhere(correct.broken!=t.broken):
       i,jj=r.b.i[edge],r.b.j[edge]
       a=(i,jj)[side]
       dist=np.linalg.norm(s.y[i]-s.y[jj]);length=r.b.L[edge]
       pred=(dist-length-r.b.alpha*t.T[a]*length)/length-r.b.crit
       updated=(dist-length-r.b.alpha*correct.T[a]*length)/length-r.b.crit
       print('event',s.k,it,edge,side,a,pred,updated,t.T[a],correct.T[a],t.broken[edge,side],correct.broken[edge,side],flush=True)
      # Retry this interval from the same starting state. Only refresh the heat rate.
      guess=L.copy();guess[:,3]=F[:,3]
      if it==7:raise RuntimeError('Bond ends disagree')
      continue
     assert correct.pairs==t.pairs and np.array_equal(correct.broken,t.broken)
     gap=correct.pos()-t.pos()
     err=np.max(abs(gap))
     diff=F[:,:3]-L[:,:3]
     free=np.ones(len(F),bool)
     free[7208:].reshape(2,r.b.fe.n)[:,r.b.fe.end]=False
     imp=np.vstack([(correct.vel-t.vel)*r.b.mass,((correct.V-t.V)*r.b.sign*r.b.fe.mass[None,:,None]).reshape(-1,3)])
     impulseErr=np.max(abs((imp-dt*diff)[free]))
     # Mechanical work for the actual predicted displacement vs the corrected kick.
     work=(F[:,:3]*d).sum()
     wd=(F[:,:3]*gap).sum()
     correct.U=t.U;correct.y=t.y
     t=correct
     L=F
     break
    delta=(Y[:,:5]-Q[:,:5]).sum(0)*D**3
    residual=delta-flux+np.r_[0,L[:,:3].sum(0)*dt,(L[:,:3]*d).sum()+L[:,3].sum()*dt]
    space=y[:,0]>0
    assert (Y[:,0]>=0).all() and np.isfinite(Y).all()
    wet=space&(Y[:,0]>0)
    empty=space&~wet
    assert not np.any(Y[empty,:5]) and not np.any(y[empty,1:7])
    if empty.any():
     vac.writerow([t.k,t.k*.0625,empty.sum(),y[empty,0].sum()*D**3,*np.flatnonzero(empty)])
    assert wet.any() and np.all(np.isfinite(y[wet]))
    speeds=np.linalg.norm(y[:,1:4],axis=1)
    hot=np.argmax(speeds)
    hi=np.argmax(y[:,5])
    hotwriter.writerow([t.k,hi,*y[hi],Y[hi,0]*D**3,Y[hi,4]*D**3])
    assert wet[hot] and y[wet,5].min()>0
    iz,iy,ix=np.unravel_index(hot,(56,24,32))
    events.extend((t.k-1,i) for i in sorted(t.pairs-s.pairs))
    rows.append([t.k,t.k*.0625,it+1,err,len(t.pairs),*contact[:2],L[7208:23273,2].sum(),L[:7208,2].sum(),*diag[5:9],np.linalg.norm(y[:,1:4],axis=1).max(),*residual,work,wd,impulseErr,ix,iy,iz,*y[hot],y[wet,5].min(),y[wet,5].max(),np.sqrt(np.dot(speeds[wet]**2,Y[wet,0])/Y[wet,0].sum())])

    assert np.isfinite(rows[-1]).all()
    writer.writerow(end_energy(s,t,F,flux,work))
    history.writerow(rows[-1])
    s,B,Q,L=t,C,Y,F
    if s.k in (8661, 14081, 19200, 25681, 26511, 27120, 30400, 38400, 41600):
     checkpoint(output,f'state_{s.k}.npz',tag,s,B,Q,L)
  finally:
   logvac.close()
   table.close()
   energy.close()
   os.chdir(root)
 checkpoint(output,'final.npz',tag,s,B,Q,L)

if __name__=='__main__':
 tag=sys.argv[1];steps=int(sys.argv[2]);dest=sys.argv[3]
 assert tag in ('wave','cell')
 resume=sys.argv[4] if len(sys.argv)>4 else None
 start=1 if resume is None else int(np.load(resume)['k'])
 assert 0<steps<=48000-start
 run(tag,steps)
