"""Measure one complete three-pebble history at its native time step."""
from pathlib import Path
import hashlib,json,math,sys
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
def read(path):return pd.read_csv(path,float_precision='round_trip')
def connectivity(pairs,n,loss,end):
 # Add edges in reverse order and mark an initial pair when its components meet.
 label=list(range(n));group=[[i] for i in label];touch=[set() for _ in label]
 for e,(i,j) in enumerate(pairs):
  touch[i].add(e);touch[j].add(e)
 large=np.ones(end+1,int);restored=np.zeros(len(loss),int)
 for e in np.argsort(loss)[::-1]:
  i,j=pairs[e];a,b=label[i],label[j]
  if a==b:continue
  if len(group[a])<len(group[b]):a,b=b,a
  for v in group[b]:label[v]=a
  group[a].extend(group[b]);group[b].clear()
  k=loss[e];large[k-1]=max(large[k-1],len(group[a]))
  edges=touch[a]&touch[b]
  assert e in edges
  restored[list(edges)]=k;touch[a]^=touch[b];touch[b].clear()
 assert len(set(label))==1 and (restored>=loss).all()
 return restored,np.maximum.accumulate(large[::-1])[::-1]
def measure(kind,law,folders):
 root=Path(__file__).resolve().parent
 case=json.loads((root/'cases.json').read_text())[kind]
 paths=case['source']
 folder=folders[-1]
 cfgdata=(root/paths['inputs.json']).read_bytes();cfg=json.loads(cfgdata)
 def history(name):
  parts=[]
  for d in folders:
   a=read(d/f'{name}_{law}.csv')
   if parts:
    assert a.k.iloc[0]>parts[-1].k.iloc[0]
    overlap=parts[-1][parts[-1].k>=a.k.iloc[0]]
    if len(overlap):
     pd.testing.assert_frame_equal(overlap.reset_index(drop=True),a.iloc[:len(overlap)].reset_index(drop=True),check_exact=True)
     parts[-1]=parts[-1].iloc[:-len(overlap)]
   parts.append(a)
  return pd.concat(parts,ignore_index=True)
 dt=cfg['dt_ps']/1000;end=round(3000/dt);idx=lambda ns:round(ns/dt)
 assert end*dt==3000 and cfg['exchange_ps']==cfg['dt_ps']
 q=np.load(root/paths['solid.npz']);fe=np.load(root/paths['fem.npz']);n=cfg['points'];assert n==case['points']
 pairs=cKDTree(q['x']).query_pairs(cfg['horizon_m'],output_type='ndarray')
 sig=hashlib.sha256()
 for a in (q['x'],*pairs.T,fe['x'],fe['t']):sig.update(np.ascontiguousarray(a).tobytes())
 sig.update(cfgdata)
 with np.load(folder/'final.npz') as state:
  assert state['k']==end and state['mesh_id']==sig.hexdigest() and state['law']==law
  z=state['broken'];assert z.shape==(len(pairs),2) and z.min()>=0 and z.max()<end
  assert state['Q'].shape==(np.prod(cfg.get('gas_shape',[32,24,56])),7)
 h=history('history');e=history('energy')
 for d in [h,e]:
  assert np.isfinite(d.to_numpy()).all()
  np.testing.assert_array_equal(d.k,np.arange(2,end+1))
 np.testing.assert_array_equal(h.ns,h.k*dt)
 np.testing.assert_array_equal(h.work_J,e.work_gas_on_solid_J)
 failed=np.where(z>0,z+1,end+1)
 np.testing.assert_array_equal(h.bonds,np.searchsorted(np.sort(failed.min(1)),h.k,side='right'))
 loss=failed.max(1);last,largest=connectivity(pairs,n,loss,end)
 force=np.r_[0,(h.top+h.bottom).to_numpy()/2]
 peak=int(force.argmax());low=peak+np.flatnonzero(force[peak:]<.1*force[peak])[0]
 drop=np.argmax(-np.diff(largest))+1
 sel=last<=idx(2600);count=int(sel.sum());assert count>0
 med=lambda arr:np.partition(arr[sel],(count-1)//2)[(count-1)//2]
 first,apart=med(loss),med(last)
 for k in {peak,low,first,apart,idx(1200),idx(1500),idx(1900),idx(2600),drop-1,drop,end}:
  live=loss>k;a,b=pairs[live].T
  lab=connected_components(coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n)),directed=False)[1]
  assert largest[k]==np.bincount(lab).max()
  np.testing.assert_array_equal(lab[pairs[:,0]]!=lab[pairs[:,1]],last<=k)
 fixed=e[e.k>idx(1900)];assert (fixed.work_end_J==0).all()
 w=math.fsum(fixed.work_gas_on_solid_J)*1e6;heat=math.fsum(fixed.heat_solid_J)*1e6
 d=dict(kind=kind,law=law,dt_ps=dt*1000,dx_um=1000/cfg.get('gas_shape',[32])[0],pairs=count,peak_N=force[peak],peak_ns=peak*dt,direct_ns=first*dt,last_ns=apart*dt,median_delay_ns=np.median((last[sel]-loss[sel])*dt),unloading_uNs=math.fsum(force[idx(1200):idx(1900)])*dt*.001,tenth_ns=low*dt,largest_at_tenth=largest[low]/n,largest_2600=largest[idx(2600)]/n,drop_ns=drop*dt,lost=largest[drop-1]-largest[drop],largest_end=largest[end]/n,work_to_solids_uJ=w,heat_to_solids_uJ=heat,net_to_solids_uJ=w+heat,mass_abs_kg=h.dm.abs().sum(),momentum_abs_Ns=np.linalg.norm(h[['dx','dy','dz']],axis=1).sum(),energy_abs_J=h.dE.abs().sum())
 for c in ['vmax','Tmin','Tmax','rms_mass']:
  p=h[c].idxmin() if c=='Tmin' else h[c].idxmax()
  d[c]=h.loc[p,c];d[c+'_ns']=h.loc[p,'ns']

 return d
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('case',choices=['base','fine','grid','time'])
 p.add_argument('law',choices=['cell','wave'])
 p.add_argument('folders',nargs='+',type=Path)
 args=p.parse_args()
 d=measure(args.case,args.law,args.folders)
 print(pd.DataFrame([d]).to_csv(index=False),end='')
