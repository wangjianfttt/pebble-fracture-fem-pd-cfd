"""Reconstruct the reported comparisons from saved data without running a solver."""
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components,minimum_spanning_tree
from wave_replay import reference
if not __debug__: raise RuntimeError('Run without -O.')
root=Path(__file__).resolve().parent
def csv(f):return pd.read_csv(root/f,float_precision='round_trip')
def close(x,y):np.testing.assert_allclose(x,y,rtol=1.e-9,atol=1.e-12,equal_nan=True)
def one(d,**kw):
    for key,val in kw.items():d=d[d[key]==val]
    assert len(d)==1,kw
    return d.iloc[0]
with np.load(root/'histories/initial.npz') as data:
    a,b=data['pairs'].astype(int).T
    n=len(data['x_m'])
assert n==4224 and len(a)==412968
def labels(stop,k):
 ok=stop>k
 z=connected_components(csr_matrix((np.ones(ok.sum()),(a[ok],b[ok])),shape=(n,n)),directed=False)[1]
 s=np.bincount(z);order=np.argsort(-s,kind='stable')
 return order.argsort()[z],s[order]
def largest(stop):
 # Add edges backwards in time, retaining a maximum spanning tree of failure steps.
 tree=minimum_spanning_tree(csr_matrix((48002-stop,(a,b)),shape=(n,n))).tocoo()
 assert tree.nnz==n-1
 par=np.arange(n);size=np.ones(n,int);y=np.ones(48001,int)
 def find(h):
  while h!=par[h]:h=par[h]
  return h
 for ix in np.argsort(tree.data):
  i,j=find(tree.row[ix]),find(tree.col[ix])
  if size[i]<size[j]:i,j=j,i
  par[j]=i;size[i]+=size[j];u=48001-int(tree.data[ix])
  y[u]=max(y[u],size[i])
 return np.maximum.accumulate(y[::-1])[::-1]
def history(case):
    with np.load(root/'histories'/(case+'.npz')) as z:
        br=z['end_step'].astype(int)
        stop=br.max(1)
        M=largest(stop)
        F=(abs(z['top_N'])+abs(z['bottom_N']))/2
        assert len(F)==47999 and M[1]==n and (np.diff(M)<=0).all()
        k=np.argmax(-np.diff(M))+1 if M[-1]<n else None
        return dict(k=k,M=M,F=F,stop=stop,first=br.min(),box=z['boxes_um'])
def table(u,v,k):
    p,cp=labels(u['stop'],k)
    q,cq=labels(v['stop'],k)
    z=np.bincount(p*len(cq)+q,minlength=len(cp)*len(cq)).reshape(len(cp),len(cq))
    assert np.array_equal(cp,z.sum(1)) and np.array_equal(cq,z.sum(0))
    return z
def collapsed(z,s):
    out=np.zeros((s+1,s+1),int)
    i,j=np.nonzero(z)
    np.add.at(out,(i.clip(max=s),j.clip(max=s)),z[i,j])
    return out
def wave():
    for file,rows in zip(('comparison','crossings','trace'),reference()):
        d=csv('wave/'+file+'.csv')
        close(d.values,pd.DataFrame(rows)[d.columns].values)
    w=csv('wave/wave_steps.csv')
    frac=w.fraction
    ps=2*w.ref*w.N/frac
    pi=(w.total-2*w.ref)*w.N/(1-frac)
    close(ps/pi,w.ratio)
    close(frac*(1-frac)*(pi-ps)/2/w.N,w.duration-w.ref)
    assert len(w)==106 and (abs(w.duration-w.ref)<abs(w.middle-w.ref)).all()
    z=abs(w.chord_duration-w.ref)-abs(w.chord_middle-w.ref)
    assert ((z<0).sum(),(z>0).sum())==(103,1)
    d=csv('wave/errors.csv')
    p=d[d.method=='mid_instant'].merge(d[d.method=='mid_duration'],on=['N','elements'])
    assert len(d)==17 and len(p)==6 and (p.J_y<p.J_x).all() and (p.C_y<p.C_x).all() and (p.R_y<p.R_x).sum()==2
    q=csv('wave/branch_independent.csv')
    assert len(q)==5 and (q.q1>0).all() and (q.qhalf<0).all()
    print('Rod: 106 crossing steps, 6 pairs, 5 load conflicts. Finest impulse errors (%)',p.J_x.iloc[-1]*100,p.J_y.iloc[-1]*100)
def run():
    for line in (root/'SHA256.txt').read_text().splitlines():
        sig,f=line.split('  ',1)
        assert hashlib.sha256((root/f).read_bytes()).hexdigest()==sig,f
    wave()
    d=csv('contact/comparison.csv')
    close(d.Hertz,0.008*(d.s/.05)**1.5)
    for m in [1,2,4]:
        p=csv(f'contact/patch{m}.csv')
        close(d[d.pitch==25/m].force,p.F_N)
        close(d[d.pitch==25/m].old_force,csv(f'contact/n10488_m{m}.csv').F_N)
    for path,count,key in [('point/local_detail.csv',14,'MDchange'),('disk24/local12.csv',3,'first_stable')]:
        d=csv(path)
        assert len(d)==count and (d.MS6>=.5).all() and (d.MD6==0.).all() and (d[key]<=5).all()
        folder=path.split('/')[0]
        passes=csv(folder+'/update_passes.csv')
        weights=csv(folder+'/update_weights.csv')
        assert len(passes)==count*12
        for r in d.itertuples():
            law=getattr(r,'law','cell')
            def select(t):return t[(t.elements==r.mesh)&(t.event_step==r.k)&(t.gas==law)]
            p,w=select(passes),select(weights)
            assert len(p)==12
            for ms in [1,0]:
                vals=p[p.ms==ms].sort_values('pass').weight_gap.to_numpy()
                assert len(vals)==6
                for j,gap in enumerate(vals,1):
                    part=w[(w.ms==ms)&(w.iteration==j)]
                    close(abs(part.used-part.returned).max(),gap)
                close(vals[[1,5]],[getattr(r,'MS2' if ms else 'MD2'),getattr(r,'MS6' if ms else 'MD6')])
    cases=json.loads((root/'cases.json').read_text())
    large={}
    for name,cfg in cases.items():
        for v in cfg['files'].values():assert (root.parent/v).is_file(),v
        model,m,law,r=name.split('_')
        m=int(m)
        t=history(name)
        M,k,F=t['M'],t['k'],t['F']
        with np.load(root/'histories'/(name+'.npz')) as z:
            if r=='MS':
                q=one(csv('point/same_motion.csv'),mesh=m,contact=model[:-2],gas=law)
                f=slice(t['first']-2,None)
                close([np.abs(z['gas_J']).sum()*1.e9,np.abs(z['gas_J']-z['signedJ']).sum()*1.e9,z['changedN'][f].sum()/z['absN'][f].sum(),z['flipN'][f].sum()/z['absN'][f].sum(),z['passes'].sum()],
                      [q.sum_abs_gas_nJ,q.sum_abs_fixed_nJ,q.post_sampling_share,q.post_flip_share,q.gas_updates])
        k10=np.flatnonzero((np.arange(2,48001)>19200)&(F<.1*F.max()))
        Fmax=F.max()
        J=F[19199:30399].sum()/16000
        if model=='disk14':
            row=one(csv('disk14/comparison.csv'),mesh=m,law='disk')
            close([Fmax,J,t['first']/16,100*M[-1]/n],[row.F_peak_N,row.impulse_uNs,row.first_end_ns,row.M_end_pct])
            assert k is None
            continue
        t10=(k10[0]+1.5)/16
        lab,s=labels(t['stop'],48000)
        assert s[0]==M[-1]
        if model=='point14':
            row=one(csv('point/paired.csv'),elements=m,method=r,law=law)
            energy=csv(f'point/{r}_{m}_{law}_energy.csv')
            close([Fmax,J,k/16,t10,s[0]/n],[row.peak_N,row.unloading_uNs,row.drop_ns,row.tenth_ns,row.largest_end])
        else:
            row=one(csv('disk24/table9.csv'),mesh=m,scheme=r)
            energy=csv(f'disk24/{r}_{m}_energy.csv')
            large[m,r]=t
            before,l0=labels(t['stop'],k-1)
            after,l1=labels(t['stop'],k)
            edge=(after[a]<2)&(after[b]<2)&(after[a]!=after[b])
            assert np.all(before[after<2]==0) and np.count_nonzero(edge&(t['stop']>=k))==1
            close([Fmax,J,t['first']/16,t10,k/16,100*s[0]/n,100*s[1]/n,l0[0],l1[0],l1[1]],
                  [row.peak_N,row.unloading_uNs,row.first_ns,row.tenth_ns,row.largest_drop_ns,row.final_1_pct,row.final_2_pct,row.parent_count,row.child_1,row.child_2])
        close(abs(energy.diff_total).sum()*1000,row.S_nJ)
    for m in [1311,10488]:
        u,v=[large[m,r] for r in ('MS','MD')]
        d=one(csv('separation/history.csv'),mesh=m)
        close(100*np.linalg.norm(u['F']-v['F'])/np.linalg.norm(u['F']),d.force_rel_pct)
        z=table(u,v,48000)
        close(collapsed(z,8),np.loadtxt(root/f'separation/final_{m}.csv',delimiter=','))
        for row in csv('separation/same_time.csv').query('mesh==@m').itertuples():
            close(collapsed(table(u,v,row.k),2).ravel(),list(row)[-9:])
        if m==10488:
            rank=z[:8].argmax(1)
            assert sorted(rank)==list(range(8)) and sum(rank==np.arange(8))==1
            count=z[np.arange(8),rank].sum()
            assert count==1873 and z[:8].sum()==1966
            for r,t in zip(['MS','MD'],[u,v]):
                for k in [u['k'],v['k'],48000]:
                    assert np.array_equal(labels(t['stop'],k)[0]+1,csv('separation/figure15_ranks.csv')[f'{r}_{k}'])
            print('Fine mesh, final matched points among eight largest MS pieces:',count,'of',z[:8].sum())
    print('Checks passed for',len(cases),'histories, contact data, 17 selected updates and fragment identities.')
if __name__=='__main__':run()
