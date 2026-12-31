"""Prescribed wave histories. No load is fed back to the reference motion."""
from pathlib import Path
import csv, numpy as np
D=Path(__file__).resolve().parent
def put(name,rows):
    with (D/name).open('w',newline='') as g:
        f=csv.DictWriter(g,fieldnames=list(rows[0]));f.writeheader();f.writerows(rows)
def replay(a,s):
    assert len(s)==18 and (np.diff(s)>0).all()
    assert a.shape==(5601,10)
    totals=[];changes=[];traces=[]
    for N in (100,200,400,800,1600,3200):
        t,X,V,R,I,J,W,C,i,j=a[::3200//N].T
        assert np.allclose(np.diff(t),1/N) and t[-1]==1.75
        assert np.all((j>i)==(np.searchsorted(s,t)%2==1))
        mid=(t[:-1]+t[1:])/2
        h=np.diff(t); single=np.diff(I+J); exact=np.diff(J)
        events=np.diff(np.searchsorted(s,t));ix=events>0
        # Exact overlap of each interval of shared loading with each time step.
        overlap=sum(np.maximum(np.minimum(t[1:],r)-np.maximum(t[:-1],l),0) for l,r in zip(s[::2],s[1::2]))
        b={'start':.5*(j[:-1]>i[:-1]),'middle':.5*(np.searchsorted(s,mid)%2),'duration':.5*overlap/h}
        # Repeat on the straight segment joining the same two wave states.
        q=(j-i)
        qc=q[1:]*q[:-1]<0
        tau=np.where(qc,np.maximum(q[:-1],q[1:])/np.maximum(abs(np.diff(q)),1e-100),(q[:-1]>0).astype(float))
        b['chord_middle']=.5*((q[:-1]+q[1:])>0)
        b['chord_duration']=.5*tau
        assert np.all((tau>=0)&(tau<=1))
        assert (qc<=ix).all()
        assert np.allclose(np.diff(X),np.diff(i)+b['chord_duration']*np.diff(q),rtol=0,atol=5e-15)
        jt={k:v*single for k,v in b.items()}
        # Independent split-and-sum check using all changes inside the step.
        for m in range(len(h)):
            cuts=[t[m],*s[(s>t[m])&(s<t[m+1])],t[m+1]]
            part=sum((y-x) for x,y in zip(cuts,cuts[1:]) if sum(s<(x+y)/2)%2)
            assert abs(part-overlap[m])<2e-14
            assert b['middle'][m]==.5*any(l<mid[m]<r for l,r in zip(s[::2],s[1::2]))
        assert abs(overlap.sum()-sum(s[1::2]-s[::2]))<1e-13
        assert min(abs(mid[:,None]-s).ravel())>1e-10
        row=dict(N=N,steps=len(h),resolved=int(qc.sum()),changed=int(ix.sum()),events=int(events.sum()),Jref=J[-1],Tref=overlap.sum())
        cur={}
        for k,v in jt.items():
            cur[k]=np.r_[0,np.cumsum(v)]
            row[k+'_pct']=100*np.linalg.norm(cur[k]-J)/np.linalg.norm(J)
            row[k+'_L1_switch']=abs(v[ix]-exact[ix]).sum()
            row[k+'_J']=cur[k][-1]
            row[k+'_T']=2*(h*b[k]).sum()
            assert np.max(abs((1-b[k])*single+v-single))<2e-16
            assert np.max(abs((v-exact)[~ix]))<1e-12
        totals.append(row)
        for m in np.where(ix)[0]:
            changes.append(dict(N=N,left=t[m],right=t[m+1],events=events[m],fraction=2*b['duration'][m],total=single[m],ref=exact[m],**{k:v[m] for k,v in jt.items()}))
        if N==100:
            for m,tt in enumerate(t):
                traces.append(dict(time=tt,Jref=J[m],**{k:v[m] for k,v in cur.items()}))
    return totals,changes,traces
if __name__=='__main__':
    a=np.load(D.parents[1]/'rod/ref0.npy')
    for name,rows in zip(('comparison','crossings','trace'),replay(a,np.loadtxt(D/'switch0.txt'))):
        with open(name+'.csv','x',newline='') as out:
            w=csv.DictWriter(out,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
