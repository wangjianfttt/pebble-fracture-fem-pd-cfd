from pathlib import Path
import numpy as np, csv
from rod import run,assess,old
from sys import argv
settings=[(100,80),(200,80),(400,80),(800,80),(1600,80)]+[(3200,l) for l in (20,40,80,160,320,640)]
if len(argv)>1:settings=[(3200,640),(100,80)]
rows=[]; cases=[]; stats=[]; sample={}; work_steps=[]
for N,L in settings:
 for name in ('mid_duration','mid_instant'):
    count=[]
    a,it=run(N,L,0,name,count)
    if name=='mid_instant':
        stats.append(dict(N=N,elements=L,steps=len(count),min_abs_mid_gap=min(min(abs(x[1]),abs(x[2])) for x in count),nunique=sum(x[3]==1 for x in count)))
        for k,q1,qh,num,*state in count:
            if num!=1: cases.append(dict(N=N,elements=L,step=k,t=k/N,q_one=q1,q_half=qh,admissible=num,**dict(zip(['i','j','vi','vj','s','free','D','b'],state))))
    if a is None:
        print('branch',cases[-1]);continue
    if name=='mid_instant':
        change=np.flatnonzero(np.diff(a[:-1,10]))+1
        sample[N,L]=tuple(map(int,change))
        diff=a[:,8]-a[:,9]
        assert np.all((a[:-1,10]==1)==(diff[:-1]+diff[1:]>=0))
        assert min(abs(diff[:-1]+diff[1:]))>1e-13
    h=1/N
    assert np.max(abs(np.diff(a[:,4]+a[:,5])/h+a[:-1,11]))<3e-11
    assert np.max(abs(np.diff(a[:,5])/h+a[:-1,11]*(1-a[:-1,10])))<2e-11
    pw=1+.15*np.diff(a[:,1])/h
    for k in range(1,4):
        lag=k*N//2;pw[lag:]+=.30*np.diff(a[:,1])[:-lag]/h
    assert np.max(abs(a[:-1,11]-pw))<3e-11
    row=assess(a,N,L,0,name,it)
    # Check based on the output histories, without using the work in column 13.
    ref=np.load(old/'ref0.npy')[::3200//N]; err=a[:,:10]-ref
    for col,k in [(3,'R'),(5,'J'),(7,'C')]:
        assert abs(row[k]-(sum(err[:,col]**2)/sum(ref[:,col]**2))**.5)<1e-13
    last=int(.75*N)+1
    row['C_early']=np.linalg.norm(err[:last,7])/np.linalg.norm(ref[:last,7])
    row['C_early_share']=np.linalg.norm(err[:last,7])**2/np.linalg.norm(err[:,7])**2
    row['terminal_rel_error']=abs(a[-1,5]/ref[-1,5]-1)
    assert np.max(abs(ref[N:,3]-2*ref[:last,7]))<1.e-10
    w=a[:-1,10]
    if name=='mid_duration':
        q=a[:,9]-a[:,8]
        assert np.max(abs((1-w)*np.diff(q)-np.diff(np.maximum(q,0))*.5))<1.e-13
    work=(np.diff(a[:,4])*np.diff(a[:,8])+np.diff(a[:,5])*np.diff(a[:,9]))/h
    if name=='mid_instant':
        q=a[:,9]-a[:,8]; change=np.where(q[1:]*q[:-1]<0.)[0]
        for n in change:
            pi=a[n,11]; assert pi>0
            tau=-q[n]/(q[n+1]-q[n])
            assert tau!=0.5
            dc=.5*abs(q[n+1]-q[n])
            expected=pi*dc*(-tau if tau<.5 else 1-tau)
            value=a[n,13]
            assert abs(value-expected)<1.e-15 and np.sign(value)==np.sign(expected)
            work_steps.append(dict(N=N,L=L,step=n,crossing=tau,pressure=pi,dslope=dc,predicted=expected,observed=value))
    ew=sum(abs(work+pw*np.diff(a[:,1])))/sum(abs(pw*np.diff(a[:,1])))
    assert abs(ew-row['work_error'])<1.e-11
    row['gap0_min']=min(abs(a[:-1,8]-a[:-1,9]))
    row.update(T=2*h*sum(1-a[:-1,10]),avg=-2*a[-1,5]/(2*h*sum(1-a[:-1,10])))
    rows.append(row)
    print(N,L,name,'CJR%',*[round(row[m]*100,7) for m in 'CJR'],'T',round(row['T'],8),'crossings',row['switches'])
def save(fn,rr,header):
 with open(fn,'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=header);w.writeheader();w.writerows(rr)
if len(argv)==1:
 print('Switch indices for completed middle samples',sample)
 assert sample[3200,320]==sample[3200,640]
 save('work_steps.csv',work_steps,list(work_steps[0]))
 save('errors.csv',rows,list(rows[0]))
 save('ambiguity.csv',cases,list(cases[0]))
 save('steps.csv',stats,list(stats[0]))
