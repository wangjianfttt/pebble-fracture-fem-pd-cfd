"""Independent local check: solve two linear equations by elimination for each end face."""
import decimal,csv
from decimal import Decimal as F
decimal.getcontext().prec=50
def read(name):
 with open(name) as f:return list(csv.DictReader(f))
res=[]
for row in read('ambiguity.csv'):
    n=int(row['N']); h=1/F(n)
    i,j,vi,vj,s,f,D,b=[F(row[k]) for k in ('i','j','vi','vj','s','free','D','b')]
    q=j-i
    assert s>0 and D<0
    def try_weight(w):
        out=[]
        for active in [True,False]:
            def residual(x,y):
                # End contact stays active, checked below. Replace the secant exactly.
                C=16*(2*s+f-x)/(1-16*D)
                bond=18*q+9*(y-x)
                face=(q+x+y)/2 if active else x
                pressure=2*b+F('.15')/h*(face-max(F(0),q)/2)
                return (x-h*vi-5*h*h*(bond+C-w*pressure),y-h*vj-5*h*h*(-bond-(1-w)*pressure))
            l,r=residual(0,0)
            a,c=residual(1,0);u,v=residual(0,1)
            a-=l;c-=r;u-=l;v-=r
            det=a*v-c*u
            x,y=(u*r-v*l)/det,(c*l-a*r)/det
            if (q+y-x>0)!=active:continue
            assert max(map(abs,residual(x,y)))<F('1e-42')
            C=16*(2*s+f-x)/(1-16*D)
            assert s+f+D*C-x>0
            out.append((q+(y-x)/2,q+y-x))
        assert len(out)==1
        return out[0]
    x1=try_weight(F(1))[0];xh=try_weight(F('.5'))[0]
    assert x1>0 and xh<0
    delta=max(abs(x1-F(row['q_one'])),abs(xh-F(row['q_half'])))
    assert delta<F('1e-15')
    def diff(w):
        right=try_weight(w)[1]
        share=F(int(q>0)) if (q>0)==(right>0) else max(q,right)/abs(q-right)
        return w-(1-share/2)
    left=F('.5');right=F(1)
    for _ in range(114):
        m=(left+right)/2
        if diff(m)>0:right=m
        else:left=m
    assert abs(diff(m))<F('1e-28')
    print(n,row['elements'],float(x1),float(xh),'max gap change', float(delta), 'local duration w',float(m))
    if n==100:
        with open('local_map.csv','w',newline='') as g:
            wtr=csv.writer(g);wtr.writerow(['w','qm','duration','middle'])
            for k in range(501):
                w=F('0.5')+F(k)/1000; qm=try_weight(w)[0]
                wtr.writerow([float(w),float(qm),float(w-diff(w)),1 if qm<=0 else .5])
    res.append([n,row['elements'],row['t'],x1,xh,delta,m])
with open('branch_independent.csv','w',newline='') as g:
    csv.writer(g).writerows([['N','L','time','q1','qhalf','absolute_change','w_at_same_state']]+res)
d={(int(v['N']),int(v['elements']),v['method']):v for v in read('errors.csv')}
print(' N L ratios J/C/R and point impulse at the end')
for (n,l,k),x in d.items():
    if k=='mid_instant':
        y=d[n,l,'mid_duration']
        print(n,l,*(round(float(x[u])/float(y[u]),4) for u in ['J','C','R']),x['Jj'],y['Jj'])
print('min gap at start for MD',min(float(x['gap0_min']) for x in d.values() if x['method']=='mid_duration'))
