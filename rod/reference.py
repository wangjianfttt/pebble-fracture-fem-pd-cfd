import numpy as np
from scipy.integrate import solve_ivp
from bisect import bisect_right
def exact(fixed,tol):
 segments=[];starts=[];switches=[]
 def val(t):
  j=bisect_right(starts,t)-1
  fn,w=segments[j]
  return fn(t),w
 y=np.array([.002,0.,0.,0.,0.,0.,0.,0.])
 w=1.
 for m in range(4):
  lo=m*.5;hi=min(lo+.5,1.75)
  cuts=sorted(set([lo,hi]+[t+.5*k for t in switches for k in range(1,4) if lo<t+.5*k<hi]))
  for left,right in zip(cuts,cuts[1:]):
   past=[segments[bisect_right(starts,(left+right)/2-.5*k)-1] for k in range(1,m+1)]
   def ode(t,Y):
    i,j,vi,vj,u=Y[:5];vel=w*vi+(1-w)*vj
    p=1+.15*vel
    for k,(fn,r) in enumerate(past,1):
     q=fn(t-.5*k)
     p+=.30*(r*q[2]+(1-r)*q[3])
    c=32*max(u-i,0);spring=18*(j-i)
    return [vi,vj,10*(spring+c-w*p),10*(-spring-(1-w)*p),-c/2,-w*p,-(1-w)*p,-p*vel]
   def turn(t,Y):return Y[0]-Y[1]
   turn.terminal=True
   while left<right-1.e-13:
    turn.direction=-1 if w==1 else 1
    sol=solve_ivp(ode,(left,right),y,method='DOP853',events=None if fixed else turn,rtol=tol,atol=tol*.01,dense_output=True,max_step=.002)
    assert sol.success and sol.t[-1]>left,(left, right,sol.message,w,y,switches[-5:])
    starts.append(left);segments.append((sol.sol,w))
    left=sol.t[-1];y=sol.y[:,-1]
    if sol.status==1:
     y=y.copy();y[:2]=y[:2].mean();switches.append(left);w=1.5-w
 ts=np.arange(5601)/3200
 def contact(t):
  if t<0:return 0
  a,_=val(t);return 32*max(a[4]-a[0],0)
 a=[]
 for t in ts:
  Y,b=val(t)
  a.append([t,b*Y[0]+(1-b)*Y[1],b*Y[2]+(1-b)*Y[3],2*contact(t-1),*Y[5:8],contact(t),*Y[:2]])
 return np.array(a),switches
if __name__=='__main__':
 for fixed in [0,1]:
  a,r=exact(fixed,1e-10);b,s=exact(fixed,1e-12)
  print(fixed,len(r),len(s),np.max(abs(b-a),axis=0),s)
  np.save(f'ref{fixed}',b);np.savetxt(f'switch{fixed}.txt',s)
