import numpy as np
import fe
from scipy.spatial import cKDTree
from scipy.ndimage import binary_propagation
faces=np.sort(np.concatenate([np.delete(fe.t,j,axis=1) for j in range(4)]),axis=1)
faces,num=np.unique(faces,axis=0,return_counts=True)
faces=faces[num==1]
faces=faces[fe.x[faces,2].min(axis=1)<.37e-3]
dot=lambda a,b:np.sum(a*b,axis=-1)
def contact(y,T,z,u,w,h,force,Q,stiff,dy,dz):
 # Projection onto moving triangles, including the edges. Coordinates local to each neighbour.
 sel=np.where((y[:,2]>.25e-3-h)&(np.sum(y[:,:2]**2,axis=1)<(.29e-3)**2))[0]
 F=np.zeros_like(z);q=np.zeros(len(z))
 if not len(sel):return F,q,0.
 xyz=z[faces]
 idx=cKDTree(xyz.mean(axis=1)).query(y[sel],k=8)[1]
 a,b,c=np.moveaxis(xyz[idx],2,0)
 r=y[sel,None,:]-a
 e=b-a;f=c-a
 aa=dot(e,e);bb=dot(f,f);ab=dot(e,f);ra=dot(r,e);rb=dot(r,f)
 den=aa*bb-ab*ab
 s=(ra*bb-rb*ab)/den;l=(rb*aa-ra*ab)/den
 choices=[np.stack((1-s-l,s,l),axis=-1)]
 for j,(org,vec) in enumerate([(a,e),(b,c-b),(c,-f)]):
  t=np.clip(dot(y[sel,None,:]-org,vec)/dot(vec,vec),0,1)
  choices.append(np.roll(np.stack((1-t,t,t*0),axis=-1),j,axis=2))
 W=np.stack(choices,axis=2)
 r=r[:,:,None,:]-W[:,:,:,1,None]*e[:,:,None,:]-W[:,:,:,2,None]*f[:,:,None,:]
 d=dot(r,r);d[:,:,0][choices[0].min(axis=-1)<0]=1
 k=d.reshape(len(sel),-1).argmin(axis=1)
 I=np.arange(len(sel)),k//4,k%4
 R=r[I];D=np.linalg.norm(R,axis=1);pen=h/2-D
 # Freeze the closest triangle coordinates and normal at the midpoint.
 A0=W[I];J0=faces[idx[I[:2]]]
 delta=dot(dy[sel]-(A0[:,:,None]*dz[J0]).sum(axis=1),R)/np.maximum(D,1e-15)
 p0=pen+.5*delta;p1=pen-.5*delta
 ok=np.maximum(p0,p1)>0
 P=sel[ok];J=faces[idx[I[:2]][ok]];A=W[I][ok]
 nrm=R[ok]/np.maximum(D[ok,None],1e-15)
 a0=np.maximum(p0[ok],0);a1=np.maximum(p1[ok],0)
 fn=stiff*.5*(a0+a1)
 cross=(p0[ok]*p1[ok]<0)
 fn[cross]*=(a0[cross]+a1[cross])/abs(delta[ok][cross])
 fp=nrm*fn[:,None]
 heat=1e-5*np.sqrt(fn/.1)*(dot(A,u[J])-T[P])
 force[P]+=fp;Q[P]+=heat
 np.add.at(F,J,-A[:,:,None]*fp[:,None,:]);np.add.at(q,J,-A*heat[:,None])
 return F,q,pen.max(initial=0)