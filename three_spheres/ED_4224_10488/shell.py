import numpy as np
def skin(G,y,h,b,axis):
 if not hasattr(G,'trim'):
  # Integrate the initial sphere over each occupied column by midpoint sampling.
  u,v=(axis+1)%3,(axis+2)%3
  boundary=np.abs(y[:,axis])+1.0*h>np.sqrt(np.maximum((250e-6)**2-y[:,u]**2-y[:,v]**2,0))
  ids=np.flatnonzero(boundary)
  a=(np.arange(64)+.5)/64-.5
  r=(y[ids,u,None]+h*a)**2
  t=(y[ids,v,None]+h*a)**2
  z=np.sqrt(np.maximum((250e-6)**2-r[:,:,None]-t[:,None,:],0)).mean((1,2))
  trim=(z-abs(y[ids,axis]))/h-.5
  trim=np.clip(trim,-.92,.92)
  G.trim=ids,axis+3*(y[ids,axis]>0),np.sign(y[ids,axis])*trim*h/G.dx
 i,j,k=G.trim;b[i,j]+=k
 assert (b[:len(y),3:6]>b[:len(y),:3]).all()
