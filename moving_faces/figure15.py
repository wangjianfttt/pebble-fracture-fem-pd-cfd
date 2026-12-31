"""Plot the mass histories, fragment intersections and cross sections (Figure 15)."""
from pathlib import Path
import numpy as np, os, subprocess, sys, tempfile, ctypes as ct
import matplotlib as mpl
mpl.use("Agg")
from matplotlib import pyplot as plt, colors as mc, patheffects as pe
from matplotlib.patches import FancyArrowPatch
from scipy.ndimage import distance_transform_edt
from check import history, labels, table, collapsed, root, n
data=root.parent/'data'
here=root/'separation'
mpl.rcParams.update({'font.family':'serif','font.serif':['Times New Roman','STIXGeneral','DejaVu Serif'],'font.size':8.5,'mathtext.fontset':'stix','pdf.fonttype':42,'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,'axes.linewidth':.8,'axes.labelsize':9,'axes.labelweight':'bold','legend.frameon':False})
blue='#184e70';red='#b54c30';ink='#192c38'
rgba=lambda c:np.array(mc.to_rgb(c))
temp=tempfile.TemporaryDirectory()
libfile=Path(temp.name)/'boxes.so'
subprocess.run([os.environ.get('CXX','clang++' if sys.platform=='darwin' else 'g++'),'-std=c++17','-O3','-fPIC','-shared',str(root/'src/boxes.cpp'),'-o',str(libfile)],check=True)
def lab(ax,x,y,t,col=ink,fs=9.3,ha='center',**kw):
 return ax.text(x,y,t,ha=ha,va='center',color=col,fontsize=fs,**kw)
def arrow(ax,xy,uv,col=ink,w=1.05,size=8.4,both=False,**kw):
 a=FancyArrowPatch(xy,uv,arrowstyle='<|-|>' if both else '-|>',shrinkA=0,shrinkB=0,mutation_scale=size,lw=w,color=col,**kw);ax.add_patch(a);return a
def figtext(f,x,y,label,c=ink,s=10.0,ha='left',weight='bold'):
 f.text(x,y,label,fontsize=s,ha=ha,va='center',color=c,weight=weight)
def tag(a,letter,x=-.19,y=1.055):
 a.text(x,y,'('+letter+')',transform=a.transAxes,weight='bold',ha='left',va='center',fontsize=9.6)
lib=ct.CDLL(str(libfile));I=ct.c_int;D=ct.c_double;P0=ct.c_void_p
lib.render106.argtypes=[I,P0,P0,D,D,I,I,P0,P0,P0];lib.render106.restype=None
lib.shade106.argtypes=[I,I,D,P0,P0,P0,P0,P0,I,P0];lib.shade106.restype=None
def ptr(*xs):
 assert all(x.flags.c_contiguous for x in xs)
 return [P0(x.ctypes.data) for x in xs]
def rot(az,el):
 az,el=np.deg2rad([az,el])
 right=[np.cos(az),np.sin(az),0]
 up=[-np.sin(az)*np.cos(el),np.cos(az)*np.cos(el),np.sin(el)]
 return np.array([right,up,np.cross(right,up)],float)
def draw(B,colors,R,span=650,cut=1.e5,W=1080,H=None,typ=0):
 H=H or W
 c=np.ascontiguousarray(colors,dtype=np.float64)[:,:3].copy()
 B=np.ascontiguousarray(B,dtype=np.float64)
 assert B.shape==(len(c),6) and np.all(B[:,:3]<B[:,3:])
 np.testing.assert_allclose(R@R.T,np.eye(3),atol=1e-12)
 depth=np.empty((H,W));owner=np.empty((H,W),np.int32);face=np.empty_like(owner)
 lib.render106(len(B),*ptr(B,R),span,cut,W,H,*ptr(depth,owner,face))
 assert (owner[[0,-1]]<0).all() and (owner[:,[0,-1]]<0).all()
 arr=np.zeros((H,W,4),np.uint8)
 lib.shade106(W,H,span/W,*ptr(R,owner,depth,face,c),typ,*ptr(arr))
 return arr,owner,face
fm=['#225879','#d99643','#3b8e81','#a53932','#c6ced1']
def pal(r):return np.array([rgba(s) for s in fm])[np.minimum(r,4)]
def triad(ax,R,xy,length,names='xyz'):
 for q,name in zip(R.T,names):
  if name=="-" or np.linalg.norm(q[:2])<.28:continue
  arrow(ax,xy,np.array(xy)+q[:2]*length,ink,.77,6.5,zorder=4,clip_on=False)
  lab(ax,*(np.array(xy)+q[:2]*(length+19)),'$'+name+'$',fs=8.3,clip_on=False)
def bar(ax,x,y,length=100):
 ax.plot([x,x+length],[y,y],color=ink,lw=1.5,clip_on=False)
 lab(ax,x+.5*length,y+29,str(length)+r' $\mu$m',fs=8.25)
def view(ax,arr,span):
 w=span/2;h=w*arr.shape[0]/arr.shape[1]
 ax.imshow(arr,extent=(-w,w,-h,h),origin='lower',interpolation='lanczos')
 ax.set(xlim=(-w,w),ylim=(-h,h),aspect='equal');ax.axis('off')
fig=plt.figure(figsize=(162/25.4,209/25.4))
u=fig.add_axes([.082,.749,.451,.216])
w=fig.add_axes([.652,.749,.307,.216])
tag(u,'a',-.151,1.085);tag(w,'b',-.221,1.085)
test={};fdata=[]
for m,ls in [(1311,(0,(3.5,1.93))),(10488,'-')]:
 for md,col in [('MS',red),('MD',blue)]:
  case=history(f'disk24_{m}_cell_{md}')
  test[m,md]=case
  k,M=case['k'],case['M']
  u.step(np.arange(len(M))/16000,M*100/n,where='post',color=col,ls=ls,lw=1.2,label=md+', '+format(m,','))
  u.plot(k/16000,100*M[k]/n,marker='o',ms=3.75,mfc='white',mec=col,mew=1.06,zorder=5)
  if m==10488:u.axvline(k/16000,ls=':',lw=.84,c=col,zorder=-1)
u.set(xlim=(1.408,1.951),xticks=np.arange(15,20)/10,ylim=(0,104),yticks=range(0,101,20),xlabel=r'Time ($\mu$s)',ylabel='Largest piece (% of mass)')
u.legend(loc='upper right',fontsize=7.75,handlelength=1.75,handletextpad=.40,borderaxespad=.2,labelspacing=.17)
A,B=[test[10488,md] for md in ['MS','MD']]
Z=table(A,B,48000);m=Z[:8,:8]
assert np.array_equal(collapsed(Z,8),np.loadtxt(here/'final_10488.csv',delimiter=','))
rank=Z.argmax(axis=1)[:8]
assert np.array_equal(np.sort(rank),np.arange(8))
w.imshow(m,origin='upper',interpolation='nearest',cmap=mc.LinearSegmentedColormap.from_list('overlap',['#f0f4f5','#a3c5d3','#174a65']),vmin=0,vmax=250)
w.set_xticks(range(8),range(1,9));w.set_yticks(range(8),range(1,9))
w.set(xlabel=r'MD rank at 3 $\mu$s',ylabel='MS rank')
for j in np.arange(.5,7,1.):
 w.axvline(j,c='white',lw=1);w.axhline(j,c='white',lw=1)
for i,j in zip(*np.nonzero(m)):lab(w,j,i,f'{m[i,j]:,}','white' if m[i,j]>180 else ink,8.0,weight='bold' if m[i,j]>180 else 'normal')
w.tick_params(length=0)
X=np.load(data/'F1_geometry.npz')['B'][:4224]
R=rot(14,27)
images=[case['box'] for case in (A,B)]
span=max(630,2.07*max(np.maximum(np.maximum(x[:,:3]*q,x[:,3:]*q).sum(axis=1),0).max() for x in images+[X] for q in [*R[:2],*-R[:2]]))
for column,(md,t) in enumerate(zip(['MS','MD'],[A,B])):
 center=.306+.447*column
 figtext(fig,center,.657,md,red if md=='MS' else blue,10.3,'center')
 for row,(h,k) in enumerate(zip([.542,.335,.118],[A['k'],B['k'],48000])):
  r,sizes=labels(t['stop'],k)
  box=images[column] if row==2 else X
  ax=fig.add_axes([center-.164,h-.124,.328,.248]);idx=column+2*row
  figtext(fig,center-.17,h+.083,'('+'cdefgh'[idx]+')',ink,9.6)
  if row<2:
   colors=pal(np.where(r<2,r,4));key=np.arange(2)
  else:
   key=(rank if column else np.arange(8))[[0,1,5,7]]
   show=np.full(len(r),4)
   for j,p in enumerate(key):show[r==p]=j
   colors=pal(show)
  arr,owners,face=draw(box,colors,R,span=span,cut=12.5,W=1300)
  view(ax,arr,span)
  for j,p in enumerate(key):
   mask=(owners>=0)&(r[owners]==p)
   dd=distance_transform_edt(mask[::3,::3])
   print(md,k,p+1,sizes[p],int(dd.max()))
   if dd.max()>=8:
    ry,cx=np.unravel_index(dd.argmax(),dd.shape)
    ax.text(cx/dd.shape[1],ry/dd.shape[0],str(p+1),c='white' if j!=1 else '#261806',transform=ax.transAxes,fontsize=9.0,weight='bold',va='center',ha='center',path_effects=[pe.withStroke(linewidth=1.1,foreground=fm[j])])
  if row==2 and column:bar(ax,.35*span,-.455*span)
  if row==2 and not column:triad(ax,R,(-.469*span,-.412*span),.086*span,"xy-")
  fdata.append(r+1)
  if not column:
   txt=(r'$%.4f\,\mu\mathrm{s}$'%(k/16000)) if row<2 else r'$3.00\,\mu\mathrm{s}$'
   fig.text(.057,h,txt,ha='center',va='center',rotation=90,fontsize=10.1,color=ink)
assert np.array_equal(np.array(fdata).T,np.loadtxt(here/'figure15_ranks.csv',delimiter=',',skiprows=1))
fig.savefig('Figure15.pdf',dpi=530)
print('Created Figure15.pdf')
