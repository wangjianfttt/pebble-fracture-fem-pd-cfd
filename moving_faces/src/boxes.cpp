// Orthographic projections of axis-aligned material boxes. Distances in micrometres.
// R has rows along right, up and towards the camera. The visible face is the nearest
// intersection of the ray with the union. The optional cut is normal to local z.
#include <algorithm>
#include <cmath>
#include <vector>
#include <array>
using namespace std;
extern "C" void render106(int n, const double *B, const double *R,
                         double span, double cut, int W, int H,
                         double *depth, int *owner, int *face) {
 double dx=span/W;
 for(int l=0;l<W*H;l++){depth[l]=-1e5;owner[l]=-1;face[l]=-1;}
 for(int k=0;k<n;k++){
  double lo[3],hi[3],p[2]={0.,0.},w[2]={0.,0.};
  for (int a=0;a<3;a++){lo[a]=B[6*k+a];hi[a]=B[6*k+a+3];}
  if (lo[2]>=cut)continue;
  hi[2]=min(cut,hi[2]);
  for(int j=0;j<2;j++)for(int a=0;a<3;a++){
    p[j]+=R[j*3+a]*(hi[a]+lo[a])/2;
    w[j]+=abs(R[j*3+a])*(hi[a]-lo[a])/2;
  }
  int x0=max(0,int(floor((p[0]-w[0])/dx+W/2.))),x1=min(W,int(ceil((p[0]+w[0])/dx+W/2.)));
  int y0=max(0,int(floor((p[1]-w[1])/dx+H/2.))),y1=min(H,int(ceil((p[1]+w[1])/dx+H/2.)));
  for(int j=y0;j<y1;j++)for(int i=x0;i<x1;i++){
    double u=(i+.5-W/2.)*dx,v=(j+.5-H/2.)*dx;
    double tmin=-1e6,tmax=1e6;int ia=-1;
    for(int a=0;a<3;a++){
     double off=u*R[a]+v*R[3+a],c=R[6+a];
     if(abs(c)<1.e-10){
      if(off<lo[a]||off>hi[a]){tmin=1.e7;break;}
     }else{
      double a0=(lo[a]-off)/c,a1=(hi[a]-off)/c;
      if(a1<a0)swap(a0,a1);
      if(a1<tmax){tmax=a1;ia=a;}
      tmin=max(tmin,a0);
     }
    }
    int id=j*W+i;
    if(tmax>tmin && tmax>depth[id]){
      depth[id]=tmax;owner[id]=k;face[id]=(ia==2&&hi[2]==cut)?3:ia;
    }
  }
 }
}
// Geometric ambient shading along the visible surface. Coplanar facets have
// no mutual shadow. No position, material identifier or section value changes.
extern "C" void shade106(int W,int H,double dx,const double *R,const int *owner,const double *depth,const int *face,const double *col,int type,unsigned char *out){
 const double pi=acos(-1);
 struct Sample{int x,y;double u,v,dist;};
 vector<Sample> offsets;
 for(int radius: {2,5,10,20,38})for(int j=0;j<13;j++){
  double theta=2*pi*j/13.+radius;
  int x=round(radius*cos(theta)/dx),y=round(radius*sin(theta)/dx);
  offsets.push_back({x,y,x*dx,y*dx,sqrt(x*x+y*y)*dx});
 }
 for(int j=0;j<H;j++)for(int i=0;i<W;i++){
   int l=i+W*j,k=owner[l],a=face[l];
   if(k<0)continue;
   double z=depth[l];int b=a==3?2:a;
   double sgn=R[6+b]>0?1:-1;
   double nx=R[b]*sgn,ny=R[3+b]*sgn,nz=R[6+b]*sgn;
   double light=max(0.,-.45*nx+.68*ny+.59*nz);
   double occ=0,edge=0,gap=0;
   for(auto v:offsets){
    int x=i+v.x,y=j+v.y;
    if(x<0||x>=W||y<0||y>=H)continue;
    int other=y*W+x;
    if(owner[other]<0)continue;
    double dz=depth[other]-z;
    double dot=nx*v.u+ny*v.v+nz*dz;
    if(dot>0)occ+=dot/sqrt(dz*dz+v.dist*v.dist)*exp(-abs(dz)/40);
   }
   occ/=offsets.size();
   for(int dl:{-W,-1,1,W}){
    int h=l+dl;
    if(h<0||h>=W*H)continue;
    if(owner[h]!=k){gap+=.25;if(face[h]!=a||abs(depth[h]-z)>3*dx)edge+=.25;}
   }
   double albedo=(.65+.40*light)*(.98+.00038*z)*exp(-2.15*occ);
   if(a==3)albedo=1.;
   double spec=a==3?0:.042*light*light;
   for(int t=0;t<3;t++){
    double c=col[3*k+t];
    if(a!=3 && type==1){
     double base[3]={.69,.76,.8};
     c=base[t];
    }
    double val=clamp(c*albedo+spec,0.,1.);
    double border=(type==1&&a==3)? .48*gap : .17*gap;
    val=val*(1-border)+border;
    val*=1.-.375*edge;
    out[4*l+t]=(unsigned char)round(val*255);
   }
   out[4*l+3]=255;
 }
}
