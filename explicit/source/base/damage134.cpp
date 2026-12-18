#include <algorithm>
#include <cmath>
extern "C" double advance134(int count,int *i,int *j,double *L,double *w,double *C,double *x,double *T,double alpha,double *f,int*broken,int step,double crit,int*event,int*size,double*loss){
 double peak=0;int m=0;
 for(int l=0;l<count;l++){
  if(broken[2*l] && broken[2*l+1])continue;
  int a=i[l],b=j[l];
  double dx=x[3*b]-x[3*a],dy=x[3*b+1]-x[3*a+1],dz=x[3*b+2]-x[3*a+2];
  double d=sqrt(dx*dx+dy*dy+dz*dz),ext=d-L[l];
  int A=2*l,B=A+1;
  double ea=ext-alpha*T[a]*L[l],eb=ext-alpha*T[b]*L[l];
  if(!broken[A]){peak=std::max(peak,ea/L[l]);if(ea>crit*L[l]){broken[A]=step;event[m++]=A;*loss+=.5*C[a]*ea*ea;}}
  if(!broken[B]){peak=std::max(peak,eb/L[l]);if(eb>crit*L[l]){broken[B]=step;event[m++]=B;*loss+=.5*C[b]*eb*eb;}}
  double r=(broken[A]||broken[B])? ((broken[A]?0:C[a]*ea)+(broken[B]?0:C[b]*eb))/d:(w[l]*ext-L[l]*alpha*(C[a]*T[a]+C[b]*T[b]))/d;
  f[3*a]+=r*dx;f[3*a+1]+=r*dy;f[3*a+2]+=r*dz;
  f[3*b]-=r*dx;f[3*b+1]-=r*dy;f[3*b+2]-=r*dz;
 }
 *size=m;return peak;
}
