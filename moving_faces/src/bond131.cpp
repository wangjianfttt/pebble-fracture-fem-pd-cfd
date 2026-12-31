#include <cmath>
#include <algorithm>
// Intact elastic state with 3K=5G. Weights include the material point volumes.
extern "C" double internal(int count,int *i,int *j,double *L,double *w,double *C,double *x,double *T,double alpha,double *f){
 double peak=0;
 for(int l=0;l<count;l++){
  int a=i[l],b=j[l];
  double dx=x[3*b]-x[3*a],dy=x[3*b+1]-x[3*a+1],dz=x[3*b+2]-x[3*a+2];
  double d=sqrt(dx*dx+dy*dy+dz*dz);
  double ext=d-L[l];
  peak=std::max(peak,ext/L[l]-alpha*std::min(T[a],T[b]));
  double r=(w[l]*ext-L[l]*alpha*(C[a]*T[a]+C[b]*T[b]))/d;
  f[3*a]+=r*dx;f[3*a+1]+=r*dy;f[3*a+2]+=r*dz;
  f[3*b]-=r*dx;f[3*b+1]-=r*dy;f[3*b+2]-=r*dz;
 }
 return peak;
}
