#include <algorithm>
#include <vector>
using namespace std;
constexpr int NP22=2;
struct Weight178{int id;double a;};
static vector<Weight178> H178[6*NP22];
struct Line178 {double x,y;int i,j,r;};
// For each material face integrate the derivative of the maximum over
// the portions of the interval with unchanged neighbouring bonds.
extern "C" double make178(int*near,double*until,double*coord,double*delta,double*base,double*out,double dx){
 double err=0;
 for(int a=0;a<NP22;a++)for(int l=0;l<6;l++){
  int d=l%3,sg=l>=3?1:-1,ix=6*a+l,side=6*a+2*d+(sg>0);
  auto& row=H178[ix];row.clear();
  auto add=[&](int id,double val){
   for(auto& e:row)if(e.id==id){e.a+=val;return;}
   row.push_back({id,val});
  };
  int b=near[side];double end=b<NP22?until[side]:0;
  if(end<1)add(a,1-end);
  if(end>0){
   vector<double> knots{0.,end};
   for(int node:{a,b})for(int h=0;h<6;h++)if(h/2!=d){
    double t=until[6*node+h];if(t>0&&t<end)knots.push_back(t);
   }
   sort(knots.begin(),knots.end());
   for(int k=1;k<int(knots.size());k++){
    double start=knots[k-1],stop=knots[k];if(stop<=start)continue;
    vector<Line178> lines{{sg*(base[ix]-.5*(base[ix]+base[6*b+(l+3)%6])),sg*(delta[3*a+d]/dx-.5*(delta[3*a+d]+delta[3*b+d])/dx),-1,-1,0}};
    for(int u:{a,b})for(int h=0;h<6;h++)if(h/2!=d&&until[u*6+h]>start){
     int v=near[u*6+h];if(v>=NP22)continue;
     for(int r:{1,-1})lines.push_back({.5*r*(coord[3*u+d]-coord[3*v+d])/dx,.5*r*(delta[3*u+d]-delta[3*v+d])/dx,u,v,r});
    }
    if(lines.size()==1)lines.push_back({0.,0.,-2,-2,0});
    for(int m=0;m<int(lines.size());m++){
     auto p=lines[m];double lo=start,hi=stop;
     for(int j=0;j<int(lines.size())&&hi>lo;j++){
      auto z=lines[j];
      if(p.y==z.y){if(z.x>p.x||(z.x==p.x&&j<m))hi=lo;}
      else if(p.y>z.y)lo=max(lo,(z.x-p.x)/(p.y-z.y));
      else hi=min(hi,(z.x-p.x)/(p.y-z.y));
     }
     if(hi<=lo)continue;
     double f=hi-lo;
     if(p.i==-1)add(a,f);
     else {add(a,.5*f);add(b,.5*f);
      if(p.r){add(p.i,.5*sg*p.r*f);add(p.j,-.5*sg*p.r*f);}
     }
    }
   }
  }
  double sum=0;out[ix]=0;
  for(auto z:row){sum+=z.a;out[ix]+=z.a*delta[3*z.id+d]/dx;}
  err=max(err,abs(sum-1));
 }
 return err;
}
extern "C" void back178(double*P,double*F){
 for(int k=0;k<6*NP22;k++)for(auto z:H178[k])F[3*z.id+k%3]+=z.a*P[k];
}


extern "C" void flow(double u,double v,double a,double b,int fixed,double* y){
 int near[12];fill_n(near,12,2);
 double until[12]={}, x[6]={u,0,0,v,0,0},d[6]={a,0,0,b,0,0},base[12]={},out[12]={},pres[12]={},F[6]={};
 if(!fixed){near[1]=1;near[6]=0;until[1]=until[6]=1;}
 base[3]=u;base[6]=v;
 make178(near,until,x,d,base,out,1.);
 pres[3]=1;back178(pres,F);
 y[0]=out[3];y[1]=F[0];y[2]=F[3];
}
