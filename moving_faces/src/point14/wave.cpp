#include <vector>
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
using namespace std;
constexpr double cv=3115.8,R=2077.2,p0=997056,mu=3.2e-5,kap=.24;
struct V{
 double a[3];
 double &operator[](int k){return a[k];}
 V operator+(V b)const{return {a[0]+b[0],a[1]+b[1],a[2]+b[2]};}
 V operator-(V b)const{return {a[0]-b[0],a[1]-b[1],a[2]-b[2]};}
 V operator*(double c)const{return {a[0]*c,a[1]*c,a[2]*c};}
};
double dot(V a,V b){return a[0]*b[0]+a[1]*b[1]+a[2]*b[2];}
double mag(V a){return sqrt(dot(a,a));}
struct State{
 double m;V j;double e;
 State operator+(State q)const{return {m+q.m,j+q.j,e+q.e};}
 State operator-(State q)const{return {m-q.m,j-q.j,e-q.e};}
 State operator*(double c)const{return {m*c,j*c,e*c};}
};
struct Prim{double rho;V u;double p,T,c;};
Prim get(State q,double v){
 if(q.m<=0||v<=0)return {};
 V u=q.j*(1/q.m);double T=(q.e/q.m-.5*dot(u,u))/cv;
 return {q.m/v,u,q.m/v*R*T,T,sqrt(max(0.,(5./3)*R*T))};
}
State cons(Prim p){return {p.rho,p.u*p.rho,p.rho*(cv*p.T+.5*dot(p.u,p.u))};}
struct Box{V l,h;int id;};
static int maskID[NP22*6];
extern "C" void setMask(int*m){copy(m,m+NP22*6,maskID);}
struct Patch{int c,id;V n;double area;int side=-1,box=-1;double loc=0,dist=.5,chord=0,blocked=0;};
struct Cell{double v,a[6];int owner;V first;double vbar;};
struct Geo{
 vector<Cell> g;vector<Patch>w;
};
struct Wall{V u;double T;};
struct Flow{int i,j,d;double a;};
struct Link{int id,i;V f;};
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

// Local choice at the midpoint of the linear motion. Identical candidates and
// priority as in make178. Motion and pressure are still evaluated over the step.
struct Pick {
 int id[4],co[4],n,code;
 double margin;
 void add(int i,int w){
   for(int t=0;t<n;++t)if(id[t]==i){co[t]+=w;return;}
   id[n]=i;co[n++]=w;
 }
 int get(int i)const{for(int t=0;t<n;t++)if(id[t]==i)return co[t];return 0;}
 bool same(const Pick& z)const{
   for(int i=0;i<n;++i)if(co[i]!=z.get(id[i]))return false;
   for(int i=0;i<z.n;++i)if(z.co[i]!=get(z.id[i]))return false;
   return true;
 }
};
constexpr int Nfaces=6*NP22;
static Pick chosen[Nfaces];
static double forceP[Nfaces],diffMS[Nfaces],workMS[Nfaces];
static int piecesP[Nfaces];
static int* near0;static double *tau0,*coord0,*base0,spacing;
static int forceFace=-1,forceCode=-1;
extern "C" void fixpick(int ix,int code){forceFace=ix;forceCode=code;}
static Pick evalmid(int ix,const double* delta,bool fixed){
 int a=ix/6,l=ix%6,d=l%3,sg=l>=3?1:-1,side=6*a+2*d+(sg>0),b=near0[side];
 Pick p={};p.margin=1;
 if(b==NP22||tau0[side]==0){p.add(a,2);return p;}
 double dx=spacing;
 double best=sg*(base0[ix]-.5*(base0[ix]+base0[6*b+(l+3)%6]))+
    .5*(sg*(delta[3*a+d]/dx-.5*(delta[3*a+d]+delta[3*b+d])/dx));
 double next=-1.e30;
 int win=0,u0=-1,v0=-1,r0=0,code=0;
 bool lock=fixed&&ix==forceFace;
 auto consider=[&](double x,int u,int v,int r){
   ++code;
   if((lock&&forceCode==code)||(!lock&&x>best)){
     next=best;best=x;win=code;u0=u;v0=v;r0=r;
   }else if(x>next)next=x;
 };
 for(int u:{a,b})for(int h=0;h<6;h++)if(h/2!=d&&tau0[u*6+h]>0){
   int v=near0[u*6+h];if(v>=NP22)continue;
   double z=.5*(coord0[3*u+d]-coord0[3*v+d])/dx+.5*(.5*(delta[3*u+d]-delta[3*v+d])/dx);
   consider(z,u,v,1);consider(-z,u,v,-1);
 }
 if(!code)consider(0.,-2,-2,0);
 p.margin=(best-next)*dx;p.code=win;
 if(!win)p.add(a,2);
 else{p.add(a,1);p.add(b,1);if(r0){p.add(u0,sg*r0);p.add(v0,-sg*r0);}}
 return p;
}
extern "C" double selectMS(int*near,double*until,double*coord,double*delta,double*base,double dx,int use){
 near0=near;tau0=until;coord0=coord;base0=base;spacing=dx;
 double err=0.;
 for(int ix=0;ix<Nfaces;ix++){
   auto& row=H178[ix];Pick p=evalmid(ix,delta,true);chosen[ix]=p;
   forceP[ix]=0;piecesP[ix]=0;
   double diff=0,work=0,sum=0;
   for(auto t:row){
      diff+=abs(t.a-.5*p.get(t.id));
      work-=t.a*delta[3*t.id+ix%3];
   }
   for(int i=0;i<p.n;i++){
      double w=.5*p.co[i];sum+=w;work+=w*delta[3*p.id[i]+ix%3];
      bool found=false;
      for(auto z:row)if(z.id==p.id[i])found=true;
      if(!found)diff+=abs(w);
   }
   workMS[ix]=work;diffMS[ix]=diff;
   err=max(err,abs(sum-1.));
   if(use){
      row.clear();
      for(int i=0;i<p.n;i++)if(p.co[i])row.push_back({p.id[i],.5*p.co[i]});
   }
 }
 return err;
}
extern "C" void compareMS(double*correct,double*stats,double*details) {
 fill(stats,stats+16,0.);stats[10]=1.;stats[11]=1.;
 for(int j=0;j<Nfaces;j++){
   if(!piecesP[j])continue;
   const Pick& p=chosen[j];Pick q=evalmid(j,correct,false);
   double f=forceP[j];
   stats[0]++;stats[1]+=piecesP[j];stats[2]+=abs(f);
   if(diffMS[j]>1e-12){stats[3]++;stats[4]+=abs(f);stats[5]+=abs(f)*diffMS[j];}
   stats[6]+=abs(f*workMS[j]);stats[7]+=f*workMS[j];
   stats[10]=min(stats[10],p.margin);stats[11]=min(stats[11],q.margin);
   if(p.margin==0)stats[12]++;
   if(q.margin==0)stats[13]++;
   if(p.code!=q.code)stats[14]++;
   if(!p.same(q)){
     int i=stats[8];stats[8]++;stats[9]+=abs(f);
     if(i<64){
       double* r=details+6*i;
       r[0]=j;r[1]=p.code;r[2]=q.code;r[3]=p.margin;r[4]=q.margin;r[5]=f;
     }
   }
 }
}

static double area1390[2][NP22*6],press1390[2][NP22*6];
extern "C" void sample1390(double* x){
 for(int j=0;j<2;j++) for(int k=0;k<NP22*6;k++){
 x[(2*j)*NP22*6+k]=area1390[j][k];x[(2*j+1)*NP22*6+k]=press1390[j][k];}
}
// Exclude only fluid boxes belonging to the independently advanced cavity.
struct Cut1403{double t; V lo,hi;};
static vector<double> splits1403;
static vector<int> selected1403;
static vector<Cut1403> pieces1403;
static int invalid1403=0;
extern "C" void split1403(int n,int* ids,int nt,double* ts,int m,double* boxes){
 selected1403.assign(ids,ids+n);
 splits1403.assign(ts,ts+nt);
 pieces1403.clear();invalid1403=0;
 for(int k=0;k<m;k++){
  auto p=boxes+7*k;
  pieces1403.push_back({p[0],{p[1],p[2],p[3]},{p[4],p[5],p[6]}});
 }
}
extern "C" int failures1403(){return invalid1403;}
bool inside1403(V lo,V hi,double t){
 bool found=false;
 V h=hi-lo;
 double v=h[0]*h[1]*h[2],overlap=0;
 for(auto &b:pieces1403){
  if(abs(b.t-t)>2e-13)continue;
  found=true; double dv=1;
  for(int d=0;d<3;d++)dv*=max(0.,min(hi[d],b.hi[d])-max(lo[d],b.lo[d]));
  overlap+=dv;
 }
 double err=2e-13*(h[0]*h[1]+h[0]*h[2]+h[1]*h[2]);
 if(!found||min(overlap,abs(v-overlap))>err)invalid1403++;
 return overlap>v*.5;
}

static double net1409[5];
extern "C" void export1409(double* x){copy(net1409,net1409+5,x);}
static double audit1588[16];
extern "C" void sample1588(double* a){copy(audit1588,audit1588+16,a);}
struct Solver{
 vector<Link> link;
 vector<double> groupVol,pending;
 vector<V> correction;
 int probe=-1;

 bool contact=getenv("RUS")==nullptr;

 int nx,ny,nz,N,D[3],nsolid;double dx;
 Geo old,cur;vector<State> q;vector<vector<int>> bins;
 vector<int> parent;vector<Flow> flows;
 Solver(int x,int y,int z,double h,int ns):nx(x),ny(y),nz(z),N(x*y*z),D{1,x,x*y},nsolid(ns),dx(h),q(N),bins(N),parent(N){}
 vector<Box> prev;
 void geom(Geo& G,Box*next,int n){
  if(prev.empty())prev.assign(next,next+n);
  vector<Box> sample(n);
  Box* b=sample.data();vector<double> times;

  G.g.resize(N);G.w.clear();
  for(auto&v:bins)v.clear();
  for(int k=0;k<n;k++){
   auto l=next[k].l,h=next[k].h;
   for(int d=0;d<3;d++){l[d]=min(l[d],prev[k].l[d]);h[d]=max(h[d],prev[k].h[d]);}
   for(int z=max(0,int(floor(l[2])));z<min(nz,int(ceil(h[2])));z++)
    for(int y=max(0,int(floor(l[1])));y<min(ny,int(ceil(h[1])));y++)
     for(int x=max(0,int(floor(l[0])));x<min(nx,int(ceil(h[0])));x++)bins[x+nx*y+nx*ny*z].push_back(k);
  }
  vector<Box>A,B;
  for(int i=0;i<N;i++){
   auto &g=G.g[i];g={};g.owner=-1;
   if(bins[i].empty()){g.v=1;g.vbar=1;g.first=V{i%nx+.5,i/nx%ny+.5,i/(nx*ny)+.5};for(auto&v:g.a)v=1;continue;}
   V lo={double(i%nx),double(i/nx%ny),double(i/(nx*ny))};V hi=lo+V{1,1,1};
   times.clear();times.push_back(0.);times.push_back(1.);
   auto event=[&](double x,double y){
    if((x<0&&y>0)||(x>0&&y<0))times.push_back(x/(x-y));
   };
   for(int d=0;d<3;d++)for(int m:bins[i]){
    for(int k=0;k<2;k++){
     double x=k?prev[m].h[d]:prev[m].l[d],y=k?next[m].h[d]:next[m].l[d];
     if(min(x,y)>=hi[d]||max(x,y)<=lo[d])continue;
     event(x-lo[d],y-lo[d]);event(x-hi[d],y-hi[d]);
     for(int j:bins[i])if(j<m){
      event(x-prev[j].l[d],y-next[j].l[d]);event(x-prev[j].h[d],y-next[j].h[d]);
     }
    }
   }
   bool separate=find(selected1403.begin(),selected1403.end(),i)!=selected1403.end();
   if(separate)times=splits1403;
   sort(times.begin(),times.end());
   int base=G.w.size();
   for(int seg=0;seg<(int)times.size();seg++)for(int q=0;q<(seg?2:1);q++){
    double delta=seg?times[seg]-times[seg-1]:0;
    if(seg&&delta<1e-13)continue;
    double t=seg?times[seg-1]+delta*(.5+(q?1:-1)*.2886751345948129):1.;
    double weight=.5*delta;
    for(int m:bins[i]){
     b[m]=next[m];if(!seg)continue;
     b[m].l=prev[m].l+(next[m].l-prev[m].l)*t;
     b[m].h=prev[m].h+(next[m].h-prev[m].h)*t;
    }
   A.clear();A.push_back({lo,hi,-1});
   for(int m:bins[i]){
    Box s=b[m];g.owner=s.id;B.clear();
    for(auto t:A){
     bool touch=true;
     for(int d=0;d<3;d++)if(t.h[d]<=s.l[d]||t.l[d]>=s.h[d])touch=false;
     if(!touch){B.push_back(t);continue;}
     for(int d=0;d<3;d++){
      if(t.l[d]<s.l[d]){Box u=t;u.h[d]=s.l[d];B.push_back(u);t.l[d]=s.l[d];}
      if(t.h[d]>s.h[d]){Box u=t;u.l[d]=s.h[d];B.push_back(u);t.h[d]=s.h[d];}
     }
    }
    A.swap(B);if(A.empty())break;
   }
   for(auto t:A){
    if(separate&&inside1403(t.l,t.h,&G==&old?0.:(seg?times[seg-1]+delta*(.5+(q?1:-1)*.2886751345948129):1.)))continue;
    V len=t.h-t.l;if(!seg){g.v+=len[0]*len[1]*len[2];continue;}
    double dv=weight*len[0]*len[1]*len[2];
    g.vbar+=dv;g.first=g.first+(t.h+t.l)*(.5*dv);
    for(int d=0;d<3;d++){
     int l=(d+1)%3,r=(d+2)%3;
     for(int k=0;k<2;k++){
      double v=k?t.h[d]:t.l[d];
      if(v==(k?hi[d]:lo[d])){g.a[2*d+k]+=weight*len[l]*len[r];continue;}
      for(int m:bins[i]){
       auto s=b[m];if(v!=(k?s.l[d]:s.h[d]))continue;
       double l0=max(t.l[l],s.l[l]),l1=min(t.h[l],s.h[l]);
       double r0=max(t.l[r],s.l[r]),r1=min(t.h[r],s.h[r]);
       if(l1<=l0||r1<=r0)continue;
       double w=(l1-l0)*(r1-r0);
       // Assign coincident wall area only once, even at a shared FE node.
       vector<array<double,4>> parts,tmp;
       for(int e:bins[i]){
         if(e>=m)break;
         auto a=b[e];if((k?a.l[d]:a.h[d])!=v)continue;
         if(a.h[l]<=l0||a.l[l]>=l1||a.h[r]<=r0||a.l[r]>=r1)continue;
         if(parts.empty())parts.push_back({l0,l1,r0,r1});
         tmp.clear();w=0;
         for(auto u:parts){
          double L=max(a.l[l],u[0]),H=min(a.h[l],u[1]),R=max(a.l[r],u[2]),S=min(a.h[r],u[3]);
          if(L>=H||R>=S){tmp.push_back(u);continue;}
          if(u[0]<L)tmp.push_back({u[0],L,u[2],u[3]});
          if(H<u[1])tmp.push_back({H,u[1],u[2],u[3]});
          if(u[2]<R)tmp.push_back({L,H,u[2],R});
          if(S<u[3])tmp.push_back({L,H,S,u[3]});
         }
         parts.swap(tmp);for(auto u:parts)w+=(u[1]-u[0])*(u[3]-u[2]);
         if(parts.empty())break;
       }
       if(w>1e-14){V normal={};w*=weight;normal[d]=(k?1:-1)*w;
         double length=0,occ=0;
         auto chord=[&](double x,double y,double ar){
           double L=k?v-lo[d]:hi[d]-v;
           bool hit=false;
           for(int e:bins[i]){
             if(e==m)continue;
             auto a=b[e];
             if(x<a.l[l]||x>a.h[l]||y<a.l[r]||y>a.h[r])continue;
             double g=k?v-a.h[d]:a.l[d]-v;
             if(g>0&&g<L){L=g;hit=true;}
           }
           length+=ar*L;
           if(hit)occ+=ar;
         };
         if(parts.empty())chord(.5*(l0+l1),.5*(r0+r1),w);
         else for(auto u:parts)chord(.5*(u[0]+u[1]),.5*(u[2]+u[3]),weight*(u[1]-u[0])*(u[3]-u[2]));
         int ix=base;
         for(;ix<(int)G.w.size();ix++)if(G.w[ix].id==s.id&&G.w[ix].side==2*d+1-k&&G.w[ix].box==m)break;
         if(ix==(int)G.w.size())G.w.push_back({i,s.id,normal,w,2*d+1-k,m,w*v,.5,length,occ});
         else{G.w[ix].n=G.w[ix].n+normal;G.w[ix].area+=w;G.w[ix].loc+=w*v;G.w[ix].chord+=length;G.w[ix].blocked+=occ;}}
      }
     }
    }
   }
  }
  }
  prev.assign(next,next+n);
  // Coincident faces, e.g. neighbouring FE columns
  for(int i=0;i<N;i++)for(int d=0;d<3;d++){
   int j=i+D[d];if(j>=N || (d==0&&j%nx==0)||(d==1&&j/nx%ny==0))continue;
   double &p=G.g[i].a[2*d+1],&r=G.g[j].a[2*d];
   if(abs(p-r)>1e-12){
    V w={};w[d]=p-r;int c=p>r?i:j;int id=G.g[c==i?j:i].owner;
    if(id>=0)G.w.push_back({c,id,w,abs(p-r),-1,-1,abs(p-r)*(1+(d==0?i%nx:(d==1?i/nx%ny:i/nx/ny)))});
   }
   p=r=min(p,r);
  }
 }
 int root(int i){while(i!=parent[i])i=parent[i]=parent[parent[i]];return i;}
 void init(Box*b,int n,V u){
  geom(old,b,n);
  for(int i=0;i<N;i++)q[i]=cons({.8,u,p0,600,1441.})*old.g[i].v;
 }
 int step(Box*b,int n,Wall*wall,double dt,double*back,double*out,double*log,int sub,int test,double merge){
  fill(audit1588,audit1588+16,0.);
  double stat[5][2][11]={};
  vector<Box> before=prev;
  geom(cur,b,n);
  vector<double> dw(nsolid);
  auto normalSpeed=[&](const Patch&w){
    if(nsolid<=720)return dot(w.n,wall[w.id].u);
    
    if(w.side<0)return dot(w.n,wall[w.id].u);
    int d=w.side/2;
    double du=w.side%2?b[w.box].h[d]-before[w.box].h[d]:b[w.box].l[d]-before[w.box].l[d];
    return du*dx/dt*w.n.a[d];
  };
  const int probe=(nx/2-1)+nx*(ny/2-1-int(72.916666e-6/dx))+nx*ny*(nz/2-1);
  auto core=[&](int i){return abs(i%nx+.5-nx*.5)*dx<125e-6 && abs(i/nx%ny+.5-ny*.5)*dx<125e-6 && abs(i/(nx*ny)+.5-nz*.5)*dx<125e-6;};
  vector<double> recv(N),fp(N),fj(N);
  vector<V> qforce(N);
  State initial=q[probe];
  for(int i=0;i<N;i++)if(core(i))log[26]+=q[i].m*dx*dx*dx;
  link.clear();
  vector<double> v(N),v1(N),area(N),sf(N),sweep(N),norm(N);
  vector<V> ns(N),vel(N);
  for(int i=0;i<N;i++){
   parent[i]=i;v[i]=old.g[i].v;v1[i]=cur.g[i].v;
   for(int d=0;d<3;d++)ns[i][d]=cur.g[i].a[2*d+1]-cur.g[i].a[2*d];
  }
  // Assign residual surface at exactly aligned cell boundaries, track roundoff
  for(auto w:cur.w)ns[w.c]=ns[w.c]+w.n;
  for(int i=0;i<N;i++)if(mag(ns[i])>1e-11){
   log[0]=max(log[0],mag(ns[i]));int id=cur.g[i].owner;
   if(id>=0)cur.w.push_back({i,id,ns[i]*(-1.),mag(ns[i])});
  }
  flows.clear();
  for(int i=0;i<N;i++)for(int d=0;d<3;d++){
   int j=i+D[d];if(j>=N||(d==0&&j%nx==0)||(d==1&&j/nx%ny==0))continue;
   double a=cur.g[i].a[2*d+1];
   if(a>1e-12)flows.push_back({i,j,d,a});
  }
  // Shared open face only. Merge the largest available face first.
  vector<int> nb(N),left(N),right(N);
  vector<vector<int>> graph(N);
  vector<int> merged;
  bool penalty=getenv("PENALTY")!=nullptr;
  vector<double> dragweight(N);

  for(int it=0;it<16;it++){
   fill(sf.begin(),sf.end(),0.);int change=0;
   for(auto f:flows){
    int i=root(f.i),j=root(f.j);if(i==j)continue;
    if(min(v[i],v1[i])<merge&&f.a>sf[i]){sf[i]=f.a;nb[i]=j;left[i]=f.i;right[i]=f.j;}
    if(min(v[j],v1[j])<merge&&f.a>sf[j]){sf[j]=f.a;nb[j]=i;left[j]=f.j;right[j]=f.i;}
   }
   for(int i=0;i<N;i++)if(sf[i]>0&&root(i)==i&&min(v[i],v1[i])<merge){
    int j=root(nb[i]);if(j==i)continue;
    int l=left[i],r=right[i];graph[l].push_back(r);graph[r].push_back(l);
    merged.push_back(i);
    parent[i]=j;v[j]+=v[i];v1[j]+=v1[i];change++;
   }
   if(!change)break;
  }
  vector<int> active;vector<State> Q(N),dq(N);vector<Prim> P(N);
  State begin={},outside={},surface={};double scale=dx*dx*dx;
  vector<int> shell(N,8),origin;
  vector<double> de(N),fluxE(N);
  double track[9][20]={};
  auto xyz=[&](int i)->V{return {i%nx+.5-nx*.5,i/nx%ny+.5-ny*.5,i/(nx*ny)+.5-nz*.5};};
  for(int i=0;i<N;i++){
   int k=shell[i]=min(8,int(mag(xyz(i))*dx/31.25e-6));auto &r=track[k];
   r[0]+=q[i].m*scale;r[1]+=q[i].e*scale;r[2]+=old.g[i].v*scale;
   de[i]=-q[i].e;
  }
  for(int i=0;i<N;i++){
   int r=root(i);dragweight[r]+=cur.g[i].v*(1-cur.g[i].v);Q[r]=Q[r]+q[i];begin=begin+q[i];
   if(i==r&&min(v[i],v1[i])>1e-12)active.push_back(i);
  }
  vector<V> ctr(N);vector<double> bar(N);
  for(int i=0;i<N;i++){
    int j=parent[i];bar[j]+=cur.g[i].vbar;ctr[j]=ctr[j]+cur.g[i].first;
  }
  for(int i:active)if(bar[i]>0)ctr[i]=ctr[i]*(1./bar[i]);
  vector<Patch> W;W.reserve(old.w.size()+cur.w.size());
  for(auto G:{&cur})for(auto w:G->w){
   origin.push_back(w.c);
   int i=parent[w.c];w.c=i;
   if(w.side>=0&&bar[i]>0){
    int d=w.side/2;
    double dist=(w.loc/w.area-ctr[i][d])*(w.side%2?-1:1);
    double chord=w.chord/w.area;
    if(chord>0&&(dist<=1e-10||(w.blocked>0&&dist>=chord)))w.dist=chord*.5;
    else if(dist>1.e-10)w.dist=dist;
    else log[2]+=w.area;
   }else if(w.loc>0&&bar[i]>0){
    int d=w.n[0]!=0?0:(w.n[1]!=0?1:2);
    double dist=(w.loc/w.area-ctr[i][d])*(w.n[d]>0?1:-1);
    if(dist>1e-10)w.dist=dist;else log[2]+=w.area;
   }else log[2]+=w.area;
   area[i]+=w.area;vel[i]=vel[i]+wall[w.id].u*w.area;
   sweep[i]+=dot(w.n,wall[w.id].u);W.push_back(w);
  }
  fill(sf.begin(),sf.end(),0.);
  for(auto w:W){sf[w.c]+=normalSpeed(w);log[3]+=w.area;}
  for(int i:active){
    log[1]+=abs((v1[i]-v[i])*dx/dt-sweep[i])*dx*dx*dt;
    log[4]+=abs((v1[i]-v[i])*dx/dt-sf[i])*dx*dx*dt;
  }
  log[60]=log[4];
  vector<Flow> faces;faces.reserve(flows.size());
  for(auto f:flows){
   int i=parent[f.i],j=parent[f.j];if(i==j)continue;
   faces.push_back(f);
  }
  vector<double> vs(N),sumA(N);
  for(auto f:faces){sumA[parent[f.i]]+=f.a;sumA[parent[f.j]]+=f.a;}
  double cf=1.e20;
  for(int i:active)if(sumA[i]>0)cf=min(cf,min(v[i],v1[i])/sumA[i]);

  for(int j=0;j<2;j++){
 fill(area1390[j],area1390[j]+6*NP22,0.);
 fill(press1390[j],press1390[j]+6*NP22,0.);
 }
 for(int k=0;k<int(W.size());k++){auto w=W[k];int i=origin[k];
 if(w.id<NP22&&w.side>=0&&i%nx==15&&i/nx/ny==31){
 int j=i/nx%ny-7;
 if(j==0||j==1)area1390[j][w.id*6+w.side/2+3*(w.side%2)]+=w.area;
 }}
  vector<double> press178(W.size());
  link.resize(W.size());double t=0;
  while(t<1-1e-12){
   double vmax=1500;
   for(int i:active){
    vs[i]=v[i]+t*(v1[i]-v[i]);P[i]=get(Q[i],vs[i]);dq[i]={};
    if(P[i].T<0||!isfinite(P[i].T)||Q[i].m<0){fprintf(stderr,"bad %d %.9g %.9g %.9g %.9g %.9g\n",i,t,vs[i],P[i].T,P[i].rho,mag(P[i].u));return -1;}
    if(vs[i]>.01)vmax=max(vmax,P[i].c+mag(P[i].u));
   }
   double z=min({1.-t,1./sub,min(.22,.80*cf)*dx/(dt*vmax)});
   for(int i:active)if(Q[i].m>0 && v1[i]>v[i])z=min(z,0.20*vs[i]/(v1[i]-v[i]));
   if(z<1e-12 || log[13]>15000)return -2;
   double h=z*dt/dx;
   for(auto f:faces){
    int i=parent[f.i],j=parent[f.j],d=f.d;auto a=P[i],b=P[j];double u=a.u[d],w=b.u[d];
    double s=max(abs(u)+a.c,abs(w)+b.c);
    State l=cons(a),r=cons(b);
    State F=(l*u+r*w+(l-r)*s)*.5;
    F.j[d]+=.5*(a.p+b.p);F.e+=.5*(a.p*u+b.p*w);
    if(contact&&a.rho>0&&b.rho>0){
      double sl=min(u-a.c,w-b.c),sr=max(u+a.c,w+b.c);
      double dl=a.rho*(sl-u),dr=b.rho*(sr-w);
      double star=(b.p-a.p+dl*u-dr*w)/(dl-dr);
      if(star>sl&&star<sr){
       Prim side=star>=0?a:b;
       State base=star>=0?l:r;
       double speed=star>=0?sl:sr,un=side.u[d];
       State flux=base*un;flux.j[d]+=side.p;flux.e+=side.p*un;
       if(sl<0&&sr>0){
        double den=side.rho*(speed-un);
        double m=den/(speed-star);
        State qstar={m,side.u*m,m*(base.e/base.m+(star-un)*(star+side.p/den))};
        qstar.j[d]=m*star;
        flux=flux+(qstar-base)*speed;
       }
       F=flux;
      }
    }
    // Pairwise heat and viscous flux with finite heat capacity
    double m=min(Q[i].m,Q[j].m);
    if(m>0){
     V visc=(a.u-b.u)*(mu/(dx+16*h*f.a*mu/m));
     F.j=F.j+visc;F.e+=.5*dot(visc,a.u+b.u)+kap*(a.T-b.T)/(dx+16*h*f.a*kap/(cv*m));
    }
    F=F*(h*f.a);dq[i]=dq[i]-F;dq[j]=dq[j]+F;
    recv[f.i]-=F.m;recv[f.j]+=F.m;
    fluxE[f.i]-=F.e;fluxE[f.j]+=F.e;
    int ka=shell[f.i],kb=shell[f.j];
    if(ka!=kb){
     double dir=ka>kb?1:-1;
     double dm=dir*F.m*scale;
     for(int k=min(ka,kb);k<max(ka,kb);k++){
      auto &r=track[k];
      r[3]+=max(0.,dm);r[4]+=max(0.,-dm);
      r[5]+=dir*F.e*scale;
      r[6]+=z*f.a*dx*dx;
     }
    }
    if(f.i==probe||f.j==probe){
     double sg=f.i==probe?-1:1;
     log[36+2*d+(sg<0)]+=sg*F.m*scale;
     log[42]+=sg*F.j[1]*scale;
     log[43]+=sg*.5*(a.p+b.p)*h*f.a*scale;
     log[44]+=sg*F.e*scale;
    }
   }
   for(int d=0;d<3;d++)for(int k=0;k<2;k++){
    int L=d==0?nx:d==1?ny:nz;
    for(int a=0;a<N/(D[d]*L);a++)for(int r=0;r<D[d];r++){
     int i=(a*L+k*(L-1))*D[d]+r;auto p=P[i];State F={};double sign=k?1:-1;
     if(test){
      F=cons(p)*p.u[d];F.j[d]+=p.p;F.e+=p.p*p.u[d];F=F*(-h*sign);
     }else if(d==0){
      if(!k){
       double pr=p.p;F={.4,{.2+pr,0,0},.4*(cv*600+.125)+.5*pr};
      }else{
       F=cons(p)*p.u[0];F.j[0]+=p0;F.e+=p0*p.u[0];
      }
      F=F*(-h*sign);
     }else{F.j=p.u*(-h*2*mu/dx);F.j[d]-=h*sign*p.p;}
     outside=outside+F;dq[i]=dq[i]+F;log[5+d*2+k]-=F.m*scale/dt;
    }
   }
  // The area vector is outward from gas. A moving wall compresses the gas for d>0.
  auto piston=[](Prim a,double d){
    double s=d*(2./3.);
    if(d>=0.)return a.p+a.rho*d*(s+hypot(s,a.c));
    double t=max(0.,1.+d/(3*a.c));
    return a.p*t*t*t*t*t;
  };
  vector<V> ua(N),rhs(N),jac(N);
  for(int i:active)ua[i]=P[i].u;
  double err1588=0.;
  for(int iter=0;iter<16;iter++){
    for(int i:active){
      double m=Q[i].m+dq[i].m;
      rhs[i]=Q[i].j+dq[i].j-ua[i]*m;
      jac[i]={m,m,m};
    }
    for(auto &w:W){
      int i=w.c;
      if(min(v[i],v1[i])<=1e-12||Q[i].m<=0||w.area<=0)continue;
      int l=abs(w.n.a[0])>0?0:(abs(w.n.a[1])>0?1:2);
      if(abs(abs(w.n.a[l])-w.area)>1e-10*w.area)return -71;
      auto a=P[i];
      double d=(dot(w.n,ua[i])-normalSpeed(w))/w.area;
      double s=d*(2./3.),r=hypot(s,a.c),t=max(0.,1.+d/(3*a.c));
      double der=d>0?a.rho*(s+r)*(1+s/r):a.rho*a.c*t*t*t*t;
      rhs[i][l]-=h*w.n.a[l]*piston(a,d);
      jac[i][l]+=h*w.area*der;
    }
    err1588=0.;
    for(int i:active)if(Q[i].m>0){
      for(int l=0;l<3;l++){
        if(!(jac[i][l]>0))return -72;
        double change=rhs[i][l]/jac[i][l];
        if(!isfinite(change))return -73;
        ua[i][l]+=change;err1588=max(err1588,abs(change));
      }
    }
    if(err1588<1.e-10)break;
    if(iter==15)return -74;
  }
  audit1588[15]=max(audit1588[15],err1588);

   int iw=0;for(auto w:W){
    int index=iw++;int i=w.c;if(min(v[i],v1[i])<=1e-12||Q[i].m<=0)continue;
    auto p=P[i];auto S=wall[w.id];V dv=S.u-p.u;
    if(w.area<=0)continue;
    double vn=normalSpeed(w)/w.area;
    double pw=piston(p,dot(w.n,ua[i])/w.area-vn);
    int a1588=(w.id<NP22?0:(w.id<NP22+2283?5:10));
    double weight=w.n[2]*dx*dx*z;
    audit1588[a1588]+=pw*weight;
    audit1588[a1588+1]+=p.p*weight;
    audit1588[a1588+2]+=piston(p,-vn)*weight;
    audit1588[a1588+3]+=piston(p,dot(w.n,p.u)/w.area-vn)*weight;
    audit1588[a1588+4]+=abs(pw-p.p)*w.area*dx*dx*z;
    double cap=h*area[i]/Q[i].m;
    V friction=dv*(w.area*mu/(w.dist*dx+4*cap*mu));
    if(penalty&&v1[i]>0){
      double factor=1-exp(-6e8*dragweight[i]*dt*z/v1[i]);
      friction=dv*(Q[i].m*factor/h*w.area/area[i]);
    }
    double heat=kap*w.area*(S.T-p.T)/(w.dist*dx+4*cap*kap/cv);
    if(w.id<NP22&&w.side>=0)press178[index]+=pw*w.n[w.side/2]*dx*dx*z;
    V F=w.n*(-pw)+friction;
    link[index].id=w.id;link[index].i=i;link[index].f=link[index].f-F*(dx*dx*z);
    if(i==parent[probe])log[45]+=F[1]*h*scale;
    double fix=pw*(dot(w.n,S.u)-normalSpeed(w));
    int who=w.id>=NP22?4:(w.side<0?3:maskID[w.id*6+w.side]);
    double* rec=stat[who][w.dist*dx<1.e-6];
    double fac=dx*dx*z*dt;
    rec[0]+=w.area*fac;
    rec[1]-=heat*fac;
    rec[2]+=max(0.,-heat)*fac;
    rec[3]+=-pw*normalSpeed(w)*fac;
    rec[4]+=dot(friction,S.u)*fac;
    rec[5]+=dot(friction,dv)*fac;
    rec[6]+=dot(friction,w.n)*dot(dv,w.n)/(w.area*w.area)*fac;
    rec[7]+=p.T*w.area*fac;
    rec[8]+=pw*w.area*fac;
    rec[9]+=dot(dv,dv)*w.area*fac;
    rec[10]+=w.dist*dx*w.area*fac;
    dw[w.id]-=fix*dx*dx*z*dt;
    State src={0,F,dot(F,S.u)+heat+fix};src=src*h;
    dq[i]=dq[i]+src;surface=surface+src;
    int oc=origin[index];
    de[oc]-=src.e;
    track[shell[oc]][7]+=heat*fac;
    track[shell[oc]][8]+=src.e*scale-heat*fac;
    for(int d=0;d<3;d++)back[4*w.id+d]-=F[d]*dx*dx*z;
    back[4*w.id+3]-=heat*dx*dx*z;
    log[11]+=dot(w.n,S.u)*pw*z*dt*dx*dx;
   }
   for(int i:active){
    Q[i]=Q[i]+dq[i];
    log[12]+=P[i].p*(v1[i]-v[i])*scale*z;
    double defect=P[i].p*(sf[i]*h-(v1[i]-v[i])*z);
    if(!getenv("NOWORK")){
     Q[i].e+=defect;surface.e+=defect;
     de[i]-=defect;track[shell[i]][9]+=defect*scale;
    }
    log[25]+=abs(defect)*scale;
   }
   t+=z;log[13]++;
  }
  State end={};vector<double> need(N);
  for(int i=0;i<N;i++){
   int r=parent[i];double a=cur.g[i].v;
   double mOld=q[i].m;
   q[i]=v1[r]>1e-12?Q[r]*(a/v1[r]):(i==r?Q[r]:State{});
   need[i]=(q[i].m-mOld-recv[i])*scale;
   if(v1[r]<=1e-12)log[14]+=q[i].m*scale;
   auto p=get(q[i],a);
   de[i]=(de[i]+q[i].e-fluxE[i])*scale;
   auto &sr=track[shell[i]];
   sr[10]+=q[i].m*scale;sr[11]+=q[i].e*scale;sr[12]+=a*scale;
   if(a>0){
    double ur=dot(p.u,xyz(i))/mag(xyz(i));
    sr[13]+=p.p*a*scale;sr[14]+=q[i].m*ur*scale;
    sr[15]+=q[i].m*mag(p.u)*scale;
    sr[16]+=q[i].m*scale;
   }
   if(p.T<0||!isfinite(p.T)||q[i].m<0)return -3;
   out[8*i]=a;for(int d=0;d<3;d++)out[8*i+d+1]=p.u[d];
   out[i*8+4]=p.rho;out[i*8+5]=p.T;out[i*8+6]=p.p;out[i*8+7]=v1[r];
   end=end+q[i];
   if(core(i)){log[27]+=q[i].m*scale;log[28]+=recv[i]*scale;}
   if(i==probe){
    log[29]=initial.m*scale;log[30]=q[i].m*scale;log[31]=recv[i]*scale;
    log[32]=initial.j[1]*scale;log[33]=q[i].j[1]*scale;log[34]=initial.e*scale;log[35]=q[i].e*scale;
    log[46]=area[r];log[47]=old.g[i].v;
    for(int d=0;d<6;d++)log[48+d]=cur.g[i].a[d];
   }
  }
  // Reconstruct the flux along the actual open faces used to agglomerate cut cells.
  vector<int> tree(N,-1),queue;
  for(int i=0;i<N;i++)if(!graph[i].empty()&&tree[i]<0){
   tree[i]=i;queue.clear();queue.push_back(i);
   for(size_t k=0;k<queue.size();k++){
    int v=queue[k];for(int w:graph[v])if(tree[w]<0){tree[w]=v;queue.push_back(w);}
   }
   for(int k=int(queue.size())-1;k>0;k--){
    int v=queue[k],w=tree[v];double flow=need[v];
    need[w]+=flow;
    double eg=de[v];de[w]+=eg;
    int kv=shell[v],kw=shell[w];
    for(int k=min(kv,kw);k<max(kv,kw);k++){
     auto &r=track[k];r[17]+=(kv<kw?1:-1)*flow;r[18]+=(kv<kw?1:-1)*eg;
     r[19]+=abs(flow);
    }
    log[54]+=(int(core(v))-int(core(w)))*flow;
    log[55]+=((v==probe)-(w==probe))*flow;
    if(core(v)!=core(w))log[56]+=abs(flow);
   }
   log[57]+=abs(need[i]);
  }
  log[58]=log[27]-log[26]-log[28]-log[54];
  FILE *ft=fopen("shells.bin","ab");fwrite(track,sizeof(track),1,ft);fclose(ft);
  log[59]=log[30]-log[29]-log[31]-log[55];
  for(int k=0;k<int(W.size());k++)if(press178[k]!=0){
   auto w=W[k];int d=w.side/2;
   int face=6*w.id+d+3*(w.side%2);
   double pressure=press178[k]; forceP[face]+=pressure;piecesP[face]++;
   int cell=origin[k],j=cell/nx%ny-7;
   if(cell%nx==15&&cell/nx/ny==31&&(j==0||j==1))press1390[j][face]+=pressure;
   back[4*w.id+d]-=pressure;link[k].f[d]-=pressure;
   for(auto z:H178[face]){
    double f=z.a*pressure;
    back[4*z.id+d]+=f;
    if(z.id==w.id)link[k].f[d]+=f;
    else if(f!=0){V val={};val[d]=f;link.push_back({z.id,w.c,val});}
   }
  }
  net1409[0]=outside.m*scale;net1409[4]=outside.e*scale;
  for(int j=0;j<3;j++)net1409[j+1]=outside.j[j]*scale;
  State diff=(end-begin-outside-surface)*scale;
  log[15]=diff.m;log[16]=mag(diff.j);log[17]=diff.e;log[18]=end.m*scale;log[19]=end.e*scale;
  log[20]=outside.m*scale;log[21]=outside.e*scale;log[22]=surface.e*scale;
  V react={};double work=0;
  for(int i=0;i<nsolid;i++){V f={back[4*i],back[4*i+1],back[4*i+2]};react=react+f;work+=dot(f,wall[i].u)+back[4*i+3];}
  log[23]=mag(react*dt+surface.j*scale);log[24]=work*dt+surface.e*scale;
  for(int k=0;k<nsolid;k++)log[61+k]=dw[k];
  FILE *fout=fopen("patch.bin","ab");fwrite(stat,sizeof(stat),1,fout);fclose(fout);
  groupVol=v1;
  swap(old,cur);return 0;
 }
};
extern "C" Solver* create(int x,int y,int z,double h,int ns){return new Solver(x,y,z,h,ns);}
extern "C" void init(Solver*s,Box*b,int n,V*u){s->init(b,n,*u);}
extern "C" int step(Solver*s,Box*b,int n,Wall*w,double dt,double*back,double*out,double*log,int sub,int test,double merge){return s->step(b,n,w,dt,back,out,log,sub,test,merge);}
extern "C" void release(Solver*s){delete s;}

extern "C" int settle(Solver*s,V*d,V*df,double*log){
 double scale=s->dx*s->dx*s->dx;
 vector<double> E(s->N),A(s->nsolid);
 for(auto r:s->link)A[r.id]+=mag(r.f);
 for(auto r:s->link){
  if(A[r.id]==0)continue;
  double work=dot(r.f+df[r.id]*(mag(r.f)/A[r.id]),d[r.id]);
  E[r.i]-=work;
 }
 if(s->pending.empty())s->pending.resize(s->N);
 double settled[9]={};double prior=0,held=0,l1=0,peak=0,flux=0;int num=0;
 vector<double> cap(s->N);
 for(int i=0;i<s->N;i++){
   int j=s->parent[i];auto q=s->q[i];
   if(q.m>0)cap[j]+=scale*(q.e-.5*dot(q.j,q.j)/q.m);
   prior+=s->pending[i];flux+=E[i];
   if(s->groupVol[j]>1e-12){E[j]+=s->pending[i];s->pending[i]=0;}
 }
 const double fraction=getenv("FRACTION")?atof(getenv("FRACTION")):.5;
 vector<double> rest(s->N);
 for(int i=0;i<s->N;i++)if(E[i]!=0){
   double limit=fraction*max(0.,cap[i]);
   double now=clamp(E[i],-limit,limit);
   rest[i]=E[i]-now;E[i]=now;
   if(s->groupVol[i]<=1e-12)s->pending[i]+=rest[i];
 }
 for(int i=0;i<s->N;i++){
  int j=s->parent[i];double v=s->groupVol[j];
  if(v>1e-12)s->pending[i]+=rest[j]*s->old.g[i].v/v;
  double outstanding=s->pending[i];
  held+=outstanding;l1+=abs(outstanding);peak=max(peak,abs(outstanding));
  if(outstanding!=0)num++;
  if(v<=1e-12)continue;
  double diff=E[j]*s->old.g[i].v/v;
  if(diff==0)continue;
  double e=s->q[i].e;
  s->q[i].e+=diff/scale;
  log[1]+=(s->q[i].e-e)*scale;
  V x={i%s->nx+.5-s->nx*.5,i/s->nx%s->ny+.5-s->ny*.5,i/(s->nx*s->ny)+.5-s->nz*.5};
  settled[min(8,int(mag(x)*s->dx/31.25e-6))]+=(s->q[i].e-e)*scale;
  log[2]=max(log[2],abs(diff)/(1e-40+e*scale));
  if(get(s->q[i],s->old.g[i].v).T<=0)return -1;
 }
 FILE *sf19=fopen("increments.bin","ab");fwrite(settled,8,9,sf19);fclose(sf19);log[0]=flux;log[3]=held-prior;
 FILE* fp=fopen("spread.csv","a");
 fprintf(fp,"%d,%.16g,%.16g,%.16g,%.16g,%.16g,%.16g\n",num,prior,held,l1,peak,flux,log[1]);fclose(fp);
 return 0;
}
extern "C" void export178(Solver*s,double*x,int restore){
 if(restore)s->pending.resize(s->N);
 for(int i=0;i<s->N;i++){
  State&q=s->q[i];double*r=x+7*i;
  if(restore){q={r[0],{r[1],r[2],r[3]},r[4]};s->old.g[i].v=r[5];s->pending[i]=r[6];}
  else{r[0]=q.m;for(int k=0;k<3;k++)r[1+k]=q.j[k];r[4]=q.e;r[5]=s->old.g[i].v;r[6]=s->pending.empty()?0:s->pending[i];}
 }
}
