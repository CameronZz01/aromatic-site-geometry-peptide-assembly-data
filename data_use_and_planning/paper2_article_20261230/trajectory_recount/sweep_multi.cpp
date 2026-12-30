// Exact squared distance to a sliding probe bead; nm, orthorhombic PBC.
#include <vector>
#include <array>
#include <cmath>
#include <algorithm>
using namespace std;
struct V{
 double x,y,z;
 V operator-(const V& b)const{return{x-b.x,y-b.y,z-b.z};}
 V operator+(const V& b)const{return{x+b.x,y+b.y,z+b.z};}
 V operator*(double a)const{return{x*a,y*a,z*a};}
 double dot(V b)const{return x*b.x+y*b.y+z*b.z;}
 double n2()const{return dot(*this);}
};
V mic(V w,V L){
 return {w.x-L.x*nearbyint(w.x/L.x),w.y-L.y*nearbyint(w.y/L.y),w.z-L.z*nearbyint(w.z/L.z)};
}
// Relative to segment midpoint. The probe sweeps +/-0.25 nm.
double sweep(V delta,V u){
 double q=delta.dot(u);
 double t=clamp(q,-.25,.25);
 return delta.n2()+t*(t-2*q);
}
constexpr double lo=.35*.35, hi=.45*.45;
// Periodic cell list, cell width > .45 + .25. Store unwrapped positions.
struct Grid{
 V L;
 int nx,ny,nz;
 vector<vector<int>> g;
 const V* x;
 int nb;
 int key(int i,int j,int k)const{
   return (((i%nx+nx)%nx)*ny+(j%ny+ny)%ny)*nz+(k%nz+nz)%nz;
 }
 array<int,3> index(V p)const{
   return {int(floor(p.x*nx/L.x)),int(floor(p.y*ny/L.y)),int(floor(p.z*nz/L.z))};
 }
 Grid(V box,const V* pos,int n,int num):nb(num),L(box),nx(L.x/.701),ny(L.y/.701),nz(L.z/.701),g(nx*ny*nz),x(pos){
   for(int a=0;a<n;a++){
     auto [i,j,k]=index(x[a]);g[key(i,j,k)].push_back(a);
   }
 }
 double others(V p,V u,int chain,double best)const{
   auto [i,j,k]=index(p);
   for(int di=-1;di<=1;di++)for(int dj=-1;dj<=1;dj++)for(int dk=-1;dk<=1;dk++)
     for(int a:g[key(i+di,j+dj,k+dk)])if(a/nb!=chain){
       V w=mic(x[a]-p,L);
       if(w.n2()>.491)continue;
       best=min(best,sweep(w,u));
       if(best<lo)return best;
     }
   return best;
 }
};
extern "C" void run(int n,int nt,int nd,int nb,int np,const V* pos,const V* box,const int* targets,const V* dirs,const V* offsets,unsigned char* result){
 V L=*box;
 Grid grid(L,pos,n,nb);
 for(int a=0;a<nt;a++){
  int t=targets[a],c=t/nb;
  V r[15]; for(int i=0;i<nb;i++)r[i]=mic(pos[c*nb+i]-pos[t],L);
  for(int j=0;j<nd;j++){
   V u=dirs[j], mid=u*.80;
   double s=hi,b=hi;
   auto save=[&](double sq){
    *result++=(sq>=lo)+(sq>=.40*.40)+(sq>=hi);
   };
   // Anchor first; a collision here blocks both the bead and the peptide.
   for(int k=0;k<nb && s>=lo;k++)s=min(s,sweep(r[k]-mid,u));
   b=s<lo?s:grid.others(pos[t]+mid,u,c,s);
   save(s);save(b);
   for(int m=1;m<np && s>=lo;m++){
     V p=mid+offsets[j*np+m];
     for(int k=0;k<nb && s>=lo;k++)s=min(s,sweep(r[k]-p,u));
     b=min(s,b);
     if(b>=lo)b=grid.others(pos[t]+p,u,c,b);
   }
   save(s);save(b);
  }
 }
}
