// Independent cell-list, bipartite matching and connected-components audit.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>
#include <numeric>
using namespace std;
struct V {double x,y,z;};
constexpr int N=600;
constexpr bool ar(int i){return (i>=1 && i<=5)||(i>=7 && i<=9);}
constexpr int site(int i){return i<=5?1:2;}
struct Grid {
    int nx,ny,nz;
    double x,y,z;
    vector<int> head,link;
    vector<V> w;
    Grid(const double* b, const float* u,int n):
        nx(floor(b[0]/.600000001)),ny(floor(b[1]/.600000001)),nz(floor(b[2]/.600000001)),
        x(b[0]),y(b[1]),z(b[2]),head(nx*ny*nz,-1),link(n),w(n){
        for(int i=0;i<n;i++){
            V t=wrap(u+i*3);w[i]=t;
            int c=flat(t.x*nx/x,t.y*ny/y,t.z*nz/z);
            link[i]=head[c];head[c]=i;
        }
    }
    V wrap(const float* p) const {
        return {p[0]-floor(p[0]/x)*x,p[1]-floor(p[1]/y)*y,p[2]-floor(p[2]/z)*z};
    }
    int flat(int i,int j,int k)const {
        return ((i+nx)%nx*ny+(j+ny)%ny)*nz+(k+nz)%nz;
    }
    template<class F> void search(V t, int after, F action) const{
        int a=t.x*nx/x,b=t.y*ny/y,c=t.z*nz/z;
        for(int i=a-1;i<=a+1;i++)for(int j=b-1;j<=b+1;j++)for(int k=c-1;k<=c+1;k++){
            int q=head[flat(i,j,k)];
            while(q>after){
                auto p=w[q];
                double dx=abs(t.x-p.x),dy=abs(t.y-p.y),dz=abs(t.z-p.z);
                dx=min(dx,x-dx);dy=min(dy,y-dy);dz=min(dz,z-dz);
                if(dx*dx+dy*dy+dz*dz<=.36)action(q);
                q=link[q];
            }
        }
    }
};
struct Pair {
    // For each bead on the first chain, keep the exact neighbours on the other.
    uint16_t partners[12]={};
    uint8_t left=0,right=0;
    bool matched()const{
        unsigned above=0;
        for(int i=0;i<12;i++)if(partners[i]){
            unsigned all=partners[i]|above;
            if(above && (all&(all-1)))return true;
            above=all;
        }
        return false;
    }
};
static Pair mem[N*N];
int findroot(int *r,int i){
    while(r[i]!=i){r[i]=r[r[i]];i=r[i];}
    return i;
}
extern "C" int graph(const double* box,const float* p,int* edges,int* comp,int* num,int* den) {
    Grid g(box,p,N*12);
    vector<int> seen;seen.reserve(N*12);
    for(int l=0;l<N*12;l++){
        int i=l/12,b=l%12;
        g.search(g.w[l],(i+1)*12-1,[&](int q){
            int j=q/12,a=q%12,key=i*N+j;
            auto &s=mem[key];
            if(!s.partners[b]){
                bool first=true;
                for(auto t:s.partners)if(t){first=false;break;}
                if(first)seen.push_back(key);
            }
            s.partners[b]|=1<<a;
            if(ar(b)&&ar(a)){s.left|=site(b);s.right|=site(a);}
        });
    }
    iota(comp,comp+N,0);fill_n(num,N,0);fill_n(den,N,0);
    int m=0;
    for(auto key:seen){
        auto &s=mem[key];int i=key/N,j=key%N;
        if(s.left){
            num[i]+=s.left==3;num[j]+=s.right==3;++den[i];++den[j];
        }
        if(s.matched()){
            edges[m++]=key*2+(s.left!=0);
            int a=findroot(comp,i),b=findroot(comp,j);
            comp[max(a,b)]=min(a,b);
        }
        s=Pair{};
    }
    for(int i=0;i<N;i++)comp[i]=findroot(comp,i);
    sort(edges,edges+m);
    return m;
}
extern "C" void water(const double* box,const float* p,int nw,int* count){
    Grid g(box,p+7800*3,nw);
    fill_n(count,N*12,0);
    for(int i=0;i<N;i++)for(int b=0;b<12;b++){
        g.search(g.wrap(p+3*(i*13+b)),-1,[&](int){++count[i*12+b];});
    }
}
