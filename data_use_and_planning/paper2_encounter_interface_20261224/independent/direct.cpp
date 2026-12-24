// Independent A-B reconstruction. nm, zero-based indices. No trajectory writes.
#include <algorithm>
#include <cmath>
#include <vector>
#include <numeric>
#include <cstdint>
using namespace std;
static inline double square(double t){return t*t;}
static inline double d2(const float* p,const float* q,const double* b){
    double s=0;
    for(int k=0;k<3;++k){
        double d=double(p[k])-double(q[k]);
        s+=square(d-b[k]*nearbyint(d/b[k]));
    }
    return s;
}
extern "C" double nearest(const float*x,const double*b,const int*mask,int*out,int*inside){
    double best=1e30;
    for(int i=0;i<600;i++)if(mask[i]==1)
    for(int j=0;j<600;j++)if(mask[j]==2)
    for(int p=0;p<12;p++)
    for(int q=0;q<12;q++){
        double d=d2(x+3*(12*i+p),x+3*(12*j+q),b);
        if(d<=1.)inside[i]=inside[j]=1;
        if(d<best)best=d,out[0]=i,out[1]=j,out[2]=p,out[3]=q;
    }
    return sqrt(best);
}
struct Cell {
    int n[3]; double w[3];
    vector<int> starts, next;
    Cell(const double*b,int count):next(count){
        int total=1;
        for(int k=0;k<3;k++){
            n[k]=int(b[k]/.60000001); w[k]=n[k]/b[k]; total*=n[k];
        }
        starts.assign(total,-1);
    }
    inline int at(double x,int k)const{
        int v=int(floor(x*w[k]));
        if((unsigned)v>=(unsigned)n[k])v=(v%n[k]+n[k])%n[k];
        return v;
    }
    inline int flat(int i,int j,int k)const{return (i*n[1]+j)*n[2]+k;}
    inline void put(const float*p,int l){
        int h=flat(at(p[0],0),at(p[1],1),at(p[2],2));
        next[l]=starts[h];starts[h]=l;
    }
    template<class Fn> inline void search(const float*p,Fn examine)const{
        int a[3][3];
        for(int k=0;k<3;k++){
            int v=at(p[k],k);a[k][0]=v?v-1:n[k]-1;a[k][1]=v;a[k][2]=(v+1==n[k])?0:v+1;
        }
        for(int i:a[0])for(int j:a[1])for(int k:a[2])
            for(int l=starts[flat(i,j,k)];l!=-1;l=next[l])if(examine(l))return;
    }
};
inline bool arom(int i){return (i>0&&i<6)||(i>6&&i<10);}
extern "C" int raw(const float*x,const double*b,const int*mask,int*out){
    Cell grid(b,7200);
    for(int j=0;j<600;j++)if(mask[j]==2)
        for(int q=12*j;q<12*j+12;q++)grid.put(x+3*q,q);
    int m=0,seen[600]={},idx[600],left[600],right[600],ar[600];
    for(int i=0;i<600;i++)if(mask[i]==1){
        int n=0;
        for(int p=0;p<12;p++){
            const float*t=x+3*(12*i+p);
            grid.search(t,[&](int l){
                if(d2(t,x+3*l,b)<=.36){
                    int j=l/12,q=l%12;
                    if(seen[j]!=i+1){idx[n++]=j;seen[j]=i+1;ar[j]=left[j]=right[j]=0;}
                    left[j]|=1<<p;
                    right[j]|=1<<q;
                    ar[j]|=arom(p)&&arom(q);
                }
                return false;
            });
        }
        // A matching of size >=2 exists iff neither support is a singleton.
        for(int z=0;z<n;z++){
            int j=idx[z];
            if((left[j]&(left[j]-1)) && (right[j]&(right[j]-1)))out[m++]=2*(600*i+j)+ar[j];
        }
    }
    return m;
}
extern "C" void wet(const float*x,const double*b,int n,int*out){
    const float*h=x+3*7800;
    Cell grid(b,n);
    for(int j=0;j<n;j++)grid.put(h+3*j,j);
    for(int i=0;i<600;i++)for(int p=0;p<12;p++)if(arom(p)){
        const float*t=x+3*(13*i+p);
        grid.search(t,[&](int j){
            if(d2(t,h+3*j,b)>.36)return false;
            ++out[i];return true;
        });
    }
}
