#include <algorithm>
#include <vector>
#include <cstdint>
#include <stdexcept>
using namespace std;
using I=int64_t;
static I pairs(I n) {return n*(n-1)/2;}

// Each undirected edge encoded as N*min(u,v)+max(u,v), sorted.
struct Graph {
    int n,clock=0;
    vector<vector<int>> adj;
    vector<int> tin,lo,sub;
    int *part;
    vector<int> cuts;
    Graph(int n0,int *p):n(n0),adj(n),tin(n),lo(n),sub(n),part(p){}
    void visit(int v,int from,int root) {
        tin[v]=lo[v]=++clock;
        sub[v]=1;part[v]=root;
        for(int w:adj[v]) {
            if(w==from) continue;
            if(tin[w]) lo[v]=min(lo[v],tin[w]);
            else {
                visit(w,v,root);
                sub[v]+=sub[w];lo[v]=min(lo[v],lo[w]);
                if(lo[w]>tin[v]) cuts.push_back(sub[w]);
            }
        }
    }
};
extern "C" int snapshot(int n,int m,const int* e,int* part,I* out) {
    Graph g(n,part);
    for(int i=0;i<m;i++){
        int v=e[i]/n,w=e[i]%n;
        if(v<0||w>=n||v>=w||(i&&e[i]<=e[i-1]))return 1;
        g.adj[v].push_back(w);g.adj[w].push_back(v);
    }
    I bridges=0,bulk=0,same=0,isolates=0,degree2=0,wedges=0,closed=0;
    vector<int> sizes;
    vector<int> mark(n,-1);
    for(int v=0;v<n;v++){
        if(!g.tin[v]){
            g.cuts.clear();g.visit(v,-1,v);int sz=g.sub[v];
            sizes.push_back(sz);same+=pairs(sz);
            bridges+=g.cuts.size();
            for(int u:g.cuts)bulk+=(min(u,sz-u)>=8);
        }
        I k=g.adj[v].size();
        isolates+=(k==0);degree2+=k*k;wedges+=pairs(k);
        for(int w:g.adj[v])mark[w]=v;
        for(int w:g.adj[v])for(int u:g.adj[w])if(w<u && mark[u]==v)closed++;
    }
    if(closed%3||closed>wedges||g.clock!=n||m>same)return 2;
    sort(sizes.rbegin(),sizes.rend());
    I a[]={sizes.front(),sizes.size()>1?sizes[1]:0,(I)sizes.size(),isolates,degree2,
           same,wedges,closed,bridges,bulk};
    copy(a,a+10,out);return 0;
}
static I co(vector<I>& codes) {
    sort(codes.begin(),codes.end()); I ans=0;
    for(size_t i=0,j;i<codes.size();i=j){
        j=i+1;while(j<codes.size()&&codes[i]==codes[j])j++;ans+=pairs(j-i);
    }
    return ans;
}
// Simultaneous component membership via intersections of partitions.
// Integer counts avoid ever treating the pairs as independent samples.
extern "C" int step(int n,const int* a,int ma,const int* b,int mb,const int* c,int mc,
                    const int* x,const int* y,const int* z,I s0,I s1,I* out) {
    I add=0,cross=0,kept=0;
    int i=0,k=0;
    for(int j=0;j<mb;j++){
        while(i<ma&&a[i]<b[j])i++;
        if(i<ma&&a[i]==b[j])continue;
        add++;
        if(x[b[j]/n]!=x[b[j]%n]){
            cross++;
            while(k<mc&&c[k]<b[j])k++;
            if(k<mc&&c[k]==b[j])kept++;
        }
    }
    vector<I> xy(n),yz(n),xyz(n);
    for(int v=0;v<n;v++){
        xy[v]=(I)x[v]*n+y[v];
        if(mc>=0){yz[v]=(I)y[v]*n+z[v];xyz[v]=xy[v]*n+z[v];}
    }
    I both=co(xy),G=s1-both,L=s0-both,Kg=mc<0?0:co(yz)-co(xyz);
    if(G<0||L<0||G-L!=s1-s0||Kg<0||Kg>G||cross>G||kept>cross||add-cross>s0-ma)return 1;
    I r[]={add,ma-mb+add,cross,add-cross,pairs(n)-s0,s0-ma,G,L,s0,kept,Kg,
            mc<0?0:cross,mc<0?0:G,ma,mc<0?0:1};
    copy(r,r+15,out);return 0;
}
