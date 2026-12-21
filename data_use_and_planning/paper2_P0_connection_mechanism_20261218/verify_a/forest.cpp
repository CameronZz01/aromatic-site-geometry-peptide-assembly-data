// Independent verification: breadth-first spanning forest, not a low-link DFS.
// A tree edge is a bridge iff it belongs to no fundamental cycle.
// A sorted upper-triangle adjacency intersection counts each triangle once.
#include <algorithm>
#include <array>
#include <vector>
using namespace std;
constexpr int N=600;
extern "C" void forest(int m,const int* E,int* label,int* stats){
    vector<int> adj[N];
    int parent[N],depth[N],q[N],sub[N],size[N]={};
    bool cyclic[N]={};
    fill(label,label+N,-1);
    for(int k=0;k<m;k++){
        int a=E[k]/N,b=E[k]%N;
        adj[a].push_back(b);adj[b].push_back(a);
    }
    int nc=0,tail=0,head=0,wedges=0,tri=0;
    for(int i=0;i<N;i++){
        int d=adj[i].size();wedges+=d*(d-1)/2;
        for(int j:adj[i])if(j>i){
            auto p=upper_bound(adj[i].begin(),adj[i].end(),j);
            auto r=upper_bound(adj[j].begin(),adj[j].end(),j);
            while(p!=adj[i].end() && r!=adj[j].end()){
                if(*p==*r){++p;++r;++tri;}
                else if(*p<*r) ++p;
                else ++r;
            }
        }
        if(label[i]>=0)continue;
        q[tail++]=i;depth[i]=0;parent[i]=-1;label[i]=i;nc++;
        while(head<tail){
            int a=q[head++];sub[a]=1;size[i]++;
            for(int b:adj[a])if(label[b]<0){
                label[b]=i;parent[b]=a;depth[b]=depth[a]+1;q[tail++]=b;
            }
        }
    }
    for(int k=0;k<m;k++){
        int x=E[k]/N,y=E[k]%N;
        if(parent[x]==y || parent[y]==x) continue;
        while(x!=y){
            if(depth[x]<depth[y])swap(x,y);
            cyclic[x]=true;x=parent[x];
        }
    }
    int bridges=0,big=0;
    while(tail){
        int i=q[--tail]; if(parent[i]<0)continue;
        sub[parent[i]]+=sub[i];
        if(!cyclic[i]){
            bridges++;
            if(sub[i]>=8 && size[label[i]]-sub[i]>=8)big++;
        }
    }
    int out[]={nc,wedges,tri,bridges,big};
    copy(out,out+5,stats);
}
