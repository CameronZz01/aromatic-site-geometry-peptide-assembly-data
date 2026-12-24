// P2a's graph and water implementations are pinned and compiled in the same translation unit.
#include "cell.cpp"

// mask=1: original A, mask=2: original B, 0: all others.
// The original support of each induced subgraph never changes over time.
extern "C" int branch(const double* box, const float* x, const int* mask, int* out, int* cross) {
    static int e[N*(N-1)/2];
    int roots[N],num[N],den[N];
    const int m=graph(box,x,e,roots,num,den);
    iota(roots,roots+N,0);
    int n=0,rr=0,firstA=-1,firstB=-1;
    bool diverseA=false,diverseB=false;
    for(int p=0;p<m;++p) {
        int t=e[p]/2, i=t/N, j=t%N;
        if(!mask[i] || !mask[j]) continue;
        if(mask[i]==mask[j]) {
            int a=findroot(roots,i), b=findroot(roots,j);
            roots[max(a,b)]=min(a,b);
        } else {
            if(mask[i]==2) swap(i,j);
            if(!n) {firstA=i;firstB=j;}
            diverseA|=i!=firstA;
            diverseB|=j!=firstB;
            rr+=e[p]%2;
            cross[n++]=(i*N+j)*2+e[p]%2;
        }
    }
    // A bipartite edge set has a matching of size >=2 iff neither side is a singleton.
    out[0]=n>0; out[1]=n; out[2]=diverseA && diverseB; out[3]=rr;
    int pop[N]={};
    for(int i=0;i<N;++i) if(mask[i]) ++pop[findroot(roots,i)];
    out[4]=out[5]=out[6]=out[7]=0;
    for(int i=0;i<N;++i) if(pop[i]) {
        int offset=mask[i]-1;
        ++out[4+offset];
        out[6+offset]=max(out[6+offset],pop[i]);
    }
    return n;
}
