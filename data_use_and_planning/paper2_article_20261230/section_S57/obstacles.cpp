// Include the S38 periodic grid and the exact segment-distance function unchanged.
#include "sweep.cpp"
static constexpr double cut2 = .40 * .40;
// 0 eligible open; 1 partner(s); 2 other(s); 3 both classes; 4 blocked by target.
extern "C" void classify(int nt, const V* x, const V* box, const int* targets,
    const V* dirs, const V* offsets, const unsigned char* P, unsigned char* out) {
    const V L=*box;
    Grid grid(L,x,7200);
    for(int it=0;it<nt;++it) {
        const int t=targets[it], self=t/12;
        V own[12];
        for(int h=0;h<12;++h) own[h]=mic(x[12*self+h]-x[t],L);
        const auto partner=P+self*600;
        for(int j=0;j<48;++j) {
            V u=dirs[j], center[12];
            unsigned char mask=0;
            for(int m=0;m<12 && !mask;++m) {
                const V q=u*.80+offsets[j*12+m];
                center[m]=x[t]+q;
                for(V off:own) {
                    if(sweep(off-q,u)<cut2) { mask=4; break; }
                }
            }
            // Only stop after BOTH kinds of blocker have been found.
            for(int m=0; m<12 && mask<3;++m) {
                const V q=center[m];
                auto [i,k,l]=grid.index(q);
                for(int a=i-1;a<=i+1 && mask<3;++a)
                for(int b=k-1;b<=k+1 && mask<3;++b)
                for(int c=l-1;c<=l+1 && mask<3;++c) {
                    for(int atom:grid.g[grid.key(a,b,c)]) {
                        int other=atom/12;
                        if(other==self) continue;
                        unsigned char bit=partner[other]?1:2;
                        if(mask & bit) continue;
                        V v=mic(x[atom]-q,L);
                        if(v.n2()<=.65*.65+1e-12 && sweep(v,u)<cut2) {
                            mask |= bit;
                            if(mask==3) break;
                        }
                    }
                }
            }
            *out++=mask;
        }
    }
}
