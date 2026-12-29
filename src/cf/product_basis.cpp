// Change Gaussian product coordinates without rounding intermediate integrals.
#include <algorithm>
#include <cstddef>
#include <vector>
#include "twoword.cpp"
namespace {
struct Element {
    double n,h,dn,dh;
};
struct Both {
    Wide n,h;
    Both():n(),h(){}
    Both(Element a):n(a.n,a.dn),h(a.h,a.dh){}
    Element store() const {return {n.hi,h.hi,n.lo,h.lo};}
    void add(Wide w,Both x){n+=w*x.n;h+=w*x.h;}
    void scale(Wide w){n*=w;h*=w;}
};
}
// Columns are consecutive, each thread owns disjoint tiles. The input row
// order is (relative width, intrinsic primitive). Only the first k widths
// carry excited products. Input and output use the same two-word layout.
extern "C" void product(int worker,int workers,int columns,int dim,int widths,int k,
                         int pivot,const double* scale,const Wide* g,const Wide* dual,
                         const Wide* radial,const Element* src,Element* dst) {
    constexpr int chunk=12;
    const std::size_t stride=columns;
    std::vector<Both> ground(widths*chunk);
    std::vector<Both> temp(k*chunk);
    for(int start=worker*chunk;start<columns;start+=workers*chunk) {
        int len=std::min(chunk,columns-start);
        for(int w=0;w<widths;++w) {
            Both* q=ground.data()+w*chunk;
            std::fill_n(q,len,Both());
            for(int i=0;i<dim;++i){
                int a=w*dim+i;
                Wide factor=g[i]*scale[a];
                const auto* p=src+a*stride+start;
                for(int t=0;t<len;++t) q[t].add(factor,p[t]);
            }
            for(int t=0;t<len;++t) dst[w*stride+start+t]=q[t].store();
        }
        for(int i=0;i<dim;++i){
            if(i==pivot) continue;
            for(int w=0;w<k;++w){
                int a=w*dim+i;
                auto* v=temp.data()+w*chunk;
                const auto* p=src+a*stride+start;
                for(int t=0;t<len;++t) {
                    v[t]=p[t];
                    v[t].scale(scale[a]);
                    v[t].add(-dual[i],ground[w*chunk+t]);
                }
            }
            for(int r=0;r<k;++r) {
                Both sums[chunk];
                for(int w=0;w<k;++w){
                    Wide coeff=radial[r*k+w];
                    if(coeff.hi==0 && coeff.lo==0) continue;
                    for(int t=0;t<len;++t) sums[t].add(coeff,temp[w*chunk+t]);
                }
                int a=widths+r*(dim-1)+i-(i>pivot);
                for(int t=0;t<len;++t) dst[a*stride+start+t]=sums[t].store();
            }
        }
    }
}

extern "C" void scale_rows(int worker,int workers,int columns,int rows,
                          const double* scale,const Element* src,Element* dst) {
    for(int i=worker;i<rows;i+=workers){
        const auto first=std::size_t(i)*columns;
        for(int t=0;t<columns;++t){
            Both val(src[first+t]);
            val.scale(scale[i]);
            dst[first+t]=val.store();
        }
    }
}
// Batched gather from row blocks of a symmetric lower triangle.
extern "C" void gather(int worker,int workers,int nr,int nc,int start,int stop,
                       const int* left,const int* right,const Element* src,Element* dst) {
    for(int i=worker;i<nr;i+=workers){
        const int u=left[i];
        if(u>=stop) continue;
        const std::size_t base=std::size_t(i)*nc;
        for(int j=0;j<nc;++j){
            const int v=right[j],r=std::max(u,v);
            if(start<=r && r<stop)
                dst[base+j]=src[std::size_t(r-start)*stop+std::min(u,v)];
        }
    }
}
extern "C" void place(int worker,int workers,int nr,int nc,int n,int diagonal,
                      const int* left,const int* right,const Element* src,Element* dst) {
    for(int i=worker;i<nr;i+=workers){
        const int u=left[i];
        for(int j=0;j<nc;++j){
            const int v=right[j];
            if(diagonal && u<v) continue;
            const Element z=src[std::size_t(i)*nc+j];
            dst[std::size_t(u)*n+v]=z;
            dst[std::size_t(v)*n+u]=z;
        }
    }
}
