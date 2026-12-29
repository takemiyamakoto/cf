// Accurate tall-by-thin products. Three leading binary chunks are summed
// exactly by binary64 GEMM. The last four products include small remainders.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>
#include "twoword.cpp"

#ifdef __APPLE__
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#endif

namespace {
struct Element { double n,h,dn,dh; };

// Split each row on a common lattice. For a k-term inner product, each
// exact product has at most 2*bits bits plus ceil(log2(k)) bits in its sum.
template<int count>
void split(const double* a, const double* b, std::size_t k, int bits, double* const* parts) {
    double z=0;
    for(std::size_t j=0;j<k;++j) z=std::max(z,std::abs(a[j]));
    int exponent=0;
    std::frexp(z,&exponent);
    double shift[3];
    for(int r=0;r<3;++r) shift[r]=std::ldexp(1.5,exponent+52-bits*(r+1));
    for(std::size_t j=0;j<k;++j){
        Wide x(a[j],b[j]);
        if constexpr(count==7) parts[6][j]=x.hi;
        for(int r=0;r<3;++r){
            double h=(x.hi+shift[r])-shift[r];
            parts[r][j]=h;
            x=x-Wide(h);
            if constexpr(count==7) {
                parts[5-r][j]=x.hi;
            }
        }
        if constexpr(count==4) parts[3][j]=x.hi;
    }
}
}

extern "C" void unpack(int worker,int workers,int n,int dim,int norm,double energy,double low,
                       const int* ix,const Element* src,double* h,double* l) {
    for(int i=worker;i<n;i+=workers) {
        auto* a=src+std::size_t(ix[i])*dim;
        Wide e(energy,low);
        for(int j=0;j<n;++j) {
            auto t=a[ix[j]];
            Wide x(t.n,t.dn);
            if(!norm) x=Wide(t.h,t.dh)-e*x;
            std::size_t p=std::size_t(i)*n+j;
            h[p]=x.hi;l[p]=x.lo;
        }
    }
}

extern "C" void accurate(int worker,int workers,int m,int k,int n,
                         const double* a,const double* da,const double* bt,const double* dbt,
                         double* c,double* dc) {
    constexpr int tile=96;
#ifdef __APPLE__
    const int bits=(53-static_cast<int>(std::ceil(std::log2(k))))/2-1;
    std::size_t left=std::size_t(tile)*k,right=std::size_t(n)*k,cap=std::size_t(tile)*n;
    std::vector<double> aa(4*left),bb(7*right),product(cap);
    std::vector<Wide> sums(cap);
    for(int j=0;j<n;++j){
        double* p[7];
        for(int r=0;r<7;++r) p[r]=bb.data()+r*right+j*k;
        split<7>(bt+j*k,dbt+j*k,k,bits,p);
    }
    for(int start=worker*tile;start<m;start+=workers*tile) {
        const int width=std::min(tile,m-start);
        for(int i=0;i<width;++i){
            double* p[4];
            for(int r=0;r<4;++r) p[r]=aa.data()+r*left+i*k;
            std::size_t offset=std::size_t(start+i)*k;
            split<4>(a+offset,da+offset,k,bits,p);
        }
        std::fill_n(sums.data(),width*n,Wide());
        // A0*B0..2, A0*rest3, A1*B0..1, A1*rest2, A2*B0, A2*rest1, rest3*B.
        // Last four B rows are unsplit rest3, rest2, rest1 and B.
        for(int x=0;x<=3;++x) {
            for(int y=0;y<=3-x;++y){
                const int part=(x+y==3) ? 3+x : y;
                cblas_dgemm(CblasRowMajor,CblasNoTrans,CblasTrans,width,n,k,1.,
                            aa.data()+x*left,k,bb.data()+part*right,k,0.,product.data(),n);
                for(int u=0;u<width*n;++u) sums[u]+=product[u];
            }
        }
        for(int u=0;u<width*n;++u){
            auto index=std::size_t(start)*n+u;
            c[index]=sums[u].hi; dc[index]=sums[u].lo;
        }
    }
#else
    for(int i=worker;i<m;i+=workers) {
        for(int j=0;j<n;++j) {
            Wide v;
            for(int r=0;r<k;++r) {
                auto x=std::size_t(i)*k+r,y=std::size_t(j)*k+r;
                v+=Wide(a[x],da[x])*Wide(bt[y],dbt[y]);
            }
            c[i*n+j]=v.hi;dc[i*n+j]=v.lo;
        }
    }
#endif
}
