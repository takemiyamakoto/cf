// Two L=2 solid harmonics and one rank-two pair tensor. The spin and
// isospin factors include the signed 1/24 antisymmetrizer in Python.
#include "gaussian.cpp"

namespace {
inline double dot(const double* u, const double* v) {
    return u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
}

inline void apply(const double* c, const double* u, double* v) {
    for (int k=0;k<3;++k) v[k]=dot(c+3*k,u);
}

template<int fixed>
void block(int worker, int stride, int rows, int cols, int count, int types, int symmetric,
           const double* ell, const double* diff, const double* bra, const double* ket,
           const double* u, const double* v, const double* left, const double* right,
           const int* ilabel, const int* jlabel, const double* weights, double* out) {
    const int n=fixed ? fixed : count;
    for (int i=worker;i<rows;i+=stride) {
        for (int j=0;j<(symmetric ? i+1 : cols);++j) {
            double* value=out+(std::size_t(i)*cols+j)*n;
            const double* w=weights+(ilabel[i]*types+jlabel[j])*24*6;
            const double* b=ket+9*24*j;
            const double* vec=v+3*24*j;
            for (int p=0;p<24;++p,b+=9,vec+=3,w+=6) {
                double c[9], cu[3], cv[3];
                const double ov=inv32(inverse(bra+9*i,b,c));
                apply(c,u+3*i,cu);
                apply(c,vec,cv);
                const double z=dot(cu,vec);
                for (int k=0;k<6;++k) {
                    if (w[k]==0) continue;
                    const double* d=diff+3*k;
                    const double fg=dot(cu,d)*dot(cv,d), q=bilinear(d,c,d);
                    const double factor=ov*w[k]*fg;
                    // Each traceless quadratic contracts once with the other
                    // two. The Gaussian regulator updates all three covariances.
                    for (int m=0;m<n;++m) {
                        const double t=1+ell[m]*q, r=1/t;
                        value[m]+=factor*(z-ell[m]*fg*r)*r*r*r/std::sqrt(t);
                    }
                }
            }
            const double scale=7*left[i]*right[j];
            for (int m=0;m<n;++m) {
                value[m]*=scale;
                if (symmetric && i!=j) out[(std::size_t(j)*cols+i)*n+m]=value[m];
            }
        }
    }
}
}

extern "C" void tensor_dd(int worker, int stride, int rows, int cols, int count, int types,
                           int symmetric, const double* ell, const double* diff,
                           const double* bra, const double* ket, const double* u, const double* v,
                           const double* left, const double* right, const int* ilabel,
                           const int* jlabel, const double* weights, double* out) {
    // Specialize common cutoff batches so the compiler can unroll them.
    auto run = count==1 ? block<1> : (count==3 ? block<3> : block<0>);
    run(worker,stride,rows,cols,count,types,symmetric,ell,diff,bra,ket,u,v,left,right,
        ilabel,jlabel,weights,out);
}
