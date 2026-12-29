// Correlated-Gaussian D/D central kernels and D/S tensor insertion.
// Reuse the scalar inverse, bilinear forms and normalization convention.
#include "gaussian.cpp"

namespace {
inline double dot(const double* u, const double* v) {
    return u[0]*v[0] + u[1]*v[1] + u[2]*v[2];
}
inline void apply(const double* m, const double* u, double* v) {
    for (int j=0;j<3;++j) v[j]=dot(m+3*j,u);
}
inline double sq(double x) { return x*x; }
inline double reg(double l, double q, double z, double p) {
    const double t=1+l*q;
    return inv32(t)*sq(z-l*p/t);
}
}

// Rows are divided among workers. Only the owning worker writes a given
// lower triangle element and its transpose. Ket A and vector are permuted.
extern "C" void dwave_parts(int worker, int stride, int size, int types,
                       const double* params, const double* diff,
                       const double* bra, const double* ket,
                       const double* u, const double* v, const double* scale,
                       const int* labels, const double* weights,
                       double* overlap, double* hamiltonian,
                          double* triplet, double* three) {
    constexpr int edge[4][3]={{0,1,3},{0,2,4},{1,2,5},{3,4,5}};
    const double kinetic=params[0], coulomb=params[1], vs=params[2], vt=params[3];
    const double v3=params[4], ls=params[5], lt=params[6], l3=params[7];
    for (int i=worker;i<size;i+=stride) {
        const double* a=bra+9*i;
        for (int j=0;j<=i;++j) {
            double norm=0, energy=0, pair_t=0, triple=0;
            const double* w=weights+(labels[i]*types+labels[j])*24*23;
            const double* b=ket+9*24*j;
            const double* vec=v+3*24*j;
            for (int perm=0;perm<24;++perm,b+=9,vec+=3,w+=23) {
                double c[9], cu[3], cv[3], bcu[3], acv[3], q[6], f[6], g[6];
                const double ov=inv32(inverse(a,b,c));
                apply(c,u+3*i,cu);
                apply(c,vec,cv);
                apply(b,cu,bcu);
                apply(a,cv,acv);
                const double z=dot(cu,vec);
                double trace=0;
                for (int k=0;k<9;k+=3) trace+=bilinear(a+k,c,b+k);
                double e=kinetic*w[0]*(3*trace*z*z+4*z*dot(bcu,acv));
                for (int k=0;k<6;++k) {
                    const double* d=diff+3*k;
                    q[k]=bilinear(d,c,d);
                    f[k]=dot(cu,d);
                    g[k]=dot(cv,d);
                    const double p=f[k]*g[k], y=p/q[k];
                    const double t=w[7+k]*reg(lt,q[k],z,p);
                    if (triplet) pair_t+=ov*t;
                    e+=vs*w[1+k]*reg(ls,q[k],z,p)+vt*t
                        +coulomb*w[13+k]*std::sqrt(2/(pi*q[k]))*(z*z-2*z*y/3+y*y/5);
                }
                for (int k=0;k<4;++k) {
                    if (w[19+k]==0) continue;
                    double cyclic=0;
                    for (int m=0;m<3;++m) {
                        const int x=edge[k][m], y=edge[k][(m+1)%3], t=edge[k][(m+2)%3];
                        const double X=1+l3*q[x], Y=1+l3*q[y];
                        // The first and last oriented edges of a triangle meet
                        // head-to-tail. Their difference is not the third edge.
                        const double xy=(m==2 ? -0.5 : 0.5)*l3*(q[x]+q[y]-q[t]);
                        const double det=X*Y-xy*xy;
                        const double delta=Y*f[x]*g[x]+X*f[y]*g[y]-xy*(f[x]*g[y]+f[y]*g[x]);
                        cyclic+=inv32(det)*sq(z-l3*delta/det);
                    }
                    if (three) triple+=ov*w[19+k]*cyclic;
                    e+=v3*w[19+k]*cyclic;
                }
                norm+=w[0]*ov*z*z;
                energy+=e*ov;
            }
            const double factor=scale[i]*scale[j];
            overlap[i*size+j]=overlap[j*size+i]=norm*factor;
            hamiltonian[i*size+j]=hamiltonian[j*size+i]=energy*factor;
            const auto ij=std::size_t(i)*size+j, ji=std::size_t(j)*size+i;
            if (triplet) triplet[ij]=triplet[ji]=pair_t*factor;
            if (three) three[ij]=three[ji]=triple*factor;
        }
    }
}

// One normalized D harmonic against a scalar. The spin/angle factors are
// supplied by Python. Output is per unit strength in fm^2 at each cutoff.
extern "C" void insertion_channels(int worker, int stride, int rows, int cols, int count,
                          const double* ell, const double* diff,
                          const double* bra, const double* ket, const double* u,
                          const double* left, const double* right,
                          const int* labels, const double* weights, double* out,
                          const int* right_labels, int types) {
    for (int i=worker;i<rows;i+=stride) {
        for (int j=0;j<cols;++j) {
            const double* b=ket+9*24*j;
            const int type=labels[i]*types+(right_labels ? right_labels[j] : 0);
            const double* w=weights+type*24*6;
            double* value=out+(std::size_t(i)*cols+j)*count;
            for (int p=0;p<24;++p,b+=9,w+=6) {
                double c[9], cu[3];
                const double ov=inv32(inverse(bra+9*i,b,c));
                apply(c,u+3*i,cu);
                for (int k=0;k<6;++k) {
                    if (w[k]==0) continue;
                    const double* d=diff+3*k;
                    const double q=bilinear(d,c,d), f=ov*w[k]*sq(dot(cu,d));
                    for (int m=0;m<count;++m) {
                        const double t=1+ell[m]*q;
                        value[m]+=f*inv32(t)/(t*t);
                    }
                }
            }
            for (int m=0;m<count;++m) value[m]*=left[i]*right[j];
        }
    }
}

extern "C" void dwave(int worker, int stride, int size, int types,
                       const double* params, const double* diff,
                       const double* bra, const double* ket,
                       const double* u, const double* v, const double* scale,
                       const int* labels, const double* weights,
                       double* overlap, double* hamiltonian) {
    dwave_parts(worker,stride,size,types,params,diff,bra,ket,u,v,scale,labels,weights,overlap,hamiltonian,nullptr,nullptr);
}

extern "C" void insertion(int worker, int stride, int rows, int cols, int count,
                          const double* ell, const double* diff,
                          const double* bra, const double* ket, const double* u,
                          const double* left, const double* right,
                          const int* labels, const double* weights, double* out) {
    insertion_channels(worker,stride,rows,cols,count,ell,diff,bra,ket,u,left,right,labels,weights,out,nullptr,1);
}
// Local, spin-independent four-body Gaussian exp(-rho²/R²). The same
// permutation is applied to the orbital vector and to the Gaussian.
extern "C" void hyperradial(int worker, int stride, int size, int types, int ell, int count,
                            const double* shifts, const double* bra, const double* ket,
                            const double* u, const double* v, const double* scale,
                            const int* labels, const double* weights, double* out) {
    for (int i=worker;i<size;i+=stride) {
        for (int j=0;j<=i;++j) {
            const double* w=weights+(labels[i]*types+labels[j])*24;
            const double* b=ket+9*24*j;
            const double* vec=v+3*24*j;
            double* value=out+(std::size_t(i)*size+j)*count;
            for (int perm=0;perm<24;++perm,b+=9,vec+=3) {
                if (w[perm]==0) continue;
                for (int k=0;k<count;++k) {
                    double c[9], a[9];
                    for (int m=0;m<9;++m) a[m]=bra[9*i+m];
                    for (int m=0;m<9;m+=4) a[m]+=shifts[k];
                    const double ov=inv32(inverse(a,b,c));
                    value[k]+=ov*w[perm]*(ell==2 ? sq(bilinear(u+3*i,c,vec)) : 1);
                }
            }
            for (int k=0;k<count;++k) {
                value[k]*=scale[i]*scale[j];
                out[(std::size_t(j)*size+i)*count+k]=value[k];
            }
        }
    }
}
