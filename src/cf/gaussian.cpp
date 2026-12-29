// Fully antisymmetrized few-nucleon integrals. No fitted D-D matrix elements.
// Each primitive is a normalized scalar Gaussian in orthogonal Jacobi
// coordinates. Fewer than 4 particles use inert unit-width spectator axes.
#include <cmath>
#include <cstddef>

namespace {
constexpr double pi = 3.14159265358979323846;
inline double inv32(double x) { return 1.0 / (x * std::sqrt(x)); }

inline double bilinear(const double* u, const double* a, const double* v) {
    return u[0]*(a[0]*v[0]+a[1]*v[1]+a[2]*v[2])
         + u[1]*(a[3]*v[0]+a[4]*v[1]+a[5]*v[2])
         + u[2]*(a[6]*v[0]+a[7]*v[1]+a[8]*v[2]);
}

// Invert A+B, positive definite by construction.
inline double inverse(const double* a, const double* b, double* inv) {
    const double x=a[0]+b[0], y=a[4]+b[4], z=a[8]+b[8];
    const double p=a[1]+b[1], q=a[2]+b[2], r=a[5]+b[5];
    inv[0]=y*z-r*r; inv[4]=x*z-q*q; inv[8]=x*y-p*p;
    inv[1]=inv[3]=q*r-p*z;
    inv[2]=inv[6]=p*r-q*y;
    inv[5]=inv[7]=p*q-x*r;
    const double det=x*inv[0]+p*inv[1]+q*inv[2];
    const double scale=1.0/det;
    for (int k=0;k<9;++k) inv[k]*=scale;
    return det;
}
}

// Each spin weight vector contains the signed overlap, six coefficients for
// each two-body operator and four for the three-body spin-isospin projector.
extern "C" void integrate_parts(int n, int size, int nperm, int types,
                          const double* params, const double* diff,
                          const double* original, const double* transformed,
                          const double* norms, const int* labels, const double* weights,
                          double* overlap, double* hamiltonian,
                          double* triplet, double* three, int worker, int stride) {
    const int pairs=n*(n-1)/2;
    const int triples=(n==4 ? 4 : (n==3 ? 1 : 0));
    // Pair order for each triangle from combinations(range(n),2).
    const int edge[4][3]={{0,1,n==3 ? 2 : 3},{0,2,4},{1,2,5},{3,4,5}};
    const double kinetic=params[0], coulomb=params[1], vs=params[2], vt=params[3];
    const double v3=params[4], ls=params[5], lt=params[6], l3=params[7];
    for (int i=worker;i<size;i+=stride) {
        const double* a=original+9*i;
        for (int j=0;j<=i;++j) {
            double norm=0.0, energy=0.0, pair_t=0.0, triple=0.0;
            const double* w=weights+((labels[i]*types+labels[j])*nperm)*23;
            const double* b=transformed+std::size_t(9)*nperm*j;
            for (int perm=0;perm<nperm;++perm, b+=9, w+=23) {
                double c[9], q[6];
                const double ov=inv32(inverse(a,b,c));
                double trace=-0.5*(4-n);
                for (int k=0;k<9;k+=3) trace+=bilinear(a+k,c,b+k);
                double e=3*kinetic*trace*w[0];
                for (int k=0;k<pairs;++k) {
                    const double* d=diff+3*k;
                    q[k]=bilinear(d,c,d);
                    const double t=w[7+k]*inv32(1+lt*q[k]);
                    if (triplet) pair_t+=ov*t;
                    e+=vs*w[1+k]*inv32(1+ls*q[k])+vt*t
                        +coulomb*w[13+k]*std::sqrt(2.0/(pi*q[k]));
                }
                for (int k=0;k<triples;++k) {
                    double t[3];
                    for (int m=0;m<3;++m) t[m]=l3*q[edge[k][m]];
                    double cyclic=0.0;
                    for (int m=0;m<3;++m) {
                        const double u=t[m], v=t[(m+1)%3], cross=(u+v-t[(m+2)%3])/2;
                        cyclic+=inv32((1+u)*(1+v)-cross*cross);
                    }
                    if (three) triple+=ov*w[19+k]*cyclic;
                    e+=v3*w[19+k]*cyclic;
                }
                norm+=w[0]*ov;
                energy+=e*ov;
            }
            const double scale=norms[i]*norms[j];
            overlap[std::size_t(i)*size+j]=overlap[std::size_t(j)*size+i]=norm*scale;
            hamiltonian[std::size_t(i)*size+j]=hamiltonian[std::size_t(j)*size+i]=energy*scale;
            const auto ij=std::size_t(i)*size+j, ji=std::size_t(j)*size+i;
            if (triplet) triplet[ij]=triplet[ji]=pair_t*scale;
            if (three) three[ij]=three[ji]=triple*scale;
        }
    }
}

extern "C" void integrate(int n, int size, int nperm, int types,
                          const double* params, const double* diff,
                          const double* original, const double* transformed,
                          const double* norms, const int* labels, const double* weights,
                          double* overlap, double* hamiltonian) {
    integrate_parts(n,size,nperm,types,params,diff,original,transformed,norms,labels,weights,overlap,hamiltonian,nullptr,nullptr,0,1);
}
