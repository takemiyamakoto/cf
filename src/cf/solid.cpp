// Analytic Gaussian integrals for products of up to two L=2 harmonics per
// state. Angular, spin and isospin contractions are supplied by solid.py.
#include <algorithm>
#include <cmath>
#include <cstddef>

#if defined(CF_WIDE) || defined(CF_MIXED)
#include "twoword.cpp"
#endif
#ifdef CF_WIDE
namespace {
using Real=Wide;
constexpr Real pi(3.141592653589793,1.2246467991473532e-16);
}
#else
namespace {
using Real=double;
constexpr Real pi=3.141592653589793;
inline Real root(Real x){ return std::sqrt(x); }
}
#endif


namespace {
#ifdef CF_MIXED
using Sum=Wide;
#else
using Sum=Real;
#endif
inline Real inv32(Real x) { return 1.0 / (x * root(x)); }

inline Real bilinear(const Real* u, const Real* a, const Real* v) {
    return u[0]*(a[0]*v[0]+a[1]*v[1]+a[2]*v[2])
         + u[1]*(a[3]*v[0]+a[4]*v[1]+a[5]*v[2])
         + u[2]*(a[6]*v[0]+a[7]*v[1]+a[8]*v[2]);
}

// Invert A+B, positive definite by construction.
template<class T,class R>
inline R inverse(const R* a, const T* b, R* inv) {
    const R x=a[0]+b[0], y=a[4]+b[4], z=a[8]+b[8];
    const R p=a[1]+b[1], q=a[2]+b[2], r=a[5]+b[5];
    inv[0]=y*z-r*r; inv[4]=x*z-q*q; inv[8]=x*y-p*p;
    inv[1]=inv[3]=q*r-p*z;
    inv[2]=inv[6]=p*r-q*y;
    inv[5]=inv[7]=p*q-x*r;
    const R det=x*inv[0]+p*inv[1]+q*inv[2];
    const R scale=1.0/det;
    for (int k=0;k<9;++k) inv[k]*=scale;
    return det;
}

struct Vec { Real x,y,z; };
template<class T>
inline Vec read(const T* x){return {x[0],x[1],x[2]};}
inline Vec mul(const Real* a,Vec x){
    return {a[0]*x.x+a[1]*x.y+a[2]*x.z, a[3]*x.x+a[4]*x.y+a[5]*x.z,
            a[6]*x.x+a[7]*x.y+a[8]*x.z};
}
inline Real dot(Vec x,Vec y){return x.x*y.x+x.y*y.y+x.z*y.z;}
constexpr int size[6]={1,0,1,1,6,22};
using Cov=Real[5][5];

template<int n>
inline Real polynomial(const double* w, const Cov& z,const int* edges){
    if constexpr (n==0) return w[0];
    if constexpr (n==1) return 0.0;
    if constexpr (n==2) return w[0]*z[0][1]*z[0][1];
    if constexpr (n==3) return w[0]*z[0][1]*z[1][2]*z[2][0];
    Real sum=0;
    for (int g=0;g<size[n];++g){
#ifdef CF_PAIRED
        if(w[g]==0) continue;
#endif
        Real v=w[g];
        const int* p=edges+220*n+10*g;
        for(int i=0;i<n;++i) v*=z[p[2*i]][p[2*i+1]];
        sum+=v;
    }
    return sum;
}

template<int n>
inline Real kinetic(const double* w,const Cov& z,const Cov& dz,const int* edges){
    Real sum=0;
    for(int g=0;g<size[n];++g){
        const int* p=edges+220*n+10*g;
        Real v=w[g], d=0;
        for(int k=0;k<n;++k){
            const int i=p[2*k],j=p[2*k+1];
            d=d*z[i][j]+v*dz[i][j];
            v*=z[i][j];
        }
        sum+=d;
    }
    return sum;
}

template<int n>
inline Real shifted(const double* w,const Cov& z,const Real* r,Real d,const int* edges){
    Cov zz;
    for(int i=0;i<n;++i)
        for(int j=0;j<i;++j)
            zz[j][i]=zz[i][j]=z[i][j]-d*r[i]*r[j];
    return polynomial<n>(w,zz,edges);
}

// Integral over a normalized scalar Gaussian with a new precision matrix.
// Only off-diagonal covariances enter since each individual H2 has trace zero.
template<int n>
inline Real many(const double* w,const Real* m,const double* shift,
                   const Vec* v,const int* edges){
    Real c[9];
    const Real det=inverse(m,shift,c);
    Cov z;
    for(int i=0;i<n;++i){
        const auto t=mul(c,v[i]);
        for(int j=0;j<i;++j) z[j][i]=z[i][j]=dot(v[j],t);
    }
    return inv32(det)*polynomial<n>(w,z,edges);
}

constexpr Real x[5]={0.046910077030668,0.23076534494715845,0.5,
                       0.7692346550528415,0.953089922969332};
constexpr Real wt[5]={0.11846344252809454,0.23931433524968324,0.28444444444444444,
                        0.23931433524968324,0.11846344252809454};

template<int n>
void integrate_one(int nl,const Real* a,const Real* b,const double* w,const int* mask,
                   const double* params,const double* diff,const double* shifts,
                   const int* edges,Sum* out){
    // For a ket with solid harmonics on orthogonal Jacobi axes, the
    // polynomial is harmonic in nine dimensions. Differentiate its overlap
    // with respect to free heat evolution to get the kinetic matrix element.
    Real m[9], c[9];
    for(int k=0;k<9;++k)m[k]=a[k]+b[k];
#ifdef CF_MIXED
    Wide ac[9], cov[9];
    std::copy_n(a,9,ac);
    const Wide det=inverse(ac,b,cov);
    const Wide ov=1/(det*root(det));
    for(int k=0;k<9;++k) c[k]=cov[k].hi;
#else
    const Real ov=inv32(inverse(a,b,c));
#endif
    Vec v[5],cv[5],bcv[5];
    Cov z,dz;
    for(int i=0;i<n;++i){
        v[i]=read(i<nl ? a+9+3*i : b+9+3*(i-nl));
        cv[i]=mul(c,v[i]);
        bcv[i]=mul(b,cv[i]);
        for(int j=0;j<i;++j){
            z[i][j]=z[j][i]=dot(v[j],cv[i]);
            Real u=-dot(bcv[i],bcv[j]);
            if(i>=nl) u+=dot(v[i],bcv[j]);
            if(j>=nl) u+=dot(v[j],bcv[i]);
            dz[i][j]=dz[j][i]=2*u;
        }
    }
    Sum e=0;
    if(*mask&1){
        Real tr=0;
        for (int k=0;k<9;k+=3)tr+=bilinear(a+k,c,b+k);
        Real norm=polynomial<n>(w,z,edges);
        out[0]+=ov*norm;
        e=params[0]*(Sum(3)*tr*norm+kinetic<n>(w,z,dz,edges));
#ifndef CF_PAIRED
        out[2]+=many<n>(w,m,shifts+108,v,edges);
#endif
    }
    for(int k=0;k<6;++k){
        if(!(*mask&(1<<(k+1))))continue;
        const Vec axis=read(diff+3*k);
        const Real q=dot(axis,mul(c,axis));
        Real r[5];
        for(int i=0;i<n;++i)r[i]=dot(cv[i],axis);
        for(int h=0;h<2;++h){
            const Real lam=params[5+h],u=1/(1+lam*q);
            e+=Sum(params[2+h])*u*root(u)*shifted<n>(w+6*(1+6*h+k),z,r,lam*u,edges);
        }
        // The regulator on S12 r^2 is a rank-one precision update. The
        // pair vector itself supplies the final quadratic vertex.
        const Real u=1/(1+params[9]*q);
        for(int i=0;i<n;++i)z[i][n]=z[n][i]=r[i]*u;
        r[n]=0;
        e+=Sum(params[8])*u*root(u)*shifted<n+1>(w+138+22*k,z,r,params[9]*u,edges);
        if(*mask&(1<<(7+k))){
            // Coulomb integral after the substitution t=sqrt(a*q/(1+a*q)).
            // The polynomial in t has degree <=2n, hence exact Gauss integration.
            Real p=0;
            for(int j=0;j<5;++j)
                p+=wt[j]*shifted<n>(w+6*(13+k),z,r,x[j]*x[j]/q,edges);
            e+=Sum(params[1])*root(2/(pi*q))*p;
        }
    }
    out[1]+=ov*e;
    for(int k=0;k<4;++k){
        if(!(*mask&(1<<(13+k)))) continue;
        for(int j=0;j<3;++j)
            out[1]+=Sum(params[4])*many<n>(w+6*(19+k),m,shifts+9*(3*k+j),v,edges);
    }
}
}

extern "C" void wick(int worker,int stride,int n,int types,int start,int compensated,
                     const double* states,
                     const int* labels,const int* order,const double* params,const double* diff,
                     const double* shifts,const int* edges,const double* weights,const int* active,
                     double* result){
    const auto routines= {&integrate_one<0>,&integrate_one<1>,&integrate_one<2>,
                          &integrate_one<3>,&integrate_one<4>};
    for(int i=worker+start;i<n;i+=stride){
        const double* first=states+std::size_t(i)*24*15;
#ifdef CF_WIDE
        Real a[15];
        std::copy_n(first,15,a);
#else
        const double* a=first;
#endif
        for(int j=0;j<=i;++j){
            const double* b=states+std::size_t(j)*24*15;
            const int k=24*(labels[i]*types+labels[j]);
            auto calc=routines.begin()[order[i]+order[j]];
#ifdef CF_PAIRED
            auto dst=result+4*(std::size_t(i)*n+j);
#else
            auto dst=result+3*(std::size_t(i)*n+j);
#endif
#if defined(CF_WIDE) || defined(CF_MIXED)
            Sum sum[3]={};
            for(int p=0;p<24;++p,b+=15){
                if(!active[k+p]) continue;
#ifdef CF_MIXED
                const Real* ket=b;
#else
                Real ket[15];
                std::copy_n(b,15,ket);
#endif
                calc(order[i],a,ket,weights+std::size_t(k+p)*270,active+k+p,
                     params,diff,shifts,edges,sum);
            }
#ifdef CF_PAIRED
            dst[0]=sum[0].hi; dst[1]=sum[1].hi;
            dst[2]=sum[0].lo; dst[3]=sum[1].lo;
#else
            for(int l=0;l<3;++l) dst[l]=sum[l].hi;
#endif
#else
            double low[3]={};
            for(int p=0;p<24;++p,b+=15){
                if(!active[k+p]) continue;
                double term[3]={};
                calc(order[i],a,b,weights+std::size_t(k+p)*270,active+k+p,
                     params,diff,shifts,edges,compensated?term:dst);
                if(compensated){
                    // The antisymmetrizer can nearly annihilate a primitive.
                    // Retain the low words of each signed addition with TwoSum.
                    for(int l=0;l<3;++l){
                        double v=dst[l]+term[l], h=v-dst[l];
                        low[l]+=(dst[l]-(v-h))+(term[l]-h);
                        dst[l]=v;
                    }
                }
            }
            if(compensated) for(int l=0;l<3;++l) dst[l]+=low[l];
#endif
        }
    }
}
