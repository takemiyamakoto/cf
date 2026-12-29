// Analytic Gaussian integrals for products of up to two L=2 harmonics per
// state. Angular, spin and isospin contractions are supplied by solid.py.
#include <algorithm>
#include <cmath>
#include <cstddef>
#include "gaussian.cpp"

namespace {
struct Vec { double x,y,z; };
inline Vec read(const double* x){return {x[0],x[1],x[2]};}
inline Vec mul(const double* a,Vec x){
    return {a[0]*x.x+a[1]*x.y+a[2]*x.z, a[3]*x.x+a[4]*x.y+a[5]*x.z,
            a[6]*x.x+a[7]*x.y+a[8]*x.z};
}
inline double dot(Vec x,Vec y){return x.x*y.x+x.y*y.y+x.z*y.z;}
constexpr int size[6]={1,0,1,1,6,22};
using Cov=double[5][5];

template<int n>
inline double polynomial(const double* w, const Cov& z,const int* edges){
    if constexpr (n==0) return w[0];
    if constexpr (n==1) return 0.0;
    if constexpr (n==2) return w[0]*z[0][1]*z[0][1];
    if constexpr (n==3) return w[0]*z[0][1]*z[1][2]*z[2][0];
    double sum=0;
    for (int g=0;g<size[n];++g){
        double v=w[g];
        const int* p=edges+220*n+10*g;
        for(int i=0;i<n;++i) v*=z[p[2*i]][p[2*i+1]];
        sum+=v;
    }
    return sum;
}

template<int n>
inline double kinetic(const double* w,const Cov& z,const Cov& dz,const int* edges){
    double sum=0;
    for(int g=0;g<size[n];++g){
        const int* p=edges+220*n+10*g;
        double v=w[g], d=0;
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
inline double shifted(const double* w,const Cov& z,const double* r,double d,const int* edges){
    Cov zz;
    for(int i=0;i<n;++i)
        for(int j=0;j<i;++j)
            zz[j][i]=zz[i][j]=z[i][j]-d*r[i]*r[j];
    return polynomial<n>(w,zz,edges);
}

// Integral over a normalized scalar Gaussian with a new precision matrix.
// Only off-diagonal covariances enter since each individual H2 has trace zero.
template<int n>
inline double many(const double* w,const double* m,const double* shift,
                   const Vec* v,const int* edges){
    double c[9];
    const double det=inverse(m,shift,c);
    Cov z;
    for(int i=0;i<n;++i){
        const auto t=mul(c,v[i]);
        for(int j=0;j<i;++j) z[j][i]=z[i][j]=dot(v[j],t);
    }
    return inv32(det)*polynomial<n>(w,z,edges);
}

constexpr double x[5]={0.046910077030668,0.23076534494715845,0.5,
                       0.7692346550528415,0.953089922969332};
constexpr double wt[5]={0.11846344252809454,0.23931433524968324,0.28444444444444444,
                        0.23931433524968324,0.11846344252809454};

template<int n>
void integrate_one(int nl,const double* a,const double* b,const double* w,const int* mask,
                   const double* params,const double* diff,const double* shifts,
                   const int* edges,double* out){
    // For a ket with solid harmonics on orthogonal Jacobi axes, the
    // polynomial is harmonic in nine dimensions. Differentiate its overlap
    // with respect to free heat evolution to get the kinetic matrix element.
    double m[9], c[9];
    for(int k=0;k<9;++k)m[k]=a[k]+b[k];
    const double ov=inv32(inverse(a,b,c));
    Vec v[5],cv[5],bcv[5];
    Cov z,dz;
    for(int i=0;i<n;++i){
        v[i]=read(i<nl ? a+9+3*i : b+9+3*(i-nl));
        cv[i]=mul(c,v[i]);
        bcv[i]=mul(b,cv[i]);
        for(int j=0;j<i;++j){
            z[i][j]=z[j][i]=dot(v[j],cv[i]);
            double u=-dot(bcv[i],bcv[j]);
            if(i>=nl) u+=dot(v[i],bcv[j]);
            if(j>=nl) u+=dot(v[j],bcv[i]);
            dz[i][j]=dz[j][i]=2*u;
        }
    }
    double e=0;
    if(*mask&1){
        double tr=0;
        for (int k=0;k<9;k+=3)tr+=bilinear(a+k,c,b+k);
        double norm=polynomial<n>(w,z,edges);
        out[0]+=ov*norm;
        e=params[0]*(3*tr*norm+kinetic<n>(w,z,dz,edges));
        out[2]+=many<n>(w,m,shifts+108,v,edges);
    }
    for(int k=0;k<6;++k){
        if(!(*mask&(1<<(k+1))))continue;
        const Vec axis=read(diff+3*k);
        const double q=dot(axis,mul(c,axis));
        double r[5];
        for(int i=0;i<n;++i)r[i]=dot(cv[i],axis);
        for(int h=0;h<2;++h){
            const double lam=params[5+h],u=1/(1+lam*q);
            e+=params[2+h]*u*std::sqrt(u)*shifted<n>(w+6*(1+6*h+k),z,r,lam*u,edges);
        }
        // The regulator on S12 r^2 is a rank-one precision update. The
        // pair vector itself supplies the final quadratic vertex.
        const double u=1/(1+params[9]*q);
        for(int i=0;i<n;++i)z[i][n]=z[n][i]=r[i]*u;
        r[n]=0;
        e+=params[8]*u*std::sqrt(u)*shifted<n+1>(w+138+22*k,z,r,params[9]*u,edges);
        if(*mask&(1<<(7+k))){
            // Coulomb integral after the substitution t=sqrt(a*q/(1+a*q)).
            // The polynomial in t has degree <=2n, hence exact Gauss integration.
            double p=0;
            for(int j=0;j<5;++j)
                p+=wt[j]*shifted<n>(w+6*(13+k),z,r,x[j]*x[j]/q,edges);
            e+=params[1]*std::sqrt(2/(pi*q))*p;
        }
    }
    out[1]+=ov*e;
    for(int k=0;k<4;++k){
        if(!(*mask&(1<<(13+k)))) continue;
        for(int j=0;j<3;++j)
            out[1]+=params[4]*many<n>(w+6*(19+k),m,shifts+9*(3*k+j),v,edges);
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
        const double* a=states+std::size_t(i)*24*15;
        for(int j=0;j<=i;++j){
            const double* b=states+std::size_t(j)*24*15;
            const int k=24*(labels[i]*types+labels[j]);
            auto calc=routines.begin()[order[i]+order[j]];
            auto dst=result+3*(std::size_t(i)*n+j);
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
        }
    }
}
