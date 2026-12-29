// Wick coefficients for two spherical cuts on independent standard 3-vectors.
// E[exp(A.y+B.z) 1{|y|<x, |rho*y+s*z|<b}] has coefficient
// out[i][j][k] / (i! j! k!) at U^i V^j W^k, where U=A.A/2, V=B.B/2,
// W=A.B. The full-space factors are 1 at k=0 and 0 for k>0.
#pragma once

#include <algorithm>
#include <cmath>

namespace cf_cut {
namespace detail {
constexpr double pi=3.14159265358979323846;
constexpr double rsqrt2=0.70710678118654752440;
constexpr double fact[11]={1,1,2,6,24,120,720,5040,40320,362880,3628800};
constexpr double df[11]={1,3,15,105,945,10395,135135,2027025,34459425,654729075,13749310575.};
constexpr double bin[6][6]={{1},{1,1},{1,2,1},{1,3,3,1},{1,4,6,4,1},{1,5,10,10,5,1}};

inline double density(double x) {
    return 0.39894228040143267794*std::exp(-0.5*x*x);
}

// Plackett's correlation integral for the centered bivariate normal
// rectangle. Angle t=acos(correlation) removes the square-root endpoint.
// Limit each panel's aspect ratio to resolve the narrow nearly parallel case.
inline double box(double x,double y,double rho,double s) {
    constexpr double nodes[]={.12523340851146894,.3678314989981802,.5873179542866175,
                              .7699026741943047,.9041172563704748,.9815606342467192};
    constexpr double weights[]={.24914704581340297,.2334925365383549,.2031674267230659,
                              .16007832854334636,.10693932599531876,.04717533638651128};
    const double base=std::erf(x*rsqrt2)*std::erf(y*rsqrt2);
    const double d=.5*(x-y)*(x-y), b=x*y;
    double lo=std::atan2(s,rho), hi=pi*.5, sum=0;
    if (d+b*.5>38.) return base;
    while(hi>lo) {
        const double left=std::max(lo,.50*hi);
        const double mid=.5*(hi+left), h=.5*(hi-left);
        auto term=[&](double t) {
            double q=std::cos(t), w=1-q, v=1+q;
            if (s<.001 && w<1.e-6) w=2*std::sin(.5*t)*std::sin(.5*t);
            const double u=d/(v*w);
            return std::exp(-u-b/v)-std::exp(-u-b/w);
        };
        double v=0;
        for(int i=0;i<6;++i)
            v+=weights[i]*(term(mid-nodes[i]*h)+term(mid+nodes[i]*h));
        sum+=h*v;
        hi=left;
        if(hi<2.e-16 || d>38*hi*hi) break;
    }
    return base+sum/pi;
}

// For a radius x on the first surface and b on the second, z lies in
// |z+a*n| < b/s with n=y/x. Completing the square in z gives
// exp(V) P_3(lambda + V + a n.B) with lambda=a^2/2 and P the noncentral
// chi-square CDF. Its coefficients in V and n.B are
// h[l][q] = a^q d_lambda^q P_(3+2l)(lambda), before division by l! q!.
struct Face {
    double prob, delta;
    double h[5][10];
};
inline void face(double x,double y,double rho,double s,int degree,Face& out) {
    const double a=rho*x/s, b=y/s;
    // Compute the small difference before dividing by s.
    // At near-parallel cuts use 1-rho=s^2/(1+rho) so rounding in
    // rho*x is not magnified by the small conditional standard deviation.
    const double lo=s<.001 ? (y-x)/s+x*s/(1+rho) : (y-rho*x)/s;
    const double hi=(y+rho*x)/s;
    const double m=density(lo), p=density(hi), d=a*b;
    const double diff=d<.5 ? m*(-std::expm1(-2*d)) : m-p;
    out.prob=.5*(std::erf(lo*rsqrt2)+std::erf(hi*rsqrt2));
    out.delta=diff/a;
    if (!degree) return;
    auto& h=out.h;
    const int top=2*degree-1;
    h[0][0]=out.prob-out.delta;
    if (std::abs(lo)>14.) {
        for (int l=0;l<degree;++l) {
            h[l][0]=out.prob;
            for(int q=1;q<=top-2*l;++q) h[l][q]=0;
        }
        return;
    }
    if (a<2.5) {
        // Adjacent CDF differences D_l=P_(3+2l)-P_(5+2l) are scaled
        // modified spherical Bessel functions. Backward ratios are stable
        // near the origin. Anchor them at the analytic D_(-1).
        double D[10], ratio[10];
        double r=0;
        const double aa=a*a, bb=b*b;
        const int end=top+6+int(d);
        for(int l=end;l>=top-1;--l) r=bb/(2*l+5+aa*r);
        for(int l=top-2;l>=-1;--l) {
            r=bb/(2*l+5+aa*r);
            ratio[l+1]=r;
        }
        double v=out.delta;
        for(int l=0;l<top;++l) D[l]=v*=ratio[l];
        for(int l=1;l<degree;++l) h[l][0]=h[l-1][0]-D[l-1];
        for(int q=1;q<=top;++q) {
            for(int l=0;l<degree && l*2+q<=top;++l) h[l][q]=-a*D[l];
            for(int l=0;l<top-q;++l) D[l]=a*(D[l+1]-D[l]);
        }
        return;
    }
    // For a large displacement, avoid differences of nearly equal CDFs.
    // Differentiate P_3(lambda+a*t) and expand its two normal densities.
    // Their exponents vary by -a*t +/- b*(sqrt(a*a+2*a*t)-a).
    double e[10],f[10],g[10],r[10],v[10];
    e[0]=m; f[0]=p; r[0]=1; v[0]=diff;
    double u=1/a, q=b, prev=0;
    for(int k=0;k<top;++k) {
        if(k) {
            if(k>1) q*=double(3-2*k)*u/k;
            g[k]=k*q;
            double de=lo*e[k-1], df0=-hi*f[k-1];
            for(int j=2;j<=k;++j) {
                de+=g[j]*e[k-j];
                df0-=g[j]*f[k-j];
            }
            e[k]=de/k; f[k]=df0/k;
            r[k]=(1-2*k)*u*r[k-1]/k;
            v[k]=e[k]-f[k];
        }
        double term=v[k];
        for(int j=1;j<=k;++j) term+=r[j]*v[k-j];
        prev=e[k]+f[k]-term/d-2*u*prev;
        h[0][k+1]=-b*u*fact[k]*prev;
    }
    for(int l=1;l<degree;++l)
        for(int k=0;k<=top-2*l;++k) h[l][k]=h[l-1][k]+u*h[l-1][k+1];
}

using Poly=double[6][6];
using Array=double[6][6][6];

// Boundary flux A.n integrated over the sphere. The angular mean of
// exp((x A + t B).n) is sum_m (x^2 U + x t W + t^2 V)^m/(m! (2m+1)!!).
// A.d_A/x produces the factor (2i+k)/x.
inline void surface(double x, const Face& f, int degree, Array& val) {
    double power[11]={2*x*density(x)};
    for(int l=1;l<=2*degree;++l)power[l]=power[l-1]*x;
    for(int n=1;n<=degree;++n)
        for(int i=0;i<=n;++i)
            for(int j=0;j<=n-i;++j) {
                int k=n-i-j;
                if(2*i+k==0){val[n][i][j]=0; continue;}
                double t=0;
                for(int h=0;h<=j;++h)
                    t+=bin[j][h]*f.h[j-h][k+2*h]/df[i+k+h];
                val[n][i][j]=t*(2*i+k)*power[2*i+k]/(fact[i]*fact[j]*fact[k]);
            }
}

// Multiply a homogeneous polynomial of degree n-1 by a U+b V+c W.
inline void linear(Poly& p,int n,double a,double b,double c) {
    for(int i=n;i>=0;--i)
        for(int j=n-i;j>=0;--j)
            p[i][j]=(i ? a*p[i-1][j]:0)+(j ? b*p[i][j-1]:0)
                       +(i+j<n ? c*p[i][j]:0);
}

// Rotate the second boundary flux back to the original source coordinates
// by nested Horner evaluation of U', V', W'.
inline void combine(Array& dst, const Array& src,double rho,double s,int degree) {
    const double r=rho*rho, q=s*s, b=rho*s;
    Array w;
    w[0][0][0]=1;
    for(int n=1;n<=degree;++n) {
        Poly tmp, sum;
        for(int i=0;i<n;++i)for(int j=0;j<n-i;++j)w[n][i][j]=w[n-1][i][j];
        linear(w[n],n,2*b,-2*b,q-r);
        sum[0][0]=src[n][n][0];
        for(int d=1;d<=n;++d) {
            linear(sum,d,r,q,b);
            tmp[0][0]=src[n][n-d][d];
            for(int k=1;k<=d;++k) {
                linear(tmp,k,q,r,-b);
                const double z=src[n][n-d][d-k];
                for(int i=0;i<=k;++i)for(int j=0;j<=k-i;++j)
                    tmp[i][j]+=z*w[k][i][j];
            }
            for(int i=0;i<=d;++i)for(int j=0;j<=d-i;++j)sum[i][j]+=tmp[i][j];
        }
        for(int i=0;i<=n;++i)for(int j=0;j<=n-i;++j)dst[n][i][j]+=sum[i][j];
    }
}

inline void single(double x,int n,double* p) {
    const double z=x*x;
    double q=2*x*density(x);
    // For very short orthogonal radii the cumulative subtraction
    // loses even the sign of the high moments. Sum the positive tail.
    if(x<0.6) {
        for(int i=0;i<=n;++i) {
            q*=z/(2*i+3);
            double term=q;
            p[i]=term;
            for(int j=1;j<64;++j) {
                term*=z/(2*i+3+2*j);
                p[i]+=term;
                if(term<=1.e-17*p[i])break;
            }
        }
        return;
    }
    p[0]=std::erf(x*rsqrt2)-q;
    for(int i=1;i<=n;++i) {
        q*=z/(2*i+1);
        p[i]=p[i-1]-q;
    }
}
} // namespace detail

// Inputs: x,y > 0, sigma > 0, rho^2+sigma^2=1, 0 <= degree <= 5.
// Only cells i+j+k <= degree are touched. A signed rho is allowed.
inline void moments(double x,double y,double rho,double sigma,int degree,
                    double (&out)[6][6][6]) {
    using namespace detail;
    if(rho==0) {
        double ax[6],ay[6];
        single(x,degree,ax); single(y,degree,ay);
        for(int i=0;i<=degree;++i)for(int j=0;j<=degree-i;++j)
            for(int k=0;k<=degree-i-j;++k) out[i][j][k]=k?0:ax[i]*ay[j];
        return;
    }
    const double r=std::abs(rho);
    Face a,b;
    face(x,y,r,sigma,degree,a);
    face(y,x,r,sigma,degree,b);
    // Integration by parts in the radial Maxwell density reduces the
    // scalar integral to a normal rectangle and explicit boundary terms.
    out[0][0][0]=box(x,y,r,sigma)-2*(x*density(x)*a.prob+y*density(y)*b.prob)
                   +2*x*density(x)*a.delta;
    if(!degree) return;
    Array first,second;
    surface(x,a,degree,first);
    surface(y,b,degree,second);
    combine(first,second,r,sigma,degree);
    // Gaussian IBP: source Euler derivative = 2(U+V)F minus both fluxes.
    for(int n=1;n<=degree;++n)
        for(int i=0;i<=n;++i)for(int j=0;j<=n-i;++j) {
            const int k=n-i-j;
            double sum=(i?i*out[i-1][j][k]:0)+(j?j*out[i][j-1][k]:0);
            double sign=(rho<0 && k%2)?-1.:1.;
            out[i][j][k]=(sum-.5*sign*fact[i]*fact[j]*fact[k]*first[n][i][j])/n;
        }
}
} // namespace cf_cut
