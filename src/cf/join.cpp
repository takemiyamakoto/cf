// Small open-channel systems after elimination of microscopic configurations.
#include <algorithm>
#include <cmath>
#include <vector>
#include "twoword.cpp"

extern "C" int definite(int n,Wide* a,double* minimum) {
    *minimum=1;
    for(int j=0;j<n;++j){
        Wide value=a[j*n+j];
        for(int k=0;k<j;++k) value=value-a[j*n+k]*a[j*n+k];
        if(!std::isfinite(value.hi) || value.hi<=0){
            *minimum=value.hi;
            return j+1;
        }
        *minimum=std::min(*minimum,value.hi/a[j*n+j].hi);
        a[j*n+j]=root(value);
        for(int i=j+1;i<n;++i){
            Wide b=a[i*n+j];
            for(int k=0;k<j;++k) b=b-a[i*n+k]*a[j*n+k];
            a[i*n+j]=b/a[j*n+j];
        }
    }
    return 0;
}

extern "C" int series(int n,int p,int count,const Wide* a,const Wide* edge,Wide* result) {
    std::vector<Wide> lu(a,a+n*n), x(n*p*count);
    std::vector<int> piv(n);
    for(int j=0;j<n;++j) {
        int m=j;
        for(int i=j+1;i<n;++i)
            if(std::abs(lu[i*n+j].hi)>std::abs(lu[m*n+j].hi)) m=i;
        piv[j]=m;
        if(m!=j) for(int k=0;k<n;++k) std::swap(lu[j*n+k],lu[m*n+k]);
        if(!std::isfinite(lu[j*n+j].hi) || lu[j*n+j].hi==0) return j+1;
        for(int i=j+1;i<n;++i){
            Wide h=lu[i*n+j]/lu[j*n+j];
            lu[i*n+j]=h;
            for(int k=j+1;k<n;++k) lu[i*n+k]=lu[i*n+k]-h*lu[j*n+k];
        }
    }
    std::copy_n(edge,n*p,x.data());
    for(int q=0;q<count;++q) {
        Wide* y=x.data()+q*n*p;
        for(int i=1;i<=q;++i){
            const Wide* m=a+i*n*n;
            const Wide* prev=y-i*n*p;
            for(int r=0;r<n;++r)
                for(int k=0;k<n;++k)
                    for(int t=0;t<p;++t) y[r*p+t]=y[r*p+t]-m[r*n+k]*prev[k*p+t];
        }
        for(int j=0;j<n;++j)
            for(int t=0;t<p;++t) std::swap(y[j*p+t],y[piv[j]*p+t]);
        for(int i=0;i<n;++i)
            for(int k=0;k<i;++k)
                for(int t=0;t<p;++t) y[i*p+t]=y[i*p+t]-lu[i*n+k]*y[k*p+t];
        for(int i=n-1;i>=0;--i) {
            for(int k=i+1;k<n;++k)
                for(int t=0;t<p;++t) y[i*p+t]=y[i*p+t]-lu[i*n+k]*y[k*p+t];
            for(int t=0;t<p;++t) y[i*p+t]=y[i*p+t]/lu[i*n+i];
        }
        for(int i=0;i<p;++i)
            for(int j=0;j<p;++j){
                Wide v;
                for(int k=0;k<n;++k) v+=edge[k*p+i]*y[k*p+j];
                result[q*p*p+i*p+j]=v;
            }
    }
    return 0;
}
