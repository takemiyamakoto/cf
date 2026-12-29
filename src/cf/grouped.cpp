// Reuse spatial integrals for spin and charge components with the same
// Gaussian axes. We contract graph values with the original sparse weights.
#define CF_WIDE
#define CF_PAIRED
#include "solid.cpp"
namespace {
template<int n>
inline void graphs(const Cov& z, const int* edges, Real scale, Real* out) {
    for(int g=0;g<size[n];++g) {
        const int* p=edges+220*n+10*g;
        Real v=scale;
        for(int i=0;i<n;++i) v*=z[p[2*i]][p[2*i+1]];
        out[g]+=v;
    }
}

template<int n>
inline void changed(const Cov& z,const Real* r,Real d,const int* edges,Real scale, Real* out) {
    Cov q;
    for(int i=0;i<n;++i)
        for(int j=0;j<i;++j)
            q[j][i]=q[i][j]=z[i][j]-d*r[i]*r[j];
    graphs<n>(q,edges,scale,out);
}

template<int n>
void terms(int nl, const Real* a, const Real* b, int mask, const double* params,
           const double* diff, const double* shifts, const int* edges, Real* values){
    Real m[9], c[9];
    for(int k=0;k<9;++k) m[k]=a[k]+b[k];
    const Real ov=inv32(inverse(a,b,c));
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
    if(mask&1){
        Real tr=0;
        for(int k=0;k<9;k+=3) tr+=bilinear(a+k,c,b+k);
        for(int g=0;g<size[n];++g) {
            const int* p=edges+220*n+10*g;
            Real s=ov,d=0;
            for(int k=0;k<n;++k){
                const int i=p[2*k],j=p[2*k+1];
                d=d*z[i][j]+s*dz[i][j];
                s*=z[i][j];
            }
            values[270+g]=s;
            values[g]=params[0]*(3*tr*s+d);
        }
    }
    for(int k=0;k<6;++k){
        if(!(mask&(1<<(k+1)))) continue;
        const Vec axis=read(diff+3*k);
        const Real q=dot(axis,mul(c,axis));
        Real r[5];
        for(int i=0;i<n;++i)r[i]=dot(cv[i],axis);
        for(int h=0;h<2;++h){
            const Real lam=params[5+h], u=1/(1+lam*q);
            changed<n>(z,r,lam*u,edges,ov*params[2+h]*u*root(u),values+6*(1+6*h+k));
        }
        const Real u=1/(1+params[9]*q);
        for(int i=0;i<n;++i) z[i][n]=z[n][i]=r[i]*u;
        r[n]=0;
        changed<n+1>(z,r,params[9]*u,edges,ov*params[8]*u*root(u),values+138+22*k);
        if(mask&(1<<(7+k))){
            const Real weight=ov*params[1]*root(2/(pi*q));
            for(int j=0;j<5;++j)
                changed<n>(z,r,x[j]*x[j]/q,edges,weight*wt[j],values+6*(13+k));
        }
    }
    for(int k=0;k<4;++k){
        if(!(mask&(1<<(13+k)))) continue;
        for(int j=0;j<3;++j){
            Real inverse_matrix[9];
            const Real det=inverse(m,shifts+9*(3*k+j),inverse_matrix);
            Cov q;
            for(int i=0;i<n;++i){
                const auto t=mul(inverse_matrix,v[i]);
                for(int h=0;h<i;++h) q[h][i]=q[i][h]=dot(v[h],t);
            }
            graphs<n>(q,edges,inv32(det)*params[4],values+6*(19+k));
        }
    }
}
}

extern "C" void grouped(int worker,int stride,int n,int types,int start,int count,
                         const double* states,const int* labels,const int* order,
                         const double* params,const double* diff,const double* shifts,
                         const int* edges,const double* weights,const int* active,double* result,
                         const int* ptr,const int* ids,const int* offsets,const int* index) {
    const auto routines={&terms<0>,&terms<1>,&terms<2>,&terms<3>,&terms<4>};
    for(int i=start+worker;i<count;i+=stride){
        const int first=ptr[i],bra=ids[first];
        Real a[15];
        std::copy_n(states+std::size_t(bra)*360,15,a);
        for(int j=0;j<=i;++j){
            const int ket=ids[ptr[j]];
            auto calc=routines.begin()[order[bra]+order[ket]];
            int num=0,keys[64];
            double* positions[64];
            Real norm[64]={},ham[64]={};
            for(int r=first;r<ptr[i+1];++r){
                for(int s=ptr[j];s<ptr[j+1];++s){
                    if(i==j && s>r) continue;
                    const int x=ids[r],y=ids[s];
                    keys[num]=24*(labels[x]*types+labels[y]);
                    positions[num++]=result+4*(std::size_t(std::max(x,y))*n+std::min(x,y));
                }
            }
            for(int p=0;p<24;++p){
                int mask=0;
                for(int q=0;q<num;++q) mask |=active[keys[q]+p];
                if(!mask) continue;
                Real b[15], values[276]={};
                std::copy_n(states+std::size_t(ket)*360+15*p,15,b);
                calc(order[bra],a,b,mask,params,diff,shifts,edges,values);
                for(int q=0;q<num;++q) {
                    const int u=keys[q]+p;
                    const double* w=weights+std::size_t(u)*270;
                    for(int l=offsets[u];l<offsets[u+1];++l){
                        const int ix=index[l];
                        ham[q]+=w[ix]*values[ix];
                        if(ix<6) norm[q]+=w[ix]*values[270+ix];
                    }
                }
            }
            for(int q=0;q<num;++q){
                auto dst=positions[q];
                dst[0]=norm[q].hi; dst[1]=ham[q].hi;
                dst[2]=norm[q].lo; dst[3]=ham[q].lo;
            }
        }
    }
}
