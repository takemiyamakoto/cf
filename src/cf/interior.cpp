// Weak four-body integrals on the intersection of two cluster domains.
// Reuse the Jacobi and Wick conventions of the unrestricted solver.
#include "solid.cpp"
#include "cut_moments.hpp"

namespace interior {
using Matrix = double[9];
constexpr int step[4]={0,36,6,1};
using Edge = double[4];
inline Vec times(Vec v, double a){return {a*v.x,a*v.y,a*v.z};}
inline Vec minus(Vec u,Vec v){return {u.x-v.x,u.y-v.y,u.z-v.z};}
inline void outer(double* out, Vec p,Vec q) {
    double a[]={p.x,p.y,p.z}, b[]={q.x,q.y,q.z};
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) out[3*i+j]=a[i]*b[j];
}

struct Region {
    // Conditional covariance plus a polynomial in three formal contractions.
    // The complement of one/two standardized axes is an ordinary Gaussian.
    Matrix base[4];
    double moment[6][6][6];
    int terms;
    double value(int k) const { return moment[k/36][k/6%6][k%6]; }

    void init(const double* c, const double* cuts, int degree) {
        std::copy_n(c,9,base[0]);
        Vec dir[2],axis[2];
        double radius[2];
        int m=0;
        for(int k=0;k<2;++k) {
            const auto* row=cuts+4*k;
            if(!row[3])continue;
            Vec a=read(row), u=mul(c,a);
            double s=std::sqrt(dot(a,u));
            if(row[3]>=11*s)continue;
            dir[m]=times(a,1/s); axis[m]=times(u,1/s); radius[m++]=row[3]/s;
        }
        terms=1;
        moment[0][0][0]=1;
        if(!m)return;
        Vec u=axis[0];
        double r=radius[0],rho=0,sigma=0;
        if(m==2) {
            rho=dot(dir[0],axis[1]);
            Vec p=minus(dir[1],times(dir[0],rho));
            Vec q=mul(c,p);
            sigma=std::sqrt(std::max(0.,dot(p,q)));
            if(sigma<1.e-10){
                r=std::min(r,radius[1]);
                m=1;
            }else{
                Vec v=times(q,1/sigma);
                outer(base[2],v,v);
                outer(base[3],u,v);
                Matrix other;
                outer(other,v,u);
                for(int k=0;k<9;++k) {
                    base[3][k]+=other[k];
                    base[0][k]-=base[2][k];
                }
            }
        }
        outer(base[1],u,u);
        for(int k=0;k<9;++k) base[0][k]-=base[1][k];
        if(m==2){
            terms=4;
            cf_cut::moments(r,radius[1],rho,sigma,degree,moment);
            return;
        }
        terms=2;
        // Lower gamma P(k+3/2,r²/2). Use a positive series for small
        // arguments instead of subtracting nearly equal terms.
        double z=0.5*r*r;
        double mass=std::sqrt(2/pi)*r*std::exp(-z);
        double p=std::erf(r/std::sqrt(2.))-mass;
        for(int k=0;k<=degree;++k){
            mass*=z/(k+1.5);
            if(z<k+1.5){
                double t=mass;
                p=t;
                for(int j=1;j<64;++j){
                    t*=z/(k+1.5+j);
                    p+=t;
                    if(t<1.e-17*p)break;
                }
            }
            moment[k][0][0]=p;
            p-=mass;
        }
    }
    template<int d> inline double fold(const Edge* z,int n,int index) const {
        if constexpr (d==0) return value(index);
        else {
            double total=0;
            for(int k=0;k<n;++k) total+=(*z)[k]*fold<d-1>(z+1,n,index+step[k]);
            return total;
        }
    }
    template<int d> inline double avg(const Edge* z,int index=0) const {
        if(terms==4) return fold<d>(z,4,index);
        if(terms==1){
            double p=1;
            for(int i=0;i<d;++i)p*=z[i][0];
            return p;
        }
        double a[6]={1,0,0,0,0,0};
        for(int i=0;i<d;++i){
            for(int j=i+1;j>0;--j)a[j]=a[j]*z[i][0]+a[j-1]*z[i][1];
            a[0]*=z[i][0];
        }
        double x=0;
        for(int i=0;i<=d;++i)x+=a[i]*moment[index/36+i][0][0];
        return x;
    }
};

// Compute a contracted Wick graph under a cut. For kinetic energy replace one
// covariance line at a time by the two-gradient contraction. The physical
// domain stays fixed throughout this calculation.
template<int n, bool weak>
void graphs(int nl,const double* a,const double* b,const Vec* v,
            const double* c,const double* cuts,const int* edges,
            double scale,double* dst,double* grad=nullptr) {
    if constexpr(n==1) return;
    Region r;
    r.init(c,cuts,n+int(weak));
    Vec cv[4][5];
    double tr[4];
    Edge z[5][5];
    for(int k=0;k<r.terms;++k){
        for(int i=0;i<n;++i){
            cv[k][i]=mul(r.base[k],v[i]);
            for(int j=0;j<i;++j) z[j][i][k]=z[i][j][k]=dot(v[j],cv[k][i]);
        }
        if constexpr(weak){
            tr[k]=0;
            for(int l=0;l<9;l+=3) tr[k]+=3*bilinear(a+l,r.base[k],b+l);
        }
    }
    Edge lines[6];
    for(int g=0;g<size[n];++g){
        const int* p=edges+220*n+10*g;
        for(int i=0;i<n;++i)
            std::copy_n(z[p[2*i]][p[2*i+1]],r.terms,lines[i]);
        double val;
        if constexpr(n==0)val=r.moment[0][0][0];
        else val=r.avg<n>(lines);
        dst[g]+=scale*val;
        if constexpr(weak){
            std::copy_n(tr,r.terms,lines[n]);
            double t=r.avg<n+1>(lines);
            if constexpr(n>=2){
                for(int h=0;h<n;++h){
                    const int i=p[2*h],j=p[2*h+1];
                    const Vec vi=mul(i<nl?b:a,v[i]),vj=mul(j<nl?b:a,v[j]);
                    // Missing line when both gradients hit a harmonic.
                    if((i<nl)!=(j<nl)){
                        std::copy_n(lines[n-1],r.terms,lines[h]);
                        t+=dot(v[i],v[j])*r.avg<n-1>(lines);
                        if(h!=n-1)std::copy_n(z[i][j],r.terms,lines[h]);
                    }
                    // Terms linear in the covariance when one gradient
                    // hits an exponential and the other a harmonic.
                    for(int k=0;k<r.terms;++k)
                        lines[h][k]=-dot(vi,cv[k][j])-dot(vj,cv[k][i]);
                    t+=r.avg<n>(lines);
                    // Both gradients hit exponentials. Attach the two
                    // legs of X^T A B X to the ends of the omitted line.
                    for(int k=0;k<r.terms;++k){
                        const Vec l=mul(b,mul(a,cv[k][i])),m=mul(a,mul(b,cv[k][i]));
                        for(int q=0;q<r.terms;++q)
                            lines[h][q]=dot(l,cv[q][j])+dot(m,cv[q][j]);
                        t+=r.avg<n>(lines,step[k]);
                    }
                    std::copy_n(z[i][j],r.terms,lines[h]);
                }
            }
            grad[g]+=scale*t;
        }
    }
}

inline void update(const double* c,Vec v,double u,double* result){
    outer(result,v,v);
    for(int i=0;i<9;++i)result[i]=c[i]-u*result[i];
}

template<int n>
void terms(int nl,const double* a,const double* b,int mask,const double* cuts,
           const double* params,const double* diff,const double* shifts,
           const int* edges,int nq,const double* quad,double* values){
    double m[9],c[9],post[9];
    for(int k=0;k<9;++k) m[k]=a[k]+b[k];
    const double ov=inv32(inverse(a,b,c));
    Vec v[5];
    for(int i=0;i<n;++i)v[i]=read(i<nl?a+9+3*i:b+9+3*(i-nl));
    // Positive precision updates can only reduce radial variances.
    bool clipped=false;
    for(int i=0;i<2;++i) {
        const double* q=cuts+4*i;
        if(q[3] && q[3]*q[3]<121*bilinear(q,c,q))clipped=true;
    }
    constexpr double empty[8]={};
    if(!clipped)cuts=empty;
    if(mask&1)graphs<n,true>(nl,a,b,v,c,cuts,edges,ov,values+270,values);
    for(int i=0;i<size[n];++i)values[i]*=params[0];
    for(int k=0;k<6;++k){
        if(!(mask&(1<<(1+k))))continue;
        Vec d=read(diff+3*k),l=mul(c,d);
        double q=dot(d,l);
        for(int h=0;h<2;++h){
            double lam=params[5+h],u=1/(1+lam*q);
            update(c,l,lam*u,post);
            graphs<n,false>(nl,a,b,v,post,cuts,edges,ov*params[2+h]*u*std::sqrt(u),values+6*(1+k+6*h));
        }
        double u=1/(1+params[9]*q);
        v[n]=d;
        update(c,l,params[9]*u,post);
        graphs<n+1,false>(nl,a,b,v,post,cuts,edges,ov*params[8]*u*std::sqrt(u),values+138+22*k);
        if(mask&(1<<(7+k))){
            double weight=ov*params[1]*std::sqrt(2/(pi*q));
            for(int j=0;j<(clipped?nq:5);++j){
                double z=clipped?quad[2*j]:x[j],mass=clipped?quad[2*j+1]:wt[j];
                update(c,l,z*z/q,post);
                graphs<n,false>(nl,a,b,v,post,cuts,edges,weight*mass,values+6*(13+k));
            }
        }
    }
    for(int k=0;k<4;++k){
        if(!(mask&(1<<(13+k))))continue;
        for(int h=0;h<3;++h){
            double s=inv32(inverse(m,shifts+9*(3*k+h),post));
            graphs<n,false>(nl,a,b,v,post,cuts,edges,s*params[4],values+6*(19+k));
        }
    }
}
}  // namespace interior

// Single spatial probe, before spin weights. For independent integral checks.
extern "C" void probe(int nl,int nr,const double* a,const double* b,const double* cuts,
                      const double* params,const double* diff,const double* shifts,
                      const int* edges,int nq,const double* quad,double* values){
    const auto kernels={&interior::terms<0>,&interior::terms<1>,&interior::terms<2>,
                        &interior::terms<3>,&interior::terms<4>};
    kernels.begin()[nl+nr](nl,a,b,(1<<17)-1,cuts,params,diff,shifts,edges,nq,quad,values);
}


// A single geometry can occur for several charge and spin components.
// Accumulate signed permutations and operator components with two words.
#include "twoword.cpp"
extern "C" void interior_batch(int worker,int stride,int n,int types,int start,int count,
                    const double* states,const int* labels,const int* order,
                    const double* params,const double* diff,const double* shifts,
                    const int* edges,const double* weights,const int* active,double* result,
                    const int* ptr,const int* ids,const int* offsets,const int* index,
                    const double* domains,int nq,const double* quad) {
    const auto kernels={&interior::terms<0>,&interior::terms<1>,&interior::terms<2>,
                        &interior::terms<3>,&interior::terms<4>};
    for(int i=start+worker;i<count;i+=stride){
        const int first=ptr[i],bra=ids[first];
        const auto* a=states+std::size_t(bra)*360;
        for(int j=0;j<=i;++j){
            const int ket=ids[ptr[j]];
            auto calc=kernels.begin()[order[bra]+order[ket]];
            int num=0,keys[64];
            double* positions[64];
            Wide norm[64]={},ham[64]={};
            for(int r=first;r<ptr[i+1];++r){
                for(int s=ptr[j];s<ptr[j+1];++s){
                    if(i==j && s>r) continue;
                    const int x=ids[r],y=ids[s];
                    keys[num]=24*(labels[x]*types+labels[y]);
                    positions[num++]=result+4*(std::size_t(std::max(x,y))*n+std::min(x,y));
                }
            }
            double cuts[8];
            std::copy_n(domains+std::size_t(bra)*96,4,cuts);
            for(int p=0;p<24;++p){
                int mask=0;
                for(int q=0;q<num;++q) mask|=active[keys[q]+p];
                if(!mask) continue;
                std::copy_n(domains+std::size_t(ket)*96+4*p,4,cuts+4);
                double values[276]={};
                calc(order[bra],a,states+std::size_t(ket)*360+15*p,mask,cuts,
                     params,diff,shifts,edges,nq,quad,values);
                for(int q=0;q<num;++q) {
                    const int u=keys[q]+p;
                    const double* w=weights+std::size_t(u)*270;
                    for(int l=offsets[u];l<offsets[u+1];++l){
                        const int ix=index[l];
                        ham[q]+=Wide(w[ix])*values[ix];
                        if(ix<6) norm[q]+=Wide(w[ix])*values[270+ix];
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
