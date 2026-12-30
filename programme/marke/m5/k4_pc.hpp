#pragma once
#include "k4_model.hpp"

// Lowest bit = first unknown. Bit 127 stores the constant after converting
// values at zero and the coordinate vectors to polynomial coefficients.
constexpr U C0=U(1)<<127;
inline U linear4(U v,int n){
    U a=(v&C0)?~v:v; return (a&(bit128(n)-1))|(v&C0);
}
struct Solve4 {
    U row[128]{};
    bool bad=false;
    bool add(U a){
        while(a){
            int i=loBit(a);
            if(i==127){bad=true;break;}
            if(!row[i]){row[i]=a;return true;}
            a^=row[i];
        }
        return false;
    }
    int solve(U *f,int n,int p,int &s)const{
        int u=0;
        assert(!bad&&n<127);
        for(int i=n-1;i>=0;i--){
            if(i==p-1)s=u;
            if(!row[i])f[i]=bit128(u++);
            else{
                f[i]=row[i]&C0;
                BITS(a,row[i]&~(C0|bit128(i)))f[i]^=f[loBit(a)];
            }
        }
        return u;
    }
};
using Word4=array<U,12>;
struct Frame4{
    const Layer &layer;
    Pair top[5]{};
    int k;
    Piv<v32> span;
    Frame4(const Layer& a,const vector<Pair>& basis,const v32 *r,int k0):layer(a),k(k0){
        for(int i=0;i<k;i++){
            BITS(b,r[i]){Pair x=basis[loBit(b)];top[i].chi^=x.chi;top[i].alt^=x.alt;}
            span.add(top[i].chi,unit(i));
        }
        assert(span.rank==k);
    }
    bool stable(const Lift& g,Matrix& Q)const{
        for(int i=0;i<k;i++){
            v32 x=layer.imagePair(g,top[i].chi);
            v32 y=span.project(x);
            if(x)return false;
            BITS(a,y)Q.col[loBit(a)]|=unit(i);
        }
        return true;
    }
};
struct PC4{
    const Base& b;
    int d,e,h,k,z,u,n,P,N,L;
    Word4 rel[12][12]{},im[12]{};
    U *slots[128],*top[64],*second[50];
    int n2;
    Solve4 eq;
    int kernel;
    int target=0;
    v32 eps[5]{};
    int weight(int i)const{return i<d?1:i<z?2:i<u?3:4;}
    // Relations of leading weight w, including the [W,W] constraints.
    template<typename Fun> void relations(int w,Fun op)const{
        if(w==2){
            for(int i=0;i<b.D;i++)op(b.rows[i],b.cols[i]);
            return;
        }
        for(int j=w==3?d:z;j<(w==3?z:u);j++){
            op(j,j);for(int i=0;i<d;i++)op(j,i);
        }
        if(w==4)for(int j=d;j<z;j++)for(int i=d;i<j;i++)op(j,i);
    }
    bool rhs(int j,int i)const{return i==j&&bool(eps[weight(i)]&unit(i));}
    bool mark(v32 l,v32 beta,int J){
        eps[1]=l;eps[2]=beta<<d;target=J;
        for(int w=3;w<=J;w++){
            int begin=w==3?z:u,len=w==3?h:k;
            for(v32 x=1;x<unit(len);x++){
                bool ok=true;
                relations(w,[&](int j,int i){
                    U a=-U(rhs(j,i));
                    BITS(v,x)a^=rel[j][i][begin+loBit(v)];
                    if(a)ok=false;
                });
                if(ok){assert(!eps[w]);eps[w]=x<<begin;}
            }
            if(!eps[w])return false;
        }
        return true;
    }
    // Bit-sliced digit of phi(word)/2^(w-1) - rhs, after all carries.
    U digit(const Word4& word,int w,int gap,bool old)const{
        U val[3];fill_n(val,gap+1,-U(old));
        for(int t=0;t<=gap;t++)BITS(a,eps[w+t]){
            U v=word[loBit(a)];
            for(int j=t;j<=gap;j++){U carry=v&val[j];val[j]^=v;v=carry;}
        }
        return val[gap];
    }
    int restrictMap(Solve4& f)const{
        int r=0;
        for(int i=0;i<u;i++){
            int w=weight(i);
            if(w<target)r+=f.add(linear4(digit(im[i],w,1,eps[w]&unit(i)),N));
        }
        return r;
    }
    explicit PC4(const Frame4& a):b(a.layer.b),d(b.d),e(b.e),h(b.h),k(a.k),
        z(d+e),u(z+h),n(u+k),P(0),N(0),L(0),n2(0){
        assert(n<=12&&k*b.D<64);
        auto set=[](Word4& v,int j,v32 mask){BITS(x,mask)v[j+loBit(x)]=~U(0);};
        for(int i=0;i<u;i++){
            int start=i<d?d:i<z?z:u;
            int stop=i<d?z:i<z?u:n;
            for(int j=start;j<stop;j++)slots[P++]=&im[i][j];
            if(i<z)for(int j=stop;j<(i<d?u:n);j++)second[n2++]=&im[i][j];
        }
        N=P;
        for(int m=0;m<b.D;m++){
            auto &w=rel[b.rows[m]][b.cols[m]];
            set(w,d,b.q[m]);
            for(int i=z;i<u;i++)slots[N++]=&w[i];
            for(int i=u;i<n;i++)top[L++]=&w[i];
        }
        for(int j=d;j<z;j++)for(int i=0;i<=d;i++){
            auto &w=rel[j][i==d?j:i];
            set(w,z,i==d?a.layer.S[j-d]:a.layer.B[i][j-d]);
            for(int l=u;l<n;l++)slots[N++]=&w[l];
        }
        for(int r=0;r<k;r++){
            for(int j=z;j<u;j++)for(int i=0;i<=d;i++)
                if(a.top[r].chi>>((j-z)*b.m+i)&1)rel[j][i==d?j:i][u+r]=~U(0);
            int l=0;
            for(int i=d;i<z;i++)for(int j=i+1;j<z;j++)
                if(a.top[r].alt>>(l++)&1)rel[j][i][u+r]=~U(0);
        }
        assert(N<127&&n2<=50&&L+n2<127);
    }
    // Weighted PC collection as in g_sechs.hpp (A4), extended to arbitrary
    // dimensions in degrees 3 and 4. Each bit lane is one assignment.
    void add(Word4& x,int i,U a)const{
        if(i>=u){x[i]^=a;return;}
        int end=i<d?u:i<z?z:i+1;
        U tail[12];
        for(int j=i+1;j<end;j++){tail[j]=x[j]&a;x[j]^=tail[j];}
        U both=x[i]&a;x[i]^=a;
        if(both)mul(x,rel[i][i],both,i<d?d:i<z?z:u);
        for(int j=i+1;j<end;j++)if(U y=tail[j]){
            add(x,j,y);
            mul(x,rel[j][i],y,j<d?d:(i<d&&j<z)?z:u);
        }
    }
    void mul(Word4& x,const Word4& y,U a=~U(0),int start=0)const{
        for(int i=start;i<n;i++)if(U t=y[i]&a)add(x,i,t);
    }
    Word4 pairword(int j,int i)const{
        auto x=rel[j][i];if(i!=j)x[j]=x[i]=~U(0);return x;
    }
    void diag(const Lift& g,const Matrix& Q){
        for(int i=0;i<n;i++){
            im[i]={};
            int start=i<d?0:i<z?d:i<u?z:u;
            auto& m=i<d?g.a->G:i<z?g.a->H:i<u?g.R:Q;
            BITS(a,m.col[i-start])im[i][start+loBit(a)]=~U(0);
        }
    }
    Word4 error(int j,int i)const{
        Word4 a=im[j],w{};
        mul(a,im[i],~U(0),i<d?0:d);
        if(i!=j){w=im[i];mul(w,im[j],~U(0),j<d?0:d);}
        for(int l=j<d?d:z;l<n;l++)if(U y=rel[j][i][l])
            mul(w,im[l],y,l<z?d:l<u?z:u);
        for(int l=j<d?z:u;l<n;l++)a[l]^=w[l];
        return a;
    }
    // Consistency. Only overlaps of three V letters can still fail.
    bool triples(){
        for(int i=P;i<N;i++)*slots[i]=bit128(i);
        for(int w=2;w<target;w++)relations(w,[&](int j,int i){
            eq.add(linear4(digit(rel[j][i],w,1,rhs(j,i)),N));
        });
        if(eq.bad)return false;
        for(int j=0;j<d;j++)for(int i=0;i<=j;i++)for(int r=0;r<=i;r++){
            auto a=pairword(j,i);add(a,r,~U(0));
            Word4 w{};w[j]=~U(0);mul(w,pairword(i,r));
            for(int y=u;y<n;y++)eq.add(linear4(a[y]^w[y],N));
            if(eq.bad)return false;
        }
        return true;
    }
    void first(U* out)const{
        int a=P;
        for(int m=0;m<b.D;m++){
            auto w=error(b.rows[m],b.cols[m]);
            for(int j=z;j<u;j++)out[a++]=linear4(w[j],N);
        }
        for(int j=d;j<z;j++)for(int i=0;i<=d;i++){
            auto w=error(j,i==d?j:i);
            for(int l=u;l<n;l++)out[a++]=linear4(w[l],N);
        }
        assert(a==N);
    }
    void last(U* out){
        U *ptr[48],diff[48];int cnt=0;
        auto adjust=[&](Word4& word,int w,bool bit){
            int l=loBit(eps[w+2]);assert(cnt<48);
            ptr[cnt]=&word[l];diff[cnt]=digit(word,w,2,bit);
            word[l]^=diff[cnt++];
        };
        for(int i=0;i<z;i++){
            int w=weight(i);if(w+2<=target)adjust(im[i],w,eps[w]&unit(i));
        }
        if(target==4)relations(2,[&](int j,int i){adjust(rel[j][i],2,rhs(j,i));});
        int a=0;
        for(int m=0;m<b.D;m++){
            auto w=error(b.rows[m],b.cols[m]);
            for(int j=u;j<n;j++)out[a++]=w[j];
        }
        for(int i=0;i<cnt;i++)*ptr[i]^=diff[i];
    }
    Solve4 idfixed;
    bool prepare(){
        if(!triples())return false;
        for(int i=0;i<n;i++)im[i][i]=~U(0);
        for(int i=0;i<P;i++)*slots[i]=bit128(i);
        U out[128];
        first(out);
        kernel=P-restrictMap(idfixed);
        assert(!idfixed.bad);
        for(int i=P;i<N;i++){
            assert(!(out[i]>>P));
            if(idfixed.add(out[i])){
                eq.add(bit128(i));kernel--;
            }
        }
        if(eq.bad)return false;
        for(int i=P;i<N;i++)idfixed.row[i]=eq.row[i];
        return true;
    }
    int fixed(const Lift& g,const Matrix& Q,U* forms,int& s){
        diag(g,Q);
        if(g.a->identity)return idfixed.solve(forms,N,P,s);
        for(int i=0;i<N;i++)*slots[i]=bit128(i);
        U out[128];
        first(out);
        Solve4 f=eq;
        restrictMap(f);
        for(int i=P;i<N;i++)f.add(out[i]);
        if(f.bad)return -1;
        return f.solve(forms,N,P,s);
    }
    // Cokernel of the last homogeneous system. Keep linear combinations of
    // output rows annihilating the last tails and all second-order shears.
    int quotient(v64 *proj,const U* forms){
        for(int i=0;i<N;i++)*slots[i]=(forms[i]&C0)?~U(0):0;
        for(int i=0;i<L;i++)*top[i]=bit128(i);
        for(int i=0;i<n2;i++)*second[i]=bit128(i+L);
        U out[64];last(out);
        for(int i=0;i<L;i++)*top[i]=0;
        for(int i=0;i<n2;i++)*second[i]=0;
        Piv<U> hmat;
        int m=0;
        for(int i=0;i<L;i++){
            U a=linear4(out[i],n2+L)&~C0;
            if(U y=hmat.add(a,bit128(i)))proj[m++]=v64(y);
        }
        return m;
    }
};
