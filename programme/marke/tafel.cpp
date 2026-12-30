#include "marke.hpp"
#include "eltern2.hpp"
using namespace Alt;
z binom[15][8];
struct Universal{
    const Parent& p;
    const Points& T;
    Square sq;
    Square::Table table;
    w basic[15][24]={};
    Universal(const Parent& p0,const Points& t):p(p0),T(t),sq(t,p.e){
        for(int i=0;i<p.t;i++)for(int j=0;j<=p.d;j++)for(int a=0;a<p.e;a++)
            if(p.syn[i]>>(j*p.e+a)&1)sq.rows[j][1<<a]|=1u<<i;
        sq.expand();table.build(sq,p.q);
        for(int x=0;x<(1<<p.d);x++)assert(table.q[x]==p.value[x]);
        for(int j=0;j<p.e;j++)for(int l=0;l<T.D;l++){
            u x=T.v[l];
            for(u i=x;i;i&=i-1)for(u y=sq.B(x,1<<j)^sq.S(1<<j);y;y&=y-1)
                basic[bit0(y)][j*p.d+bit0(i)]^=w(1)<<l;
        }
    }
    w middle(w g)const{
        u eq[6]={};
        for(int i=0;i<T.D;i++){
            u x=T.v[i];
            u a=p.value[x]|(p.value[act(g,p.d,x)]<<p.e);
            while(a&((1u<<p.e)-1)){
                int j=bit0(a);
                if(!eq[j]){eq[j]=a;a=0;break;}
                a^=eq[j];
            }
            assert(!a);
        }
        w m=0;
        for(int i=0;i<p.e;i++){
            u v=1u<<i;
            while(v&((1u<<p.e)-1)){assert(eq[bit0(v)]);v^=eq[bit0(v)];}
            m|=w(v>>p.e)<<(i*p.e);
        }
        assert(inv(m,p.e));return m;
    }
};
struct Check{
    const Universal& U;
    const Points& T;
    const Parent& p;
    const Image P;
    int d,e,t,D,L;
    w a;
    // TC on the space of scalar solutions; J and C are in grid coordinates.
    u TC[14]={};
    w C[14]={},J[14][24]={};
    int fixed=0;
    vector<u> ker;
    Check(const Universal& u0,w g):U(u0),T(U.T),p(U.p),P(T,g),d(p.d),e(p.e),t(p.t),D(T.D),L(d*e),a(U.middle(g)){
        u sy[14]={};
        for(int j=0;j<=d;j++)for(int l=0;l<e;l++){
            u w0=col(a,e,l);
            u v=j==d?U.sq.S(w0):U.sq.B(col(g,d,j),w0);
            for(;v;v&=v-1)sy[bit0(v)]|=1u<<(j*e+l);
        }
        Upper<u,16> diff;
        u rows[14]={};
        for(int j=0;j<t;j++){
            for(int i=0;i<t;i++)if(sy[j]&(p.syn[i]&-p.syn[i]))TC[j]|=1u<<i;
            assert(applyCols(p.syn.data(),TC[j])==sy[j]);diff.add(TC[j]);
            for(u y=TC[j]^(1u<<j);y;y&=y-1)rows[bit0(y)]^=1u<<j;
            for(u y=TC[j];y;y&=y-1)for(int l=0;l<L;l++)J[j][l]^=U.basic[bit0(y)][l];
        }
        assert(diff.rank==t);
        diff={};for(int i=0;i<t;i++)diff.add(rows[i]);
        ker=diff.kernel(t);fixed=ker.size();
        if(g!=eye(d)){
            u tag[36]={};U.table.shift(U.sq,P,a,tag);
            for(int i=0;i<D;i++)for(u y=tag[i];y;y&=y-1)C[bit0(y)]^=w(1)<<i;
        }
    }
    Quotient quotient(int h,w R)const{
        Quotient m;
        for(int j=0;j<h;j++){
            for(int l=0;l<e;l++)m.b.add(z(T.part(p.q,l))<<(D*j));
            for(int i=0;i<D;i++){
                z v=z(P.actD[i])<<(D*j);
                for(u b=col(R,h,j);b;b&=b-1)v^=z(1)<<(D*bit0(b)+i);
                m.b.add(v);
            }
        }
        m.finish(h*D);
        return m;
    }
    // With R=1, first average over the shear, then count planes in its
    // kernel. Use the orthogonal space instead if its dimension is smaller.
    z trivial(int h)const{
        if(fixed<h)return 0;
        auto Q=quotient(1,1);
        int f=Q.f;
        if(!f)return binom[fixed][h];
        assert(f*fixed<=128);
        Upper<z,128> H;
        z shift=0,y[24]={};
        for(int i=0;i<fixed;i++)for(u l=ker[i];l;l&=l-1){
            int k=bit0(l);
            shift^=Q(C[k])<<(f*i);
            for(int j=0;j<L;j++)y[j]^=Q(J[k][j])<<(f*i);
        }
        vector<z> basis;
        for(int i=0;i<L;i++)if(H.add(y[i]))basis.push_back(y[i]);
        int r=H.rank;
        if(fixed==h)return H.reduce(shift)?0:z(1)<<(f*h-r);
        if(fixed==h+1&&r>10){
            // Contributions of rank 0 and 1. Each nonzero row direction
            // determines a subspace of rank at most one with 2^f elements.
            z num=0;
            for(u x=1;x<(1u<<fixed);x++){
                z v=0;
                for(u b=x;b;b&=b-1)v^=z(1)<<(f*bit0(b));
                auto A=H;
                for(int j=0;j<f;j++)A.add(v<<j);
                if(!A.reduce(shift))num+=z(1)<<(r+f-A.rank);
            }
            return exact(product(num,z(1)<<(f*h)),z(1)<<r);
        }
        bool dual=f*fixed-r<r;
        if(dual)basis=H.kernel(f*fixed);
        int len=basis.size();assert(len<=24);
        z x=dual?0:shift;
        sw ans=0;
        for(u a0=0;a0<(1u<<len);a0++){
            if(a0)x^=basis[bit0(a0)];
            u row[32]={};int k=0;
            z v=x;
            for(int j=0;j<fixed;j++,v>>=f){
                u b=u(v)&((1u<<f)-1);
                while(b){
                    if(!row[bit0(b)]){row[bit0(b)]=b;k++;break;}
                    b^=row[bit0(b)];
                }
                if(k>(dual?h:fixed-h))break;
            }
            if(dual){
                if(k<=h)ans+=(parity(x&shift)?-1:1)*sw(binom[fixed-k][h-k]);
            }else if(k<=fixed-h)ans+=sw(binom[fixed-k][h]);
        }
        assert(ans>=0);
        if(dual)return z(ans);
        return exact(product(z(ans),z(1)<<(f*h)),z(1)<<r);
    }
    z forced(int h)const{
        assert(h==t);
        w r=0;
        for(int i=0;i<h;i++)r|=w(TC[i])<<(i*h);
        auto Q=quotient(h,transpose(r,h));
        z y[24]={},c=0;
        for(int i=0;i<t;i++){
            c^=z(C[i])<<(D*i);
            for(int l=0;l<L;l++)y[l]^=z(J[i][l])<<(D*i);
        }
        Big G;
        for(int i=0;i<L;i++)G.add(Q(y[i]));
        return G.add(Q(c))?0:(z(1)<<(Q.f-G.rank));
    }
    z other(int h,const Cls& cls,bool test)const{
        w R=cls.mat;
        Upper<u,8> b;
        for(int i=0;i<h;i++)b.add(col(R,h,i)^(1u<<i));
        if(b.rank>t-fixed||h-b.rank>fixed)return 0;
        // Intertwining equation T_g X_i = sum_j R_ij X_j.
        Small m;
        for(int i=0;i<h;i++)for(int j=0;j<t;j++){
            w x=0;
            for(int k=0;k<t;k++)if(TC[k]>>j&1)x^=w(1)<<(i*t+k);
            for(int k=0;k<h;k++)if(col(R,h,k)>>i&1)x^=w(1)<<(k*t+j);
            m.add(x);
        }
        auto v=m.kernel(h*t);
        vector<z> Y(v.begin(),v.end());
        Family F(h,t,Y);
        if(!F.nonempty())return 0;
        auto Q=quotient(h,R);
        Pencil M(F,L,Q.f);
        for(int j=0;j<F.n;j++){
            z cols[25]={};
            for(w x=v[j];x;x&=x-1){
                int k=bit0(x),l=k%t,offset=(k/t)*D;
                for(int u0=0;u0<L;u0++)cols[u0]^=z(J[l][u0])<<offset;
                cols[L]^=z(C[l])<<offset;
            }
            for(int l=0;l<=L;l++)M.ts[l][j]=Q(cols[l]);
        }
        return exact(product(cls.size,M.sum(test)),gl(h));
    }
    z count(int h,bool test)const{
        if(h==t)return forced(h);
        z val=trivial(h);
        if(fixed<t)for(auto& cls:glclasses[h])if(cls.mat!=eye(h))plusEq(val,other(h,cls,test));
        return val;
    }
};
int main(int argc,char**argv){
    assert(argc==3);
    int order=stoi(argv[1]),step=stoi(argv[2]);
    assert(order>=6&&order<=12&&step>0);
    readgl();
    for(int t=0;t<=14;t++)for(int h=0;h<=min(t,7);h++)binom[t][h]=gr(t,h);
    map<array<int,3>,w> ref;
    if(order<=11){
        ifstream f("basis4096/basis2048/eltern/k3.txt");
        int n,d,h,i;w s;
        while(f>>n>>d>>h>>i>>s)if(n==order)ref[{n-h,i,h}]=s;
        assert(f.eof());
    }
    int verified=0;
    for(int d=2;d<=min(order-4,7);d++){
        auto parents=Alt::parents(d,step,order);
        Points T(d);
        #pragma omp parallel for schedule(dynamic,4)
        for(auto& p:parents){
            Universal U(p,T);
            int h=order-d-p.e;
            assert(h>=2&&h<=p.t);
            z plain=0,withMark=0,mass=0;
            for(auto& diag:p.reduced)for(auto g:lower(d,p.b,diag.mat)){
                Check c(U,g.mat);
                z wt=product(g.weight,diag.weight);
                z term=product(wt,c.count(h,true));
                plusEq(plain,term);plusEq(withMark,product(term,packedMarks(d,g.mat)));
                plusEq(mass,wt);
            }
            assert(mass==p.order());
            z a=exact(plain,mass),b=exact(withMark,mass);
            assert(a&&b>=a&&b<=product(a,(1u<<d)-1));
            if(order<=11)assert(ref.at({d+p.e,p.id,h})==a);
            #pragma omp critical
            {
                verified++;
                cout<<d<<" "<<p.e<<" "<<h<<" "<<p.id<<" "<<str(a)<<" "<<str(b)<<"\n";
                if(verified%1000==0)cout.flush();
            }
        }
    }
    cerr<<"Eltern "<<verified<<endl;
    if(order<=11&&step==1)assert(verified==int(ref.size()));
}
