// Zweite Klassenstufe ohne Quadrikliste. Rang und Möbiusinversion.
#define RANG
#include "op.cpp"
#include <gmpxx.h>
using Z=mpz_class;
struct Element{int a;u64 w;Map g;};
struct Mod{int p,m,d,f;u64 ord;Map s,h;vector<Element> G;};
Map block(int d,const Map& U,const Map& V){
    Map f=U;for(int j=d;j<12;j++)f[j]=V[j-d]<<d;return f;
}
Map power(const Map& f,int k){
    Map v=f;for(int j=1;j<k;j++)for(auto& x:v)x=app(f.data(),x);return v;
}
vector<Mod> modules(){
    ifstream r("daten/marke/l4/paar.dir");assert(r);
    vector<Mod> trivial,non,all;
    for(int m:{2,4})trivial.push_back({1,m,0,0,1,{},{},{{1,1,{}}}});
    Mod x{};int b;
    while(r>>x.p>>x.m>>x.d>>x.ord>>b){
        auto mat=[&](Map& v){for(int i=0;i<x.d;i++)r>>v[i];};
        mat(x.s);mat(x.h);
        auto compose=[&](Map g,Map h){
            for(auto& col:h)col=app(g.data(),col);
            return h;
        };
        Map id{};for(int i=0;i<x.d;i++)id[i]=unit(i);
        assert(power(x.h,x.m)==id&&power(x.s,x.p)==id);
        if(x.p>1)assert(x.s!=id&&compose(x.h,x.s)==compose(power(x.s,exponent_r(x.p,x.m)),x.h));
        x.f=x.p==1?x.d:0;
        u64 mass=0;map<int,u64> powers;
        for(int i=0;i<b;i++){
            Element v{};r>>v.a>>v.w;mat(v.g);assert(r&&v.w<=x.ord-mass);
            assert(compose(v.g,x.h)==compose(x.h,v.g));
            assert(compose(v.g,x.s)==compose(power(x.s,v.a),v.g));
            mass+=v.w;x.G.push_back(v);powers[v.a]+=v.w;
        }
        assert(mass==x.ord);
        if(x.p>1)for(auto [a,v]:powers)assert(v*powers.size()==x.ord);
        (x.p>1?non:trivial).push_back(x);x={};
    }
    assert(r.eof());
    for(const auto& a:trivial){
        if(a.d)all.push_back(a);
        for(const auto& b:non)if(a.m==b.m&&a.d+b.d<=11-__builtin_ctz(a.m)-1){
            auto join=[&](const Map& f,const Map& g){return block(a.d,f,g);};
            Mod u{b.p,a.m,a.d+b.d,a.d,a.ord*b.ord,join(a.s,b.s),join(a.h,b.h),{}};
            assert(u.ord/b.ord==a.ord);
            for(auto& g:a.G)for(auto& h:b.G)u.G.push_back({h.a,g.w*h.w,join(g.g,h.g)});
            all.push_back(move(u));
        }
    }
    return all;
}
struct Sub{u64 mask;vector<u32> basis;int mu;};
using Subs=vector<Sub>;
Subs moebius(int e,const Map& s,const Map& h,const Map& g){
    assert(e<=6);
    Subs sub{{1,{},1}};
    auto dual=[&](const Map& z,u32 x){u32 y=0;for(int j=0;j<e;j++)if(par(x&z[j]))y|=unit(j);return y;};
    for(int k=1;k<=e;k++){
        u64 count=1;for(int j=1;j<=k;j++){count*=one(e-k+j)-1;assert(count%(one(j)-1)==0);count/=one(j)-1;}
        u32 row[6];auto put=[&](u32* r){
            u64 mask=1;
            for(int j=0;j<k;j++)BITS(b,mask)mask|=one(low(b)^r[j]);
            for(int j=0;j<k;j++)for(auto z:{&s,&h,&g})if(!(mask&one(dual(*z,r[j]))))return;
            int mu=0;for(auto& l:sub)if((l.mask&mask)==l.mask)assert(!__builtin_sub_overflow(mu,l.mu,&mu));
            if(mu)sub.push_back({mask,vector<u32>(r,r+k),mu});
        };
        if(k==6){for(int j=0;j<6;j++)row[j]=unit(j);put(row);}
        else subspaces(e,k,0,count,1,put);
    }
    int sum=0;for(auto& x:sub)assert(!__builtin_add_overflow(sum,x.mu,&sum));
    assert(!sum);return sub;
}
struct Direct:Engine{
    int e,freeq;
    u64 pairs=0,systems=0,subs=0;
    Direct(int d,int e):Engine(to_string(d)+to_string(e)),e(e){assert(d>=2&&e>=1&&d+e<=10);}
    u32 act0(const Map& f,u32 x){return app(f.data(),x);}
    // Die führenden Relationen sind diesmal selbst Unbekannte.
    bool quotient(const Job& j){
        p=j.p;m=j.m;r=exponent_r(p,m);a=j.a;
        Aff eq;int k=0;
        for(auto [b,u]:R[2])for(int i=d;i<n;i++)rel[b][u][i]=big(k++);
        assert(k<127);
        for(auto& v:{j.s,j.h,j.g}){
            images(v);errors(0,[&](U x,int j){eq.put(Aff::form(x));});
        }
        assert(!eq.bad);U sol[128];
        freeq=eq.solution(sol,k);
        if(!freeq)return false;
        k=0;
        Piv<u32> span;
        for(auto [b,u]:R[2]){
            U row[6];for(int i=0;i<e;i++)rel[b][u][d+i]=row[i]=sol[k++]>>1;
            for(int l=0;l<freeq;l++){
                u32 v=0;for(int i=0;i<e;i++)if(row[i]&big(l))v|=unit(i);
                span.add(v);
            }
        }
        return span.rank==e;
    }
    virtual Z system(const Job& j,u32 z,u32 b,const Subs& lattice){
        systems++;
        int q=freeq;Morph S{},H{},G{};Word B{},Z0{};
        pack(S,j.s);pack(H,j.h);pack(G,j.g);pack(B,b);pack(Z0,z);
        assert(q+3*d*e+2*e<127);
        for(auto f:{&S,&H,&G})for(int i=0;i<d;i++)for(int l=d;l<n;l++)(*f)[i][l]=big(q++);
        for(int l=d;l<n;l++){Z0[l]=big(q++);B[l]=big(q++);}
        Aff eq;auto put=[&](U x,int){eq.put(Aff::form(x));};
        laws(1,S,H,Z0,eq);
        diff(image(S,B,2),B,2,put);
        arrow(1,S,H,Z0,G,B,a,put);
        // x=0 löst das System vor der Forderung nach Surjektivität.
        assert(!eq.bad);
        Z sum=0;
        for(auto& L:lattice){
            subs++;
            Aff tmp=eq;
            for(auto v:L.basis)for(auto [k,u]:R[2]){
                U x=0;BITS(y,v)x^=rel[k][u][d+low(y)];tmp.put(x);
            }
            int dim=q;
            for(int i=0;i<q;i++)dim-=!!tmp.row[i];
            assert(!tmp.bad&&dim>=0);
            sum+=Z(L.mu)<<dim;
        }
        assert(sum>=0);return sum;
    }
    virtual void coupling(const Job& j){}
    virtual Z term(const Job& j,const Subs& lattice){
        pairs++;
        if(!quotient(j))return 0;
        coupling(j);
        Piv<u32> norm,diff;
        vector<u32> F;
        auto N=[&](u32 x){u32 y=0;for(int i=0;i<m;i++){y^=x;x=act0(j.h,x);}return y;};
        for(u32 x=0;x<unit(d);x++)if(act0(j.s,x)==x){
            F.push_back(x);norm.add(N(x));diff.add(act0(j.h,x)^x);
        }
        Z sum=0;
        for(u32 z:F)if(act0(j.h,z)==z&&norm.rem(z)==z)
            for(u32 b:F)if(diff.rem(b)==b&&N(b)==(act0(j.g,z)^z))
                sum+=system(j,z,b,lattice);
        return sum<<(norm.rank+diff.rank);
    }
    Z run(const Mod& V,const Mod& W,bool child){
        Z sum=0;
        auto join=[&](const Map& f,const Map& g){return block(d,f,g);};
        set<int> K;for(auto& h:W.G)K.insert(h.a);
        // Bis n=11 ist ein bewegtes W bei j>0 nur für p=5 möglich.
        // Sämtliche relativen Exponenten müssen vertreten sein.
        if(W.p!=1){
            set<int> A;for(auto& g:V.G)A.insert(g.a);
            assert(A==K&&int(K.size())==V.p-1);
        }
        for(auto& h:W.G){
            Subs L=moebius(e,W.s,W.h,h.g);
            for(int k:K){
                auto sw=power(W.s,k);
                for(auto& g:V.G)if(W.p==1||h.a==g.a){
                    Job j{V.p,V.m,g.a,join(V.s,sw),join(V.h,W.h),join(g.g,h.g),1};
                    sum+=term(j,L)*g.w*h.w;
                }
            }
        }
        Z den=(Z(V.ord)*W.ord)<<(d*e+V.f+W.f);
        if(child)den<<=d+e+1;
        if(sum%den!=0){cerr<<"Rest: "<<V.p<<" "<<V.m<<" "<<d<<" "<<e<<" "<<V.f<<" "<<W.f<<" "<<sum<<" / "<<den<<endl;abort();}
        return sum/den;
    }
};

// Klasse drei, letzte Dimension eins. Die Einschränkungen der Operatoren auf
// M = P_1 werden vorab bestimmt. Die übrigen Gleichungen sind additiv
// auf M, auch falls M einen Summanden der Ordnung vier besitzt.
struct Third:Direct{
    Engine up;
    struct Lambda { u32 bits; vector<U> cubic; };
    vector<Lambda> choices;
    u64 lambdas=0,central=0;
    int maxcols=0;
    Third(int d,int e):Direct(d,e),up(to_string(d)+to_string(e)+"1"){}
    // Mögliche Kopplungen. Bit (d+1)*j+i steht für B_i bzw. s bei i=d.
    void assign(u32 bits){
        for(int j=0;j<e;j++)for(int i=0;i<=d;i++)
            up.rel[d+j][i==d?d+j:i][n]=-U((bits>>((d+1)*j+i))&1);
    }
    void coupling(const Job& j) override{
        up.p=p;up.m=m;up.r=r;up.a=a;
        int k=(d+1)*e;assert(k<=30);
        Aff eq;
        for(auto g:{j.s,j.h,j.g})for(int l=0;l<e;l++)for(int i=0;i<=d;i++){
            u32 x=unit((d+1)*l+i);
            BITS(b,u32(g[d+l])>>d)BITS(t,i==d?unit(d):u32(g[i]))
                x^=unit((d+1)*low(b)+low(t));
            eq.put(x);
        }
        U sol[128];int f=eq.solution(sol,k);assert(f<25);
        choices.clear();
        for(auto [b,u]:R[2])up.rel[b][u]=rel[b][u];
        for(u32 t=1;t<unit(f);t++){
            u32 l=0;
            for(int i=0;i<k;i++)if(parity((sol[i]>>1)&t))l|=unit(i);
            assign(l);Piv<U> pivot;
            up.triple(3,3,[&](U x){assert(!(x>>freeq));pivot.add(x);});
            if(pivot.rank==freeq)continue;
            Lambda L{l,{}};
            for(auto x:pivot.b)if(x)L.cubic.push_back(x);
            choices.push_back(move(L));
        }
    }
    // Reduziertes System in der zweiten Schicht mit Zusatzbedingungen Uq=0.
    // Bis zur zentralen Prüfung in derselben Koordinatenbasis.
    Z full(const Aff& eq,int k,const Subs& lattice,Engine& A){
        Z val=0;
        for(auto& L:lattice){
            Aff tmp=eq;subs++;
            for(u32 y:L.basis)for(auto [b,u]:R[2]){
                U x=0;BITS(t,y)x^=A.rel[b][u][d+low(t)];tmp.put(x);
            }
            int dim=k;for(int i=0;i<k;i++)dim-=!!tmp.row[i];
            assert(!tmp.bad&&dim>=0);
            val+=Z(L.mu)<<dim;
        }
        assert(val>=0);
        return val;
    }
    // Bei q=0 und verschwindenden V-Nachschwänzen bleiben genau
    // die Bedingungen auf den drei Abbildungen von M. Je eine Variable
    // pro W-Basisvektor und Abbildung.
    vector<u32> restrictions(const Job& j,u32 z,u32 b){
        for(auto [i,l]:R[2])up.rel[i][l]={};
        Morph S{},H{},G{};Word B{},Z0{};
        pack(S,j.s);pack(H,j.h);pack(G,j.g);pack(B,b);pack(Z0,z);
        int k=0;
        for(auto F:{&S,&H,&G}){
            (*F)[n][n]=~U(0);
            for(int i=d;i<n;i++)(*F)[i][n]=big(k++);
        }
        Aff eq;
        up.laws(1,S,H,Z0,eq);
        up.arrow(1,S,H,Z0,G,B,a,[&](U x,int){eq.put(Aff::form(x));});
        vector<u32> out;
        if(!eq.bad){
            U sol[128];int f=eq.solution(sol,k);
            for(u32 t=0;t<unit(f);t++){
                u32 v=0;
                for(int l=0;l<k;l++)if(parity(sol[l]&(2*t+1)))v|=unit(l);
                out.push_back(v);
            }
        }
        return out;
    }
    Z system(const Job& j,u32 z,u32 b,const Subs& lattice) override{
        if(choices.empty())return 0;
        systems++;
        int q=freeq;Morph S{},H{},G{};Word B{},Z0{};
        pack(S,j.s);pack(H,j.h);pack(G,j.g);pack(B,b);pack(Z0,z);
        assert(q+3*d*e+2*e<127);
        for(auto f:{&S,&H,&G})for(int i=0;i<d;i++)for(int l=d;l<n;l++)(*f)[i][l]=big(q++);
        for(int l=d;l<n;l++){Z0[l]=big(q++);B[l]=big(q++);}
        Aff eq;auto put=[&](U x,int){eq.put(Aff::form(x));};
        laws(1,S,H,Z0,eq);
        diff(image(S,B,2),B,2,put);
        arrow(1,S,H,Z0,G,B,a,put);
        assert(!eq.bad);
        Z sum=0;
        for(auto& L:choices){
            Aff sub=eq;
            for(auto x:L.cubic)sub.put(x);
            if(!full(sub,q,lattice,*this))continue;
            lambdas++;
            assign(L.bits);
            auto lifts=restrictions(j,z,b);
            if(lifts.empty())continue;
            U sol[128];int k=sub.solution(sol,q);
            assert(k+int(R[2].size())+3*d+2<127);
            auto solve=[&](U row){
                U x=0;BITS(t,row)x^=sol[low(t)];
                assert(!(x&1));return x>>1;
            };
            // Beliebige Hebungen der Basis modulo Z und zusätzlich alle
            // zentralen Erzeuger. Die Spuren sind einzelne Testvektoren.
            for(auto [i,l]:R[2]){
                for(int v=d;v<n;v++)up.rel[i][l][v]=solve(rel[i][l][v]);
                up.rel[i][l][n]=big(k++);
            }
            auto S1=S,H1=H,G1=G;Word Z1=Z0,B1=B;
            for(auto F:{&S1,&H1,&G1}){
                (*F)[n][n]=~U(0);
                for(int i=0;i<d;i++){
                    for(int v=d;v<n;v++)(*F)[i][v]=solve((*F)[i][v]);
                    (*F)[i][n]=big(k++);
                }
            }
            for(int i=d;i<n;i++){Z1[i]=solve(Z1[i]);B1[i]=solve(B1[i]);}
            Z1[n]=big(k++);B1[n]=big(k++);
            maxcols=max(maxcols,k);
            for(u32 l:lifts){
                central++;
                for(auto F:{&S1,&H1,&G1})for(int i=d;i<n;i++,l>>=1)(*F)[i][n]=-U(l&1);
                Aff test;
                for(auto F:{&S1,&H1,&G1})up.preserve(*F,1,test);
                up.laws(2,S1,H1,Z1,test);
                auto check=[&](U x,int){assert(!(x>>k));test.put(x);};
                up.diff(up.image(S1,B1,3),B1,3,check);
                up.arrow(2,S1,H1,Z1,G1,B1,a,check);
                assert(!test.bad);
                sum+=full(test,k,lattice,up);
            }
        }
        return sum;
    }
};
int main(int argc,char** argv){
    assert(argc>=3);
    int lo=atoi(argv[1]),hi=atoi(argv[2]);assert(hi<=11);
    auto M=modules();
    using Key0=tuple<int,int,int,int,int,int,int,int>;
    map<Key0,Z> result;
    vector<tuple<int,int,int>> jobs;
    for(int i=0;i<(int)M.size();i++)for(int l=0;l<(int)M.size();l++)for(int child:{0,1}){
        auto& V=M[i];auto& W=M[l];int n=V.d+W.d+__builtin_ctz(V.m)+child;
        if(V.p==1||W.m!=V.m||n<lo||n>hi||W.d>V.d*(V.d+1)/2||(W.p!=1&&W.p!=V.p))continue;
        if(argc>3&&atoi(argv[3])!=child)continue;
        if(argc>4&&atoi(argv[4])!=V.p)continue;
        if(argc>5&&atoi(argv[5])!=V.m)continue;
        jobs.emplace_back(i,l,child);
    }
    #pragma omp parallel for schedule(dynamic)
    for(int a=0;a<(int)jobs.size();a++){
        auto [i,l,child]=jobs[a];auto& V=M[i];auto& W=M[l];int n=V.d+W.d+__builtin_ctz(V.m)+child;
        auto tic=omp_get_wtime();
        auto run=[&](auto& D){
            Z x=D.run(V,W,child);
            #pragma omp critical
            {
                if(x!=0)result[{n,V.p,V.m,V.d,W.d,V.f,W.f,child}]+=x;
                cerr<<n<<" "<<V.p<<" "<<V.m<<" "<<V.d<<W.d<<(child?"1":"")<<" "<<D.pairs<<" "<<D.systems<<" "<<D.subs;
                if constexpr(is_same_v<decay_t<decltype(D)>,Third>)cerr<<" "<<D.lambdas<<" "<<D.central<<" "<<D.maxcols;
                cerr<<" "<<omp_get_wtime()-tic<<endl;
            }
        };
        if(child){Third D(V.d,W.d);run(D);}
        else{Direct D(V.d,W.d);run(D);}
    }
    for(auto& [key,v]:result){
        auto [n,p,m,d,e,f,b,c]=key;
        string t=c?",1":"";
        cout<<n<<" "<<p<<" "<<m<<" "<<d<<","<<e<<t<<" "<<f<<","<<b<<t<<" "<<v<<"\n";
    }
}
