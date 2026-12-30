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
    ifstream r("daten/rahmen/l3/paar.dir");assert(r);
    vector<Mod> trivial,non,all;
    for(int m:{2,4})trivial.push_back({1,m,0,0,1,{},{},{{1,1,{}}}});
    Mod x{};int b;
    while(r>>x.p>>x.m>>x.d>>x.ord>>b){
        auto mat=[&](Map& v){for(int i=0;i<x.d;i++)r>>v[i];};
        mat(x.s);mat(x.h);
        x.f=x.p==1?x.d:0;
        u64 mass=0;map<int,u64> powers;
        for(int i=0;i<b;i++){
            Element v{};r>>v.a>>v.w;mat(v.g);assert(r&&v.w<=x.ord-mass);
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
            int mu=0;for(auto& l:sub)if((l.mask&mask)==l.mask)mu-=l.mu;
            if(mu)sub.push_back({mask,vector<u32>(r,r+k),mu});
        };
        if(k==6){for(int j=0;j<6;j++)row[j]=unit(j);put(row);}
        else subspaces(e,k,0,count,1,put);
    }
    int sum=0;for(auto& x:sub)sum+=x.mu;
    assert(!sum);return sub;
}
struct Direct:Engine{
    int e,freeq,maximum=0;
    u64 pairs=0,systems=0,subs=0;
    Direct(int d,int e):Engine(to_string(d)+to_string(e)),e(e){assert(d>=2&&e>=1&&d+e<=10);}
    u32 act0(const Map& f,u32 x){return app(f.data(),x);}
    // Die führenden Relationen sind diesmal selbst Unbekannte.
    bool quotient(const Job& j){
        p=j.p;m=j.m;r=m==2?p-1:2;a=j.a;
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
    Z system(const Job& j,u32 z,u32 b,const Subs& lattice){
        systems++;
        int q=freeq; maximum=max(maximum,freeq+3*d*e+2*e);Morph S{},H{},G{};Word B{},Z0{};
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
    Z term(const Job& j,const Subs& lattice){
        pairs++;
        if(!quotient(j))return 0;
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
    Z run(const Mod& V,const Mod& W){
        Z sum=0;
        auto join=[&](const Map& f,const Map& g){return block(d,f,g);};
        set<int> K;for(auto& h:W.G)K.insert(h.a);
        if(W.p!=1){set<int> A;for(auto& g:V.G)A.insert(g.a);assert(A==K);}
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
        if(sum%den!=0){cerr<<"Rest: "<<V.p<<" "<<V.m<<" "<<d<<" "<<e<<" "<<V.f<<" "<<W.f<<" "<<sum<<" / "<<den<<endl;abort();}
        return sum/den;
    }
};
int main(int argc,char** argv){
    assert(argc>=3);
    int lo=atoi(argv[1]),hi=atoi(argv[2]),prime=argc>3?atoi(argv[3]):0;
    if(lo<2||hi<lo||hi>11||(hi>10&&prime!=3)||(prime&&prime!=3&&prime!=5&&prime!=7&&prime!=17))throw invalid_argument("n=11 nur p=3. m=4 fuer 17 und 5 nicht freigegeben.");
    auto M=modules();
    using Key0=tuple<int,int,int,int,int,int,int>;
    map<Key0,Z> result;
    vector<pair<int,int>> jobs;
    for(int i=0;i<(int)M.size();i++)for(int l=0;l<(int)M.size();l++){
        auto& V=M[i];auto& W=M[l];int n=V.d+W.d+__builtin_ctz(V.m);
        if((prime&&V.p!=prime)||V.p==1||W.m!=V.m||n<lo||n>hi||W.d>V.d*(V.d+1)/2||(W.p!=1&&W.p!=V.p))continue;
        jobs.emplace_back(i,l);
    }
    #pragma omp parallel for schedule(dynamic)
    for(int a=0;a<(int)jobs.size();a++){
        auto [i,l]=jobs[a];auto& V=M[i];auto& W=M[l];int n=V.d+W.d+__builtin_ctz(V.m);
        Direct D(V.d,W.d);auto tic=omp_get_wtime();Z x=D.run(V,W);
        #pragma omp critical
        {
            if(x!=0)result[{n,V.p,V.m,V.d,W.d,V.f,W.f}]+=x;
            cerr<<n<<" "<<V.p<<" "<<V.m<<" "<<V.d<<W.d<<" "<<D.pairs<<" "<<D.systems<<" "<<D.subs<<" "<<omp_get_wtime()-tic<<" "<<D.maximum<<"\n";
        }
    }
    for(auto& [key,v]:result){
        auto [n,p,m,d,e,f,b]=key;
        cout<<n<<" "<<p<<" "<<m<<" "<<d<<","<<e<<" "<<f<<","<<b<<" "<<v<<"\n";
    }
    return 0;
}
