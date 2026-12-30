#ifdef NDEBUG
#error assertions required
#endif
#include <set>
#include "pruef_m6_pc.hpp"
#include <numeric>
#include <functional>
#include <stdexcept>
string decimal(U v){
    if(!v)return "0";
    string s;
    while(v){s.push_back(char('0'+v%10));v/=10;}
    reverse(s.begin(),s.end());return s;
}
U parse(const string& s){
    U a=0;
    for(char c:s){
        assert(c>='0'&&c<='9'&&a<=(~U(0)-(c-'0'))/10);
        a=10*a+c-'0';
    }
    return a;
}
void increment(U& s,U x,u64 w=1){
    U z; assert(!__builtin_mul_overflow(x,U(w),&z));
    assert(!__builtin_add_overflow(s,z,&s));
}
// Eine reduzierte Matrix je Unterraum. Für jede Pivotmenge stehen
// aufeinanderfolgende Binärzahlen für die freien Einträge.
template<class Callback> inline void subspaces(int t,int h,u64 start,u64 end,u64 stride,Callback visit){
    assert(t<32&&h<=5&&stride);
    u32 row[6],pivot[6],mask[6];int shift[6];
    u64 offset=0,next=start;
    for(u32 p=unit(h)-1;p<unit(t)&&next<end;){
        int i=0,bits=0;
        BITS(a,p){
            pivot[i]=a&-a;mask[i]=(unit(t)-2*pivot[i])&~p;
            shift[i]=bits;bits+=__builtin_popcount(mask[i]);i++;
        }
        assert(i==h&&bits<63);
        u64 stop=offset+one(bits);
        for(;next<min(stop,end);next+=stride){
            u64 z=next-offset;
            for(i=0;i<h;i++)row[i]=pivot[i]|_pdep_u32(z>>shift[i],mask[i]);
            visit(row);
        }
        offset=stop;
        u32 u=p&-p,v=p+u;
        p=v|(((p^v)>>2)>>loBit(u));
    }
    assert(next>=end);
}
struct Arrow{Map u;unsigned b;};
using Group=vector<Arrow>;
struct Obj{Map s,h;unsigned z;};
using Morph=array<Word,12>;
struct Job{int p,m,a;Map s,h,g;u64 w;};
struct Engine:PC{
#include "../rahmen/op/lift.hpp"
    int p,m,a,r;
    int pivotIndex(int i,int q)const{
#if defined(WECHSEL) && !defined(OHNEPIVOT)
        return q-1-i;
#else
        return i;
#endif
    }
    Map diag;
    u64 calls[12]{},nodes=0,frames=0;
    int peak[12]{};u64 raum=0,stabil=0;int tmax=0;
    Engine(string profile):PC(Profile(profile,"")){}
    unsigned act(const Map& f,unsigned x)const{return app(f.data(),x);}
    unsigned fp(const Map& f,int w,vector<u32>* out=nullptr)const{
        Piv<u32> e;
        for(int i=start[w];i<start[w+1];i++){
            // Nur der Diagonalblock zählt. Ein partieller Lift kann schon höhere Bits enthalten.
            u32 v=e.add((f[i]&(unit(start[w+1])-1))^unit(i),unit(i));
            if(v&&out)out->push_back(v);
        }
        return dim[w]-e.rank;
    }
    void pack(Word& o,unsigned x,U mask=~U(0))const{BITS(y,x)o[low(y)]|=mask;}
    void pack(Morph& f,const Map& z)const{for(int j=0;j<n;j++)pack(f[j],z[j]);}
    Word image(const Morph& f,const Word& x,int end)const{
        Word out;
        for(int j=0;j<start[end+1];j++)if(x[j])mul(out,f[j],x[j],start[wt[j]],end);
        return out;
    }
    template<class F> void diff(const Word& x,const Word& y,int end,F put){
        for(int i=start[end];i<start[end+1];i++)put(x[i]^y[i],i);
    }
    void preserve(const Morph& F,int t,Aff& eq){
        copy_n(F.data(),n,im);
        errors(t,[&](U x,int j){eq.put(Aff::form(x));});
    }
    // Gleichungen der Objekte. τ ist Linkskonjugation.
    void laws(int t,const Morph& S,const Morph& H,const Word& Z,Aff& eq){
        auto put=[&](U x,int j){eq.put(Aff::form(x));};
        for(int w=3;w<=c-t;w++)triple(w,w+t,[&](U x){eq.put(Aff::form(x));});
        preserve(S,t,eq);preserve(H,t,eq);
        for(int j=0;j<start[c-t+1]&&!eq.bad;j++){
            int end=wt[j]+t;
            Word y=S[j];
            for(int i=1;i<p;i++)y=image(S,y,end);
            diff(y,Word{},end,put);
            y=H[j];for(int i=0;i<r;i++)y=image(S,y,end);
            diff(image(H,S[j],end),y,end,put);
            y=H[j];for(int i=1;i<m;i++)y=image(H,y,end);
            mul(y,Z,~U(0),0,end);
            Word z=Z;add(z,j,~U(0),end);diff(y,z,end,put);
        }
        diff(image(S,Z,t+1),Z,t+1,put);diff(image(H,Z,t+1),Z,t+1,put);
    }
    // σ(b)=b. Korrektur von b auf der nächsten Schicht durch Inversion von 1+σ
    // auf dem nichttrivialen Summanden. Die verbleibende Freiheit ist Fix(σ).
    Word correct(int t,const Morph& S,Word& b,Aff* eq){
        int end=t+1;Word err=image(S,b,end),y,corr;
        for(int j=start[end];j<start[end+1];j++)y[j]=err[j]^b[j];
        Word v=y;
        for(int i=1;i<p;i++){
            v=image(S,v,end);
            if(i%2)for(int j=start[end];j<start[end+1];j++)corr[j]^=v[j];
        }
        Word u=image(S,corr,end);
        for(int j=start[end];j<start[end+1];j++){
            U chk=y[j]^corr[j]^u[j];
            if(eq)eq->put(Aff::form(chk));else assert(!chk);
            b[j]^=corr[j];
        }
        return corr;
    }
    template<class F>void arrow(int t,const Morph& S,const Morph& H,const Word& Z,const Morph& A,
            const Word& B,int pow,F put){
        copy_n(A.data(),n,im);errors(t,put);
        for(int i=0;i<2;i++)for(int j=0;j<start[c-t+1];j++){
            int end=wt[j]+t;
            if(!i){
                Word y=A[j];for(int k=0;k<pow;k++)y=image(S,y,end);
                diff(image(A,S[j],end),y,end,put);
            }else{
                Word y=image(A,H[j],end),z=B;
                mul(y,B,~U(0),0,end);
                mul(z,image(H,A[j],end),~U(0),0,end);
                diff(y,z,end,put);
            }
        }
        int end=t+1;Word v=B,y=B;
        for(int i=1;i<m;i++){v=image(H,v,end);mul(y,v,~U(0),0,end);}
        mul(y,Z,~U(0),0,end);
        diff(image(A,Z,end),y,end,put);
    }
    Arrow compose(const Arrow& u,const Arrow& v,int t){
        Arrow out{};
        auto subst=[&](u32 x,int end){
            u32 y=0;
            BITS(b,x)BITS(w,u32(u.u[low(b)])&(unit(start[end+1])-1))push(y,low(w),end);
            return y;
        };
        for(int i=0;i<n;i++)out.u[i]=subst(v.u[i],min(c,wt[i]+t));
        out.b=subst(v.b,t+1);BITS(y,u.b)push(out.b,low(y),t+1);
        return out;
    }
#ifdef KONTROLLE
#include "test.hpp"
#endif
    U solve(int t,const Obj& O, const Arrow& outer,const Group& kernel){
        calls[t]++;
        const auto& cols=X[t];auto& shift0=shift[t];
        int l=cols.size(),k=shift0.size(),q=l+2*k+dim[t+1];
        assert(q<127);
        Aff eq;
        Morph S{},H{};Word Z;
        pack(S,O.s);pack(H,O.h);pack(Z,O.z);
        for(int i=0;i<l;i++)at(cols[i])=big(i);
        for(int i=0;i<k;i++){auto [j,v]=shift0[i];S[j][v]=big(l+i);H[j][v]=big(l+k+i);}
        for(int i=0;i<dim[t+1];i++)Z[start[t+1]+i]=big(l+2*k+i);
        laws(t,S,H,Z,eq);
        if(eq.bad){clear(t);return 0;}
        // Unipotente Änderungen, ergänzt um die neue Schicht.
        Group gens=kernel;gens.reserve(60);
        for(auto [j,v]:shift0){gens.push_back({id,0});gens.back().u[j]|=unit(v);}
        vector<u32> fix;fp(O.s,t+1,&fix);
        {Piv<u32> e;u32 M=(unit(start[t+2])-1)&~(unit(start[t+1])-1);for(int i=start[t+1];i<start[t+2];i++)e.add((u32(O.s[i])&M)^unit(i),0);
         if((int)fix.size()!=dim[t+1]-e.rank)abort();Piv<u32> g;for(u32 y:fix){if(y&~M)abort();g.add(y);}if(g.rank!=(int)fix.size())abort();
         for(int j=0;j<n;j++)if(u32(diag[j])>>start[wt[j]+1]||u32(diag[j])&(unit(start[wt[j]])-1))abort();}
        int frei=q;for(int i=0;i<q;i++)frei-=!!eq.row[i];
        for(u32 y:fix)gens.push_back({id,y});
        int h=gens.size();assert(h<64);
        Morph A{};Word B;pack(A,id);
        for(int i=0;i<h;i++){
            for(int j=0;j<n;j++)pack(A[j],gens[i].u[j]^id[j],big(i));
            pack(B,gens[i].b,big(i));
        }
        Word delta=correct(t,S,B,nullptr);
        for(int j=start[t+1];j<start[t+2];j++)BITS(b,delta[j])gens.at(low(b)).b^=unit(j);
        u64 rows[128],via[128]{},pivot[64]{};
        int s=0,rank=0;
        arrow(t,S,H,Z,A,B,1,[&](U x,int j){
            assert(!(x>>h));rows[s]=x;
            BITS(b,u32(diag[j]))via[s+low(b)-j]^=u64(x);
            s++;
        });
        assert(s==q);
        for(int ii=0;ii<q;ii++){
            int i=pivotIndex(ii,q);
            u64 y=rows[i];
            while(y){int j=high(y);if(!pivot[j]){pivot[j]=y;eq.put(big(i));rank++;break;}y^=pivot[j];}
        }
        if(eq.bad)abort(); // Normierung einer nichtleeren Lösungsmenge darf nie scheitern
        {int f0=q;for(int i=0;i<q;i++)f0-=!!eq.row[i];if(f0+rank!=frei)abort();}
        Lift lift;
        A={};B={};pack(A,outer.u);pack(B,outer.b);
        delta=correct(t,S,B,&eq);s=0;
        arrow(t,S,H,Z,A,B,a,[&](U x,int){lift.put(via[s++],Aff::form(x),eq);});
        clear(t);
        if(eq.bad)return 0;
        U forms[128];
        int f=eq.solution(forms,q);
        peak[t]=max(peak[t],f);
        assert(__builtin_popcountll(lift.piv)==rank);
#ifdef DEBUG_OP
        if(diag==id&&outer.b==0)cerr<<"ok "<<t<<" f "<<f<<" h "<<h<<" r "<<rank<<" z "<<O.z<<endl;
#endif
        #ifndef KONTROLLE
        if(t==c-1)return big(f);
#endif
        assert(f<63);
        auto apply=[&](Arrow u,u64 code){
            BITS(b,code)u=compose(u,gens[low(b)],t);
            return u;
        };
        Group next;
        BITS(b,(one(h)-1)^lift.piv)next.push_back(apply({id,0},lift.back(b&-b,0)));
        U ans=0;
        for(u64 j=0;j<one(f);j++){
            U val=(U(j)<<1)|1,x=0;
            for(int i=0;i<q;i++)if(parity(forms[i]&val))x|=big(i);
            Obj up=O;
            for(int i=0;i<l;i++)at(cols[i])=-U((x>>i)&1);
            for(int i=0;i<k;i++){
                auto [w,v]=shift0[i];if(x&big(l+i))up.s[w]|=unit(v);
                if(x&big(l+k+i))up.h[w]|=unit(v);
            }
            up.z|=u32(x>>(l+2*k))<<start[t+1];
            auto g=outer;
            for(int i=start[t+1];i<start[t+2];i++)if(parity(Aff::form(delta[i])&(x|Aff::C)))g.b^=unit(i);
            g=apply(g,lift.back(0,x|Aff::C));
#ifdef KONTROLLE
            audit(t,up,g,next);
#endif
            if(t==c-1)increment(ans,1);else increment(ans,solve(t+1,up,g,next));
        }
        clear(t);return ans;
    }
    // m=1. Zwei unabhängige Hebbarkeitsbedingungen auf demselben Quotienten.
    U pure(int t,const Map& s,const Map& S,const Map& g,const Map& G,const vector<Map>& h){
        calls[t]++;
        const auto& cols=X[t];
        int l=cols.size(),a=h.size(),q=a+shift[t].size();
        assert(q<64);
        Aff eq;
        for(int i=0;i<l;i++)at(cols[i])=big(i);
        for(int w=3;w<=c-t;w++)triple(w,w+t,[&](U x){eq.put(Aff::form(x));});
        if(eq.bad){clear(t);return 0;}
        images(id);
        for(int i=0;i<a;i++)for(int j=0;j<n;j++)pack(im[j],h[i][j]^id[j],big(i));
        for(int i=a;i<q;i++){
            auto [j,v]=shift[t][i-a];im[j][v]|=big(i);
        }
        u64 rows[128],pivot[64]{};
        int k=0,rank=0;
        errors(t,[&](U x,int j){assert(!(x>>q));rows[k++]=x;});
        assert(k==l);
        for(int ii=0;ii<l;ii++){
            int i=pivotIndex(ii,l);
            u64 y=rows[i];
            while(y){int j=high(y);if(!pivot[j]){pivot[j]=y;eq.put(big(i));rank++;break;}y^=pivot[j];}
        }
        Lift oneS,oneG;
        auto get=[&](const Map& f,const Map& D,Lift& y){
            u64 via[128]{};
            for(int i=0;i<l;i++){
                int j=cols[i].s;BITS(b,u32(D[j]))via[i+low(b)-j]^=rows[i];
            }
            images(f);k=0;
            errors(t,[&](U x,int j){y.put(via[k++],Aff::form(x),eq);});
            assert(__builtin_popcountll(y.piv)==rank);
        };
        if(!eq.bad)get(s,S,oneS);
        if(!eq.bad&&G!=id)get(g,G,oneG);
        clear(t);
        if(eq.bad)return 0;
        U forms[128];
        int f=eq.solution(forms,l);
        peak[t]=max(peak[t],f);
        if(t==c-2)return big(f);
        assert(f<63);
        auto apply=[&](Map u,u64 code,const Map& D){
            BITS(b,code){
                int i=low(b);
                if(i<a)u=prod(u,h[i],t);
                else{auto [j,v]=shift[t][i-a];u[j]^=D[v];}
            }
            return u;
        };
        vector<Map> next;
        BITS(b,(one(q)-1)^oneS.piv)next.push_back(apply(id,oneS.back(b&-b,0),id));
        U ans=0;
        for(u64 j=0;j<one(f);j++){
            U val=(U(j)<<1)|1,x=Aff::C;
            for(int i=0;i<l;i++){
                bool bit=parity(forms[i]&val);
                at(cols[i])=-U(bit);
                if(bit)x|=big(i);
            }
            increment(ans,pure(t+1,apply(s,oneS.back(0,x),S),S,apply(g,oneG.back(0,x),G),G,next));
        }
        clear(t);return ans;
    }
    // Über V. Repräsentanten der z-Verschiebungen und der b-Klassen
    // modulo innerer Wechsel aus N^σ.
    U fixed(const Job& J){
        p=J.p;m=J.m;a=J.a;diag=J.g;r=m==2?p-1:2;
        if(m==1)return pure(1,J.s,J.s,J.g,J.g,{});
        Piv<u32> norm,diff;
        vector<u32> T,F;
        auto N=[&](u32 x){u32 y=0;for(int j=0;j<m;j++){y^=x;x=act(J.h,x);}return y;};
        for(u32 x=0;x<unit(d);x++)if(act(J.s,x)==x){
            F.push_back(x);norm.add(N(x));diff.add(act(J.h,x)^x);
            if(act(J.h,x)==x)T.push_back(x);
        }
        U ans=0;u64 den=F.size()>>(diff.rank+norm.rank);
        for(auto z:T)if(norm.rem(z)==z){
            u32 u=act(J.g,z)^z;if(norm.rem(u))continue;
            int k=0;
            for(auto b:F)if(diff.rem(b)==b&&N(b)==u){
                k++;auto value=solve(1,{J.s,J.h,z},{J.g,b},{});increment(ans,value);
#ifdef DEBUG_OP
                cerr<<" z "<<z<<" b "<<b<<" g "<<J.g[0]<<" "<<J.g[1]<<" "<<J.g[2]<<" "<<decimal(value)<<"\n";
#endif
            }
            assert(k==int(den));
        }
        // Division erst nach der Summe über den Zentralisator.
        U value=0;increment(value,ans,unit(norm.rank+diff.rank));return value;
    }
    map<string,U> total;
    void frame(int w,const vector<Job>& gs){
        if(w>c){
            frames++;
            string k;
            for(int i=1;i<=c;i++)k+=char('0'+fp(gs[0].s,i));
#ifdef DEBUG_OP
            cerr<<"frame "<<frames<<endl;for(int u=2;u<=c;u++){for(auto [j,i]:R[u]){int z=0;for(int k=start[u];k<start[u+1];k++)if(rel[j][i][k])z|=unit(k-start[u]);cerr<<z;}cerr<<" ";}cerr<<endl;
#endif
            for(auto& g:gs){nodes++;increment(total[k],fixed(g),g.w);}
            return;
        }
        auto kernel=lines(w);
        int k=dim[w],t=kernel.size();
        if(t<k)return;
        assert(t<32);
        U limit=1;
        for(int i=1;i<=k;i++){
            limit*=one(t-k+i)-1;
            assert(!(limit%(one(i)-1)));limit/=one(i)-1;
        }
        assert(!(limit>>64));tmax=max(tmax,t);
        subspaces(t,k,0,u64(limit),1,[&](auto v){
            u32 row[6];Piv<u32> sub;
            for(int i=0;i<k;i++){row[i]=app(kernel.data(),v[i]);sub.add(row[i],unit(i));}
            auto lift=[&](Map& z){
                for(int i=0;i<k;i++){
                    u32 x=transform(w,z,row[i]);u32 y=sub.project(x);
                    if(x)return false;
                    BITS(a,y)z[start[w]+low(a)]|=unit(start[w]+i);
                }
                return true;
            };
            Map s=gs.front().s,h=gs.front().h;raum++;
            if(!lift(s)||!lift(h))return;stabil++;
            vector<Job> ng;ng.reserve(gs.size());
            for(auto g:gs)if(lift(g.g)){g.s=s;g.h=h;ng.push_back(g);}
            assert(!ng.empty());
            for(int i=0;i<(int)R[w].size();i++){
                auto [j,u]=R[w][i];
                for(int s=0;s<k;s++)rel[j][u][start[w]+s]=-U((row[s]>>i)&1);
            }
            frame(w+1,ng);
        });
    }
    Map two(const vector<u64>& Q,Map g){
        Piv<u64> basis;
        for(int i=0;i<dim[2];i++)basis.add(Q[i],one(i));
        auto mon=[&](int i,int j){if(i>j)swap(i,j);return i==j?i:d+i*(2*d-i-1)/2+j-i-1;};
        auto eval=[&](u32 x){u64 a=0;BITS(b,x)BITS(y,b)a|=one(mon(low(b),low(y)));return a;};
        for(int k=0;k<dim[2];k++){
            u64 x=0;
            for(int i=0;i<d;i++)for(int j=i;j<d;j++){
                u64 y=i==j?eval(g[i]):eval(g[i]^g[j])^eval(g[i])^eval(g[j]);
                if(par(y&Q[k]))x|=one(mon(i,j));
                rel[j][i][d+k]=-U((Q[k]>>mon(i,j))&1);
            }
            BITS(y,basis.coords(x))g[d+low(y)]|=unit(d+k);
        }
        return g;
    }
};
#ifndef RANG
struct Block{
    int n,id,d,p,m;
    u64 den;
    vector<u64> Q;
    vector<Job> gs;
};
vector<Block> load(int hi,int prime,int which){
    string dir="daten/rahmen/op/";
    ifstream f(dir+"qs");assert(f);
    string line;
    map<Key,vector<u64>> data;int n,d,i;
    while(getline(f,line)){
        istringstream s(line);u64 ord;s>>n>>i>>d>>ord;
        vector<u64> Q(n-d);for(auto& x:Q)s>>x;assert(s);
        assert(data.emplace(Key(n,i),Q).second);
    }
    vector<Block> result;set<Key> seen;
    for(int q=1;q<=3;q++){
        ifstream g(dir+"paar."+to_string(q));assert(g);
        char ch;
        while(g>>ch){
            Block b{};g>>b.n>>b.id;
            if(ch=='E'){assert(seen.emplace(b.n,b.id).second);continue;}
            int L;g>>b.d>>b.p>>b.m>>b.den>>L;assert(ch=='P'&&g);
            b.Q=data.at({b.n,b.id});assert(int(b.Q.size())==b.n-b.d);
            Job v{};v.p=b.p;v.m=b.m;
            auto mat=[&](Map& z){for(int i=0;i<b.d;i++)g>>z[i];};
            mat(v.s);mat(v.h);
            u64 sum=0;
            bool ok=(prime==0||b.p==prime)&&(which==0||b.m==which)&&b.n+(b.m==1?1:__builtin_ctz(b.m))<=hi;
            for(int j=0;j<L;j++){
                g>>ch>>v.a>>v.w;mat(v.g);assert(g&&ch=='G'&&v.w<=b.den-sum);sum+=v.w;
                if(ok)b.gs.push_back(v);
            }
            assert(sum==b.den);
            if(ok)result.push_back(move(b));
        }
        assert(g.eof());
    }
    assert(data.size()==seen.size());for(auto& [key,v]:data)assert(seen.contains(key));
    return result;
}
string name(string s){string t;for(char x:s){if(!t.empty())t+=",";t+=x;}return t;}
int main(int argc,char** argv){
    assert(argc>=7);
    int lo=atoi(argv[1]),hi=atoi(argv[2]),prime=atoi(argv[3]),which=atoi(argv[4]),cmin=atoi(argv[5]),cmax=atoi(argv[6]);
    int step=argc>7?atoi(argv[7]):1,offset=argc>8?atoi(argv[8]):0;
    string only=argc>9?argv[9]:"";
    auto L=load(hi,prime,which);
    using Tag=tuple<int,int,int,string>;
    map<Tag,map<string,U>> totals;
    struct Stats{u64 raum=0,stabil=0;int tmax=0;u64 blocks=0,frames=0,nodes=0,calls[12]{};int peak[12]{};double seconds=0;};
    map<Tag,Stats> stats;
    int ct=0;
    #pragma omp parallel for schedule(dynamic)
    for(int b=offset;b<(int)L.size();b+=step){
        auto& B=L[b];int j=__builtin_ctz(B.m);
        string prefix=to_string(B.d)+to_string(B.n-B.d);
        if(only.size()&&only.substr(0,2)!=prefix)continue;
        int maxh=hi-B.n-j;
        Engine base(prefix);
        auto gs=B.gs;
        if(getenv("SAAT")){ mt19937_64 z(atoi(getenv("SAAT"))*1000003ull+b);int d=B.d;Map M{},I{};
            for(;;){Piv<u32> e;for(int i=0;i<d;i++){M[i]=z()&(unit(d)-1);e.add(M[i],unit(i));}if(e.rank<d)continue;for(int i=0;i<d;i++)I[i]=e.coords(unit(i));break;}
            auto con=[&](Map&g){Map o{};for(int i=0;i<d;i++)o[i]=app(M.data(),u64(app(g.data(),u64(I[i]))));g=o;};
            auto mon=[&](int i,int j){if(i>j)swap(i,j);return i==j?i:d+i*(2*d-i-1)/2+j-i-1;};
            auto eval=[&](u32 x){u64 a=0;BITS(b,x)BITS(y,b)a|=one(mon(low(b),low(y)));return a;};
            for(auto&q:B.Q){u64 x=0;for(int i=0;i<d;i++)for(int j=i;j<d;j++){u64 y=i==j?eval(I[i]):eval(I[i]^I[j])^eval(I[i])^eval(I[j]);if(par(y&q))x|=one(mon(i,j));}q=x;}
            for(auto&g:gs){con(g.s);con(g.h);con(g.g);} }
        auto s=base.two(B.Q,gs[0].s),h=base.two(B.Q,gs[0].h);
        for(auto& g:gs){g.s=s;g.h=h;g.g=base.two(B.Q,g.g);}
        U den=U(B.den)*(B.m==1?1:unit(base.fp(s,1)));
        auto rec=[&](auto&& rec,string x,int left)->void{
            if(only.size()&&only.substr(0,x.size())!=x)return;
            int c=x.size(),n=hi-left;
            if(n>=lo&&c>=cmin&&(c>2||B.m>1)&&(!only.size()||x==only)){
                auto tic=omp_get_wtime();
                Engine E(x);
                E.two(B.Q,gs[0].s);
                E.frame(3,gs);
                Tag tag{n,B.p,B.m,x};
                #pragma omp critical
                {
                    for(auto& [k,v]:E.total){
                        if(v%den){cerr<<"Rest "<<x<<" "<<B.id<<" "<<B.p<<" "<<B.m<<" "<<k<<" "<<decimal(v)<<" / "<<decimal(den)<<endl;abort();}
                        if(v)increment(totals[tag][k],v/den);
                    }
                    auto& r=stats[tag];r.raum+=E.raum;r.stabil+=E.stabil;r.tmax=max(r.tmax,E.tmax);r.blocks++;r.frames+=E.frames;r.nodes+=E.nodes;r.seconds+=omp_get_wtime()-tic;
                    for(int i=1;i<c;i++){r.calls[i]+=E.calls[i];r.peak[i]=max(r.peak[i],E.peak[i]);}
                }
            }
            if(c<cmax)for(int k=1;k<=min(left,(B.d+1)*(x.back()-'0'));k++)rec(rec,x+char('0'+k),left-k);
        };
        rec(rec,prefix,maxh);
        #pragma omp atomic
        ++ct;
    }
    for(auto& [key,R]:stats){
        auto [n,p,m,x]=key;
        cerr<<"R "<<n<<" "<<p<<" "<<m<<" "<<x<<" t<="<<R.tmax<<" Unterraeume "<<R.raum<<" stabil "<<R.stabil<<" s "<<R.seconds<<"\n";if(!R.nodes)continue;
        cerr<<n<<" "<<p<<" "<<m<<" "<<x<<" "<<R.blocks<<" "<<R.frames<<" "<<R.nodes<<" "<<R.seconds;
        for(int i=1;i<(int)x.size();i++)cerr<<" "<<R.calls[i]<<"/"<<R.peak[i];
        cerr<<"\n";
        for(auto& [k,v]:totals[key])cout<<n<<" "<<p<<" "<<m<<" "<<name(x)<<" "<<name(k)<<" "<<decimal(v)<<"\n";
    }
    cerr<<"Blöcke "<<ct<<" / "<<L.size()<<endl;
}
#endif
