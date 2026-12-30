// Profil [d,e,1], Kopplung zuerst. Aus L2 mit größerem Bereich für Klasse zwei.
// Matrizen sind Spaltenmatrizen. Die Koordinaten von q sind e Quadriken.
// Eingabe und Kontrollrechnung in modules0.py und auswertung.py.
#ifdef NDEBUG
#error Assertions required
#endif
#include "../e_base.hpp"
#include <random>
#include <array>
using Lin = Gauss<w,64>;
using Wide = Gauss<z,128>;
constexpr int E=7, D=55, C=220, L=30;
inline w bit(int i){assert(0<=i&&i<64);return w(1)<<i;}
inline z unit(int i){assert(0<=i&&i<128);return z(1)<<i;}

struct Element { int a; z weight,g; };
struct Module { int id,p,d,f; z order,s; vector<Element> cls; };
z mat(istream &f,int d){
    z m=0;
    for(int i=0;i<d;i++){u v; f>>v; assert(f&&v<(1u<<d)); m|=z(v)<<(i*d);}
    assert(inv(m,d));
    return m;
}
vector<Module> input(){
    ifstream f("daten/marke/l4/mod.txt"); assert(f);
    vector<Module> mods;
    int i,p,d,b,c; string o;
    while(f>>i>>p>>d>>b>>o>>c){
        assert(i==(int)mods.size()&&1<=d&&d<=10&&b<=d);
        Module m{i,p,d,b,parse128(o),mat(f,d),{}};
        z total=0;map<int,z> powers;
        for(int j=0;j<c;j++){
            int a;string weight;f>>a>>weight;
            auto size=parse128(weight),g=mat(f,d);
            z t=eye(d);
            for(int k=0;k<a;k++)t=times(t,m.s,d);
            assert(times(g,m.s,d)==times(t,g,d));
            plusEq(total,size);plusEq(powers[a],size);
            m.cls.push_back({a,size,g});
        }
        assert(total==m.order);
        for(auto [a,v]:powers)assert(product(v,powers.size())==total);
#ifdef AUDIT
        // Basiswechsel mischt auch den festen und den bewegten Teil.
        mt19937_64 rnd(581 + i);
        z x=0;
        do {
            x=z(rnd())<<64; x|=rnd();
            x &= unit(d*d)-1;
        } while(!inv(x,d));
        auto conjugate=[&](z y){return times(times(x,y,d),inv(x,d),d);};
        m.s=conjugate(m.s);
        for(auto& c:m.cls)c.g=conjugate(c.g);
#endif
        mods.push_back(move(m));
    }
    assert(f.eof()&&mods.size()==56);
    return mods;
}

struct Sub {
    z mask;
    vector<u> basis;
    int mu;
};
// Möbius ab 0 im Verband der gemeinsamen invarianten Unterräume von W*.
// Eine Basis in reduzierter Zeilenstufenform pro Unterraum.
const vector<Sub>& lattice(int e,z s,z h){
    static thread_local map<tuple<int,z,z>,vector<Sub>> cache;
    auto& subs=cache[{e,s,h}];
    if(!subs.empty())return subs;
    subs.push_back({1,{},1});
    z st=transpose(s,e),ht=transpose(h,e);
    for(int k=1;k<=e;k++){
        z num=0;
        rref<u>(e,k,[&](u *v){
            num++; z mask=1;
            for(int i=0;i<k;i++)for(z a=mask;a;a&=a-1)mask|=unit(bit0(a)^v[i]);
            for(int i=0;i<k;i++)
                if(!(mask&unit(act(st,e,v[i])))||!(mask&unit(act(ht,e,v[i]))))return;
            int mu=0;
            for(auto& q:subs)if((mask&q.mask)==q.mask)
                if(__builtin_sub_overflow(mu,q.mu,&mu))abort();
            if(mu)subs.push_back({mask,vector<u>(v,v+k),mu});
        });
        assert(num==gr(e,k));
    }
    int sum=0;for(auto& x:subs)if(__builtin_add_overflow(sum,x.mu,&sum))abort();
    assert(!sum);
    return subs;
}

struct Equations {
    vector<w> rows;
    int mu;
};
struct Pull {
    w c[D]{};
    w operator()(w x)const{return applyCols(c,x);}
};
struct Stats {
    z parents=0,count=0;
    w pairs=0,active=0,lambda=0,orbits=0,valid=0,tests=0;
    int maxq=0,maxl=0;
    void add(const Stats& b){
        plusEq(parents,b.parents);plusEq(count,b.count);
        pairs+=b.pairs;active+=b.active;lambda+=b.lambda;orbits+=b.orbits;
        valid+=b.valid;tests+=b.tests;
        maxq=max(maxq,b.maxq);maxl=max(maxl,b.maxl);
    }
};

// Wenige invertierbare Abbildungen aus dem simultanen Kommutanten.
// Die Auswahl beeinflusst ausschließlich die Größe der Teilbahnen.
vector<z> commuting(int d,z s,z g){
    Wide eq;
    for(z a:{s,g})for(int i=0;i<d;i++)for(int j=0;j<d;j++){
        z y=z(col(a,d,j))<<(d*i);
        for(int t=0;t<d;t++)if(col(a,d,t)>>i&1)y^=unit(d*t+j);
        eq.add(y); // Variablen hier zeilenweise
    }
    auto ker=eq.kernel(d*d);
    vector<z> out;
#ifdef AUDIT
    mt19937_64 rnd(219353);
#else
    mt19937_64 rnd(1601007);
#endif
    for(int t=0;t<128&&out.size()<5;t++){
        z v=0;
        for(auto b:ker)if(rnd()&1)v^=b;
        z a=transpose(v,d);
        if(a==eye(d)||!inv(a,d)||find(out.begin(),out.end(),a)!=out.end())continue;
        assert(times(a,s,d)==times(s,a,d)&&times(a,g,d)==times(g,a,d));
        out.push_back(a);
    }
    return out;
}

struct Ranks {
    int d,e,D0=0,C0=0,nq=0;
    z s,t,g,h;
    int idx[10][10]{},i0[D]{},i1[D]{},cube[10][10][10]{};
    Pull S,G;
    Lin images;
    vector<z> basis;
    w qrow[1<<E][D]{};  // Zeilen der Abbildung q -> y q für jedes y
    w cubic[L][C]{};    // Gleichungen pro Kopplungsbit
    vector<Equations> conditions;
    Stats &st;
    bool test;
    Ranks(int d0,int e0,z s0,z t0,z g0,z h0,Stats& stats,bool audit):
        d(d0),e(e0),s(s0),t(t0),g(g0),h(h0),st(stats),test(audit){
        assert(2<=d&&d<=10&&1<=e&&e<=E&&d+e<=11);
        for(int i=0;i<d;i++)for(int j=i;j<d;j++){
            idx[i][j]=idx[j][i]=D0;i0[D0]=i;i1[D0++]=j;
            for(int k=j;k<d;k++){
                int a[]={i,j,k};
                do{cube[a[0]][a[1]][a[2]]=C0;}while(next_permutation(a,a+3));
                C0++;
            }
        }
        assert(C0<=C&&D0<=D&&D0*e<128);
        S=pull(s);G=pull(g);
    }
    Pull pull(z a)const{
        Pull A;
        z tr=transpose(a,d);
        for(int r=0;r<D0;r++){
            for(u x=col(tr,d,i0[r]);x;x&=x-1)
                for(u y=col(tr,d,i1[r]);y;y&=y-1)
                    A.c[r]^=bit(idx[bit0(x)][bit0(y)]);
        }
        return A;
    }
    // q(sx)=t q(x), q(gx)=h q(x)
    void intertwine(Wide& eq,const Pull& a,z b){
        z rows[D]={};
        for(int i=0;i<D0;i++){
            images.add(a.c[i]^bit(i));
            for(w x=a.c[i];x;x&=x-1)rows[bit0(x)]|=unit(i);
        }
        z bt=transpose(b,e);
        for(int i=0;i<e;i++){
            z m=0;
            for(u y=col(bt,e,i);y;y&=y-1)m|=unit(D0*bit0(y));
            for(int j=0;j<D0;j++)eq.add((rows[j]<<(i*D0))^(m<<j));
        }
    }
    bool prepare(){
        Wide eq;
        intertwine(eq,S,t);intertwine(eq,G,h);
        nq=e*D0-eq.rank;
        assert(nq<=63);st.maxq=max(st.maxq,nq);
        if(!nq)return false;
        basis=eq.kernel(e*D0);
        assert((int)basis.size()==nq);
        for(int i=0;i<nq;i++)for(z v=basis[i];v;v&=v-1){
            int k=bit0(v);qrow[1<<(k/D0)][k%D0]|=bit(i);
        }
        for(int y=1;y<(1<<e);y++){
            if(y&(y-1))for(int j=0;j<D0;j++)
                qrow[y][j]=qrow[y&(y-1)][j]^qrow[y&-y][j];
            if(!any_of(qrow[y],qrow[y]+D0,[](w x){return x!=0;}))return false;
        }
        for(auto& sub:lattice(e,t,h)){
            Lin m;
            for(auto y:sub.basis)for(int j=0;j<D0;j++)m.add(qrow[y][j]);
            if(m.rank==nq)continue; // Nullabbildung in jedem Summanden abgezogen
            Equations c{{},sub.mu};
            for(auto x:m.b)if(x)c.rows.push_back(x);
            conditions.push_back(move(c));
        }
        return true;
    }
    z full(const Lin& eq)const{
        if(eq.rank==nq)return 0;
        z pos=0,neg=0;
        for(auto& c:conditions){
            Lin a=eq;
            for(w x:c.rows)if(a.add(x)&&a.rank==nq)break;
            plusEq(c.mu>0?pos:neg,product(abs(int64_t(c.mu)),bit(nq-a.rank)-1));
        }
        assert(pos>=neg&&pos-neg<=bit(nq-eq.rank));
        return pos-neg;
    }
    // λ hat pro W-Basisvektor d Koeffizienten von B und ein S-Bit.
    u change(u l,z a,z b)const{
        u res=0;
        const u mask=(1u<<d)-1;
        z tr=transpose(a,d);
        for(int j=0;j<e;j++){
            u x=0;
            for(u y=col(b,e,j);y;y&=y-1)x^=l>>((d+1)*bit0(y));
            res|=(act(tr,d,x&mask)|(x&(1u<<d)))<<((d+1)*j);
        }
        return res;
    }
    void fixed(Gauss<u,L>& eq,z a,z b)const{
        u rows[L]={};
        for(int j=0;j<(d+1)*e;j++){
            u x=1u<<j;
            for(u v=change(x,a,b)^x;v;v&=v-1)rows[bit0(v)]|=x;
        }
        for(auto x:rows)eq.add(x);
    }
    void cubic_rows(){
        for(int a=0;a<e;a++)for(int j=0;j<D0;j++){
            int i=i0[j],k=i1[j];w x=qrow[1<<a][j];
            for(int r=0;r<d;r++)cubic[(d+1)*a+r][cube[r][i][k]]^=x;
            cubic[(d+1)*a+d][cube[i][i][k]]^=x;
            cubic[(d+1)*a+d][cube[i][k][k]]^=x;
        }
    }
    Lin relation(u l)const{
        Lin eq;
        w rows[C]={};
        for(u v=l;v;v&=v-1){
            auto *src=cubic[bit0(v)];
            for(int j=0;j<C0;j++)rows[j]^=src[j];
        }
        for(int j=0;j<C0;j++)if(eq.add(rows[j])&&eq.rank==nq)break;
        return eq;
    }
    Lin quotient(u l)const{
        Lin N=images;
        for(int j=0;j<e;j++,l>>=d+1)for(int i=0;i<d;i++){
            w v=(l>>d&1)?bit(idx[i][i]):0;
            for(u b=l&((1u<<d)-1);b;b&=b-1)v^=bit(idx[bit0(b)][i]);
            N.add(v);
        }
        return N;
    }
    // Gegenprobe: kleine Intertwiner-Räume vollständig durchlaufen,
    // Rang der q-Zeilen und der Faser anstelle beider Inversionen.
    z direct(u l,const Lin& Q,const Lin& N)const{
        z count=0;
        const w mask=bit(D0)-1;
        for(w i=1;i<bit(nq);i++){
            bool ok=true;
            for(w x:Q.b)if(parity(x&i)){ok=false;break;}
            if(!ok)continue;
            z q=applyCols(basis.data(),i);
            Lin E0,F=N;
            for(int a=0;a<e;a++,q>>=D0){E0.add(w(q)&mask);F.add(w(q)&mask);}
            if(E0.rank==e)plusEq(count,l?unit(D0-F.rank):1);
        }
        return count;
    }
    z term(u l){
        Lin eq=relation(l);
        z n=full(eq);
        if(!n)return 0;
        st.valid++;
        Lin N=quotient(l);
        int f=D0-N.rank;
#ifdef AUDIT
        // Der Dualraum der Faser besteht aus den Funktionalen auf
        // Q, die N und sämtliche Zeilen von q annullieren.
        auto ann=N.kernel(D0);
        assert(int(ann.size())==f);
        z count=0;
        auto impose=[&](Lin& a,int y,w phi){
            w row=0;
            for(;phi;phi&=phi-1)row^=qrow[y][bit0(phi)];
            a.add(row);
        };
        if(f<=10){
            for(w x=0;x<bit(f);x++){
                Lin a=eq;w phi=applyCols(ann.data(),x);
                for(int j=0;j<e;j++)impose(a,1<<j,phi);
                plusEq(count,full(a));st.tests++;
            }
        }else{
            // Für große Dualräume alle 2^e Formen, ohne Reduktion.
            for(int y=0;y<(1<<e);y++){
                Lin a=eq;
                for(w phi:ann)impose(a,y,phi);
                plusEq(count,full(a));st.tests++;
            }
            count=exact(product(count,unit(f)),unit(e));
        }
#else
        // Für y in (t*-1)W* + (h*-1)W* liegt y q automatisch in N.
        Gauss<u,E> rem;
        for(z a:{t,h}){
            z tr=transpose(a,e);
            for(int i=0;i<e;i++)rem.add(col(tr,e,i)^(1u<<i));
        }
        z count=n;
        if(f)for(int y=1;y<(1<<e);y++)if(rem.rem(y)==(u)y){
            Lin a=eq;
            w req[D]={};
            for(int j=0;j<D0;j++)if(qrow[y][j]){
                for(w v=N.rem(bit(j));v;v&=v-1)req[bit0(v)]^=qrow[y][j];
            }
            for(int j=0;j<D0;j++)a.add(req[j]);
            plusEq(count,full(a));st.tests++;
        }
        if(f)count=exact(product(count,unit(f+rem.rank)),unit(e));
#endif
        if(test&&nq<=10)assert(direct(l,eq,N)==count);
        return count;
    }
    // Bilder im Koordinatenraum der festen λ via freie Bits. Kein
    // Vollständigkeitsanspruch an die Erzeuger nötig.
    struct Transform {
        vector<u> lo,hi;
        int split;
        u operator()(u i)const{return lo[i&((1u<<split)-1)]^hi[i>>split];}
    };
    void count(bool raw,bool child){
        st.pairs++;
        if(!prepare())return;
        z num=full(Lin{});
        if(test&&nq<=10)assert(direct(0,Lin{},Lin{})==num);
        st.parents=num;
        if(!num)return;
        st.active++; if(!child)return; assert((d+1)*e<=L);
        Gauss<u,L> eq;
        fixed(eq,s,t);fixed(eq,g,h);
        vector<u> ker=eq.kernel((d+1)*e);
        int k=ker.size();
        st.maxl=k;
        if(!k)return;
        assert(k<=20);
        st.lambda=bit(k)-1;
        cubic_rows();
        vector<Transform> gens;
        if(!raw&&k>=7){
            vector<int> free;
            for(int j=0;j<(d+1)*e;j++)if(!eq.b[j])free.push_back(j);
            auto add=[&](z a,z b){
                u cols[L]={};
                Gauss<u,L> rank;
                for(int j=0;j<k;j++){
                    u v=change(ker[j],a,b);
                    for(int i=0;i<k;i++)cols[j]|=((v>>free[i])&1)<<i;
                    assert(applyCols(ker.data(),cols[j])==v);
                    rank.add(cols[j]);
                }
                assert(rank.rank==k);
                Transform tr{{},{},k/2};
                for(u i=0;i<bit(tr.split);i++)tr.lo.push_back(applyCols(cols,i));
                for(u i=0;i<bit(k-tr.split);i++)tr.hi.push_back(applyCols(cols+tr.split,i));
                gens.push_back(move(tr));
            };
            for(auto a:commuting(d,s,g))add(a,eye(e));
            for(auto b:commuting(e,t,h))add(eye(d),b);
        }
        vector<unsigned char> used(bit(k));
        vector<u> orbit;u total=0;
        for(u i=1;i<bit(k);i++)if(!used[i]){
            orbit.clear();orbit.push_back(i);used[i]=1;
            for(size_t j=0;j<orbit.size();j++)for(auto& tr:gens){
                u x=tr(orbit[j]);
                if(!used[x]){used[x]=1;orbit.push_back(x);}
            }
            u l=applyCols(ker.data(),i);
            assert(l&&l==change(l,s,t)&&l==change(l,g,h));
            z result=term(l);
            plusEq(st.count,product(result,orbit.size()));
            total+=orbit.size();st.orbits++;
        }
        assert(total==st.lambda);
    }
};
struct Task { z g,h,t,weight; int k; };
int main(int argc,char **argv){
    // d+e von lo bis hi, p (0 = alle Eichprimzahlen), Modus, optional d
    assert(argc==5||argc==6);
    int lo=stoi(argv[1]),hi=stoi(argv[2]),prime=stoi(argv[3]),only=argc==6?stoi(argv[5]):0;
    string mode=argv[4];bool raw=mode=="raw",test=mode=="test"||raw;
    assert(3<=lo&&lo<=hi&&hi<=11);
    assert(prime==0);
    assert(test||mode=="run"||mode=="probe");
    auto mods=input();
    for(auto& V:mods)for(auto& W:mods){
        int d=V.d,e=W.d,p=V.p;
        if(p==1||(prime&&prime!=p)||(only&&d!=only)||d+e<lo||d+e>hi||e>d*(d+1)/2)continue;
        if(W.p!=1&&W.p!=p)continue;
        if(e==7&&W.p==1)continue;
        auto start=omp_get_wtime();
        vector<Task> jobs;
        z t=eye(e);
        int twists=W.p==1?1:p-1;
        for(int k=1;k<=twists;k++){
            t=times(t,W.s,e);
            for(auto& x:V.cls)for(auto& y:W.cls)if(W.p==1||x.a==y.a){
                if(mode=="probe"&&x.g!=eye(d))continue;
                jobs.push_back({x.g,y.g,t,product(x.weight,y.weight),k});
            }
        }
        vector<Stats> out(jobs.size());
        #pragma omp parallel for schedule(dynamic,2)
        for(size_t i=0;i<jobs.size();i++){
            auto [g,h,t1,weight,k]=jobs[i];
            Ranks r(d,e,V.s,t1,g,h,out[i],test);
            r.count(raw,d+e<hi);
        }
        Stats sums;
        for(size_t i=0;i<jobs.size();i++){
            auto [g,h,t1,weight,k]=jobs[i];
            auto& a=out[i];
            if(g==eye(d)&&h==eye(e)){
                assert(weight==1);
                cout<<"I "<<V.id<<" "<<W.id<<" "<<k<<" "<<str(a.parents)<<"\n";
            }
            a.parents=product(a.parents,weight);
            a.count=product(a.count,weight);
            sums.add(a);
        }
        z den=product(V.order,W.order);
        if(mode!="probe"&&(sums.parents%den||sums.count%den)){
            cerr<<"Rest "<<V.id<<" "<<W.id<<" "<<str(sums.parents)<<" "<<str(sums.count)<<" / "<<str(den)<<endl;
            abort();
        }
        cout<<(mode=="probe"?"T ":"R ")<<V.id<<" "<<W.id<<" "<<p<<" "<<d<<" "<<e<<" "<<V.f<<" "<<W.f<<" "
            <<str(sums.parents)<<" "<<str(sums.count)<<" "<<str(den)<<" "
            <<sums.pairs<<" "<<sums.active<<" "<<sums.lambda<<" "<<sums.orbits<<" "
            <<sums.valid<<" "<<sums.tests<<" "<<sums.maxq<<" "<<sums.maxl<<" "
            <<omp_get_wtime()-start<<endl;
    }
}
