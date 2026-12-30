#ifdef NDEBUG
#error assertions required
#endif
#include "hoch_pc.hpp"
#ifdef FALT
#include "falt.hpp"
#endif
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
static int probezahl;
static double cpu(){
    timespec t{};assert(!clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t));return t.tv_sec+1e-9*t.tv_nsec;
}
struct ProfileRun{
    double estimate=0;
    U sums[12]{};
    u64 frames=0,acts=0;
};
struct Engine:PC{
    ProfileRun stats;
    using Group=vector<Map>;
    mt19937_64 rnd{123};
    int J=0,phi[12]{},eps[12]{};
    const Parent& parent;
    Engine(const Profile& a,const Parent& p):PC(a),parent(p){}
    // Das nächste Bit der Differenz, wenn ein Erzeuger auf ein Normalwort geht.
    bool diff(int j,u32 word,int t)const{
        int z=-phi[j],mask=(1<<(wt[j]+t-1));
        BITS(a,word)z+=phi[low(a)];
        assert(!(z&(mask-1)));
        return z&mask;
    }
    void normalize(Map& u,int t)const{
        for(int i=0;i<n&&wt[i]+t<=J;i++)
            if(diff(i,u[i],t))u[i]^=unit(low(u32(eps[wt[i]+t])));
    }
    // Ein zusätzliches Bit der Zielgleichung pro Relation, inklusive Übertrag.
    void character(Aff& eq,int t,int m0){
        for(int w=2;w+t<=J;w++)for(auto [j,i]:R[w]){
            int b=1<<(w+t-1),z=j==i?-2*phi[j]:0;
            U row=0;
#ifdef FREI
            if(j==i)row^=big(m0+j);
#endif
            for(int s=start[w];s<start[w+t];s++)if(rel[j][i][s]){
                z+=phi[s];
#ifdef FREI
                if(wt[s]==w)row^=big(m0+s);
#endif
            }
            assert(!(z&(b-1)));
            BITS(k,u32(eps[w+t]))row^=rel[j][i][low(k)];
            eq.put(row^((z&b)?Aff::C:0));
        }
    }
    struct Lift{
        u64 left[64]{},piv=0;U right[64]{};
        void put(u64 y,U v,Aff& eq){
            while(y){
                int j=high(y);
                if(!left[j]){left[j]=y;right[j]=v;piv|=one(j);return;}
                y^=left[j];v^=right[j];
            }
            eq.put(v);
        }
        u64 back(u64 a,U x)const{
            BITS(b,piv){
                int i=low(b);
                if(parity(x&right[i])^par(a&left[i]))a|=one(i);
            }
            return a;
        }
    };
    U solve(int t,Map g,const Map& diag,Group h,double scale=1){
        const auto& cols=X[t];
        int m0=cols.size(),a=h.size(),extra=0;
        vector<PairH> moves;
#ifdef FREI
        if(t<J)extra=start[J-t+1];
        for(auto [j,s]:shift[t])moves.push_back({j,int(unit(s))});
#else
        normalize(g,t);
        for(auto& u:h)normalize(u,t);
        for(auto [j,s]:shift[t]){
            int mask=unit(s);
            if(wt[s]<=J&&phi[s])mask^=unit(low(u32(eps[wt[s]])));
            if(mask)moves.push_back({j,mask});
        }
#endif
        int q=a+moves.size(),m=m0+extra;
        assert(q<64&&m<127);
        Aff eq;
        for(int i=0;i<m0;i++)at(cols[i])=big(i);
        character(eq,t,m0);
        if(eq.bad){clear(t);return 0;}
        for(int w=3;w<=c-t;w++){
            triple(w,w+t,[&](U x){eq.put(Aff::form(x));});
            if(eq.bad){clear(t);return 0;}
        }
        images(id);
        for(int i=0;i<a;i++)for(int j=0;j<n;j++)
            BITS(b,u32(h[i][j]^id[j]))im[j][low(b)]|=big(i);
        for(int i=a;i<q;i++){
            auto [j,s]=moves[i-a];BITS(b,u32(s))im[j][low(b)]|=big(i);
        }
        u64 rows[128]{},via[128]{},pivot[64]{};
        int r=0,rank=0;
        errors(t,[&](U x,int){assert(!(x>>q));rows[r++]=x;});
        assert(r==m0);
        for(int j=0;j<extra;j++){
            for(int i=0;i<a;i++)if(diff(j,h[i][j],t))rows[m0+j]|=one(i);
            for(int i=a;i<q;i++)if(moves[i-a].j==j&&diff(j,unit(j)^moves[i-a].i,t))
                rows[m0+j]|=one(i);
        }
        for(int i=0;i<m;i++){
#ifdef WECHSEL
            int j=m-1-i;
#else
            int j=i;
#endif
            u64 y=rows[j];
            while(y){
                int l=high(y);
                if(!pivot[l]){pivot[l]=y;eq.put(big(j));rank++;break;}
                y^=pivot[l];
            }
        }
        if(eq.bad){clear(t);return 0;}
        bool trivial=diag==id;
        Lift lift;
        if(!trivial){
            for(int i=0;i<m0;i++){
                int j=cols[i].s;BITS(b,u32(diag[j]))via[i+low(b)-j]^=rows[i];
            }
            images(g);r=0;
            errors(t,[&](U x,int){lift.put(via[r++],Aff::form(x),eq);});
            for(int j=0;j<extra;j++){
                U x=big(m0+j);
                BITS(b,u32(diag[j]))x^=big(m0+low(b));
                lift.put(rows[m0+j],x^(diff(j,g[j],t)?Aff::C:0),eq);
            }
        }else if(t<c-2){
            for(int i=0;i<m;i++)lift.put(rows[i],0,eq);
        }
        clear(t);
        if(eq.bad)return 0;
        U forms[128];
        int dim0=eq.solution(forms,m);
        assert(dim0<127);
        if(t==c-2)return big(dim0);
        assert(__builtin_popcountll(lift.piv)==rank&&dim0<63);
        auto apply=[&](Map u,u64 code,bool outer=false){
            BITS(b,code){
                int i=low(b);
                if(i<a)u=prod(u,h[i],t);
                else{
                    auto [j,s]=moves[i-a];
                    BITS(v,u32(s))u[j]^=outer?diag[low(v)]:unit(low(v));
                }
            }
            return u;
        };
        Group next;next.reserve(q-rank);
        // Abstand eins liefert den Kern für die zweite Stufe.
        BITS(b,(one(q)-1)^lift.piv)next.push_back(apply(id,lift.back(b&-b,0)));
#ifdef FALT
#include "letzte.hpp"
#endif
        U ans=0;
        u64 stride=1;
        if(probezahl)while(one(dim0)/stride>u64(probezahl))stride*=2;
        double begin=stride>1?cpu():0;
        for(u64 loop=0;loop<one(dim0);loop+=stride){
            u64 val=loop+(stride>1?rnd()%stride:0);
            U z=0;
            for(int i=0;i<m;i++)if(parity(forms[i]&((U(val)<<1)|1)))z|=big(i);
            for(int i=0;i<m0;i++)at(cols[i])=-U((z>>i)&1);
            Map up=trivial?id:apply(g,lift.back(0,z|Aff::C),true);
            for(int i=0;i<extra;i++)if(z&big(m0+i))phi[i]|=unit(wt[i]+t-1);
            increment(ans,solve(t+1,up,diag,next,scale*stride));
            for(int i=0;i<extra;i++)phi[i]&=unit(wt[i]+t-1)-1;
        }
        if(stride>1)stats.estimate+=(cpu()-begin)*scale*(stride-1);
        clear(t);
        return ans;
    }
    // Bestimme die führenden Marken aus Quadraten und Kommutatoren.
    void count(const vector<Diag>& gs){
        for(auto [l,b]:parent.marks){
            eps[1]=l;eps[2]=b<<d;
            for(J=2;J<=c;J++){
#ifdef FALT
                if(J>3)break;
#endif
                if(J>2){
                    int chosen=0;
                    for(unsigned x=1;x<unit(dim[J]);x++){
                        bool ok=true;
                        for(auto [j,i]:R[J]){
                            int v=i==j&&((eps[J-1]>>i)&1);
                            BITS(u,x)v^=int(rel[j][i][start[J]+low(u)]&1);
                            if(v){ok=false;break;}
                        }
                        if(ok){assert(!chosen);chosen=x<<start[J];}
                    }
                    if(!chosen)break;
                    eps[J]=chosen;
                }
                for(int i=0;i<n;i++)phi[i]=wt[i]<=J&&(eps[wt[i]]&unit(i))?unit(wt[i]-1):0;
                for(auto& g:gs){
                    bool ok=true;
                    for(int i=0;i<d;i++)if(par(g.g[i]&l)!=phi[i]){ok=false;break;}
                    if(!ok)continue;
                    for(int i=d;i<start[J+1];i++)assert(par(g.g[i]&eps[wt[i]])==bool(phi[i]));
                    stats.acts++;
                    increment(stats.sums[J],solve(1,g.g,g.g,{}),g.w);
                }
            }
        }
    }
    void frame(int w,const vector<Diag>& gs){
        if(w>c){stats.frames++;count(gs);return;}
        auto kernel=lines(w);
        int k=dim[w],t=kernel.size();
        if(t<k)return;
        assert(t<32);
        U limit=1;
        for(int i=1;i<=k;i++){
            limit*=one(t-k+i)-1;
            assert(!(limit%(one(i)-1)));limit/=one(i)-1;
        }
        assert(!(limit>>64));
        u64 step=1;
        if(probezahl&&c==3)step=1+(u64(limit)-1)/4096;
        double startCPU=step>1?cpu():0;
        subspaces(t,k,0,u64(limit),step,[&](auto v){
            u32 row[6];Piv<u32> sub;
            for(int i=0;i<k;i++){row[i]=app(kernel.data(),v[i]);sub.add(row[i],unit(i));}
            for(int i=0;i<(int)R[w].size();i++){
                auto [j,u]=R[w][i];
                for(int s=0;s<k;s++)rel[j][u][start[w]+s]=-U((row[s]>>i)&1);
            }
            vector<Diag> ng;ng.reserve(gs.size());
            for(auto& g:gs){
                Diag z=g;bool ok=true;
                for(int i=0;i<k;i++){
                    u32 x=g.id?row[i]:transform(w,g.g,row[i]);u32 y=sub.project(x);
                    if(x){ok=false;break;}
                    BITS(a,y)z.g[start[w]+low(a)]|=unit(start[w]+i);
                }
                if(ok)ng.push_back(z);
            }
            assert(!ng.empty());
            frame(w+1,ng);
        });
        if(step>1)stats.estimate+=(step-1)*(cpu()-startCPU);
    }
    void run(const Parent& p){
        Key key={p.order,p.id};
        vector<Diag> gs;
        Base b{};b.init(p,dim[3]);
        for(auto [j,i]:R[2]){
            BITS(s,b.q[mon[i][j]])rel[j][i][d+low(s)]=~U(0);
        }
        assert(int(lines(3).size())==p.t);
        auto insert=[&](const vector<int>& u,u64 w){
            auto a=b.make(u,w);Diag g{};g.w=w;g.id=a.identity;
            for(int i=0;i<d;i++)g.g[i]=a.G.col[i];
            for(int i=0;i<b.e;i++)g.g[d+i]=a.H.col[i]<<d;
            gs.push_back(g);
        };
        if(table.contains(key)){
            assert(ord.at(key)==p.orderGL);
            for(auto& [w,u]:table.at(key))insert(u,w);
        }else{
            assert(p.orderGL<=1000000);
            for(auto& u:aut_matrices(d,p.q,false))insert(u,1);
            assert(gs.size()==p.orderGL);
        }
        frame(3,gs);if(probezahl)return;
        for(int j=2;j<=c;j++){
            auto& x=stats.sums[j];
            if(x%p.orderGL){cerr<<"Rest "<<p.id<<" "<<j<<" "<<decimal(x)<<" / "<<p.orderGL<<"\n";abort();}
            x/=p.orderGL;
        }
    }
};
void run(const Profile& a,const string& prefix,int take){
    prepare(a.d);
    vector<const Parent*> ps;
    for(auto& p:lists[{a.d,a.e}])if(p.t>=a.name[2]-'0')ps.push_back(&p);
    int size=ps.size();
    if(take>0){
        mt19937_64 rnd(191);
        map<int,vector<const Parent*>> groups;
        for(auto p:ps)groups[p->t].push_back(p);
        ps.clear();
        for(auto& [k,v]:groups){
            shuffle(v.begin(),v.end(),rnd);
            v.resize(min(int(v.size()),take));ps.insert(ps.end(),v.begin(),v.end());
        }
    }
    int z=ps.size();clock_t before=clock();
    vector<ProfileRun> st(z);
    vector<char> done(z);
    string path="daten/marke/m5/"+prefix+a.name;
    ofstream log;
    if(!take){
        ifstream prev(path+".log");string line;uintmax_t len=0;
        while(getline(prev,line)){
            if(prev.eof()){filesystem::resize_file(path+".log",len);break;}
            len+=line.size()+1;
            istringstream f(line);int i,id;u64 order;string val;
            f>>i>>id>>order;
            assert(f&&i>=0&&i<z&&!done[i]&&ps[i]->id==id&&ps[i]->orderGL==order);
            auto& e=st[i];
            for(int j=2;j<=a.c;j++){f>>val;e.sums[j]=parse(val);}
            f>>e.frames>>e.acts;assert(f);done[i]=1;
        }
        log.open(path+".log",ios::app);assert(log);
    }
    #pragma omp parallel for schedule(dynamic,4)
    for(int i=0;i<z;i++){
        if(done[i])continue;
        auto& p=*ps[i];
        Engine engine(a,p);
        engine.run(p);
        auto& r=st[i];r=engine.stats;
        if(!take){
            ostringstream buf;
            buf<<i<<" "<<p.id<<" "<<p.orderGL;
            for(int j=2;j<=a.c;j++)buf<<" "<<decimal(r.sums[j]);
            buf<<" "<<r.frames<<" "<<r.acts<<"\n";
            #pragma omp critical
            {log<<buf.str()<<flush;assert(log);}
        }
    }
    ProfileRun all;
    for(auto& r:st){
        for(int j=2;j<=a.c;j++)increment(all.sums[j],r.sums[j]);
        all.estimate+=r.estimate;all.acts+=r.acts;all.frames+=r.frames;
    }
    double sec=double(clock()-before)/CLOCKS_PER_SEC;
    ostringstream s;
    s<<a.name;
    for(int j=2;j<=a.c;j++)s<<" "<<decimal(all.sums[j]);
    s<<" "<<size<<" "<<z<<" "<<all.frames<<" "<<all.acts<<" "<<fixed<<setprecision(5)<<sec<<' '<<(sec+all.estimate)*size/max(1,z)<<"\n";
    if(!take){ofstream f(path+".txt");f<<s.str();f.close();assert(f);}
    cout<<s.str()<<flush;
}
int main(int argc,char** argv){
    assert(argc>=3);
    int n=stoi(argv[1]),take=stoi(argv[2]);assert(n<=11&&n>=6&&take>=-1);
    probezahl=take?8:0;read_data(n);
#ifdef FREI
    string prefix="frei_";
#ifdef FALT
    prefix="falt_";
#endif
#else
    string prefix="norm_";
#endif
    for(auto& a:plan)if((argc==3&&a.c>=5)||find(argv+3,argv+argc,a.name)!=argv+argc||
            (argc==4&&string(argv[3])=="kurz"&&a.c<=4))run(a,prefix,take);
}
