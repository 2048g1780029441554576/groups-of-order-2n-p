#ifdef NDEBUG
#error assertions required
#endif
#include "hoch_pc.hpp"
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
struct ProfileRun{
    u64 frames=0,acts=0,nodes[12]{};
    int mx[12]{};
    U total=0,marked=0;
#ifdef TEIL
    U cyclic=0;
#endif
    double estimate=0;
    void plus(const ProfileRun& b){
        frames+=b.frames;acts+=b.acts;estimate+=b.estimate;
        for(int i=1;i<12;i++){
            mx[i]=max(mx[i],b.mx[i]);nodes[i]+=b.nodes[i];
        }
    }
    void show(ostream& f,int c)const{
        f<<frames<<" "<<acts;
        for(int i=1;i<=c-2;i++)f<<" "<<nodes[i]<<"/"<<mx[i];
    }
};
static double cpu(){
    timespec t{};assert(!clock_gettime(CLOCK_THREAD_CPUTIME_ID,&t));return t.tv_sec+1e-9*t.tv_nsec;
}
struct Engine:PC{
    ProfileRun stats;
    int sample;
    mt19937_64 rnd;
    using Group=vector<Map>;
    Engine(const Profile& a,int limit):PC(a),sample(limit),rnd(990){}
#ifdef TEST
    // Alle Tripel und beide Seiten der Bildgleichungen vollständig sammeln.
    // Diesmal werden auch die durch die Gewichtsgrenze entfallenen
    // Überlappungen einbezogen und alle Ebenen des Ergebnisses geprüft.
    void audit(const Map& u,const Group& h,int t){
        images(u);
        for(int i=0;i<(int)h.size();i++){
            U a=big(i);
            for(int j=0;j<n;j++){
                for(int r=0;r<n;r++)im[j][r]&=~a;
                BITS(s,u32(h[i][j]))im[j][low(s)]|=a;
            }
        }
        for(int j=0;j<n;j++)for(int i=0;i<=j;i++){
            int w=i==j?wt[i]+1:wt[i]+wt[j];
            Word a=im[j],b;
            mul(a,im[i],~U(0),0,c);
            if(i!=j){b=im[i];mul(b,im[j],~U(0),0,c);}
            for(int r=0;r<n;r++)if(U x=rel[j][i][r])mul(b,im[r],x,0,c);
            for(int r=0;r<n&&wt[r]<=w+t;r++)assert(a[r]==b[r]);
            for(int s=0;s<=i;s++){
                Word left=pairword(j,i),right;add(left,s,~U(0),c);
                right[j]=~U(0);mul(right,pairword(i,s),~U(0),0,c);
                int z=j==i?wt[j]+1+wt[s]:i==s?wt[j]+wt[i]+1:wt[j]+wt[i]+wt[s];
                for(int r=0;r<n&&wt[r]<=z+t;r++)assert(left[r]==right[r]);
            }
        }
    }
#endif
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
    // Bits der führenden Funktionale auf allen Schichten.
    unsigned label=0;
    int pivotMark[13]{};
    int value(int i)const{return (label&unit(i))?int(unit(wt[i]-1)):0;}
    int imageValue(unsigned u)const{
        int v=0;BITS(b,u&label)v+=unit(wt[low(b)]-1);return v;
    }
    // Ausgewählte Hebung eines Bildwechsels auf den nächsten Abstand.
    void adjust(Map& g,int t){
        for(int i=0;i<start[target-t+1] && t<target;i++){
            int s=wt[i]+t;
            int error=imageValue(g[i])-value(i);
            assert((error&(unit(s-1)-1))==0);
            if(error&unit(s-1))g[i]^=unit(pivotMark[s]);
        }
    }
    U solve(int t,Map g,const Map& diag,const Group& previous,double scale){
        stats.nodes[t]++;
        const auto& cols=X[t];
        int m=cols.size();
        Group h=previous;
        if(t<target){
            for(auto& u:h)adjust(u,t);
            adjust(g,t);
        }
        for(auto [j,s]:shift[t]){
            if(wt[s]<=target&&s==pivotMark[wt[s]])continue;
            Map u=id;u[j]^=unit(s);
            if(value(s))u[j]^=unit(pivotMark[wt[s]]);
            h.push_back(u);
        }
        int q=h.size();
        assert(q<64);
        Aff eq;
        for(int i=0;i<m;i++)at(cols[i])=big(i);
        // Aus den bereits festen Stellen kommt der ganzzahlige Übertrag.
        for(int w=2;w+t<=target;w++)for(auto [j,i]:R[w]){
            int s=w+t,carry=i==j?-2*value(i):0;
            for(int k=start[w];k<start[s];k++)if(rel[j][i][k])carry+=value(k);
            assert(!(carry&(unit(s-1)-1)));
            U a=(carry&unit(s-1))?Aff::C:0;
            for(int k=start[s];k<start[s+1];k++)if(value(k))a^=rel[j][i][k];
            eq.put(a);
        }
        for(int w=3;w<=c-t;w++){
            triple(w,w+t,[&](U x){eq.put(Aff::form(x));});
            if(eq.bad){clear(t);return 0;}
        }
        // Unipotente Erzeuger und die neuen Elementaränderungen.
        images(id);
        for(int i=0;i<q;i++)for(int j=0;j<n;j++)
            BITS(b,u32(h[i][j]^id[j]))im[j][low(b)]|=big(i);
        u64 rows[128],via[128]{},pivot[64]{};
        int r=0,rank=0;
        errors(t,[&](U x,int j){assert(!(x>>q));rows[r++]=x;});
        assert(r==m);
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
            for(int i=0;i<m;i++){
                int j=cols[i].s;BITS(b,u32(diag[j]))via[i+low(b)-j]^=rows[i];
            }
            images(g);r=0;
            errors(t,[&](U x,int j){lift.put(via[r++],Aff::form(x),eq);});
        }else if(t<c-2
#ifdef TEST
          ||true
#endif
        ){
            for(int i=0;i<m;i++)lift.put(rows[i],0,eq);
        }
        clear(t);
        if(eq.bad)return 0;
        U forms[128];
        int dim0=eq.solution(forms,m);
        stats.mx[t]=max(stats.mx[t],dim0);
#ifndef TEST
        if(t==c-2)return big(dim0);
#endif
        assert(__builtin_popcountll(lift.piv)==rank&&dim0<63);
        auto apply=[&](Map u,u64 code,bool outer=false){
            BITS(b,code)u=prod(u,h[low(b)],t);
#ifdef TEST
            for(int i=0;i<n;i++)assert(!((imageValue(u[i])-value(i))&(unit(min(target,wt[i]+t))-1)));
#endif
            return u;
        };
        Group next;next.reserve(q-rank);
        BITS(b,(one(q)-1)^lift.piv)next.push_back(apply(id,lift.back(b&-b,0)));
#ifdef TEST
        U z0=0;u64 test=(rnd()|1);
        for(int i=0;i<m;i++){
            bool bit=parity(forms[i]&test);
            at(cols[i])=-U(bit);if(bit)z0|=big(i);
        }
        audit(trivial?id:apply(g,lift.back(0,z0|Aff::C),true),next,t);
        if(t==c-2){clear(t);return big(dim0);}
#endif
        U ans=0;
        u64 lim=one(dim0),stride=1;
        if(sample)while(lim/stride>u64(sample))stride*=2;
        double before=sample?cpu():0;
        for(u64 j=0;j<lim;j+=stride){
            u64 val=j+(stride==1?0:rnd()%stride);
            U z=0;
            for(int i=0;i<m;i++){
                bool bit=parity(forms[i]&((U(val)<<1)|1));
                at(cols[i])=-U(bit);
                if(bit)z|=big(i);
            }
            Map up=trivial?id:apply(g,lift.back(0,z|Aff::C),true);
            increment(ans,solve(t+1,up,diag,next,scale*stride));
        }
        if(stride>1)stats.estimate+=(cpu()-before)*(stride-1)*scale;
        clear(t);
        return ans;
    }
    void frame(int w,const vector<Diag>& gs){
        if(w>c){
            stats.frames++;
            for(unsigned bottom:labels){
              label=bottom;
              bool ok=true;
              for(int s=3;s<=target;s++){
                unsigned aim=0;
                Piv<u32> rows;
                for(int l=0;l<dim[s];l++){
                    unsigned row=0;
                    for(int k=0;k<int(R[s].size());k++){
                        auto [x,y]=R[s][k];
                        if(rel[x][y][start[s]+l])row|=unit(k);
                        if(x==y&&value(x))aim|=unit(k);
                    }
                    rows.add(row,unit(l));
                }
                unsigned coeff=rows.project(aim);
                if(aim){ok=false;break;}
                assert(coeff);label|=coeff<<start[s];
              }
              if(!ok)continue;
              for(int s=1;s<=target;s++)pivotMark[s]=low(label&~(unit(start[s])-1));
              for(auto& g:gs){
                bool fixed=true;
                for(int i=0;i<d;i++)if(par(g.g[i]&label)!=value(i)){fixed=false;break;}
                if(!fixed)continue;
                for(int i=d;i<start[target+1];i++)assert(par(g.g[i]&label)==bool(value(i)));
                stats.acts++;
                auto count=solve(1,g.g,g.g,{},1);
                if(!sample)increment(stats.total,count,g.w);
              }
            }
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
        assert(!(limit>>64));
        subspaces(t,k,0,u64(limit),1,[&](auto v){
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
    }
    vector<unsigned> labels;
    void run(const Parent& p){
        Key key={p.order,p.id};
        vector<Diag> gs;
        Base b{};b.init(p,1);
        assert(target>=2&&target<=c);
        for(unsigned l=1;l<unit(b.e);l++){
            unsigned x=app(b.E,l);
            if(x<unit(d)){assert(x);labels.push_back(x|(l<<d));}
        }
        assert(!labels.empty());
        for(auto [j,i]:R[2]){
            BITS(s,b.q[mon[i][j]])rel[j][i][d+low(s)]=~U(0);
        }
#ifdef TEST
        assert(int(lines(3).size())==p.t);
#endif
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
            assert(p.orderGL<=1600);
            for(auto& u:aut_matrices(d,p.q,false))insert(u,1);
            assert(gs.size()==p.orderGL);
        }
        frame(3,gs);
        if(sample)return;
        assert(stats.marked%p.orderGL==0);
        if(stats.total%p.orderGL){cerr<<"Rest "<<p.id<<" "<<decimal(stats.total)<<" / "<<p.orderGL<<"\n";abort();}
    }
};
void run(const Profile& a,string prefix,int take,int sample){
    prepare(a.d);
    vector<const Parent*> ps;
    for(auto& p:lists.at({a.d,a.e}))if(p.t>=a.name[2]-'0')ps.push_back(&p);
    int size=ps.size();
    if(sample&&take>0){
        mt19937_64 rnd(191);
        map<int,vector<const Parent*>> groups;
        for(auto p:ps)groups[p->t].push_back(p);
        ps.clear();
        for(auto& [k,v]:groups){
            shuffle(v.begin(),v.end(),rnd);
            v.resize(min(int(v.size()),take));ps.insert(ps.end(),v.begin(),v.end());
        }
    }
    int z=ps.size();double w0=omp_get_wtime();clock_t before=clock();
    vector<ProfileRun> st(z);
    vector<char> done(z);
    string path="daten/rahmen/epi/"+prefix+to_string(target)+"_"+a.name;
    ofstream log;
    if(!sample){
        assert(prefix.starts_with("hoch_"));
        ifstream prev(path+".log");string line;uintmax_t len=0;
        while(getline(prev,line)){
            if(prev.eof()){filesystem::resize_file(path+".log",len);break;}
            len+=line.size()+1;
            istringstream f(line);int i,id;u64 order;string val;
            f>>i>>id>>order>>val;
            assert(f&&i>=0&&i<z&&!done[i]&&ps[i]->id==id&&ps[i]->orderGL==order);
            auto& e=st[i];e.total=parse(val);f>>val;e.marked=parse(val);assert(e.marked%order==0);f>>e.frames>>e.acts;
            for(int j=1;j<=a.c-2;j++){char ch;f>>e.nodes[j]>>ch>>e.mx[j];assert(ch=='/');}
#ifdef TEIL
            f>>val;e.cyclic=parse(val);
            assert(e.cyclic<=e.total&&e.cyclic%order==0);
#endif
            assert(f&&e.total%order==0);done[i]=1;
        }
        log.open(path+".log",ios::app);assert(log);
    }
    #pragma omp parallel for schedule(dynamic,1)
    for(int i=0;i<z;i++){
        if(done[i])continue;
        auto& p=*ps[i];
        Engine engine(a,sample);
        engine.run(p);
        auto& r=st[i];r=engine.stats;
        if(!sample){
            ostringstream buf;
            buf<<i<<" "<<p.id<<" "<<p.orderGL<<" "<<decimal(r.total)<<" "<<decimal(r.marked)<<" ";r.show(buf,a.c);
#ifdef TEIL
            assert(r.cyclic<=r.total&&r.cyclic%p.orderGL==0);
            buf<<" "<<decimal(r.cyclic);
#endif
            buf<<"\n";
            #pragma omp critical
            {log<<buf.str()<<flush;assert(log);}
        }
    }
    ProfileRun all;
    for(int i=0;i<z;i++){
        all.plus(st[i]);
        if(!sample)increment(all.total,st[i].total/ps[i]->orderGL);
        if(!sample)increment(all.marked,st[i].marked/ps[i]->orderGL);
    }
    double sec=double(clock()-before)/CLOCKS_PER_SEC;
    rusage ru{};getrusage(RUSAGE_SELF,&ru);
    ostringstream s;
    s<<a.name<<" "<<(sample?"Probe":decimal(all.total))<<" "<<decimal(all.marked)<<" "<<a.ref<<" "<<size<<" "<<z<<" ";
    all.show(s,a.c);s<<" "<<fixed<<setprecision(5)<<sec<<" "<<omp_get_wtime()-w0<<" "<<ru.ru_maxrss<<" "<<(sec+all.estimate)*size/max(1,z)<<"\n";
    if(!sample&&a.ref!="-"&&a.ref!=decimal(all.total)){cerr<<s.str();abort();}
    if(!sample){ofstream f(path+".txt");f<<s.str();f.close();assert(f);}
    cout<<s.str()<<flush;
}
int main(int argc,char** argv){
    assert(argc>=3);
    target=stoi(getenv("ZIEL")?getenv("ZIEL"):"2");
    read_data();
    string prefix=argv[1],order=argv[2];
    int take=0,sample=0;
    if(prefix=="pilot"){assert(argc>=5);take=stoi(argv[3]);sample=stoi(argv[4]);assert(sample>0);}
    if(order=="all"||order=="eich"||order=="ziel"){
        for(auto& a:plan)if(a.c>=target&&(order=="all"||(a.ref=="-")== (order=="ziel")))run(a,prefix,take,sample);
    }else{
        istringstream in(order);string s;
        while(in>>s){
            auto it=find_if(plan.begin(),plan.end(),[&](auto& a){return a.name==s;});
            assert(it!=plan.end());run(*it,prefix,take,sample);
        }
    }
}
