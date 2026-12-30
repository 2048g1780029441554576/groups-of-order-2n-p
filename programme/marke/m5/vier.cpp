#include "marke.hpp"
#include "k4_sum.hpp"
using namespace std;
int J;
string dec4(U x){
    string s;
    do{s.push_back('0'+x%10);x/=10;}while(x);
    reverse(s.begin(),s.end());return s;
}
struct Range4{
    int ix;
    v64 lo,hi;
};
struct Result4{
    ProfileStats st;
    v64 ord=0;
    U mass=0;
};
struct Worker4{
    Base b{};
    vector<Auto> elem;
    bool full;
    int k;
    Result4 res;
    vector<Lift> lifts;
    void init(const Input& x,int h,int k0,v64 total){
        b.init(x,h);k=k0;
        auto it=tab4.find({x.order,x.id});
        v64 order=0;
        if(it!=tab4.end())for(auto& a:it->second)order+=a.first;
        full=!order||(order<=1024&&total>256);
        if(full){
            auto gs=aut_matrices(b.d,x.q,false);
            elem.reserve(gs.size());
            for(auto& g:gs)elem.push_back(b.make(g,1));
            if(order)assert(order==gs.size());
            order=gs.size();
        }else for(auto& [w,g]:it->second)elem.push_back(b.make(g,w));
        assert(order&&count_if(elem.begin(),elem.end(),[](auto& a){return a.identity;})==1);
        res.ord=order;
    }
    void visit(const v32* r){
        Layer layer(b,r);lifts.clear();
        for(auto& g:elem){
            Lift f{};
            int a=layer.image(g,f,full);
            if(a<0)return;
            if(!a)lifts.push_back(f);
        }
        res.st.lower++;
        auto upper=layer.possible();
        if(int(upper.size())<k)return;
        U subtotal=0;
        spaces(upper.size(),k,0,choose2(upper.size(),k),[&](const v32* rows){
            Frame4 f(layer,upper,rows,k);
            res.st.frames++;
            for(v32 beta=1;beta<unit(b.e);beta++){
                v32 l=app(b.E,beta);if(l>=unit(b.d))continue;
                PC4 pc(f);if(!pc.mark(l,beta,J)||!pc.prepare())continue;
                res.st.valid++;
                for(auto& g:lifts){
                    if(g.a->G.pull(l,b.d)!=l)continue;
                    Matrix Q{};
                    if(!f.stable(g,Q))continue;
                    Poly4 pol;
                    U value=pol.count(pc,g,Q,res.st);
                    if(J==4)value=div4(value,one(b.D));
                    subtotal=plus4(subtotal,times4(value,g.a->weight));
                }
            }
        });
        if(full){
            assert(!lifts.empty()&&res.ord%lifts.size()==0);
            if(subtotal%lifts.size()){cerr<<"bad lower "<<b.d<<" "<<b.e<<" "<<b.h<<" "<<k<<" "<<b.E[0]<<" "<<b.E[1]<<" "<<r[0]<<" "<<r[1]<<" subtotal "<<dec4(subtotal)<<" / "<<lifts.size()<<endl;}
            subtotal=times4(div4(subtotal,lifts.size()),res.ord);
        }
        res.mass=plus4(res.mass,subtotal);
    }
};
void run(const string& code,v64 sample,const string& prefix,v64 seed){
    double t0=omp_get_wtime();
    Family a(code);
    vector<Range4> jobs;
    const v64 chunk=2048;
    auto add_range=[&](v64 start,v64 end){
        v64 pos=0;
        for(int i=0;i<int(a.inputs.size())&&pos<end;i++){
            v64 next=pos+a.cnt[i];
            if(start<next){
                v64 stop=min(end,next)-pos;
                for(v64 j=max(start,pos)-pos;j<stop;j+=chunk)jobs.push_back({i,j,min(j+chunk,stop)});
            }
            pos=next;
        }
    };
    if(!sample||sample>=a.total)add_range(0,a.total);
    else{
        mt19937_64 rng(seed);
        int blocks=min<v64>(64,sample);
        for(int j=0;j<blocks;j++){
            v64 b=a.total*j/blocks,e=a.total*(j+1)/blocks;
            v64 len=sample*(j+1)/blocks-sample*j/blocks;
            if(len>e-b)len=e-b;
            v64 l=b+rng()%(e-b-len+1);
            add_range(l,l+len);
        }
    }
    string path=prefix+code;
    vector<Result4> ans(jobs.size());
    ofstream out;
    if(!sample){
        ifstream old(path);
        int i,id;v64 lo,hi,u,v;string s;
        while(getline(old,s)){
            if(old.eof()){cerr<<"incomplete line in "<<path<<endl;abort();}
            istringstream f(s);f>>i>>id>>lo>>hi;
            assert(f&&i>=0&&i<int(jobs.size())&&a.inputs[jobs[i].ix].id==id&&lo==jobs[i].lo&&hi==jobs[i].hi);
            auto& x=ans[i];assert(!x.ord);
            auto& t=x.st;
            f>>x.ord>>u>>v>>t.lower>>t.frames>>t.valid>>t.fixes>>t.maxS>>t.maxR>>t.maxM>>t.maxExp;
            assert(f&&x.ord);x.mass=(U(u)<<64)|v;
        }
        out.open(path,ios::app);assert(out);
    }
    vector<int> todo;
    for(int i=0;i<int(jobs.size());i++)if(!ans[i].ord)todo.push_back(i);
    // Keep the worker assignment independent of the output order.
    mt19937 rng(4711);shuffle(todo.begin(),todo.end(),rng);
    int completed=0;
    #pragma omp parallel for schedule(dynamic,1)
    for(int j=0;j<int(todo.size());j++){
        int i=todo[j];auto [ix,lo,hi]=jobs[i];
        auto& x=a.inputs[ix];
        Worker4 w;w.init(x,a.h,a.k,a.cnt[ix]);
        spaces(w.b.t,a.h,lo,hi,[&](const v32* r){w.visit(r);});
        auto& y=ans[i];y=w.res;
        auto& t=y.st;
        if(!sample){
            #pragma omp critical
            {
                out<<i<<" "<<x.id<<" "<<lo<<" "<<hi<<" "<<y.ord<<" "<<v64(y.mass>>64)<<" "<<v64(y.mass)<<" "<<t.lower<<" "<<t.frames<<" "<<t.valid<<" "<<t.fixes<<" "<<t.maxS<<" "<<t.maxR<<" "<<t.maxM<<" "<<t.maxExp<<'\n';
                if(++completed%128==0||todo.size()<256)out.flush();
                if(completed%10000==0)cerr<<code<<" "<<completed<<"/"<<todo.size()<<endl;
                assert(out);
            }
        }
    }
    if(!sample){out.flush();assert(out);}
    ProfileStats st;v64 taken=0;
    vector<Result4> parents(a.inputs.size());
    for(int i=0;i<int(jobs.size());i++){
        auto [ix,lo,hi]=jobs[i];taken+=hi-lo;
        auto& y=ans[i];auto& r=parents[ix];st.append(y.st);
        assert(y.ord&&(!r.ord||r.ord==y.ord));r.ord=y.ord;
        r.mass=plus4(r.mass,y.mass);
    }
    U result=0;
    if(!sample){
        assert(taken==a.total);
        ofstream pr(path+".eltern");assert(pr);
        for(int i=0;i<int(parents.size());i++){
            auto &r=parents[i];U c=div4(r.mass,r.ord);
            result=plus4(result,c);
            pr<<a.inputs[i].id<<" "<<dec4(c)<<" "<<r.ord<<'\n';
        }
        pr.close();assert(pr);
    }
    cout<<code<<" "<<(sample?"Probe":dec4(result))<<" "<<taken<<" "<<a.total<<" "<<jobs.size()<<" "<<st.lower<<" "<<st.frames<<" "<<st.valid<<" "<<st.fixes<<" "<<st.maxS<<" "<<st.maxR<<" "<<st.maxM<<" "<<st.maxExp<<" "<<fixed<<setprecision(5)<<omp_get_wtime()-t0<<endl;
}
int main(int argc,char**argv){
    assert(argc>=4);ios::sync_with_stdio(false);
    readClasses("basis4096/basis2048/klasse4/stabilisatoren.txt");
    readClasses("basis4096/basis2048/eltern/stabilisatoren.txt");
    readClasses("basis4096/daten/vier/hoch_gap");
    J=stoi(getenv("ZIEL"));assert(2<=J&&J<=4);
    v64 sample=stoull(argv[1]);
    v64 seed=getenv("K4_SEED")?stoull(getenv("K4_SEED")):10101;
    for(int i=3;i<argc;i++)run(argv[i],sample,argv[2],seed);
}
