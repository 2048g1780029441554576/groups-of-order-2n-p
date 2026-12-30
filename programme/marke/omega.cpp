#include "marke.hpp"
#include "rang.hpp"
#include "block.hpp"
using namespace Alt;
struct Entry{
    Plane p;
    vector<z> basis;
    int id;
    w order;
    z count;
};
vector<Entry> listAll(const Points& T,int e){
    int d0=max(4,T.d);
    string fname="basis4096/daten/drei/sp"+to_string(d0)+to_string(10-d0);
    ifstream f(fname);
    vector<Entry> out;
    Entry q{};int id=0;
    while(f>>q.order>>q.p){
        q.id=++id;
        if(q.p.r>e || q.p.b>T.d)continue;
        q.basis=T.kernel(q.p);
        Family F(q.p.r,T.D,q.basis);
        if(!F.nonempty())continue;
        F.setup();q.count=F.count();assert(q.count);
        out.push_back(q);
    }
    assert(id&&f.eof());return out;
}
// Compute the reduced conjugacy classes using maps on the columns.
struct Motion{w A,G;u R;w weight;};
vector<Motion> reduced(const Entry& E){
    auto& p=E.p;int r=p.r;
    vector<Motion> out;
    auto [order,generators]=p.chain();assert(order==E.order);
    vector<Map> H;
    for(u R:two)p.visit(p,R,-1,0,[&](Map h){H.push_back(h);return false;});
    assert(H.size()==order);
    unordered_map<w,bool> seen;seen.reserve(order);
    for(Map h:H)assert(seen.emplace((h.A<<4)+h.R,false).second);
    vector<pair<w,u>> inverses;
    for(Map h:generators)inverses.emplace_back(inv(h.A,r),inv(h.R,2));
    w mass=0;
    for(Map h:H){
        auto &v=seen.at((h.A<<4)+h.R);
        if(v)continue;
        vector<pair<w,u>> orbit={{h.A,h.R}};v=true;
        for(u i=0;i<orbit.size();i++)for(u j=0;j<generators.size();j++){
            auto [A,R]=orbit[i];auto [ai,ri]=inverses[j];auto t=generators[j];
            w b=times(ai,times(A,t.A,r),r);
            u c=times(ri,times(R,t.R,2),2);
            auto &flag=seen.at((b<<4)+c);
            if(!flag){flag=true;orbit.emplace_back(b,c);}
        }
        w g=transpose(inv(h.P,p.b),p.b);
        assert(!p.b||g);
        out.push_back({h.A,g,h.R,orbit.size()});mass+=orbit.size();
    }
    assert(mass==order);return out;
}
struct Extra{w K;u pi;w weight;};
vector<Extra> extra[5][16];
void prepareExtras(){
    for(int k=0;k<=4;k++)for(u R:two){
        auto &out=extra[k][R];z mass=0;
        for(auto& c:glclasses[k]){
            Gauss<u,8> m;
            // pi modulo R L + L K
            for(int j=0;j<k;j++)for(int i=0;i<2;i++){
                u x=col(R,2,i)<<(2*j);
                for(int l=0;l<k;l++)if(col(c.mat,k,l)>>j&1)x^=1u<<(2*l+i);
                m.add(x);
            }
            vector<bool> seen(1<<(2*k));
            for(u a=0;a<seen.size();a++)if(m.rem(a)==a&&!seen[a]){
                vector<u> orb={a};seen[a]=true;
                for(u i=0;i<orb.size();i++)for(w x:c.commute){
                    u p=0;
                    for(int j=0;j<k;j++)for(u y=col(x,k,j);y;y&=y-1)p^=col(orb[i],2,bit0(y))<<(2*j);
                    p=m.rem(p);
                    if(!seen[p]){seen[p]=true;orb.push_back(p);}
                }
                w weight=c.size*orb.size()*(1u<<m.rank);
                out.push_back({c.mat,a,weight});mass+=weight;
            }
        }
        assert(mass==(gl(k)<<(2*k)));
    }
}
vector<z> compatible(const Points& t,const Image& P,const Entry& E,w a){
    int r=E.p.r;
    if(P.g==eye(t.d)&&a==eye(r))return E.basis;
    int n=E.basis.size();Small G;
    // Values q(gx) = a q(x) on the grid.
    for(int i=0;i<t.D;i++){
        w row[6]={};
        for(int j=0;j<n;j++){
            z q=E.basis[j];
            u x=0,y=0;
            for(int s=0;s<r;s++){
                w v=t.part(q,s);
                x|=((v>>i)&1)<<s;
                y|=__builtin_parityll(v&t.ev[P.gx[i]])<<s;
            }
            for(u b=y^act(a,r,x);b;b&=b-1)row[bit0(b)]^=w(1)<<j;
        }
        for(int j=0;j<r;j++)G.add(row[j]);
        if(G.rank==n)return {};
    }
    vector<z> out;
    for(w x:G.kernel(n))out.push_back(applyCols(E.basis.data(),x));
    return out;
}
struct Trace{
    const Points& t;
    const Image& P;
    Family& F;
    int r,D;
    u R;
    Big N;
    z shift[48]{};
    Trace(const Square& sq,const Image& P0,Family& F0,w a,u c):t(sq.t),P(P0),F(F0),r(F.r),D(t.D),R(c){
        // Movement is evaluated on the interpolation grid.
        for(int i=0;i<2;i++)for(int j=0;j<D;j++){
            z x=z(P.actD[j])<<(D*i);
            for(u k=col(R,2,i);k;k&=k-1)x^=z(1)<<(D*bit0(k)+j);
            N.add(x);
        }
        for(int j=0;j<r;j++)for(int i=0;i<t.d;i++){
            z x=0;
            for(int l=0;l<D;l++)if(t.v[l]>>i&1){
                u w0=col(a,r,j);
                u v=sq.S(w0)^sq.B(P.gx[l],w0);
                if(v&1)x|=z(1)<<l;
                if(v&2)x|=z(1)<<(D+l);
            }
            N.add(x);
        }
        if(P.g==eye(t.d)&&a==eye(r))return;
        for(int i=0;i<F.n;i++){
            Square::Table v;v.build(sq,F.mats[i]);u tag[36]={};
            v.shift(sq,P,a,tag);
            for(int j=0;j<D;j++){
                if(tag[j]&1)shift[i]|=z(1)<<j;
                if(tag[j]&2)shift[i]|=z(1)<<(D+j);
            }
        }
    }
    z omega(int k,bool test)const{
        if(k<0)return 0;
        z ans=0;
        for(auto& a:extra[k][R]){
            Quotient M;M.b=N;
            for(int j=0;j<k;j++)for(int i=0;i<D;i++){
                z x=z(P.actD[i])<<((j+2)*D);
                for(u b=(col(a.K,k,j)<<2)|col(a.pi,2,j);b;b&=b-1)x^=z(1)<<(D*bit0(b)+i);
                M.b.add(x);
            }
            M.finish((k+2)*D);
            Pencil W(F,(k+2)*r,M.f);
            for(int i=0;i<F.n;i++){
                for(int j=0;j<r;j++){
                    z x=t.part(F.mats[i],j);
                    for(int b=0;b<k+2;b++)W.ts[b*r+j][i]=M(x<<(D*b));
                }
                W.ts[(k+2)*r][i]=M(shift[i]);
            }
            plusEq(ans,product(a.weight,W.sum(test)));
        }
        return exact(ans,gl(k)<<(2*k));
    }
};
struct Result{z total=0;w calls=0,pairs=0,nonzero=0;};
Result work(const Points& t,int e,const Entry& E,bool test){
    auto& p=E.p;int r=p.r;
    Result result;z mass=0;
    Square sq(t,p);
    for(auto h:reduced(E)){
        auto blocks=lower(t.d,p.b,h.G);
        for(auto l:blocks){
            z size=product(h.weight,l.weight);
            plusEq(mass,size);result.calls++;
            Image P(t,l.mat);
            auto v=compatible(t,P,E,h.A);
            Family F(r,t.D,v);
            if(!F.nonempty())continue;
            result.nonzero++;
            Trace T(sq,P,F,h.A,h.R);
            int k=e-r;
            result.pairs+=extra[k][h.R].size()+(k?extra[k-1][h.R].size():0);
            z a=T.omega(k,test),b=T.omega(k-1,test);
            assert(a>=b);plusEq(result.total,product(size,product(a-b,marked?packedMarks(t.d,l.mat):1)));
        }
    }
    assert(mass==product(E.order,blockOrder(t.d,p.b)));
    if(!result.total || result.total%mass){
        #pragma omp critical
        cerr<<"Rest "<<E.id<<" "<<p<<" "<<str(result.total)<<" / "<<str(mass)<<endl;
        abort();
    }
    result.total=exact(result.total,mass);
    return result;
}
int main(int argc,char**argv){
    assert(argc>=4);
    int d=atoi(argv[1]),e=atoi(argv[2]),step=atoi(argv[3]);
    bool test=argc>4&&atoi(argv[4]);
    double st=omp_get_wtime();
    readgl();prepareExtras();Points t(d);
    auto all=listAll(t,e);
    vector<int> idx;
    for(int j=0;j<int(all.size());j++)if(j%step==0||all[j].id==1)idx.push_back(j);
    stable_sort(idx.begin(),idx.end(),[&](int a,int b){return all[a].order>all[b].order;});
    cerr<<"Auswahl "<<idx.size()<<" von "<<all.size()<<" nach "<<omp_get_wtime()-st<<endl;
    z sums[7]={};
    w calls=0,pairs=0,nonzero=0;
    int done=0;
    #pragma omp parallel for schedule(dynamic)
    for(int j:idx){
        auto &x=all[j];auto ans=work(t,e,x,test);
        #pragma omp critical
        {
            cout<<x.p.r<<" "<<x.id<<" "<<x.p.b<<" "<<x.basis.size()<<" "<<str(x.count)<<" "<<x.order<<" "<<ans.calls<<" "<<str(ans.total)<<"\n";
            plusEq(sums[x.p.r],ans.total);
            calls+=ans.calls;pairs+=ans.pairs;nonzero+=ans.nonzero;
            if(++done%500==0){cout.flush();cerr<<done<<" nach "<<omp_get_wtime()-st<<endl;}
        }
    }
    cerr<<"g "<<calls<<" mit q "<<nonzero<<" Omega-Terme "<<pairs<<" Zeit "<<omp_get_wtime()-st<<endl;
    if(step!=1)return 0;
    z total=0;
    for(int r=2;r<=e;r++){cerr<<"r "<<r<<" Summe "<<str(sums[r])<<endl;plusEq(total,sums[r]);}
    ifstream csv("basis4096/basis2048/Klasse3.csv");
    bool found=false;string s;getline(csv,s);
    while(getline(csv,s)){
        replace(s.begin(),s.end(),',',' ');
        istringstream f(s);int n,a,b,c;w count;f>>n>>a>>b>>c>>count;assert(f);
        if(d==a&&e==b&&c==2){found=true;assert(marked||count==total);}
    }
    assert(found==(d+e<10));
    cerr<<d<<","<<e<<",2;"<<str(total)<<";"<<(found?"ok":"Kontrolle")<<";Spaltenträger und Oberräume"<<endl;
}
