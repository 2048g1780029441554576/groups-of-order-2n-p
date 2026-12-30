// Zertifikat für die gesamte Klasse-2-Eingabe, auch bei t=0.
// Pro Dimensionspaar erst Eindeutigkeit, dann die Masse aller Unterräume.
#define HOCH_MASSE
#include "hoch_klassen.cpp"
using Sig=vector<u64>;
Sig signature(const Geometry& z){
    Sig out;
    for(int x=1;x<z.n;x++){
        u64 a=0;
        for(int y=0;y<z.n;y++){
            u64 h=z.color[y]|(u64(z.color[x^y])<<20);
            h|=u64(!z.polar[x][y])<<40;
            h|=u64(z.q[x]==z.q[y])<<41;
            h|=u64(z.q[x]==z.polar[x][y])<<42;
            // Modularer Filter, nur zum Gruppieren potentieller Paare.
            h=(h^(h>>30))*UINT64_C(0xbf58476d1ce4e5b9);
            h=(h^(h>>27))*UINT64_C(0x94d049bb133111eb);
            a+=h^(h>>31);
        }
        out.push_back(a);
    }
    sort(out.begin(),out.end());
    return out;
}
int main(int argc,char** argv){
    int limit=argc>1?stoi(argv[1]):0;
    map<Key,vector<Parent>> groups;
    ifstream pl("daten/rahmen/hoch_plan");string name,value;
    while(pl>>name>>value)groups[{name[0]-'0',name[1]-'0'}];
    assert(groups.size()>0);
    ifstream f("basis4096/basis2048/eltern/klein.txt");string line;
    while(getline(f,line)){
        Parent p;istringstream s(line);s>>p.order>>p.id>>p.d;
        int x;while(s>>x)p.q.push_back(x);
        auto it=groups.find({p.d,int(p.q.size())});
        if(it!=groups.end())it->second.push_back(move(p));
    }
    for(auto& [key,ps]:groups){
        auto [d,e]=key;assert(!ps.empty());
        const int D=d*(d+1)/2;
        u64 gl=1;vector<int> id;
        for(int i=0;i<d;i++){
            assert(!__builtin_mul_overflow(gl,u64(unit(d)-unit(i)),&gl));
            id.push_back(unit(i));
        }
        U goal=1;
        for(int i=1;i<=e;i++){
            assert(!__builtin_mul_overflow(goal,U(unit(D-e+i)-1),&goal));
            assert(goal%(unit(i)-1)==0);goal/=unit(i)-1;
        }
        assert(goal<=~u64(0));
        u64 mass=0,pairs=0,n=0;
        map<Sig,vector<const Parent*>> seen;
        for(auto& p:ps){
            if(limit&&n>=u64(limit))break;
            n++;
            Piv<u32> check;
            for(int r:p.q){assert(u32(r)<unit(D));check.add(r);}
            assert(check.rank==e);
            Geometry z(p);Op a(z,id,1);Matcher m(z,a);
            u64 o=m.centralizer();
            assert(o==aut_order(d,p.q)&&gl%o==0);
            assert(!__builtin_add_overflow(mass,gl/o,&mass));
            auto& prev=seen[signature(z)];
            for(auto b:prev){
                Geometry other(*b);Op op(other,id,1);
                m.target(op,&other);pairs++;
                if(m.exists(0)){
                    cerr<<"doppelte Bahn "<<d<<" "<<e<<" "<<p.id<<" "<<b->id<<endl;
                    abort();
                }
            }
            prev.push_back(&p);
        }
        if(!limit)assert(n==ps.size()&&mass==goal);
        cout<<d<<" "<<e<<" "<<n<<" "<<ps.size()<<" "<<pairs<<" "<<mass<<" "<<u64(goal)<<endl;
    }
}
