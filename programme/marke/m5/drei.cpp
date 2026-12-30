// Zweiter Weg in Klasse 3. M1-Kollektion auf Q/E, ergänzt um die Werte
// mod 4 und die affine Bedingung für die Fortsetzung mod 8.
#ifdef NDEBUG
#error assertions required
#endif
#include "../fix.hpp"
#include <sstream>
struct Mark {
    unsigned l,b,carry,tensor;
};
struct Marked: Work {
    vector<Mark> possible,stable;
    uint pull[8]{};
    U c4=0,c8=0;
    void start(const Job& j,int last){
        prepare(j);h=last;
        assert(h*m+d+m<128);
        for(unsigned b=1;b<(1u<<e);b++){
            uint l=0,v=0,q=0;
            for(int i=0;i<e;i++)if(b>>i&1){
                l^=j.Q[i];q|=1u<<(d+i*(d+1));
            }
            if(l>>d)continue;
            assert(l);
            for(int i=0;i<D;i++)if(__builtin_popcount(b&relation[i])&2)v^=projection[i];
            uint tensor=apply_map(synproj,q);
            assert(apply_map(syz,tensor)==q);
            possible.push_back({l,b,v,tensor});
        }
        assert(!possible.empty());
    }
    template<bool eight> U score(const Mark& mk,uint alpha=0){
        Basis<U,128> eq;
        U corr=0,sh[24]={};
        int r=h*m;
        for(int i=0;i<h;i++){
            corr^=U(apply_map(C,z[i]))<<(m*i);
            for(uint k=images[z[i]];k;k&=k-1){
                auto row=lifts[bit(k)];
                for(int j=0;j<d*e;j++)sh[j]^=U(row[j])<<(m*i);
            }
            U coeff=0;
            for(int k=0;k<h;k++)if(R[k]>>i&1)coeff|=U(1)<<(k*m);
            if(eight&&(alpha>>i&1))coeff|=U(1)<<(r+d);
            for(int j=0;j<m;j++)eq.add((U(A[j])<<(i*m))^(coeff<<j));
        }
        for(int i=0;i<d;i++){
            U col=U(1)<<(r+i);
            for(int j=0;j<d;j++)if(pull[j]>>i&1)col^=U(1)<<(r+j);
            if(eight)col^=U(projection[i])<<(r+d);
            eq.add(col);
            if(__builtin_popcount(pull[i]&mk.l)&2)corr^=U(1)<<(r+i);
        }
        if(eight)corr^=U(mk.carry)<<(r+d);
        for(int j=0;j<d*e;j++){
            if(mk.b>>(j/d)&1)sh[j]^=U(1)<<(r+j%d);
            eq.add(sh[j]);
        }
        if(eq.add(corr))return 0;
        assert(eq.r<=r+d);
        return U(1)<<(r+d-eq.r);
    }
    uint coord(uint v){
        uint x=0;
        for(int l=0;l<h;l++)if(v&(z[l]&-z[l])){v^=z[l];x|=1u<<l;}
        return v?0:x;
    }
    void count(const vector<int>& g,u64 weight){
        stable.clear();
        for(int i=0;i<d;i++)pull[i]=g[i];
        for(auto mk:possible){
            bool ok=true;
            for(int i=0;i<d;i++)if(__builtin_parity(g[i]&mk.l)!=int(mk.l>>i&1)){ok=false;break;}
            if(ok)stable.push_back(mk);
        }
        if(stable.empty())return;
        action(g);
        spaces(t,h,[&](uint*v){
            copy_n(v,h,z);
            for(int i=0;i<h;i++)if(!(R[i]=coord(images[z[i]])))return;
            for(auto& mk:stable){
                increase(c4,mul(weight,score<false>(mk)));
                uint alpha=coord(mk.tensor);
                if(alpha)increase(c8,mul(weight,score<true>(mk,alpha)));
            }
        });
    }
};
int main(int argc,char**argv){
    assert(argc==3);
    int n=stoi(argv[1]),step=stoi(argv[2]);assert(n<=11&&n>=4&&step>=-1);
    map<Key,u64> orders;
    for(string path:{"basis4096/basis2048/eltern/stabilisatoren.txt","basis4096/basis2048/klasse4/stabilisatoren.txt","basis4096/daten/vier/hoch_gap"}){
        ifstream f(path);assert(f);
        int a,id,d,z;u64 o;
        while(f>>a>>id>>d>>o>>z){
            vector<Class> cc;
            U mass=0;
            while(z--){
                u64 w;f>>w;vector<int> g(d);
                for(auto& x:g)f>>x;
                assert(f&&w);increase(mass,w);cc.emplace_back(w,g);
            }
            assert(mass==o);
            Key k={a,id};
            orders[k]=o;classes[k]=move(cc);
        }
        assert(f.eof());
    }
    map<int,vector<Job>> byD;
    for(int k=0;k<1+(n>=10);k++){
        ifstream f(k?"daten/marke/m3_neun":"basis4096/basis2048/eltern/klein.txt");assert(f);
        string line;
        while(getline(f,line)){
            istringstream in(line);Job j;in>>j.a>>j.id>>j.d;int q;
            while(in>>q)j.Q.push_back(q);
            if(j.a>=n-1||j.d<2||j.d>7||j.Q.size()<2)continue;
            Span polar;
            for(int x:j.Q)polar.add(x>>j.d);
            if(polar.rank==int(j.Q.size()))continue;
            j.t=syzygies(j.d,j.Q).size();
            if(j.t<n-j.a)continue;
            j.order=aut_order(j.d,j.Q);
            byD[j.d].push_back(move(j));
        }
    }
    for(auto& [d,jobs]:byD){
        prepare(d);
        map<pair<int,int>,int> picked;vector<int> todo;
        for(int i=0;i<int(jobs.size());i++){
            auto& j=jobs[i];
            if(step>0&&picked[{j.t,j.a}]++>=step)continue;
            todo.push_back(i);
        }
        #pragma omp parallel for schedule(dynamic,8)
        for(int i:todo){
            auto& j=jobs[i];
            if(step<0){
                auto count=gauss(j.t,n-j.a);
                auto cnt=classes.contains({j.a,j.id})?classes.at({j.a,j.id}).size():j.order;
                _Pragma("omp critical")
                cout<<d<<j.a-d<<n-j.a<<" "<<j.id<<" "<<j.t<<" "<<dez(count)<<" "<<cnt<<"\n";
                continue;
            }
            Marked a{};a.start(j,n-j.a);
            Key key={j.a,j.id};
            if(classes.contains(key)){
                assert(orders.at(key)==j.order);
                for(auto& [w,g]:as_const(classes).at(key))a.count(g,w);
            }else{
                auto gs=aut_matrices(d,j.Q,false);
                assert(gs.size()==j.order);
                for(auto& g:gs)a.count(g,1);
            }
            auto x=divexact(a.c4,j.order),y=divexact(a.c8,j.order);
            #pragma omp critical
            cout<<j.d<<j.a-j.d<<n-j.a<<" "<<j.id<<" "<<j.order<<" "<<dez(x)<<" "<<dez(y)<<"\n";
        }
        cout.flush();
    }
}
