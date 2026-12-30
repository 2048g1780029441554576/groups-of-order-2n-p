#include "marke.hpp"
#include "fix.hpp"
using Tag=array<int,3>;
int main(int argc,char **argv){
    assert(argc==3);
    const int n=stoi(argv[1]),step=stoi(argv[2]);
    assert(n>=6&&n<=12&&step>=1);
    read_gap();
    vector<Job> all=jobs("basis4096/basis2048/eltern/klein.txt",
                         n>=11?"basis4096/basis2048/eltern/eltern.txt":"/dev/null");
    map<Tag,u64> ref;
    if(n<=11){
        ifstream f("basis4096/basis2048/eltern/k3.txt");int m,d,h,i;u64 v;
        while(f>>m>>d>>h>>i>>v)if(m==n)assert(ref.emplace(Tag{n-h,i,h},v).second);
        assert(f.eof());
    }
    int tested=0;
    for(int d0=2;d0<=7;d0++){
        prepare(d0);
        vector<int> q;
        map<int,int> picked;
        for(int i=0;i<int(all.size());i++){
            auto &j=all[i]; int h=n-j.a;
            if(j.d!=d0||h<2||j.t<h)continue;
            if(step>1&&picked[j.t]++>=2&&i%step)continue;
            q.push_back(i);
        }
        #pragma omp parallel for schedule(dynamic,8)
        for(int i:q){
            auto& j=all[i]; int h=n-j.a;
            Count x{};x.prepare(j);
            vector<Class> local;
            if(!j.use_gap())for(auto& g:aut_matrices(j.d,j.Q,false))local.emplace_back(1,g);
            auto &cls=j.use_gap()?as_const(classes).at({j.a,j.id}):local;
            U plain=0,withMark=0,mass=0;
            for(auto& [weight,g]:cls){
                x.action(g);
                U v=x.fixed2(h);
                if(step>1&&j.t>=7&&gauss(j.t,h)<200000)assert(v==x.fixed2(h,true));
                auto term=mul(weight,v);
                increase(plain,term);increase(withMark,mul(term,marks(j.d,g)));
                increase(mass,weight);
            }
            assert(mass==j.order);
            U a=divexact(plain,mass),b=divexact(withMark,mass);
            assert(a&&b>=a&&b<=mul(a,(1u<<j.d)-1));
            if(n<=11)assert(ref.at(Tag{j.a,j.id,h})==a);
            #pragma omp critical
            {
                tested++;
                cout<<j.d<<" "<<j.a-j.d<<" "<<h<<" "<<j.id<<" "<<dez(a)<<" "<<dez(b)<<"\n";
                if(tested%1000==0)cout.flush();
            }
        }
    }
    if(n<=11&&step==1)assert(tested==int(ref.size()));
    cerr<<"Eltern "<<tested<<endl;
}
