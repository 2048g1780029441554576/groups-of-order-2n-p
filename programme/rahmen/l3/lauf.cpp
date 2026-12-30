#define L3_JOURNAL
#include "op.cpp"
#include <sys/file.h>
#include <fcntl.h>
#include <unistd.h>
// Eine Zeile je Profil, Nummer des Blocks und Teilintervall der Klassen.
// Erst nach dem Zusammenfügen aller Teilintervalle wird durch den Nenner geteilt.
struct Part{
    int b,lo,hi;string profile;u64 cost;
    string key()const{return profile+" "+to_string(b)+" "+to_string(lo)+" "+to_string(hi);}
};
int main(int argc,char** argv){
    if(argc!=8)throw invalid_argument("n p m cmin cmax ziel eingabeversion");
    int n=stoi(argv[1]),p=stoi(argv[2]),m=stoi(argv[3]),first=stoi(argv[4]),last=stoi(argv[5]);
    if(n<3||n>11||p!=3||(m!=1&&m!=2)||first<3||last<first||last>10)
        throw invalid_argument("L3 nur p=3, m=1,2 und Klasse >=3. Eingabe fuer 5 und 17 unvollstaendig.");
    if(n==11&&m==1)cerr<<"b0 Teilsumme: ohne d+e=10 (L2)\n";
    auto L=load(n,p,m);
    if(n==11)assert(L.size()==size_t(m==1?10329:20851));
    vector<Part> jobs;set<string> all;
    for(int b=0;b<int(L.size());b++){
        auto& B=L[b];int g=B.gs.size();assert(g>0);
        auto rec=[&](auto&& rec,string x,int left)->void{
            if(!left&&int(x.size())>=first){
                // Die vielen äußeren Klassen großer erster Blöcke dürfen
                // sich die Arbeit teilen. Jede Klasse behält ihr Gewicht.
                int step=(m==2&&B.d>=5&&x.size()>=4)?4:g;
                for(int i=0;i<g;i+=step){
                    int j=min(g,i+step);
                    Part u{b,i,j,x,one(2*B.d)*u64(j-i)*(i?1:8)*(x.size()>3?8:1)};
                    assert(all.insert(u.key()).second);jobs.push_back(u);
                }
            }
            if(int(x.size())<last)for(int z=1;z<=min(left,(B.d+1)*(x.back()-'0'));z++)
                rec(rec,x+char('0'+z),left-z);
        };
        rec(rec,to_string(B.d)+to_string(B.n-B.d),n-B.n-__builtin_ctz(m));
    }
    string file=argv[6],header="L3 "+to_string(n)+" "+to_string(p)+" "+to_string(m)+" "+to_string(first)+" "+to_string(last)+" "+argv[7]+" "+to_string(all.size());
    int fd=open(file.c_str(),O_RDWR|O_CREAT,0644);
    if(fd<0||flock(fd,LOCK_EX|LOCK_NB))throw runtime_error("Journal gesperrt");
    set<string> done;
    // Ein abgebrochener letzter Datensatz ohne Zeilenende wird nie als fertig gelesen.
    ifstream input(file);
    string s;size_t complete=0;
    while(getline(input,s)){
        if(input.eof())break;
        if(!complete){if(s!=header)throw runtime_error("Eingabe oder Programm geaendert");}
        else{
            string x;int b,i,j;istringstream r(s);r>>x>>b>>i>>j;
            Part t{b,i,j,x,0};assert(r&&s.ends_with(" OK")&&all.contains(t.key())&&done.insert(t.key()).second);
        }
        complete+=s.size()+1;
    }
    input.close();assert(ftruncate(fd,complete)==0);
    ofstream out(file,ios::app);out.exceptions(ios::failbit|ios::badbit);
    if(!complete)out<<header<<endl;
    erase_if(jobs,[&](auto& t){return done.contains(t.key());});
    stable_sort(jobs.begin(),jobs.end(),[](auto& a,auto& b){return a.cost>b.cost;});
    size_t count=done.size(),limit=jobs.size();
    if(getenv("PROBE"))limit=min(limit,stoul(getenv("PROBE")));
    cerr<<header<<", bereits "<<count<<", jetzt "<<limit<<endl;
    auto tic=omp_get_wtime(),update=tic;
    #pragma omp parallel for schedule(dynamic)
    for(size_t ix=0;ix<limit;ix++){
        auto& t=jobs[ix];auto& B=L[t.b];
        auto st=omp_get_wtime();
        Engine E(t.profile);
        vector<Job> gs(B.gs.begin()+t.lo,B.gs.begin()+t.hi);
        auto s=E.two(B.Q,gs[0].s),h=E.two(B.Q,gs[0].h);
        for(auto& g:gs){g.s=s;g.h=h;g.g=E.two(B.Q,g.g);}
        U den=U(B.den)*(m==1?1:unit(E.fp(s,1)));
        E.frame(3,gs);
        ostringstream row;
        row<<t.key()<<" "<<B.n<<" "<<B.id<<" "<<B.gs.size()<<" "<<decimal(den)
           <<" "<<E.frames<<" "<<E.nodes<<" "<<E.batches<<" "<<E.combined;
        for(int i=1;i<E.c;i++)row<<" "<<E.calls[i]<<"/"<<E.peak[i];
        row<<" "<<omp_get_wtime()-st;
        for(auto& [key,v]:E.total)if(v)row<<" "<<key<<":"<<decimal(v);
        row<<" OK";
        #pragma omp critical
        {
            out<<row.str()<<endl;
            count++;
            double now=omp_get_wtime();
            if(now-update>=30){
                cerr<<count<<" / "<<all.size()<<" nach "<<now-tic<<" s, zuletzt "<<t.key()<<endl;
                update=now;
            }
        }
    }
    cerr<<"Fertig "<<count<<" / "<<all.size()<<" nach "<<omp_get_wtime()-tic<<" s"<<endl;
    out.close();close(fd);
    return 0;
}
