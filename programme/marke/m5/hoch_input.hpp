#pragma once
#include "modell.hpp"
#include <omp.h>
#include <random>
#include <filesystem>
#include <sys/resource.h>
using Key=pair<int,int>;
using Cl=pair<u64,vector<int>>;
map<Key,vector<Cl>> table;
map<Key,u64> ord;
struct Profile{
    string name;
    int d,e,c,n;
    Profile(const string& s):name(s),d(s[0]-'0'),e(s[1]-'0'),c(s.size()),n(0){
        for(char x:s)n+=x-'0';
        assert(n<=11&&c>=3);
    }
};
struct Parent : Input {int t;u64 orderGL;vector<pair<int,int>> marks;};
map<Key,vector<Parent>> lists;
vector<Profile> plan;
void read_data(int size){
    ifstream f("daten/marke/m5/plan"+to_string(size));assert(f);string s0,r0;
    while(f>>s0>>r0){plan.emplace_back(s0);assert(plan.back().n==size);}
#ifdef FREI
    ifstream drei("daten/marke/m5/planfrei"+to_string(size));assert(drei);
    while(drei>>s0){plan.emplace_back(s0);assert(plan.back().n==size);}
#endif
    for(const string path:{"basis4096/basis2048/klasse4/stabilisatoren.txt","basis4096/basis2048/eltern/stabilisatoren.txt","basis4096/daten/vier/hoch_gap"}){
        ifstream g(path);assert(g);
        int n,id,d,z;u64 o;
        while(g>>n>>id>>d>>o>>z){
            vector<Cl> r;u64 mass=0;
            for(int j=0;j<z;j++){
                u64 w;g>>w;vector<int> v(d);for(int& x:v)g>>x;
                assert(g&&w>0&&w<=o-mass);mass+=w;r.emplace_back(w,v);
            }
            assert(mass==o);Key key={n,id};
            if(table.contains(key))assert(ord.at(key)==o);
            else{ord[key]=o;table.emplace(key,move(r));}
        }
        assert(g.eof());
    }
    for(int k=0;k<1+(size==11);k++){
        ifstream inp(k?"daten/marke/m3_neun":"basis4096/basis2048/eltern/klein.txt");assert(inp);
        string line;Key last{0,0};
        while(getline(inp,line)){
            Parent p;istringstream s(line);
            s>>p.order>>p.id>>p.d;
            Key key={p.order,p.id};assert(s&&key>last);last=key;
            int x;while(s>>x)p.q.push_back(x);
            int e=p.q.size();assert(e+p.d==p.order&&p.order<=8+k);
            if(p.d<2||p.d>7||e<2||p.order>size-2)continue;
            assert(e*(p.d+1)<32);
            for(unsigned b=1;b<unit(e);b++){
                unsigned l=app(p.q.data(),b);assert(l);
                if(l<unit(p.d))p.marks.emplace_back(l,b);
            }
            if(p.marks.empty())continue;
            p.t=syzygies(p.d,p.q).size();assert(p.t>=1&&p.t<=15);
            p.orderGL=aut_order(p.d,p.q);
            lists[{p.d,e}].push_back(move(p));
        }
        assert(inp.eof());
    }
}
