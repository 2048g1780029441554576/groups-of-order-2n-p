#include "aut_list.hpp"
#define main original_main
#include "../../../basis4096/basis2048/eltern/eltern.cpp"
#undef main
#include <fstream>
#include <sstream>
int mod=1,part=0;
void out(int n,int id,int d,vector<uint64_t>&q){
    if(d<2)return;
    const auto o=aut_order(d,q);
    if(o%3&&o%5&&o%7&&o%17)return;
    cout<<n<<" "<<id<<" "<<d<<" "<<o;
    for(auto x:q)cout<<" "<<x;
    if(o>3072){
        auto a=aut_matrices(d,q,true);
        cout<<" "<<a.size();
        for(auto&v:a)for(auto x:v)cout<<" "<<x;
    }
    cout<<"\n";
}
void test(int id,const array<int,120>& v){
    if(id%mod!=part)return;
    int d=3;
    while(d<=8&&hi[d]<id)d++;
    if(d==9||lo[d]>id)return;
    if(d!=initialized)prepare(d);
    vector<uint64_t> q(9-d);
    int j=0;
    for(int n=1;n<9;n++)for(int k=0;k<n;k++)for(int l=k;l<n;l++,j++){
        if(v[j]){
            assert(n>=d && l<d && v[j]==1);
            q[n-d]|=uint64_t(1)<<mon[k][l];
        }
    }
    out(9,id,d,q);
}
int main(int argc,char**argv){
    if(argc>1){mod=atoi(argv[1]);part=atoi(argv[2]);return decode(test);}
    string line;
    while(getline(cin,line)){
        int n,id,d;istringstream a(line);a>>n>>id>>d;vector<uint64_t> q(n-d);
        for(auto&x:q)a>>x;
        assert(a&&n<=8&&d<=7);out(n,id,d,q);
    }
}
