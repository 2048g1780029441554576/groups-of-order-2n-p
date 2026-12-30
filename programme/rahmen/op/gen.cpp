#include "aut_list.hpp"
#include <sstream>
#include <iostream>
using namespace std;
int main(){
    string line;while(getline(cin,line)){
        int n,id,d;uint64_t o;istringstream a(line);a>>n>>id>>d>>o;
        if(o>3072){cout<<line<<"\n";continue;}
        vector<uint64_t> q(n-d);for(auto&x:q)a>>x;
        auto v=aut_matrices(d,q,true);
        cout<<line<<" "<<v.size();
        for(auto&u:v)for(auto x:u)cout<<" "<<x;
        cout<<"\n";
    }
    return 0;
}
