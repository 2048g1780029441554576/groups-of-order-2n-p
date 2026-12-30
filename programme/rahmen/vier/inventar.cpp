#include "hoch_input.hpp"
int main(){
    read_data();
    for(auto& [key,ps]:lists){
        size_t missing=0; u64 mx=0;
        for(auto& p:ps)if(!table.contains({p.order,p.id})){
            mx=max(mx,p.orderGL);
            if(p.orderGL>1600){
                missing++;
                auto gs=aut_matrices(p.d,p.q,true);
                cout<<"["<<p.order<<","<<p.id<<","<<p.d<<","<<p.orderGL<<",[";
                for(size_t i=0;i<gs.size();i++){
                    if(i)cout<<","; cout<<"[";
                    for(int j=0;j<p.d;j++)cout<<(j?",":"")<<gs[i][j];
                    cout<<"]";
                }
                cout<<"]],\n";
            }
        }
        cerr<<key.first<<" "<<key.second<<" "<<ps.size()<<" "<<missing<<" "<<mx<<"\n";
    }
}
