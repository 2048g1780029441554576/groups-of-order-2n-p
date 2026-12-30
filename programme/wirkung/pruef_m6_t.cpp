// dim t des Kerns fuer die dritte Schicht je quadratischem Elternteil (nur vorhandene Eltern bis |N/N_3|=2^9); daraus Zahl der in frame() durchlaufenen Unterraeume. Keine Gruppenzaehlung.
#define RANG
#include "../rahmen/op/op.cpp"
int main(){ifstream f("daten/rahmen/op/qs");string l;map<tuple<int,int>,map<int,int>> H;set<pair<int,int>> drei;for(int q=1;q<=3;q++){ifstream g("daten/rahmen/op/paar."+to_string(q));string z;while(getline(g,z))if(z[0]=='P'){istringstream s(z.substr(2));int n,i,d,p,m;s>>n>>i>>d>>p>>m;if(p==3&&m==1)drei.insert({n,i});}}
 while(getline(f,l)){istringstream s(l);int n,i,d;u64 o;s>>n>>i>>d>>o;vector<u64> Q(n-d);for(auto&x:Q)s>>x;if(!drei.count({n,i}))continue;Engine E(to_string(d)+to_string(n-d)+"1");Map id{};for(int k=0;k<d;k++)id[k]=1<<k;E.two(Q,id);H[{d,n-d}][E.lines(3).size()]++;}
 for(auto&[k,v]:H){auto[d,e]=k;for(int n:{10,11}){int r=n-d-e;if(r<1)continue;double s=0;int tm=0;for(auto[t,c]:v){if(t<r)continue;double g=1;for(int i=1;i<=r;i++)g*=(pow(2,t-r+i)-1)/(pow(2,i)-1);s+=g*c;tm=max(tm,t);}if(s>1e7||(e<=2&&d<=3))printf("|N|=2^%d Profil %d,%d,%d t<=%d Unterraeume %.3g\n",n,d,e,r,tm,s);}}
}
