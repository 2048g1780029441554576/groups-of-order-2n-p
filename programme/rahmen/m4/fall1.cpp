// Fall I nach k6.tex Satz 6.12 (Zählformel) mit Bahnenreduktion über den Zentralisator. Übernommen aus fallbahn.cpp (2048),
// geändert: Platz für d=8, 128-Bit-Prüfungen statt 62 Bit, OpenMP über die Klassen von GL_d.
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long U; typedef __int128 Z; typedef bitset<256> W;typedef unsigned __int128 T1;
int d,m,k,nc; int pos_[9][9]; map<array<int,3>,int> cub;
int cid(int a,int b,int c){array<int,3> t{a,b,c};sort(t.begin(),t.end());return cub[t];}
U prod(U a,U b){U z=0;for(int i=0;i<d;i++)if(a>>i&1)for(int j=0;j<d;j++)if(b>>j&1)z^=U(1)<<pos_[i][j];return z;}
U act(const vector<U>&g,U v){U z=0;for(;v;v&=v-1)z^=g[__builtin_ctzll(v)];return z;}
vector<U> dual(const vector<U>&x){int n=x.size();vector<U> inv(n),r(n,0);for(int i=0;i<n;i++)for(U v=0;v<(U(1)<<n);v++)if(act(x,v)==(U(1)<<i))inv[i]=v;for(int j=0;j<n;j++)for(int i=0;i<n;i++)r[j]|=(inv[i]>>j&1)<<i;return r;}
struct Piv{map<int,W> r;int n=0;void put(W v){for(;;){int p=v._Find_first();if(p==256)return;auto it=r.find(p);if(it==r.end()){r[p]=v;n++;return;}v^=it->second;}}};
T1 cubel(U q,U l){T1 z=0;for(int j=0;j<d;j++)if(l>>j&1)for(int a=0;a<d;a++)for(int b=a;b<d;b++)if(q>>pos_[a][b]&1)z^=T1(1)<<cid(a,b,j);return z;}
vector<vector<U>> M[10];vector<U> Wt[10];
W word(T1 a,int s){W w((U)(a>>64));w<<=64;w|=W((U)a);return w<<s;}

#include <random>
thread_local mt19937_64 rng(5);typedef vector<U> V;
V comp(const V&a,const V&b){V r;for(U x:b)r.push_back(act(a,x));return r;}
bool inv(const V&a){Piv p;for(U x:a)p.put(W(x));return p.n==(int)a.size();}
V unit(int n){V r;for(int i=0;i<n;i++)r.push_back(U(1)<<i);return r;}
// Zufällige Elemente des Zentralisators von a (Spaltenmatrizen)
struct Cent{int n;vector<U> ker;V a;
 Cent(const V&a_):n(a_.size()),a(a_){ // X a = a X; Unbekannte X_{ij}: Spalte j Zeile i, Bit j*n+i
  vector<pair<U,U>> rows; // (Bild, Quelle)
  for(int j=0;j<n;j++)for(int i=0;i<n;i++){U z=0;/* (Xa)_col c = X(a_c): bit j of a_c -> e_i */for(int c=0;c<n;c++)if(a[c]>>j&1)z^=U(1)<<(c*n+i);/* aX col j = a_i */z^=a[i]<<(j*n);rows.push_back({z,U(1)<<(j*n+i)});}
  map<int,pair<U,U>> piv;for(auto r:rows){while(r.first){int p=63-__builtin_clzll(r.first);auto it=piv.find(p);if(it==piv.end()){piv[p]=r;break;}r.first^=it->second.first;r.second^=it->second.second;}if(!r.first)ker.push_back(r.second);}}
 V sample(){for(;;){U z=0;for(U x:ker)if(rng()&1)z^=x;V b;for(int j=0;j<n;j++)b.push_back(z>>(j*n)&((U(1)<<n)-1));if(inv(b)){assert(comp(a,b)==comp(b,a));return b;}}}
};
struct Mo{V x,g,s;};
string lst(const V&a){string r="[";for(size_t i=0;i<a.size();i++)r+=(i?",":"")+to_string(a[i]);return r+"]";}
// Wald: Zustände, Bewegungen; liefert Wurzeln mit Größe und Baumtext
struct Root{U r;U n;string t;};
template<class Fn> vector<Root> forest(const vector<U>&Z,int M,Fn mv,bool text){
 unordered_map<U,int> id;id.reserve(Z.size()*2);for(size_t i=0;i<Z.size();i++)id[Z[i]]=i;
 vector<char> seen(Z.size());vector<Root> out;vector<vector<pair<int,int>>> ch(text?Z.size():0);
 for(size_t i=0;i<Z.size();i++)if(!seen[i]){seen[i]=1;vector<int> q{(int)i};for(size_t h=0;h<q.size();h++)for(int m=0;m<M;m++){U y=mv(m,Z[q[h]]);auto it=id.find(y);assert(it!=id.end());int j=it->second;if(!seen[j]){seen[j]=1;q.push_back(j);if(text)ch[q[h]].push_back({m,j});}}
  string t;if(text){function<void(int,size_t)> rec=[&](int v,size_t c){if(c==ch[v].size()){t+="O";return;}t+="(N "+to_string(ch[v][c].first)+" ";rec(ch[v][c].second,0);t+=" ";rec(v,c+1);t+=")";};rec(i,0);}
  out.push_back({Z[i],q.size(),t});}
 return out;}
string dez(Z x){if(x==0)return "0";string r;bool n=x<0;if(n)x=-x;while(x){r=char('0'+(int)(x%10))+r;x/=10;}return n?"-"+r:r;}
#include "marken.hpp"
int main(int c,char**v){d=atoi(v[1]);k=atoi(v[2])-1;assert(d>=1&&d<=8&&k>=0&&k<=5&&d+k<=8);bool text=c>3;m=0;for(int i=0;i<d;i++)pos_[i][i]=m++;for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)pos_[i][j]=pos_[j][i]=m++;
 for(int a=0;a<d;a++)for(int b=a;b<d;b++)for(int e=b;e<d;e++)cub[{a,b,e}]=nc++;
 const char *path=getenv("GRUPPEN_VERTRETER");
 string file=path?path:"daten/rahmen/vertreter.txt";
 string s,all;ifstream f(file);if(!f){cerr<<"Vertreterdatei fehlt: "<<file<<endl;return 1;}while(getline(f,s))all+=s+"\n";
 auto nums=[&](string key){size_t p=all.find(key);assert(p!=string::npos);p=all.find(":= [",p)+4;int dep=1;vector<U>r;while(dep){char ch=all[p];if(ch=='[')dep++;else if(ch==']')dep--;if(isdigit(ch)){U x=0;while(isdigit(all[p]))x=x*10+all[p++]-'0';r.push_back(x);continue;}p++;}return r;};
 for(int e:{d,k}){M[e].clear();auto a=nums("def matrices"+to_string(e)+" "),b=nums("def weights"+to_string(e)+" ");Wt[e]=b;for(size_t g=0;g<b.size();g++)M[e].push_back(V(a.begin()+g*e,a.begin()+(g+1)*e));}
 vector<pair<V,int>> subs;{set<int> seen;function<void(V,int)> rec=[&](V bs,int mask){if(!seen.insert(mask).second)return;subs.push_back({bs,mask});for(int x=1;x<(1<<k);x++)if(!(mask>>x&1)){int n=mask;for(int y=0;y<(1<<k);y++)if(mask>>y&1)n|=1u<<(y^x);auto b2=bs;b2.push_back(x);rec(b2,n);}};rec({},1);}
 sort(subs.begin(),subs.end(),[](auto&a,auto&b){return a.first.size()<b.first.size();});
 Z total=0,gl=1,gk=1;for(int i=0;i<d;i++)gl*=(U(1)<<d)-(U(1)<<i);for(int i=0;i<k;i++)gk*=(U(1)<<k)-(U(1)<<i);
 long systems=0,ranks=0,labels=0,rowsn=0,maxr=0,maxl=0;U full=U(1)<<d,fk=1;for(int i=0;i<k;i++)fk*=full;
 auto dig=[&](U z){V u;for(int j=0;j<k;j++)u.push_back(z>>(j*d)&(full-1));return u;};
 #pragma omp parallel for schedule(dynamic) reduction(+:labels,rowsn,systems,ranks)
 for(size_t g=0;g<Wt[d].size();g++){V px=M[d][g],P=dual(px),S(m);for(int i=0;i<d;i++)for(int j=i;j<d;j++)S[pos_[i][j]]=prod(P[i],P[j]);
  Cent CP(px);vector<Mo> kg;V id=unit(d);for(int t=0;t<40&&kg.size()<5;t++){V x=CP.sample();if(x!=id)kg.push_back({x,dual(x),{}});}
  vector<U> keys;for(U C=0;C<full;C++)if(act(P,C)==C)for(U b=1;b<full;b++)if(b!=C&&b<=(b^C)){U ab=act(P,b);if(ab==b||ab==(b^C))keys.push_back(C*full+b);}
  auto kr=forest(keys,kg.size(),[&](int i,U x){U C=act(kg[i].g,x/full),b=act(kg[i].g,x%full);return C*full+min(b,b^C);},text);
  if(text){printf("G %zu [",g);for(size_t i=0;i<kg.size();i++)printf("%s(%s,%s)",i?",":"",lst(kg[i].x).c_str(),lst(kg[i].g).c_str());printf("] [");for(size_t i=0;i<kr.size();i++)printf("%s(%llu,%s)",i?",":"",kr[i].r,kr[i].t.c_str());printf("]\n");}
  // Stabilisatoren der Schlüssel (für alle A gleich)
  vector<vector<Mo>> st;for(auto&r:kr){vector<Mo> q;U C=r.r/full,b=r.r%full;for(int t=0;t<20000&&q.size()<4;t++){V x=CP.sample();V y=dual(x);if(x!=id&&act(y,C)==C&&(act(y,b)==b||act(y,b)==(b^C)))q.push_back({x,y,unit(k)});}st.push_back(q);}
  for(size_t h=0;h<Wt[k].size();h++){auto&A=M[k][h];
   auto star=[&](U u){U r=0;for(int j=0;j<k;j++)if(__builtin_parityll(u&A[j]))r|=U(1)<<j;return r;};
   vector<pair<V,int>> inv;vector<int> mo;for(auto&L:subs){int im=0;for(int x=0;x<(1<<k);x++)if(L.second>>x&1)im|=1u<<star(x);if(im!=L.second)continue;int t=L.second==1;for(size_t j=0;j<inv.size();j++)if((inv[j].second&L.second)==inv[j].second)t-=mo[j];inv.push_back(L);mo.push_back(t);}
   Cent CA(A);vector<Mo> ag;for(int t=0;t<40&&ag.size()<3;t++){V x=CA.sample();if(x!=unit(k))ag.push_back({id,id,x});}
   vector<U> Zl;for(U z=0;z<fk;z++){V mu=dig(z);bool ok=1;for(int j=0;j<k&&ok;j++)ok=act(mu,A[j])==act(P,mu[j]);if(ok)Zl.push_back(z);}
   Z sum=0;
   for(size_t kk=0;kk<kr.size();kk++){U C=kr[kk].r/full,b=kr[kk].r%full;U Q=prod(b,b)^prod(b,C);
    vector<Mo> ms=st[kk];ms.insert(ms.end(),ag.begin(),ag.end());
    auto lr=forest(Zl,ms.size(),[&](int i,U z){V u=dig(z);U r=0;for(int j=k-1;j>=0;j--)r=r<<d|act(ms[i].g,act(u,ms[i].s[j]));return r;},text);
    labels+=Zl.size();rowsn++;Z ks=0;long rk=0;string vals,lev;
    for(auto&R:lr){V mu=dig(R.r);systems++;
     V base;{Piv p;auto add=[&](U x){int n=p.n;p.put(W(x));if(p.n>n)base.push_back(x);};for(int j=0;j<m;j++)add(S[j]^(U(1)<<j));for(int j=0;j<d;j++){U y=U(1)<<j;add(prod(y,y^C));for(U u:mu)add(prod(y,u));}}
     int r=base.size(),o1=nc,o2=nc+k*m,o3=o2+d,o4=o3+m;Z part=0;vector<Z> yv(U(1)<<k,0);
     for(size_t li=0;li<inv.size();li++)if(mo[li])for(U u=0;u<(U(1)<<k);u++){rk++;auto&L=inv[li].first;int l=L.size();assert(o4+l*m<=256);Piv p;
       for(int j=0;j<k;j++)for(int t=0;t<m;t++){U y=U(1)<<t;W w=word(cubel(y,mu[j]),0)^word(y,o1+j*m);for(int i=0;i<k;i++)if(A[j]>>i&1)w^=word(S[t],o1+i*m);if(u>>j&1)w^=word(y,o3);for(int a=0;a<l;a++)if(L[a]>>j&1)w^=word(y,o4+a*m);p.put(w);}
       for(int j=0;j<d;j++){U y=U(1)<<j;p.put(word(cubel(Q,y),0)^word(y^act(P,y),o2));}
       for(int j=0;j<k;j++)p.put(word(Q,o1+j*m)^word(mu[j],o2));
       for(int t=0;t<m;t++){U y=U(1)<<t;T1 law=cubel(y,C);for(int a=0;a<d;a++)for(int e=a+1;e<d;e++)if(pos_[a][e]==t)law^=(T1(1)<<cid(a,a,e))^(T1(1)<<cid(a,e,e));p.put(word(law,0));}
       for(U y:base)p.put(word(y,o3));for(int a=0;a<l;a++)p.put(word(Q,o4+a*m));
       int n=k*m+d+k+m+r+l-p.n-(d-(C!=0));assert(n>=0&&n<110);part+=(Z(1)<<n)*mo[li];}
     assert(m>=r&&m-r<120);part*=Z(1)<<(m-r);ks+=part*(Z)R.n;if(text){vals+=(vals.empty()?"":",")+to_string((long long)part);if(k>=4){lev+=lev.empty()?"[":",[";for(size_t u=0;u<yv.size();u++){assert(yv[u]<(Z(1)<<62));lev+=(u?",":"")+to_string((long long)yv[u]);}lev+="]";}}}
    ranks+=rk;sum+=ks*(Z)kr[kk].n;
    if(text){printf("R %zu %zu %llu %llu %zu %ld %lld ",g,h,C,b,Zl.size(),rk,(long long)ks);printf("[");for(size_t i=0;i<ms.size();i++)printf("%s(%s,%s,%s)",i?",":"",lst(ms[i].x).c_str(),lst(ms[i].g).c_str(),lst(ms[i].s).c_str());printf("] [");for(size_t i=0;i<lr.size();i++)printf("%s(%llu,%s)",i?",":"",lr[i].r,lr[i].t.c_str());printf("] [%s]\n",vals.c_str());if(k>=4)printf("Y %zu %zu %llu [%s]\n",g,h,C*full+b,lev.c_str());}}
   Z pt=2*sum;assert(pt%(1<<k)==0);pt>>=k;if(text){printf("S %zu %zu %s [",g,h,dez(pt).c_str());bool fi=1;for(size_t li=0;li<inv.size();li++)if(mo[li]){printf("%s(%s,%d)",fi?"":",",lst(inv[li].first).c_str(),mo[li]);fi=0;}printf("]\n");}
   
#pragma omp critical
   total+=pt*Wt[d][g]*Wt[k][h]*factor(px);}}
 Z den=gl*gk*(1<<k)*2;assert(total%den==0);fprintf(stderr,"d=%d e=%d systeme=%ld raenge=%ld Rest=%s Nenner=%s FallI=%s\n",d,k+1,systems,ranks,dez(total%den).c_str(),dez(den).c_str(),dez(total/den).c_str());}
