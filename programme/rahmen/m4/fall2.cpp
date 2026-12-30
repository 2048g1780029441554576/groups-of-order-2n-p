// Fall II, zwei Einsen: N_II([d,e,1,1]) nach k6.tex, Satz zur Zählformel (k6:satz:formel2).
// Summe über Klassenvertreter P in GL_d, P-feste (C,J), Klassenvertreter A in GL_k, Marken (n,sigma); innerer Teil = Zweierpotenzen aus Rängen.
// Bahnen von (C,J) und (n,sigma) unter Teilen der Zentralisatoren sparen nur Arbeit (Wald-Lemma), Unvollständigkeit wäre unschädlich.
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long U; typedef __int128 Z; typedef bitset<256> W;typedef unsigned __int128 T1;
int d,m,e,nc; int pos_[9][9]; int cu[9][9][9];
U prod(U a,U b){U z=0;for(int i=0;i<d;i++)if(a>>i&1)for(int j=0;j<d;j++)if(b>>j&1)z^=U(1)<<pos_[i][j];return z;}
typedef vector<U> V;
U act(const V&g,U v){U z=0;for(;v;v&=v-1)z^=g[__builtin_ctzll(v)];return z;}
V comp(const V&a,const V&b){V r;for(U x:b)r.push_back(act(a,x));return r;}
V unit(int n){V r;for(int i=0;i<n;i++)r.push_back(U(1)<<i);return r;}
V inverse(V a){int n=a.size();V b=unit(n);for(int i=0;i<n;i++){int j=i;while(!(a[j]>>i&1)){j++;assert(j<n);}swap(a[i],a[j]);swap(b[i],b[j]);for(j=0;j<n;j++)if(j!=i&&(a[j]>>i&1)){a[j]^=a[i];b[j]^=b[i];}}return b;}
V transp(const V&a){int n=a.size();V r(n,0);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(a[i]>>j&1)r[j]|=U(1)<<i;return r;}
struct Piv{W r[256];bool h[256]={};int n=0;void put(W v){for(;;){int p=v._Find_first();if(p==256)return;if(!h[p]){h[p]=1;r[p]=v;n++;return;}v^=r[p];}}};
T1 cubel(U q,U l){T1 z=0;for(int j=0;j<d;j++)if(l>>j&1)for(int a=0;a<d;a++)for(int b=a;b<d;b++)if(q>>pos_[a][b]&1)z^=T1(1)<<cu[a][b][j];return z;}
T1 sqc(U q){T1 z=0;for(int a=0;a<d;a++)for(int b=a+1;b<d;b++)if(q>>pos_[a][b]&1)z^=(T1(1)<<cu[a][a][b])^(T1(1)<<cu[a][b][b]);return z;}
W word(T1 a,int s){W w((U)(a>>64));w<<=64;w|=W((U)a);return w<<s;}
vector<V> M[10];V Wt[10];thread_local mt19937_64 rng(5);
bool invt(const V&a){V b;for(U x:a){for(U y:b)x=min(x,x^y);if(!x)return false;b.push_back(x);}return true;}
struct Cent{int n;V ker;V a;
 Cent(const V&a_):n(a_.size()),a(a_){vector<pair<U,U>> rows;
  for(int j=0;j<n;j++)for(int i=0;i<n;i++){U z=0;for(int c=0;c<n;c++)if(a[c]>>j&1)z^=U(1)<<(c*n+i);z^=a[i]<<(j*n);rows.push_back({z,U(1)<<(j*n+i)});}
  map<int,pair<U,U>> piv;for(auto r:rows){while(r.first){int p=63-__builtin_clzll(r.first);auto it=piv.find(p);if(it==piv.end()){piv[p]=r;break;}r.first^=it->second.first;r.second^=it->second.second;}if(!r.first)ker.push_back(r.second);}}
 V sample(){for(;;){U z=0;for(U x:ker)if(rng()&1)z^=x;V b;for(int j=0;j<n;j++)b.push_back(z>>(j*n)&((U(1)<<n)-1));if(invt(b)){assert(comp(a,b)==comp(b,a));return b;}}}
};
// Teilraum als reduzierte Basis (aufsteigend nach führendem Bit)
typedef vector<U> Sub;
Sub red(const V&g){V b;for(U x:g){for(U y:b)if(x>>(63-__builtin_clzll(y))&1)x^=y;if(!x)continue;int t=63-__builtin_clzll(x);for(U&y:b)if(y>>t&1)y^=x;b.push_back(x);}sort(b.begin(),b.end());return b;}
string dez(Z x){if(x==0)return "0";string r;bool n=x<0;if(n)x=-x;while(x){r=char('0'+(int)(x%10))+r;x/=10;}return n?"-"+r:r;}
#include "marken.hpp"
int main(int c,char**v){d=atoi(v[1]);e=atoi(v[2]);assert(d>=1&&d<=7&&e>=1&&e<=6);m=0;for(int i=0;i<d;i++)pos_[i][i]=m++;for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)pos_[i][j]=pos_[j][i]=m++;
 for(int a=0;a<d;a++)for(int b=a;b<d;b++)for(int f=b;f<d;f++){int p[3]={a,b,f};do cu[p[0]][p[1]][p[2]]=nc;while(next_permutation(p,p+3));nc++;}
 const char *path=getenv("GRUPPEN_VERTRETER");
 string file=path?path:"daten/rahmen/vertreter.txt";
 string s,all;ifstream f(file);if(!f){cerr<<"Vertreterdatei fehlt: "<<file<<endl;return 1;}while(getline(f,s))all+=s+"\n";
 auto nums=[&](string key){size_t p=all.find(key);assert(p!=string::npos);p=all.find(":= [",p)+4;int dep=1;V r;while(dep){char ch=all[p];if(ch=='[')dep++;else if(ch==']')dep--;if(isdigit(ch)){U x=0;while(isdigit(all[p]))x=x*10+all[p++]-'0';r.push_back(x);continue;}p++;}return r;};
 auto ord=[&](int n){Z g=1;for(int i=0;i<n;i++)g*=(U(1)<<n)-(U(1)<<i);return g;};
 for(int x=1;x<=max(d,e);x++){auto a=nums("def matrices"+to_string(x)+" "),b=nums("def weights"+to_string(x)+" ");Wt[x]=b;Z t=0;for(size_t g=0;g<b.size();g++){M[x].push_back(V(a.begin()+g*x,a.begin()+(g+1)*x));t+=b[g];}assert(t==ord(x));}
 M[0]={V{}};Wt[0]={1};U full=U(1)<<d;Z gesamt=0;
 for(int rho=2;rho<=min(d,e);rho+=2){int k=e-rho;Z total=0;long nCJ=0,nsys=0,nr=0;
  vector<pair<V,U>> subs;{set<U> seen;function<void(V,U)> rec=[&](V bs,U mask){if(!seen.insert(mask).second)return;subs.push_back({bs,mask});for(int x=1;x<(1<<k);x++)if(!(mask>>x&1)){U n=mask;for(int y=0;y<(1<<k);y++)if(mask>>y&1)n|=U(1)<<(y^x);auto b2=bs;b2.push_back(x);rec(b2,n);}};rec({},1);}
  sort(subs.begin(),subs.end(),[](auto&a,auto&b){return a.first.size()<b.first.size();});
  // alle rho-dimensionalen Teilräume von V*
  vector<Sub> Js;{set<Sub> cur;cur.insert(Sub{});for(int i=0;i<rho;i++){set<Sub> nx;for(auto&x:cur)for(U y=1;y<full;y++){V g=x;g.push_back(y);Sub r=red(g);if(r.size()==x.size()+1)nx.insert(r);}cur=nx;}Js.assign(cur.begin(),cur.end());}
  // nicht ausgeartete alternierende Formen
  vector<V> alt;{int na=rho*(rho-1)/2;for(int z=0;z<(1<<na);z++){V B(rho,0);int t=0;for(int i=0;i<rho;i++)for(int j=i+1;j<rho;j++,t++)if(z>>t&1){B[i]|=1<<j;B[j]|=1<<i;}if(invt(B))alt.push_back(B);}}
  #pragma omp parallel for schedule(dynamic) reduction(+:nCJ,nsys,nr)
  for(size_t g=0;g<Wt[d].size();g++){const V&P=M[d][g];V S(m);for(int i=0;i<d;i++)for(int j=i;j<d;j++)S[pos_[i][j]]=prod(P[i],P[j]);
   Cent CP(P);vector<V> kg;V id=unit(d);for(int t=0;t<60&&kg.size()<6;t++){V x=CP.sample();if(x!=id)kg.push_back(x);}
   vector<U> Cs;for(U C=1;C<full;C++)if(act(P,C)==C)Cs.push_back(C);
   vector<Sub> Jf;for(auto&J:Js){V r;for(U x:J)r.push_back(act(P,x));if(red(r)==J)Jf.push_back(J);}
   typedef pair<U,Sub> K;map<K,int> seen;Z sg=0;
   for(U C0:Cs)for(auto&J0:Jf){K st{C0,J0};if(seen.count(st))continue;
    vector<K> q{st};vector<V> tr{id};seen[st]=0;vector<V> stab;auto mv=[&](const V&x,const K&y){V r;for(U z:y.second)r.push_back(act(x,z));return K{act(x,y.first),red(r)};};
    for(size_t h=0;h<q.size();h++)for(auto&x:kg){K y=mv(x,q[h]);if(seen.emplace(y,(int)q.size()).second){q.push_back(y);tr.push_back(comp(x,tr[h]));}}
    for(int t=0;t<200&&stab.size()<8;t++){size_t h=rng()%q.size();const V&x=kg.empty()?id:kg[rng()%kg.size()];V sx=comp(inverse(tr[seen[mv(x,q[h])]]),comp(x,tr[h]));assert(mv(sx,st)==st);if(sx!=id)stab.push_back(sx);}
    nCJ++;U C=C0;const Sub&J=J0;V X;for(U j:J)X.push_back(prod(C,j));
    // P auf J in der Basis J
    V pj;for(U j:J){U y=act(P,j),z=0;for(int a=0;a<(1<<rho);a++){U w=0;for(int b=0;b<rho;b++)if(a>>b&1)w^=J[b];if(w==y)z=a;}pj.push_back(z);}
    long sP=0;V pt=transp(pj);for(auto&B:alt)if(comp(pj,comp(B,pt))==B)sP++;
    if(!sP)continue;
    int cb=__builtin_ctzll(C);auto rc=[&](U x){return x>>cb&1?x^C:x;};
    V nl;for(U x=0;x<full;x++)if(rc(x)==x)nl.push_back(x);int nb=d-1;auto dig=[&](U z,V&n){n.resize(k);for(int i=0;i<k;i++)n[i]=nl[z>>(i*nb)&((U(1)<<nb)-1)];return z>>(k*nb);};
    map<U,U> ni;for(size_t i=0;i<nl.size();i++)ni[nl[i]]=i;
    Z skj=0;
    for(size_t h=0;h<Wt[k].size();h++){const V&A=M[k][h];// A[i] Bit j = A_ji
     vector<pair<V,U>> inv;vector<int> mo;for(auto&L:subs){U im=0;for(int x=0;x<(1<<k);x++)if(L.second>>x&1)im|=U(1)<<act(A,x);if(im!=L.second)continue;int t=L.second==1;for(size_t j=0;j<inv.size();j++)if((inv[j].second&L.second)==inv[j].second)t-=mo[j];inv.push_back(L);mo.push_back(t);}
     // Marken z = (n,sigma)
     vector<U> Zl;V n,n2(k);for(U z=0;z<(U(1)<<(k*nb+k));z++){U sig=dig(z,n);if(act(A,sig)!=sig)continue;bool ok=1;fill(n2.begin(),n2.end(),0);for(int i=0;i<k;i++)n2[i]=act(P,n[i]);for(int j=0;j<k&&ok;j++){U t=0;for(int i=0;i<k;i++)if(A[i]>>j&1)t^=n2[i];ok=rc(t)==n[j];}if(ok)Zl.push_back(z);}
     vector<pair<V,V>> ms;for(auto&x:stab)ms.push_back({x,unit(k)});if(k){Cent CA(A);for(int t=0,u=0;t<40&&u<3;t++){V x=CA.sample();if(x!=unit(k)){ms.push_back({id,x});u++;}}}
     unordered_set<U> sn;Z sh=0;
     for(U z0:Zl)if(sn.insert(z0).second){vector<U> q2{z0};for(size_t i=0;i<q2.size();i++)for(auto&x:ms){V a;U sg=dig(q2[i],a);U r=act(x.second,sg)<<(k*nb);for(int j=0;j<k;j++){U t=0;for(int l=0;l<k;l++)if(x.second[l]>>j&1)t^=a[l];r|=ni.at(rc(act(x.first,t)))<<(j*nb);}if(sn.insert(r).second)q2.push_back(r);}
      nsys++;U sig=dig(z0,n);V base;{Piv p;auto add=[&](U x){int o=p.n;p.put(W(x));if(p.n>o)base.push_back(x);};for(int j=0;j<m;j++)add(S[j]^(U(1)<<j));for(int j=0;j<d;j++){U y=U(1)<<j;add(prod(y,C));for(int i=0;i<k;i++)add(prod(y,n[i])^(sig>>i&1?prod(y,y):0));}}
      int r=base.size();Z part=0;
      if(k==0){ // nur z in X mit Pz=z
       Piv p;for(U x:X)p.put(W(act(S,x)^x));part=Z(1)<<(rho-p.n);
      }else for(size_t li=0;li<inv.size();li++)if(mo[li])for(U y=0;y<(U(1)<<k);y++){nr++;auto&L=inv[li].first;int l=L.size();Piv p;
        int o1=nc,o2=o1+k*m,o3=o2+m,o4=o3+m;assert(o4+l*m<=256);
        // Spalten: Q_i
        for(int i=0;i<k;i++)for(int t=0;t<m;t++){U b=U(1)<<t;T1 law=cubel(b,n[i]);if(sig>>i&1)law^=sqc(b);W w=word(law,0)^word(S[t],o1+i*m);for(int j=0;j<k;j++)if(A[i]>>j&1){}
          for(int i2=0;i2<k;i2++)if(A[i2]>>i&1)w^=word(b,o1+i2*m); // Gleichung i2: PQ_i2 + sum_j A_j,i2 Q_j
          if(sig>>i&1)w^=word(S[t]^b,o2);if(y>>i&1)w^=word(b,o3);for(int a=0;a<l;a++)if(L[a]>>i&1)w^=word(b,o4+a*m);p.put(w);}
        for(U x:X)p.put(word(act(S,x)^x,o2));for(int t=0;t<m;t++)p.put(word(cubel(U(1)<<t,C),0));
        for(U x:X)for(int i=0;i<k;i++)p.put(word(x,o1+i*m));for(U x:base)p.put(word(x,o3));for(U x:X)for(int a=0;a<l;a++)p.put(word(x,o4+a*m));
        // Hilfsvariablen (Quotientenräume) sind eindeutig bestimmt, weil ihre Spalten unabhängig sind
        int nn=k*m+rho+m+rho*k+r+rho*l-p.n;assert(nn>=0&&nn<110);part+=(Z(1)<<nn)*mo[li];}
      assert(m>=r&&m-r<120);part*=Z(1)<<(m-r);sh+=part*(Z)q2.size();}
     skj+=sh*(Z)Wt[k][h];}
    sg+=skj*(Z)sP*(Z)q.size();}
   #pragma omp critical
   total+=sg*(Z)Wt[d][g]*factor(P);}
  Z den=ord(d)*ord(k)*(Z(1)<<(rho*k+k));fprintf(stderr,"d=%d e=%d rho=%d CJ=%ld systeme=%ld raenge=%ld Rest=%s Anzahl=%s\n",d,e,rho,nCJ,nsys,nr,dez(total%den).c_str(),dez(total/den).c_str());assert(total%den==0);gesamt+=total/den;}
 fprintf(stderr,"d=%d e=%d FallII=%s\n",d,e,dez(gesamt).c_str());}
