// W5: eigene Nachrechnung der Saetze 3.14 und 3.15. Kein Code von marke oder rahmen.
#pragma GCC diagnostic ignored "-Wmisleading-indentation"
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <map>
#include <set>
#include <bitset>
#include <algorithm>
#include <random>
#include <string>
using namespace std;
typedef uint32_t u32; typedef uint64_t u64; typedef __int128 i128;
typedef vector<u32> Mat;                       // Spalten = Bilder der Basisvektoren
static inline int par(u32 x){return __builtin_parity(x);}
static inline u32 ap(const Mat&m,u32 x){u32 r=0;while(x){int i=__builtin_ctz(x);x&=x-1;r^=m[i];}return r;}
static Mat mm(const Mat&a,const Mat&b){Mat r(b.size());for(size_t i=0;i<b.size();i++)r[i]=ap(a,b[i]);return r;}
static Mat eins(int n){Mat r(n);for(int i=0;i<n;i++)r[i]=1u<<i;return r;}
static Mat mpow(const Mat&a,int k){Mat r=eins(a.size());while(k--)r=mm(a,r);return r;}
static int rg(Mat v){int r=0;for(size_t i=0;i<v.size();i++){if(!v[i])continue;r++;u32 p=v[i]&-v[i];for(size_t k=i+1;k<v.size();k++)if(v[k]&p)v[k]^=v[i];}return r;}
static Mat transp(const Mat&a){int n=a.size();Mat r(n,0);for(int i=0;i<n;i++)for(int k=0;k<n;k++)if(a[i]>>k&1)r[k]|=1u<<i;return r;}
static Mat summe(const Mat&a,const Mat&b){Mat r=a;int n=a.size();for(u32 c:b)r.push_back(c<<n);return r;}
#define A_ISSE(x,s) do{if(!(x)){fprintf(stderr,"FEHLER %s Zeile %d: %s\n",#x,__LINE__,s);exit(3);}}while(0)

// Nullraum ueber F2, Zeilen als bitset
template<size_t N> vector<bitset<N>> kern(vector<bitset<N>> z,int n){
  vector<int> piv;size_t r=0;
  for(int c=0;c<n&&r<z.size();c++){size_t k=r;while(k<z.size()&&!z[k][c])k++;if(k==z.size())continue;swap(z[k],z[r]);
    for(size_t i=0;i<z.size();i++)if(i!=r&&z[i][c])z[i]^=z[r];piv.push_back(c);r++;}
  vector<bitset<N>> b;vector<char> ip(n,0);for(int c:piv)ip[c]=1;
  for(int f=0;f<n;f++)if(!ip[f]){bitset<N> v;v[f]=1;for(size_t i=0;i<piv.size();i++)if(z[i][f])v[piv[i]]=1;b.push_back(v);}
  return b;}
template<size_t N> int rangB(vector<bitset<N>> z){int r=0;for(size_t i=0;i<z.size();i++){if(z[i].none())continue;r++;size_t p=z[i]._Find_first();for(size_t k=i+1;k<z.size();k++)if(z[k][p])z[k]^=z[i];}return r;}

// ---- Koerper und Moduln
struct Koerper{int f;u32 pol;u32 mul(u32 a,u32 b)const{u32 r=0;for(int i=0;i<f;i++)if(b>>i&1)r^=a<<i;for(int i=2*f;i>=f;i--)if(r>>i&1)r^=pol<<(i-f);return r;}
  u32 hoch(u32 a,int k)const{u32 r=1;while(k--)r=mul(r,a);return r;}
  Mat mal(u32 c)const{Mat r(f);for(int i=0;i<f;i++)r[i]=mul(c,1u<<i);return r;}
  Mat frob(int s)const{Mat r(f);for(int i=0;i<f;i++)r[i]=hoch(1u<<i,1<<s);return r;}};
static int ordn2(int p){int f=1,x=2%p;while(x!=1){x=2*x%p;f++;}return f;}
static Koerper feld(int f){u32 pol[]={0,3,7,11,19,37,67,131};return Koerper{f,pol[f]};}
struct Modul{Mat D,T;string name;vector<int> typ;};  // typ: Vielfachheiten der Nebenklassen von <2> (j=0)
static vector<Mat> jordan(int n,int m,int mx){ // alle Jordanformen (T-1)^m=0, Bloecke absteigend
  vector<Mat> r;if(n==0){r.push_back({});return r;}
  for(int b=min(min(n,m),mx);b>=1;b--)for(auto&x:jordan(n-b,m,b)){Mat J(b);for(int i=0;i<b;i++)J[i]=(1u<<i)|(i?1u<<(i-1):0);r.push_back(summe(J,x));}
  return r;}
static int pmod(int a,int k,int p){int r=1;while(k--)r=r*a%p;return r;}
struct Welt{int p,j,m,r,f;Koerper K;u32 zeta;vector<int> rep;
  Welt(int p_,int j_):p(p_),j(j_),m(1<<j_),f(ordn2(p_)),K(feld(ordn2(p_))){
    u32 c=2;for(;;c++){u32 z=K.hoch(c,((1<<f)-1)/p);if(z!=1){zeta=z;break;}}
    r=1;if(j){for(r=2;r<p;r++){int o=1,x=r;while(x!=1){x=x*r%p;o++;}if(o==m)break;}A_ISSE(r<p,"r");}
    vector<char> g(p,0);for(int a=1;a<p;a++)if(!g[a]){rep.push_back(a);int x=a;do{g[x]=1;x=2*x%p;}while(x!=a);}}
  int klasse(int a)const{for(size_t i=0;i<rep.size();i++){int x=rep[i];do{if(x==a)return i;x=2*x%p;}while(x!=rep[i]);}return -1;}
  vector<Modul> alle(int n)const{vector<Modul> L;
    if(j==0){ // Vielfachheiten je Nebenklasse
      int k=rep.size();vector<int> v(k,0);
      while(true){int s=0;for(int x:v)s+=x;if(s*f<=n){Mat D;string nm;for(int i=0;i<k;i++){for(int q=0;q<v[i];q++)D=summe(D,K.mal(K.hoch(zeta,rep[i])));nm+=(i?",":"")+to_string(v[i]);}
          D=summe(D,eins(n-s*f));L.push_back({D,eins(n),"["+nm+"]+"+to_string(n-s*f),v});}
        int i=0;while(i<k&&++v[i]*f>n){v[i]=0;i++;}if(i==k)break;}
      return L;}
    // j>0: ein Umlauf unter <2,r>
    bool in=false;int s=0;{int x=1;for(int i=0;i<f;i++){if(x==r){in=true;s=i;}x=2*x%p;}}
    Mat Db,Tb;if(in){Db=K.mal(zeta);Tb=K.frob(s);}
    else{A_ISSE(m==2,"nur m=2 bei r ausserhalb <2>");Db=summe(K.mal(zeta),K.mal(K.hoch(zeta,r)));
      Tb=Mat(2*f);for(int i=0;i<f;i++){Tb[i]=1u<<(i+f);Tb[i+f]=1u<<i;}}
    int g=Db.size();
    for(int a=0;a*g<=n;a++){Mat D,T;for(int i=0;i<a;i++){D=summe(D,Db);T=summe(T,Tb);}
      for(auto&J:jordan(n-a*g,m,m)){Modul M{summe(D,eins(n-a*g)),summe(T,J),to_string(a)+"u",{a}};
        string nm;for(int i=0;i<(int)J.size();){int b=1;while(i+b<(int)J.size()&&(J[i+b]>>(i+b-1)&1))b++;nm+=" "+to_string(b);i+=b;}M.name+="+J("+nm+" )";
        // Relationen pruefen
        A_ISSE(mm(M.T,M.D)==mm(mpow(M.D,r),M.T),"TD=D^rT");A_ISSE(mpow(M.T,m)==eins(n),"T^m");A_ISSE(mpow(M.D,p)==eins(n),"D^p");
        L.push_back(M);}}
    return L;}
};
// alle invertierbaren g mit gD=D^a g, gT=Tg
static vector<Mat> wechsel(const Modul&M,int a){int n=M.D.size();Mat Da=mpow(M.D,a);vector<bitset<64>> z;
  auto gl=[&](const Mat&X,const Mat&Y){ // gX=Yg ; Unbekannte g[c] Bit r -> c*n+r
    for(int c=0;c<n;c++)for(int r=0;r<n;r++){bitset<64> b;for(int k=0;k<n;k++){if(X[c]>>k&1)b.flip(k*n+r);if(Y[k]>>r&1)b.flip(c*n+k);}if(b.any())z.push_back(b);}};
  gl(M.D,Da);gl(M.T,M.T);auto B=kern<64>(z,n*n);A_ISSE(B.size()<=26,"Wechselraum");
  vector<Mat> L;for(u64 s=0;s<(1ull<<B.size());s++){bitset<64> v;for(size_t i=0;i<B.size();i++)if(s>>i&1)v^=B[i];
    Mat g(n);u64 w=v.to_ullong();for(int c=0;c<n;c++)g[c]=w>>(c*n)&((1u<<n)-1);if(rg(g)==n)L.push_back(g);}
  return L;}
static Mat inv(const Mat&g){Mat r=g,q=eins(g.size());while(!(r==eins(g.size()))){q=r;r=mm(g,r);}return g==eins(g.size())?g:q;}
// (Teil-)Klassen von X unter Konjugation mit Elementen aus C
static vector<pair<Mat,u64>> klassen(const vector<Mat>&X,const vector<Mat>&C){static mt19937 z(5);vector<pair<Mat,Mat>> e;
  for(int i=0;i<6;i++){Mat c=C[z()%C.size()];e.push_back({c,inv(c)});}
  set<Mat> da;vector<pair<Mat,u64>> r;
  for(auto&x:X){if(da.count(x))continue;vector<Mat> st{x};da.insert(x);for(size_t i=0;i<st.size();i++)for(auto&c:e){Mat y=mm(c.first,mm(st[i],c.second));if(da.insert(y).second)st.push_back(y);}r.push_back({x,st.size()});}
  return r;}
// Verband der Unterraeume von W* (e<=5), stabil unter den gegebenen Matrizen; mu(0,U)
struct Raum{vector<u32> b;set<u32> el;long mu;};
static vector<Raum> verband(int e,const vector<Mat>&st){ // st wirkt auf W*
  static map<int,vector<vector<u32>>> alle;auto&A=alle[e];
  if(A.empty()){set<vector<u32>> s;vector<vector<u32>> ne{{}};s.insert(vector<u32>{});
    auto red=[&](vector<u32> v){vector<u32> r;for(int c=e-1;c>=0;c--){size_t k=0;while(k<v.size()&&!(v[k]>>c&1))k++;if(k==v.size())continue;u32 x=v[k];v.erase(v.begin()+k);for(u32&y:v)if(y>>c&1)y^=x;for(u32&y:r)if(y>>c&1)y^=x;r.push_back(x);}return r;};
    for(size_t i=0;i<ne.size();i++)for(u32 x=1;x<(1u<<e);x++){auto v=ne[i];v.push_back(x);v=red(v);if(s.insert(v).second)ne.push_back(v);}
    A=ne;}
  vector<Raum> R;for(auto&b:A){Raum U;U.b=b;for(u32 s=0;s<(1u<<b.size());s++){u32 x=0;for(size_t i=0;i<b.size();i++)if(s>>i&1)x^=b[i];U.el.insert(x);}
    bool ok=true;for(auto&m:st)for(u32 x:b)if(!U.el.count(ap(m,x)))ok=false;if(ok)R.push_back(U);}
  sort(R.begin(),R.end(),[](const Raum&a,const Raum&b){return a.b.size()<b.b.size();});
  for(size_t i=0;i<R.size();i++){if(i==0){R[i].mu=1;continue;}long s=0;for(size_t k=0;k<i;k++)if(R[k].b.size()<R[i].b.size()){bool in=true;for(u32 x:R[k].b)if(!R[i].el.count(x))in=false;if(in)s+=R[k].mu;}R[i].mu=-s;}
  return R;}
// Kopplungen: s (e Bits), Bx[i] = Maske auf W fuer v_i ; Index: 0..e-1 s, e+i*e+l
struct Kopplung{u32 s;vector<u32> B;};
static vector<Kopplung> kopplungen(int d,int e,const vector<pair<Mat,Mat>>&P){int n=e+d*e;vector<bitset<64>> z;
  for(auto&P1:P){const Mat&X=P1.first;const Mat&Y=P1.second;
    for(int l=0;l<e;l++){bitset<64> b;b.flip(l);for(int k=0;k<e;k++)if(Y[l]>>k&1)b.flip(k);z.push_back(b);}
    for(int i=0;i<d;i++)for(int l=0;l<e;l++){bitset<64> b;b.flip(e+i*e+l);for(int a=0;a<d;a++)if(X[i]>>a&1)for(int k=0;k<e;k++)if(Y[l]>>k&1)b.flip(e+a*e+k);z.push_back(b);}}
  auto B=kern<64>(z,n);A_ISSE(B.size()<=22,"Kopplungsraum");vector<Kopplung> L;
  for(u64 s=1;s<(1ull<<B.size());s++){bitset<64> v;for(size_t i=0;i<B.size();i++)if(s>>i&1)v^=B[i];u64 w=v.to_ullong();Kopplung k;k.s=w&((1u<<e)-1);for(int i=0;i<d;i++)k.B.push_back(w>>(e+i*e)&((1u<<e)-1));L.push_back(k);}
  return L;}
static inline int paarnr(int k,int i){return k*(k+1)/2+i;} // k>=i
// kubische Gleichung (18): Zeilen ueber Unbekannten q_{ki} Bit l -> paarnr*e+l
template<size_t N> vector<bitset<N>> kubisch(int d,int e,const Kopplung&L){map<vector<int>,bitset<N>> Z;
  auto mono=[](int a,int b,int c){vector<int> v{a,b,c};sort(v.begin(),v.end());return v;};
  for(int k=0;k<d;k++)for(int i=0;i<=k;i++)for(int l=0;l<e;l++){int u=paarnr(k,i)*e+l;
    if(L.s>>l&1){Z[mono(k,k,i)].flip(u);Z[mono(k,i,i)].flip(u);} // d(X_kX_i)=X_k^2X_i+X_kX_i^2 ; k=i gibt 0
    for(int a=0;a<d;a++)if(L.B[a]>>l&1)Z[mono(a,k,i)].flip(u);}
  vector<bitset<N>> r;for(auto&x:Z)if(x.second.any())r.push_back(x.second);return r;}
// Rueckzug g* auf Q*=Sym^2: Matrix auf den Koeffizienten (Basis X_kX_i)
static vector<bitset<64>> sym2(const Mat&g){int d=g.size();Mat t=transp(g);int n=d*(d+1)/2;vector<bitset<64>> R(n);
  // X_k(gx)= Zeile k von g
  for(int k=0;k<d;k++)for(int i=0;i<=k;i++)for(int a=0;a<d;a++)if(t[k]>>a&1)for(int b=0;b<d;b++)if(t[i]>>b&1)R[paarnr(k,i)].flip(paarnr(max(a,b),min(a,b)));
  return R;}
static string bruch(i128 z,i128 n){auto g=[](i128 a,i128 b){if(a<0)a=-a;while(b){i128 c=a%b;a=b;b=c;}return a;};i128 t=g(z,n);if(t){z/=t;n/=t;}
  auto s=[](i128 x){if(x==0)return string("0");bool m=x<0;if(m)x=-x;string r;while(x){r+=char('0'+(int)(x%10));x/=10;}if(m)r+='-';reverse(r.begin(),r.end());return r;};
  return n==1?s(z):s(z)+"/"+s(n);}
