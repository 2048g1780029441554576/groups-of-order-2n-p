// index2_zaehl11.cpp (aus index2_zaehl.cpp, bis |N|=2^10; größere Fälle brechen laut ab) : zu jeder Gruppe L=N:C_p (Daten aus index2_export.g) die Zahl der Gruppen G > L vom Index 2 mit G/N = Diedergruppe der Ordnung 2p.
// G <-> Paare (tau,c): tau in Aut(N), tau s tau^-1 = s^-1, tau^2 = inn_c, tau(c)=c, c in C=C_N(s); Isomorphie = Bahnen von Lambda = Gamma x| C,
// (g,z): tau -> inn_z o g tau g^-1,  c -> g(c) * tau1(z) * z  (tau1 = g tau g^-1, inn_z(x)=z^-1 x z).
// Kein gemeinsamer Code mit wirkung.cpp: keine Überlagerungsgruppen, N ist fest, Gamma kommt aus GAP. Aufruf: index2_zaehl DATEI > AUS
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <map>
#include <unordered_map>
#include <algorithm>
#include <functional>
#include <random>
#include <fstream>
#include <sstream>
#include <omp.h>
using namespace std;
typedef uint16_t w16; typedef uint64_t w64; typedef unsigned __int128 w128;
#define SICHER(x) do{if(!(x)){fprintf(stderr,"Abbruch L=%ld Zeile %d: %s\n",aktuell,__LINE__,#x);fflush(stderr);_Exit(9);}}while(0)
static thread_local long aktuell=0; static thread_local mt19937_64 zz;
static inline int tief(w64 x){return __builtin_ctzll(x);} static inline int bits(w64 x){return __builtin_popcountll(x);}

struct Lin{ // Stufenform über F2, höchste Stelle, mit Kombinationen
  vector<w64> v,k; vector<int> h;
  bool rest(w64&x,w64&c)const{for(size_t i=0;i<v.size();i++)if(x>>h[i]&1){x^=v[i];c^=k[i];}return x==0;}
  bool dazu(w64 x,w64 c){if(rest(x,c))return false;int t=63-__builtin_clzll(x);for(size_t i=0;i<v.size();i++)if(v[i]>>t&1){v[i]^=x;k[i]^=c;}v.push_back(x);k.push_back(c);h.push_back(t);return true;}
};
static const int MB=11; // m<=MB-1
typedef array<w16,MB> Bild; // Bilder der Basisfolge
struct Paar{Bild g;w16 z;};

struct Rechner{
  int m,n,p,d,r; vector<w16> M; vector<w16> iv; vector<int> an; // Schichtanfänge an[0]=0,...,an[r]=m
  vector<int> prof,fixd; Bild sig; w16 VM;
  w16 mal(w16 a,w16 b)const{return M[(size_t)a<<m|b];}
  w16 wirk(const Bild&f,w16 x)const{w16 y=0;for(;x;x&=x-1)y=mal(y,f[tief(x)]);return y;}
  Paar eins()const{Paar e;for(int i=0;i<MB;i++)e.g[i]=i<m?1<<i:0;e.z=0;return e;}
  Paar mult(const Paar&a,const Paar&b)const{Paar e;e.g.fill(0);for(int i=0;i<m;i++)e.g[i]=wirk(a.g,b.g[i]);e.z=mal(wirk(a.g,b.z),a.z);return e;} // erst b, dann a: t -> t z_b -> t a(z_b) z_a
  void tafel(const Bild&f,w16*t)const{t[0]=0;for(int j=0;j<m;j++)for(int x=0;x<(1<<j);x++)t[x|1<<j]=mal(t[x],f[j]);}
  Paar kehr(const Paar&a)const{w16 t[1<<(MB-1)],u[1<<(MB-1)];tafel(a.g,t);for(int x=0;x<n;x++)u[t[x]]=x;Paar e;e.g.fill(0);for(int i=0;i<m;i++)e.g[i]=u[1<<i];e.z=u[iv[a.z]];return e;}
  int schicht(w16 x)const{if(!x)return r;int t=tief(x),i=0;while(an[i+1]<=t)i++;return i;}
  w64 teil(w16 x,int i)const{return (x>>an[i])&((1u<<(an[i+1]-an[i]))-1);}
};

// Untergruppe von Lambda: Kette über die Bilder in V, danach F2-Schichten
struct Kette{
  const Rechner*R; struct St{vector<int> wo;vector<w16> pt;vector<Paar> u,ui,ez;}; vector<St> st; struct Pi{int s,b;Paar a,ai;}; vector<Pi> pi; vector<vector<int>> ix; w128 ziel=0;
  void neu(const Rechner*r){R=r;for(int i=0;i<R->r;i++)SICHER((R->d+1)*(R->an[i+1]-R->an[i])<=64||!i);st.assign(R->d,St());Paar e=R->eins();for(int k=0;k<R->d;k++){st[k].wo.assign(1<<R->d,-1);st[k].wo[1<<k]=0;st[k].pt={(w16)(1<<k)};st[k].u={e};st[k].ui={e};}pi.clear();ix.clear();for(int i=0;i<R->r;i++)ix.push_back(vector<int>((R->d+1)*(R->an[i+1]-R->an[i]),-1));}
  w128 ord()const{w128 o=1;for(auto&s:st)o*=s.pt.size();return o<<pi.size();}
  // Schichtvektor: Bits (i-Teil von g(b_k) b_k^-1), dann z-Teil
  static w64 vek(const Rechner&R,const Paar&a,int i){int l=R.an[i+1]-R.an[i];w64 v=0;if(i)for(int k=0;k<R.d;k++)v|=R.teil(a.g[k],i)<<(k*l);return v|R.teil(a.z,i)<<(i?R.d*l:0);} // Schicht 0: nur z
  bool nimm(Paar a){ for(int k=0;k<R->d;k++){w16 w=a.g[k]&R->VM;int i=st[k].wo[w];if(i>0){a=R->mult(st[k].ui[i],a);continue;}if(i==0)continue;
      for(int j=k;j>=0;j--){St&s=st[j];s.ez.push_back(a);size_t alt=s.pt.size();for(size_t q=0;q<s.pt.size();q++)for(size_t g=(q<alt?s.ez.size()-1:0);g<s.ez.size();g++){w16 y=R->wirk(s.ez[g].g,s.pt[q])&R->VM;if(s.wo[y]<0){s.wo[y]=s.pt.size();s.pt.push_back(y);Paar u=R->mult(s.ez[g],s.u[q]);s.u.push_back(u);s.ui.push_back(R->kehr(u));}}}
      return true;}
    for(int i=0;i<R->r;i++)while(w64 v=vek(*R,a,i)){int b=tief(v);if(ix[i][b]<0){ix[i][b]=pi.size();pi.push_back({i,b,a,R->kehr(a)});return true;}a=R->mult(a,pi[ix[i][b]].ai);}
    return false;}
  Paar zufall()const{Paar a=R->eins();for(auto&s:st)if(s.pt.size()>1)a=R->mult(a,s.u[zz()%s.pt.size()]);for(auto&q:pi)if(zz()&1)a=R->mult(a,q.a);return a;}
  vector<Paar> erz()const{vector<Paar> e=st[0].ez;for(auto&q:pi)e.push_back(q.a);return e;}
  template<class F> void auffuellen(F f){for(int i=0;ord()!=ziel;i++){SICHER(ord()<ziel&&i<100000);nimm(f());}}
};

typedef vector<w16> Mx; // Matrix auf V (Bilder der Basis)
static w16 mv(const Mx&A,w16 x){w16 y=0;for(;x;x&=x-1)y^=A[tief(x)];return y;}
static Mx mm(const Mx&A,const Mx&B){Mx C(B.size());for(size_t i=0;i<B.size();i++)C[i]=mv(A,B[i]);return C;} // erst B
static Mx mi(const Mx&A){Lin l;for(size_t i=0;i<A.size();i++)SICHER(l.dazu(A[i],1ull<<i));Mx C(A.size());for(size_t i=0;i<A.size();i++)C[l.h[i]]=l.k[i];return C;}
static w64 mk(const Mx&A){SICHER(A.size()<=8);w64 k=0;for(size_t i=0;i<A.size();i++)k|=(w64)A[i]<<(i*A.size());return k;}
static vector<Mx> bahn(const Mx&x,const vector<Mx>&G){vector<Mx> o{x},I;for(auto&g:G)I.push_back(mi(g));unordered_map<w64,int> s;s[mk(x)]=0;for(size_t q=0;q<o.size();q++)for(size_t g=0;g<G.size();g++){Mx y=mm(G[g],mm(o[q],I[g]));if(s.emplace(mk(y),0).second)o.push_back(y);}return o;}
static w64 glo(int n,int q){w64 o=1,Qn=1;for(int i=0;i<n;i++)Qn*=q;w64 t=1;for(int i=0;i<n;i++){o*=Qn-t;t*=q;}return o;}
// alle X in GL_a(2) mit X^2=1
static const vector<Mx>& invol(int a){static map<int,vector<Mx>> C;vector<Mx>*r;
  #pragma omp critical(inv)
  {auto&V=C[a];if(V.empty()){vector<Mx> G;Mx e;for(int i=0;i<a;i++)e.push_back(1<<i);for(int i=0;i+1<a;i++){Mx g=e;g[i]^=1<<(i+1);G.push_back(g);g=e;g[i+1]^=1<<i;G.push_back(g);}
    for(int t=0;2*t<=a;t++){Mx x=e;for(int i=0;i<t;i++)x[2*i]^=1<<(2*i+1);auto o=bahn(x,G);w64 z=glo(t,2)*glo(a-2*t,2)<<(t*t+2*t*(a-2*t));SICHER(glo(a,2)/z==o.size());V.insert(V.end(),o.begin(),o.end());}}r=&V;}
  return *r;}
// alle halblinearen X auf F4^b mit X^2=1 (Basis e_i, w e_i)
static const vector<Mx>& halb(int b){static map<int,vector<Mx>> C;vector<Mx>*r;
  #pragma omp critical(hal)
  {auto&V=C[b];if(V.empty()){Mx e;for(int i=0;i<2*b;i++)e.push_back(1<<i);vector<Mx> G;Mx g=e;g[0]=2;g[1]=3;G.push_back(g);for(int i=0;i+1<b;i++)for(int k=0;k<2;k++){int s=k?i+1:i,t=k?i:i+1;g=e;for(int l=0;l<2;l++)g[2*s+l]^=1<<(2*t+l);G.push_back(g);}
    Mx x=e;for(int i=0;i<b;i++)x[2*i+1]=3<<(2*i);V=bahn(x,G);SICHER(V.size()==glo(b,4)/glo(b,2));}r=&V;}
  return *r;}

struct Auf{ // Zählung über einem L
  Rechner R; vector<Paar> eb[MB]; vector<w16> ub[MB]; bool probe=false;
  // eb[i]: Hebungen (alpha,1) einer Basis von A_i/A_{i+1}; ub[i]: Hebungen in C einer Basis von (N_i/N_{i+1})^sigma
  w64 raw(const Bild&t2,w16 c2,const Bild&t,w16 c,int i)const{ // t2=eps o t, c2=c n
    int l=R.an[i+1]-R.an[i];w64 val[MB],v=0;for(int k=0;k<R.d;k++){w16 x=R.mal(t2[k],R.iv[t[k]]);SICHER(R.schicht(x)>=i&&(i||(x&R.VM)==0));val[k]=i?R.teil(x,i):0;}
    if(i)for(int k=0;k<R.d;k++){w64 s=0;for(w16 y=t[k]&R.VM;y;y&=y-1)s^=val[tief(y)];v|=s<<(k*l);} // eps(b_k)=eps(tau tau b_k)
    w16 y=R.mal(R.iv[c],c2);SICHER(R.schicht(y)>=i);return v|R.teil(y,i)<<(i?R.d*l:0);}
  void wende(const Paar&a,const Paar&ai,const Bild&t,w16 c,Bild&t2,w16&c2)const{ Bild t1;t1.fill(0);for(int k=0;k<R.m;k++)t1[k]=R.wirk(a.g,R.wirk(t,ai.g[k]));w16 zi=R.iv[a.z];t2.fill(0);for(int k=0;k<R.m;k++)t2[k]=R.mal(R.mal(zi,t1[k]),a.z);c2=R.mal(R.mal(R.wirk(a.g,c),R.wirk(t1,a.z)),a.z);}
  // Bahnenzahl der von den affinen Abbildungen f (f[0] Verschiebung, f[1+j] Bild von e_j) erzeugten Gruppe auf F2^h.
  // Verschiebungen in f werden samt ihrem Abschluss unter den linearen Teilen herausgeteilt (gleiche Bahnenzahl), der Rest wird durchlaufen.
  static w64 affin(vector<vector<w64>> f,int h){
    while(h){Lin T;vector<w64> o;for(auto&g:f){bool rein=true;for(int j=0;j<h;j++)rein&=g[j+1]==1ull<<j;if(rein&&g[0]&&T.dazu(g[0],0))o.push_back(g[0]);}
      if(o.empty())break; for(size_t q=0;q<o.size();q++)for(auto&g:f){w64 y=0;for(w64 x=o[q];x;x&=x-1)y^=g[1+tief(x)];if(T.dazu(y,0))o.push_back(y);}
      vector<int> frei;for(int j=0;j<h;j++)if(find(T.h.begin(),T.h.end(),j)==T.h.end())frei.push_back(j);
      auto q=[&](w64 x){w64 c=0,y=0;T.rest(x,c);for(size_t j=0;j<frei.size();j++)y|=(x>>frei[j]&1)<<j;return y;};
      map<vector<w64>,int> da;int h2=frei.size();vector<w64> e(h2+1,0);for(int j=0;j<h2;j++)e[j+1]=1ull<<j;da[e]=1;vector<vector<w64>> f2;for(auto&g:f){vector<w64> n(h2+1);n[0]=q(g[0]);for(int j=0;j<h2;j++)n[j+1]=q(g[1+frei[j]]);if(da.emplace(n,1).second)f2.push_back(n);} f=f2;h=h2;}
    SICHER(h<31);if(f.empty())return 1ull<<h; int a=h/2,b=h-a;w64 A=(1ull<<a)-1;vector<vector<uint32_t>> lo(f.size()),ho(f.size());
    for(size_t g=0;g<f.size();g++){lo[g].resize(1u<<a);ho[g].resize(1u<<b);lo[g][0]=f[g][0];ho[g][0]=0;for(w64 x=1;x<(1u<<a);x++)lo[g][x]=lo[g][x&(x-1)]^f[g][1+tief(x)];for(w64 x=1;x<(1u<<b);x++)ho[g][x]=ho[g][x&(x-1)]^f[g][1+a+tief(x)];}
    vector<char> da(1ull<<h,0);vector<uint32_t> o;w64 z=0;for(w64 x0=0;x0<(1ull<<h);x0++)if(!da[x0]){z++;da[x0]=1;o.assign(1,x0);while(!o.empty()){w64 x=o.back();o.pop_back();for(size_t g=0;g<f.size();g++){uint32_t y=lo[g][x&A]^ho[g][x>>a];if(!da[y]){da[y]=1;o.push_back(y);}}}}
    return z;}
  w64 stufe(int i,const Bild&t,w16 c,const Kette&D)const{
    int l=R.an[i+1]-R.an[i],d=R.d; const int zs=i?d*l:0;SICHER(zs+l<=64); int ne=eb[i].size(),nu=ub[i].size(),ng=ne+nu;
    // Basis der zulässigen Änderungen als Rohvektoren
    vector<w64> B;Lin LB;for(int j=0;j<ne;j++){w64 v=0;for(int k=0;k<d;k++)v|=R.teil(R.mal(R.iv[1<<k],eb[i][j].g[k]),i)<<(k*l);B.push_back(v);} for(int j=0;j<nu;j++)B.push_back(R.teil(ub[i][j],i)<<zs); for(int j=0;j<ng;j++)SICHER(LB.dazu(B[j],1ull<<j));
    auto eps=[&](w64 v,w16 u){w64 s=0;for(;u;u&=u-1)s^=v>>(tief(u)*l);return s&((1ull<<l)-1);};
    w64 tU[MB];for(int k=0;k<l;k++)tU[k]=R.teil(R.wirk(t,1<<(R.an[i]+k)),i);auto ta=[&](w64 u){w64 s=0;for(;u;u&=u-1)s^=tU[tief(u)];return s;}; w16 cb=c&R.VM; w16 tv[MB];for(int k=0;k<d;k++)tv[k]=t[k]&R.VM;
    // linke Seite der Bedingungen für einen Rohvektor (= Formel der Verschiebung), rechte Seite: Fehler von (t,c)
    auto link=[&](w64 v){w64 o=0;w64 nn=v>>zs;if(i){for(int k=0;k<d;k++)o|=(eps(v,1<<k)^ta(eps(v,tv[k])))<<(k*l);}return o|((i?eps(v,cb):0)^nn^ta(nn))<<zs;};
    w64 rs=0; if(i)for(int k=0;k<d;k++){w16 b=1<<k;w16 x=R.wirk(t,t[k]);w16 y=R.mal(R.mal(R.iv[c],b),c);w16 q=R.mal(R.iv[y],x);SICHER(R.schicht(q)>=i);rs|=R.teil(q,i)<<(k*l);} {w16 q=R.mal(R.iv[c],R.wirk(t,c));SICHER(R.schicht(q)>=i);rs|=R.teil(q,i)<<zs;}
    Lin GL;vector<w64> Z;for(int j=0;j<ng;j++){w64 v=link(B[j]),k=1ull<<j;if(GL.rest(v,k))Z.push_back(k);else GL.dazu(v,k);}
    w64 s0=0;{w64 v=rs;if(!GL.rest(v,s0))return 0;} auto roh=[&](w64 k){w64 v=0;for(;k;k&=k-1)v^=B[tief(k)];return v;};
    // Verschiebungen durch (eps,z) aus A_i x (C n N_i): dieselbe Abbildung link (Charakteristik 2)
    Lin TR;for(int j=0;j<ng;j++)TR.dazu(link(B[j]),1ull<<j);
    vector<w64> K;Lin QK;for(w64 k:Z){w64 v=roh(k),c0=0;TR.rest(v,c0);w64 q=0;if(!QK.rest(v,q)){QK.dazu(v,1ull<<K.size());K.push_back(v);}} // Vertreter modulo Verschiebungen
    {Lin Q2;for(size_t j=0;j<K.size();j++)SICHER(Q2.dazu(K[j],1ull<<j));QK=Q2;} int h=K.size();SICHER(h<=40&&(i==R.r-1||h<26));
    auto zerl=[&](w64 v,w64&tr){tr=0;TR.rest(v,tr);w64 q=0;SICHER(QK.rest(v,q));return q;}; // v = Summe K[q] + link(tr)
    auto heb=[&](w64 v,Bild&t2,w16&c2){w64 k=0;SICHER(LB.rest(v,k));Paar a=R.eins();w16 nn=0;for(;k;k&=k-1){int j=tief(k);if(j<ne)a=R.mult(a,eb[i][j]);else nn=R.mal(nn,ub[i][j-ne]);}t2.fill(0);for(int q=0;q<R.m;q++)t2[q]=R.wirk(a.g,t[q]);c2=R.mal(c,nn);};
    w64 r0=roh(s0); bool letzt=i==R.r-1; if(h==0&&letzt)return 1;
    vector<Paar> G=D.erz(),Gi;vector<vector<w64>> af; vector<Bild> hb(h+1);vector<w16> hc(h+1);heb(r0,hb[0],hc[0]);for(int j=0;j<h;j++)heb(r0^K[j],hb[j+1],hc[j+1]);
    vector<Paar> Gn;{map<vector<w64>,int> da;vector<w64> e(h+1,0);for(int j=0;j<h;j++)e[j+1]=1ull<<j;da[e]=1;for(auto&g:G){Paar gi=R.kehr(g);vector<w64> f(h+1);w64 tr;for(int j=0;j<=h;j++){Bild t2;w16 c2;wende(g,gi,hb[j],hc[j],t2,c2);f[j]=zerl(raw(t2,c2,t,c,i)^r0,tr);if(j)f[j]^=f[0];}if(da.emplace(f,1).second){af.push_back(f);Gn.push_back(g);Gi.push_back(gi);}}}
    if(letzt)return affin(af,h);
    vector<int> vo(1u<<h,-2),dg(1u<<h);w64 sum=0;w64 trg=1ull<<TR.v.size();
    for(w64 x0=0;x0<(1ull<<h);x0++)if(vo[x0]==-2){vector<w64> o{x0};vo[x0]=-1;for(size_t q=0;q<o.size();q++)for(size_t g=0;g<af.size();g++){w64 y=af[g][0];for(w64 x=o[q];x;x&=x-1)y^=af[g][1+tief(x)];if(vo[y]==-2){vo[y]=o[q];dg[y]=g;o.push_back(y);}}
      w64 rv=r0;for(w64 x=x0;x;x&=x-1)rv^=K[tief(x)];Bild t2;w16 c2;heb(rv,t2,c2); Kette S;S.neu(&R);SICHER(D.ziel%(o.size()*(w128)trg)==0);S.ziel=D.ziel/(o.size()*(w128)trg);
      if(S.ziel==D.ziel){sum+=stufe(i+1,t2,c2,D);continue;} // D lässt (t2,c2) in dieser Schicht schon fest
      S.auffuellen([&]{Paar a=D.zufall();Bild t3;w16 c3;w64 tr;wende(a,R.kehr(a),t2,c2,t3,c3);w64 q=zerl(raw(t3,c3,t,c,i)^r0,tr);while(vo[q]!=-1){a=R.mult(Gi[dg[q]],a);q=vo[q];}
        wende(a,R.kehr(a),t2,c2,t3,c3);SICHER(zerl(raw(t3,c3,t,c,i)^rv,tr)==0);Paar b=R.eins();for(;tr;tr&=tr-1){int j=tief(tr);Paar e;if(j<ne)e=eb[i][j];else{e=R.eins();e.z=ub[i][j-ne];}b=R.mult(b,e);}a=R.mult(b,a);
        wende(a,R.kehr(a),t2,c2,t3,c3);SICHER(raw(t3,c3,t2,c2,i)==0);return a;});
      sum+=stufe(i+1,t2,c2,S);}
    return sum;}

  string lauf(const string&zeile){ istringstream s(zeile);long id,p;int m;string go;s>>id>>p>>m>>go;aktuell=id;w128 gam=0;for(char ch:go)gam=gam*10+(ch-'0'); auto L=[&]{long x;SICHER(bool(s>>x));return (int)x;};
    vector<int> qd(m);for(int&x:qd)x=L();vector<vector<int>> kj(m,vector<int>(m));for(int j=1;j<m;j++)for(int i=0;i<j;i++)kj[j][i]=L();vector<w16> sg(m);for(auto&x:sg)x=L();int ne=L();vector<vector<w16>> ga(ne,vector<w16>(m));vector<int> ex(ne);for(int e=0;e<ne;e++){ex[e]=L();for(auto&x:ga[e])x=L();}
    SICHER(m<MB);int n=1<<m; vector<w16> T((size_t)n*n,0);auto tm=[&](w16 a,w16 b)->w16&{return T[(size_t)a<<m|b];};
    // N_k=<g_k..g_{m-1}> durch zyklische Erweiterungen: (g^e y)(g^f y')=g^{e+f} y^{g^f} y'
    for(int k=m-1;k>=0;k--){int st=1<<(k+1);vector<w16> ph(n,0);for(int y=0;y<n;y+=st){w16 r=0;for(int x=y;x;x&=x-1)r=tm(r,kj[tief(x)][k]);ph[y]=r;} // y^{g_k}
      for(int y=0;y<n;y+=st)for(int z=0;z<n;z+=st){w16 a=tm(y,z),b=tm(ph[y],z);tm(y|1<<k,z)=a|1<<k;tm(y,z|1<<k)=b|1<<k;tm(y|1<<k,z|1<<k)=tm(qd[k],b);}}
    // Gruppe: N_k ist zyklische Erweiterung von N_{k+1}, wenn ph ein Automorphismus ist (Relationen auf den Erzeugern), ph(q)=q und ph^2=inn_q
    for(int k=m-1;k>=0;k--){auto ph=[&](w16 y){w16 r=0;for(int x=y;x;x&=x-1)r=tm(r,kj[tief(x)][k]);return r;};w16 q=qd[k];SICHER((q&((2<<k)-1))==0&&ph(q)==q);
      for(int i=k+1;i<m;i++){w16 a=kj[i][k];SICHER((a&((2<<k)-1))==0&&tm(a,a)==ph(qd[i])&&tm(q,ph(a))==tm(1<<i,q));for(int j=i+1;j<m;j++)SICHER(tm(kj[j][k],a)==tm(a,ph(kj[j][i])));}}
    vector<w16> iv(n);for(int x=0;x<n;x++){w16 y=0,a=x;while(a){int k=tief(a);y|=1<<k;a=tm(a,1<<k);}SICHER(tm(x,y)==0);iv[x]=y;}
    auto huelle=[&](const vector<w16>&e0){vector<char> in(n,0);vector<w16> o{0},e;in[0]=1;for(w16 g0:e0)if(!in[g0]){e.push_back(g0);size_t alt=o.size();for(size_t q=0;q<o.size();q++)for(size_t g=q<alt?e.size()-1:0;g<e.size();g++){w16 y=tm(o[q],e[g]);if(!in[y]){in[y]=1;o.push_back(y);}}}return in;};
    // Reihe N_{i+1}=N_i^2[N_i,N], daran angepasste Basisfolge
    vector<vector<char>> Ni;Ni.push_back(vector<char>(n,1));while(count(Ni.back().begin(),Ni.back().end(),1)>1){vector<char> e(n,0);auto&A=Ni.back();for(int x=0;x<n;x++)if(A[x]){e[tm(x,x)]=1;for(int k=0;k<m;k++)e[tm(tm(iv[x],iv[1<<k]),tm(x,1<<k))]=1;}vector<w16> g;for(int x=1;x<n;x++)if(e[x])g.push_back(x);auto H=huelle(g);SICHER(H!=A);Ni.push_back(H);}
    R=Rechner();R.m=m;R.n=n;R.p=p;R.r=Ni.size()-1;vector<w16> bs;R.an={0};
    for(int i=0;i<R.r;i++){vector<w16> un;for(int x=1;x<n;x++)if(Ni[i+1][x])un.push_back(x);auto H=huelle(un);for(int x=1;x<n;x++)if(Ni[i][x]&&!H[x]){bs.push_back(x);un.push_back(x);H=huelle(un);}R.an.push_back(bs.size());R.prof.push_back(R.an[i+1]-R.an[i]);} SICHER((int)bs.size()==m);
    vector<w16> al(n),nw(n);for(int x=0;x<n;x++){w16 y=0;for(int z=x;z;z&=z-1)y=tm(y,bs[tief(z)]);al[x]=y;}{vector<char> da(n,0);for(int x=0;x<n;x++){SICHER(!da[al[x]]);da[al[x]]=1;nw[al[x]]=x;}}
    bool gleich=true;for(int x=0;x<n;x++)gleich&=al[x]==x; R.iv.resize(n); if(gleich){R.M=T;R.iv=iv;} else {R.M.resize((size_t)n*n);} if(!gleich)for(int x=0;x<n;x++){R.iv[x]=nw[iv[al[x]]];for(int y=0;y<n;y++)R.M[(size_t)x<<m|y]=nw[tm(al[x],al[y])];} R.d=R.prof[0];R.VM=(1<<R.d)-1; int d=R.d;
    auto um=[&](const vector<w16>&im){vector<w16> f(n);for(int x=0;x<n;x++){w16 y=0;for(int z=x;z;z&=z-1)y=tm(y,im[tief(z)]);f[x]=y;}Bild b;b.fill(0);for(int k=0;k<m;k++)b[k]=nw[f[bs[k]]];w16 t[1<<(MB-1)];R.tafel(b,t);vector<char> da(n,0);for(int x=0;x<n;x++){SICHER(t[x]==nw[f[al[x]]]&&!da[t[x]]);da[t[x]]=1;for(int k=0;k<m;k++)SICHER(t[R.mal(x,1<<k)]==R.mal(t[x],t[1<<k]));}return b;};
    R.sig=um(sg);vector<Bild> sp{R.eins().g};for(int e=1;e<=p;e++){Bild b;b.fill(0);for(int k=0;k<m;k++)b[k]=R.wirk(R.sig,sp.back()[k]);sp.push_back(b);}SICHER(sp[p]==sp[0]);
    vector<w16> C;for(int x=0;x<n;x++)if(R.wirk(R.sig,x)==x)C.push_back(x);
    for(int i=0;i<R.r;i++){int f=0;for(w16 x:C)if(R.schicht(x)>=i)f++;int g=0;for(w16 x:C)if(R.schicht(x)>=i+1)g++;R.fixd.push_back(tief(f/g));}
    // Lambda
    Kette K;K.neu(&R);K.ziel=gam*C.size();vector<Paar> E;for(int e=0;e<ne;e++){Paar a;a.g=um(ga[e]);a.z=0;for(int k=0;k<m;k++)SICHER(R.wirk(a.g,R.sig[k])==R.wirk(sp[ex[e]],a.g[k]));E.push_back(a);} for(w16 x:C)if(x){Paar a=R.eins();a.z=x;E.push_back(a);}
    for(auto&a:E)K.nimm(a);{Paar x=E[0],y=E[E.size()-1];int i=0;K.auffuellen([&]{if(i++%2){x=R.mult(x,E[zz()%E.size()]);x=R.mult(x,y);return x;}y=R.mult(E[zz()%E.size()],y);y=R.mult(y,x);return y;});}
    for(int i=0;i<R.r;i++){eb[i].clear();ub[i].clear();Lin a,b;int l=R.an[i+1]-R.an[i];if(i)for(auto&q:K.pi)if(q.s==i){w64 v=Kette::vek(R,q.a,i)&((1ull<<(d*l))-1);if(v&&a.dazu(v,0)){Paar e=q.a;e.z=0;eb[i].push_back(e);}}for(w16 x:C)if(R.schicht(x)==i&&b.dazu(R.teil(x,i),0))ub[i].push_back(x);int z=0;for(auto&q:K.pi)if(q.s==i)z++;SICHER((int)(eb[i].size()+ub[i].size())==z&&(int)ub[i].size()==R.fixd[i]);}
    string kopf=to_string(id)+";"+to_string((p<<m)*2)+";";for(int i=0;i<R.r;i++)kopf+=(i?",":"")+to_string(R.prof[i]);kopf+=";";for(int i=0;i<R.r;i++)kopf+=(i?",":"")+to_string(R.fixd[i]);
    {vector<char> da(p,0);vector<int> o{1};da[1]=1;for(size_t q=0;q<o.size();q++)for(int e:ex){int y=(long)o[q]*e%p;if(!da[y]){da[y]=1;o.push_back(y);}}if(!da[p-1])return kopf+";0;"+go;} // kein Element von Gamma invertiert s
    int a=R.fixd[0],b=(d-a)/2; if(R.r==1&&p==3){w64 z=0;for(int t=0;2*t<=a;t++)z+=1+(a-2*t>0);if(m>7)return kopf+";"+to_string(z)+";"+go;probe=true;}
    // Kandidaten: X auf V mit X^2=1, X sigma X = sigma^-1, X in T=Bild von Gamma
    auto mat=[&](const Paar&x){Mx A(d);for(int k=0;k<d;k++)A[k]=x.g[k]&R.VM;return A;}; Mx S(d);for(int k=0;k<d;k++)S[k]=R.sig[k]&R.VM;Mx Si=mi(S);
    auto finde=[&](const Mx&X,Paar&u){Mx Y=X;u=R.eins();for(int k=0;k<d;k++){int i=K.st[k].wo[Y[k]];if(i<0)return false;if(i){Y=mm(mat(K.st[k].ui[i]),Y);u=R.mult(u,K.st[k].u[i]);}}return true;};
    w64 To=1;for(auto&q:K.st)To*=q.pt.size(); vector<Mx> kand; Paar u; Mx id1(d);for(int k=0;k<d;k++)id1[k]=1<<k;
    if(p==3){ Lin f1;vector<w16> bv;for(int x=1;x<=R.VM;x++)if(mv(S,x)==x&&f1.dazu(x,0))bv.push_back(x);SICHER((int)bv.size()==a);Lin f2=f1;for(int x=1;x<=R.VM;x++){w16 y=mv(S,x),z=mv(S,y);if((x^y^z)==0&&f2.dazu(x,0)){SICHER(f2.dazu(y,0));bv.push_back(x);bv.push_back(y);}}SICHER((int)bv.size()==d);Mx B(bv.begin(),bv.end()),Bi=mi(B);
      for(auto&X:invol(a))for(auto&Y:halb(b)){Mx Z(d);for(int k=0;k<a;k++)Z[k]=X[k];for(int k=0;k<2*b;k++)Z[a+k]=Y[k]<<a;Mx X2=mm(B,mm(Z,Bi));if(finde(X2,u))kand.push_back(X2);} }
    if(p!=3||To<=3000){vector<Mx> k2;function<void(int,const Mx&)> re=[&](int k,const Mx&A){if(k==d){if(mm(A,A)==id1&&mm(A,S)==mm(Si,A))k2.push_back(A);return;}for(auto&q:K.st[k].u)re(k+1,mm(A,mat(q)));};SICHER(To<50000000);re(0,id1);if(p==3){SICHER(k2.size()==kand.size());sort(k2.begin(),k2.end());vector<Mx> k3=kand;sort(k3.begin(),k3.end());SICHER(k2==k3);}else kand=k2;}
    // Bahnen auf den Kandidaten
    unordered_map<w64,int> wo;for(size_t i=0;i<kand.size();i++)wo[mk(kand[i])]=i;SICHER(wo.size()==kand.size()); vector<Paar> G,Gi;vector<Mx> A,Ai;{map<Mx,int> da;da[id1]=1;for(auto&g:K.st[0].ez){Mx x=mat(g);if(da.emplace(x,1).second){G.push_back(g);Gi.push_back(R.kehr(g));A.push_back(x);Ai.push_back(mi(x));}}}
    vector<int> vo(kand.size(),-2),dg(kand.size());w64 sum=0;
    for(size_t x0=0;x0<kand.size();x0++)if(vo[x0]==-2){vector<int> o{(int)x0};vo[x0]=-1;for(size_t q=0;q<o.size();q++)for(size_t g=0;g<G.size();g++){auto it=wo.find(mk(mm(A[g],mm(kand[o[q]],Ai[g]))));SICHER(it!=wo.end());int y=it->second;if(vo[y]==-2){vo[y]=o[q];dg[y]=g;o.push_back(y);}}
      SICHER(finde(kand[x0],u));SICHER(mat(u)==kand[x0]);Kette D;D.neu(&R);SICHER(K.ziel%o.size()==0);D.ziel=K.ziel/o.size();
      D.auffuellen([&]{Paar a=K.zufall();Mx x=mat(a);int y=wo.at(mk(mm(x,mm(kand[x0],mi(x)))));while(vo[y]!=-1){a=R.mult(Gi[dg[y]],a);y=vo[y];}return a;}); sum+=stufe(0,u.g,0,D);}
    if(R.r==1&&p==3){w64 z=0;for(int t=0;2*t<=a;t++)z+=1+(a-2*t>0);SICHER(z==sum);}
    return kopf+";"+to_string(sum)+";"+go; }
};
int main(int c,char**v){ ifstream f(c>1?v[1]:"/dev/stdin");vector<string> z;string s;while(getline(f,s))if(!s.empty())z.push_back(s);vector<string> o(z.size()); size_t fertig=0;double t0=omp_get_wtime();
  #pragma omp parallel
  {zz.seed(777+omp_get_thread_num());Auf A;
   #pragma omp for schedule(dynamic,1)
   for(size_t i=0;i<z.size();i++){double t=omp_get_wtime();o[i]=A.lauf(z[z.size()-1-i]);t=omp_get_wtime()-t;
     #pragma omp critical(mel)
     {fertig++;if(t>10)fprintf(stderr,"L %s: %.1f s\n",o[i].c_str(),t);if(fertig%2000==0)fprintf(stderr,"%zu von %zu, %.0f s\n",fertig,z.size(),omp_get_wtime()-t0);}}}
  sort(o.begin(),o.end(),[](const string&a,const string&b){return atol(a.c_str())<atol(b.c_str());});for(auto&x:o)puts(x.c_str()); }
