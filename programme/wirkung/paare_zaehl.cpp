// paare_zaehl.cpp : zu jeder Gruppe L=N:C_p (Daten aus index2_export.g) die Paare (G,L), G=P:C_p, |P|=2|N|, L normal vom Index 2 in G, bis auf Isomorphie.
// G <-> (tau,c): tau in Aut(N), tau s = s tau, tau^2=inn_c, tau(c)=c, c in C_N(s). Bahnen wie in index2_zaehl.cpp (daraus abgeleitet), aber mit zentralisierendem tau.
// Zu jedem Paar: Profil und feste Punkte von P, Ordnung des Stabilisators, Invariante I(G) und die Zahl u der Untergruppen H vom Index 2 von G
// mit derselben Invariante J(G,H)=J(G,L). Daraus strenge Schranken für die Zahl der G (paare_schranken.py).
// Aufruf: paare_zaehl DATEI [KLASSEMIN] > AUS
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
#include <array>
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
typedef array<w16,9> Bild; // Bilder der Basisfolge
struct Paar{Bild g;w16 z;};

struct Rechner{
  int m,n,p,d,r; vector<w16> M; vector<w16> iv; vector<int> an; // Schichtanfänge an[0]=0,...,an[r]=m
  vector<int> prof,fixd; Bild sig; w16 VM;
  w16 mal(w16 a,w16 b)const{return M[(size_t)a<<m|b];}
  w16 wirk(const Bild&f,w16 x)const{w16 y=0;for(;x;x&=x-1)y=mal(y,f[tief(x)]);return y;}
  Paar eins()const{Paar e;for(int i=0;i<9;i++)e.g[i]=i<m?1<<i:0;e.z=0;return e;}
  Paar mult(const Paar&a,const Paar&b)const{Paar e;e.g.fill(0);for(int i=0;i<m;i++)e.g[i]=wirk(a.g,b.g[i]);e.z=mal(wirk(a.g,b.z),a.z);return e;} // erst b, dann a: t -> t z_b -> t a(z_b) z_a
  void tafel(const Bild&f,w16*t)const{t[0]=0;for(int j=0;j<m;j++)for(int x=0;x<(1<<j);x++)t[x|1<<j]=mal(t[x],f[j]);}
  Paar kehr(const Paar&a)const{w16 t[512],u[512];tafel(a.g,t);for(int x=0;x<n;x++)u[t[x]]=x;Paar e;e.g.fill(0);for(int i=0;i<m;i++)e.g[i]=u[1<<i];e.z=u[iv[a.z]];return e;}
  int schicht(w16 x)const{if(!x)return r;int t=tief(x),i=0;while(an[i+1]<=t)i++;return i;}
  w64 teil(w16 x,int i)const{return (x>>an[i])&((1u<<(an[i+1]-an[i]))-1);}
};

// Untergruppe von Lambda: Kette über die Bilder in V, danach F2-Schichten
struct Kette{
  const Rechner*R; struct St{vector<int> wo;vector<w16> pt;vector<Paar> u,ui,ez;}; vector<St> st; struct Pi{int s,b;Paar a,ai;}; vector<Pi> pi; vector<vector<int>> ix; w128 ziel=0;
  void neu(const Rechner*r){R=r;st.assign(R->d,St());Paar e=R->eins();for(int k=0;k<R->d;k++){st[k].wo.assign(1<<R->d,-1);st[k].wo[1<<k]=0;st[k].pt={(w16)(1<<k)};st[k].u={e};st[k].ui={e};}pi.clear();ix.clear();for(int i=0;i<R->r;i++)ix.push_back(vector<int>((R->d+1)*(R->an[i+1]-R->an[i]),-1));}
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
static w64 mk(const Mx&A){w64 k=0;for(size_t i=0;i<A.size();i++)k|=(w64)A[i]<<(i*A.size());return k;}
static vector<Mx> bahn(const Mx&x,const vector<Mx>&G){vector<Mx> o{x},I;for(auto&g:G)I.push_back(mi(g));unordered_map<w64,int> s;s[mk(x)]=0;for(size_t q=0;q<o.size();q++)for(size_t g=0;g<G.size();g++){Mx y=mm(G[g],mm(o[q],I[g]));if(s.emplace(mk(y),0).second)o.push_back(y);}return o;}
static w64 glo(int n,int q){w64 o=1,Qn=1;for(int i=0;i<n;i++)Qn*=q;w64 t=1;for(int i=0;i<n;i++){o*=Qn-t;t*=q;}return o;}
// alle X in GL_a(2) mit X^2=1
static const vector<Mx>& invol(int a){static map<int,vector<Mx>> C;vector<Mx>*r;
  #pragma omp critical(inv)
  {auto&V=C[a];if(V.empty()){vector<Mx> G;Mx e;for(int i=0;i<a;i++)e.push_back(1<<i);for(int i=0;i+1<a;i++){Mx g=e;g[i]^=1<<(i+1);G.push_back(g);g=e;g[i+1]^=1<<i;G.push_back(g);}
    for(int t=0;2*t<=a;t++){Mx x=e;for(int i=0;i<t;i++)x[2*i]^=1<<(2*i+1);auto o=bahn(x,G);w64 z=glo(t,2)*glo(a-2*t,2)<<(t*t+2*t*(a-2*t));SICHER(glo(a,2)/z==o.size());V.insert(V.end(),o.begin(),o.end());}}r=&V;}
  return *r;}
// alle X in GL_b(4) (als F2-Matrizen, Basis e_i, w e_i) mit X^2=1
static const vector<Mx>& halb(int b){static map<int,vector<Mx>> C;vector<Mx>*r;
  #pragma omp critical(hal)
  {auto&V=C[b];if(V.empty()){Mx e;for(int i=0;i<2*b;i++)e.push_back(1<<i);vector<Mx> G;Mx g=e;g[0]=2;g[1]=3;G.push_back(g);for(int i=0;i+1<b;i++)for(int k=0;k<2;k++){int s=k?i+1:i,t=k?i:i+1;g=e;for(int l=0;l<2;l++)g[2*s+l]^=1<<(2*t+l);G.push_back(g);}
    for(int t=0;2*t<=b;t++){Mx x=e;for(int i=0;i<t;i++)for(int l=0;l<2;l++)x[4*i+l]^=1<<(4*i+2+l);auto o=bahn(x,G);w64 z=glo(t,4)*glo(b-2*t,4)<<(2*(t*t+2*t*(b-2*t)));SICHER(glo(b,4)/z==o.size());V.insert(V.end(),o.begin(),o.end());}}r=&V;}
  return *r;}

struct Auf{ // Zählung über einem L
  Rechner R; vector<Paar> eb[9]; vector<w16> ub[9]; bool probe=false;
  // eb[i]: Hebungen (alpha,1) einer Basis von A_i/A_{i+1}; ub[i]: Hebungen in C einer Basis von (N_i/N_{i+1})^sigma
  w64 raw(const Bild&t2,w16 c2,const Bild&t,w16 c,int i)const{ // t2=eps o t, c2=c n
    int l=R.an[i+1]-R.an[i];w64 val[9],v=0;for(int k=0;k<R.d;k++){w16 x=R.mal(t2[k],R.iv[t[k]]);SICHER(R.schicht(x)>=i&&(i||(x&R.VM)==0));val[k]=i?R.teil(x,i):0;}
    if(i)for(int k=0;k<R.d;k++){w64 s=0;for(w16 y=t[k]&R.VM;y;y&=y-1)s^=val[tief(y)];v|=s<<(k*l);} // eps(b_k)=eps(tau tau b_k)
    w16 y=R.mal(R.iv[c],c2);SICHER(R.schicht(y)>=i);return v|R.teil(y,i)<<(i?R.d*l:0);}
  void wende(const Paar&a,const Paar&ai,const Bild&t,w16 c,Bild&t2,w16&c2)const{ Bild t1;t1.fill(0);for(int k=0;k<R.m;k++)t1[k]=R.wirk(a.g,R.wirk(t,ai.g[k]));w16 zi=R.iv[a.z];t2.fill(0);for(int k=0;k<R.m;k++)t2[k]=R.mal(R.mal(zi,t1[k]),a.z);c2=R.mal(R.mal(R.wirk(a.g,c),R.wirk(t1,a.z)),a.z);}
  w64 stufe(int i,const Bild&t,w16 c,const Kette&D)const{
    int l=R.an[i+1]-R.an[i],d=R.d; const int zs=i?d*l:0;SICHER(zs+l<=64); int ne=eb[i].size(),nu=ub[i].size(),ng=ne+nu;
    // Basis der zulässigen Änderungen als Rohvektoren
    vector<w64> B;Lin LB;for(int j=0;j<ne;j++){w64 v=0;for(int k=0;k<d;k++)v|=R.teil(R.mal(R.iv[1<<k],eb[i][j].g[k]),i)<<(k*l);B.push_back(v);} for(int j=0;j<nu;j++)B.push_back(R.teil(ub[i][j],i)<<zs); for(int j=0;j<ng;j++)SICHER(LB.dazu(B[j],1ull<<j));
    auto eps=[&](w64 v,w16 u){w64 s=0;for(;u;u&=u-1)s^=v>>(tief(u)*l);return s&((1ull<<l)-1);};
    w64 tU[9];for(int k=0;k<l;k++)tU[k]=R.teil(R.wirk(t,1<<(R.an[i]+k)),i);auto ta=[&](w64 u){w64 s=0;for(;u;u&=u-1)s^=tU[tief(u)];return s;}; w16 cb=c&R.VM; w16 tv[9];for(int k=0;k<d;k++)tv[k]=t[k]&R.VM;
    // linke Seite der Bedingungen für einen Rohvektor (= Formel der Verschiebung), rechte Seite: Fehler von (t,c)
    auto link=[&](w64 v){w64 o=0;w64 nn=v>>zs;if(i){for(int k=0;k<d;k++)o|=(eps(v,1<<k)^ta(eps(v,tv[k])))<<(k*l);}return o|((i?eps(v,cb):0)^nn^ta(nn))<<zs;};
    w64 rs=0; if(i)for(int k=0;k<d;k++){w16 b=1<<k;w16 x=R.wirk(t,t[k]);w16 y=R.mal(R.mal(R.iv[c],b),c);w16 q=R.mal(R.iv[y],x);SICHER(R.schicht(q)>=i);rs|=R.teil(q,i)<<(k*l);} {w16 q=R.mal(R.iv[c],R.wirk(t,c));SICHER(R.schicht(q)>=i);rs|=R.teil(q,i)<<zs;}
    Lin GL;vector<w64> Z;for(int j=0;j<ng;j++){w64 v=link(B[j]),k=1ull<<j;if(GL.rest(v,k))Z.push_back(k);else GL.dazu(v,k);}
    w64 s0=0;{w64 v=rs;if(!GL.rest(v,s0))return 0;} auto roh=[&](w64 k){w64 v=0;for(;k;k&=k-1)v^=B[tief(k)];return v;};
    // Verschiebungen durch (eps,z) aus A_i x (C n N_i): dieselbe Abbildung link (Charakteristik 2)
    Lin TR;for(int j=0;j<ng;j++)TR.dazu(link(B[j]),1ull<<j);
    vector<w64> K;Lin QK;for(w64 k:Z){w64 v=roh(k),c0=0;TR.rest(v,c0);w64 q=0;if(!QK.rest(v,q)){QK.dazu(v,1ull<<K.size());K.push_back(v);}} // Vertreter modulo Verschiebungen
    {Lin Q2;for(size_t j=0;j<K.size();j++)SICHER(Q2.dazu(K[j],1ull<<j));QK=Q2;} int h=K.size();SICHER(h<26);
    auto zerl=[&](w64 v,w64&tr){tr=0;TR.rest(v,tr);w64 q=0;SICHER(QK.rest(v,q));return q;}; // v = Summe K[q] + link(tr)
    auto heb=[&](w64 v,Bild&t2,w16&c2){w64 k=0;SICHER(LB.rest(v,k));Paar a=R.eins();w16 nn=0;for(;k;k&=k-1){int j=tief(k);if(j<ne)a=R.mult(a,eb[i][j]);else nn=R.mal(nn,ub[i][j-ne]);}t2.fill(0);for(int q=0;q<R.m;q++)t2[q]=R.wirk(a.g,t[q]);c2=R.mal(c,nn);};
    w64 r0=roh(s0); bool letzt=i==R.r-1;
    vector<Paar> G=D.erz(),Gi;vector<vector<w64>> af; vector<Bild> hb(h+1);vector<w16> hc(h+1);heb(r0,hb[0],hc[0]);for(int j=0;j<h;j++)heb(r0^K[j],hb[j+1],hc[j+1]);
    vector<Paar> Gn;{map<vector<w64>,int> da;vector<w64> e(h+1,0);for(int j=0;j<h;j++)e[j+1]=1ull<<j;da[e]=1;for(auto&g:G){Paar gi=R.kehr(g);vector<w64> f(h+1);w64 tr;for(int j=0;j<=h;j++){Bild t2;w16 c2;wende(g,gi,hb[j],hc[j],t2,c2);f[j]=zerl(raw(t2,c2,t,c,i)^r0,tr);if(j)f[j]^=f[0];}if(da.emplace(f,1).second){af.push_back(f);Gn.push_back(g);Gi.push_back(gi);}}}
    vector<int> vo(1u<<h,-2),dg(1u<<h);w64 sum=0;w64 trg=1ull<<TR.v.size();
    for(w64 x0=0;x0<(1ull<<h);x0++)if(vo[x0]==-2){vector<w64> o{x0};vo[x0]=-1;for(size_t q=0;q<o.size();q++)for(size_t g=0;g<af.size();g++){w64 y=af[g][0];for(w64 x=o[q];x;x&=x-1)y^=af[g][1+tief(x)];if(vo[y]==-2){vo[y]=o[q];dg[y]=g;o.push_back(y);}}
      if(letzt){sum++;SICHER(D.ziel%(o.size()*(w128)trg)==0);w64 rv=r0;for(w64 x=x0;x;x&=x-1)rv^=K[tief(x)];Bild t2;w16 c2;heb(rv,t2,c2);paar(t2,c2,D.ziel/(o.size()*(w128)trg));continue;}
      w64 rv=r0;for(w64 x=x0;x;x&=x-1)rv^=K[tief(x)];Bild t2;w16 c2;heb(rv,t2,c2); Kette S;S.neu(&R);SICHER(D.ziel%(o.size()*(w128)trg)==0);S.ziel=D.ziel/(o.size()*(w128)trg);
      S.auffuellen([&]{Paar a=D.zufall();Bild t3;w16 c3;w64 tr;wende(a,R.kehr(a),t2,c2,t3,c3);w64 q=zerl(raw(t3,c3,t,c,i)^r0,tr);while(vo[q]!=-1){a=R.mult(Gi[dg[q]],a);q=vo[q];}
        wende(a,R.kehr(a),t2,c2,t3,c3);SICHER(zerl(raw(t3,c3,t,c,i)^rv,tr)==0);Paar b=R.eins();for(;tr;tr&=tr-1){int j=tief(tr);Paar e;if(j<ne)e=eb[i][j];else{e=R.eins();e.z=ub[i][j-ne];}b=R.mult(b,e);}a=R.mult(b,a);
        wende(a,R.kehr(a),t2,c2,t3,c3);SICHER(raw(t3,c3,t2,c2,i)==0);return a;});
      sum+=stufe(i+1,t2,c2,S);}
    return sum;}

  mutable string aus; mutable vector<w64> col,neu_; long id_=0; int kmin=1;
  static w64 mix(w64 x){x^=x>>32;x*=0xd6e8feb86659fd93ull;x^=x>>32;x*=0xd6e8feb86659fd93ull;x^=x>>32;return x;}
  static string dez(w128 w){string z;while(w){z=char('0'+(int)(w%10))+z;w/=10;}return z.empty()?"0":z;}
  void paar(const Bild&t,w16 c,w128 st)const{ const int n=R.n,m=R.m,g2=2*n; w16 tt[512];R.tafel(t,tt);
    auto pr=[&](int a,int b){int x=a&(n-1),y=b&(n-1),e=a>>m,f=b>>m;w16 u=f?tt[x]:x;if(e&f)u=R.mal(c,u);return (int)R.mal(u,y)|(e^f)<<m;}; // (t^e x)(t^f y)
    static thread_local vector<int> si,iv,sq;si.resize(g2);iv.resize(g2);sq.resize(g2);{w16 q[512];R.tafel(R.sig,q);for(int x=0;x<g2;x++)si[x]=q[x&(n-1)]|(x&n);}
    for(int x=0;x<n;x++)iv[x]=R.iv[x];for(int x=0;x<n;x++){int y=n|x;sq[y]=pr(y,y);iv[y]=pr(R.iv[sq[y]&(n-1)],y);} for(int x=0;x<n;x++)sq[x]=R.mal(x,x); // y^-1=(y^2)^-1 y
    // Reihe von P
    vector<int> eg;for(int k=0;k<m;k++)eg.push_back(1<<k);eg.push_back(n); vector<vector<char>> Pi;Pi.push_back(vector<char>(g2,1));vector<int> gr{g2};
    while(gr.back()>1){vector<char> e(g2,0);auto&A=Pi.back();for(int x=0;x<g2;x++)if(A[x]){e[sq[x]]=1;for(int g:eg)e[pr(iv[x],pr(iv[g],pr(x,g)))]=1;}vector<char> in(g2,0);vector<int> o{0},gg;in[0]=1;for(int x=1;x<g2;x++)if(e[x]&&!in[x]){gg.push_back(x);size_t a=o.size();(void)a;for(size_t q=0;q<o.size();q++)for(int g:gg){int y=pr(o[q],g);if(!in[y]){in[y]=1;o.push_back(y);}}}SICHER((int)o.size()<gr.back());Pi.push_back(in);gr.push_back(o.size());}
    int kl=gr.size()-1; vector<int> pf,fx;for(int i=0;i<=kl;i++){int f=0;for(int x=0;x<g2;x++)if(Pi[i][x]&&si[x]==x)f++;fx.push_back(f);} string key=to_string((long)R.p<<(m+1))+";";for(int i=0;i<kl;i++)key+=(i?",":"")+to_string(tief(gr[i]/gr[i+1]));key+=";";for(int i=0;i<kl;i++)key+=(i?",":"")+to_string(tief(fx[i]/fx[i+1]));
    if(kl<kmin){aus+=key+";"+dez(st)+";0;0;0;"+to_string(id_)+"\n";return;}
    // Homomorphismen G -> F2: lambda auf V(N) sigma-fest, tau-fest, lambda(c)=0; dazu der mit Kern L
    vector<w16> la;{int d=R.d;for(int l=1;l<(1<<d);l++){bool ok=!(bits(l&(c&R.VM))&1);for(int k=0;k<d&&ok;k++)ok=(bits(l&(t[k]&R.VM))&1)==(l>>k&1)&&(bits(l&(R.sig[k]&R.VM))&1)==(l>>k&1);if(ok)la.push_back(l);}} vector<w16> lb;{Lin q;for(w16 l:la)if(q.dazu(l,0))lb.push_back(l);} int a=lb.size()+1;SICHER((1<<a)==(int)(gr[0]/gr[1])>>(tief(gr[0]/gr[1])-tief(fx[0]/fx[1])));
    // Färbung: invariant unter allen Automorphismen von P, die <sigma> normalisieren
    col.resize(g2);neu_.resize(g2); for(int x=0;x<g2;x++){w64 s=si[x]==x;for(int i=1;i<kl;i++)s=2*s+Pi[i][x];col[x]=mix(2*s+(x==0)+77);}
    auto billig=[&]{for(int x=0;x<g2;x++){w64 s=0;int y=x;for(int e=1;e<R.p;e++){y=si[y];s+=mix(col[pr(iv[x],y)]*3+1);}neu_[x]=mix(col[x]+mix(col[sq[x]]+5)*7+s*11);}col.swap(neu_);};
    auto voll=[&]{ // c(g) <- (c(g), Multimenge der (c(h),c(gh)))
      static thread_local vector<w64> ca,cb;ca.resize(g2);for(int x=0;x<g2;x++)ca[x]=mix(col[x]+3)|1; 
      for(int g=0;g<g2;g++){w64 s=0;int x=g&(n-1),e=g>>m;for(int f=0;f<2;f++){w16 u=f?tt[x]:x;if(e&f)u=R.mal(c,u);const w16*z=&R.M[(size_t)u<<m];const w64*cc=&col[(e^f)*n],*ch=&ca[f*n];for(int y=0;y<n;y++){w64 v=cc[z[y]]*ch[y];s+=v^(v>>29);}}neu_[g]=mix(col[g]+mix(s));}
      col.swap(neu_);};
    billig();billig();voll();billig();voll();billig();
    w64 I=0;for(int x=0;x<g2;x++)I+=mix(col[x]+9);I=mix(I);
    vector<w64> sm(1<<a,0);for(int x=0;x<g2;x++){int q=(x>>m)<<(a-1);for(int j=0;j+1<a;j++)q|=(bits(lb[j]&x&R.VM)&1)<<j;sm[q]+=mix(col[x]+21);}
    int uu=0;w64 J0=0;vector<w64> Js;for(int l=1;l<(1<<a);l++){w64 s=0;for(int q=0;q<(1<<a);q++)if(!(bits(l&q)&1))s+=sm[q];Js.push_back(mix(s));}J0=Js[(1<<(a-1))-1];for(w64 x:Js){if(x==J0)uu++;I+=mix(x+31);} // l=2^{a-1}: Kern ist L
    char bf[64];snprintf(bf,sizeof bf,";%016lx;%d;%d;",(unsigned long)I,uu,a);aus+=key+";"+dez(st)+bf+to_string(id_)+"\n"; }

  string lauf(const string&zeile){ aus.clear(); istringstream s(zeile);long id,p;int m;string go;s>>id>>p>>m>>go;aktuell=id;id_=id;w128 gam=0;for(char ch:go)gam=gam*10+(ch-'0'); auto L=[&]{long x;SICHER(bool(s>>x));return (int)x;};
    vector<int> qd(m);for(int&x:qd)x=L();vector<vector<int>> kj(m,vector<int>(m));for(int j=1;j<m;j++)for(int i=0;i<j;i++)kj[j][i]=L();vector<w16> sg(m);for(auto&x:sg)x=L();int ne=L();vector<vector<w16>> ga(ne,vector<w16>(m));vector<int> ex(ne);for(int e=0;e<ne;e++){ex[e]=L();for(auto&x:ga[e])x=L();}
    int n=1<<m; vector<w16> T((size_t)n*n,0);auto tm=[&](w16 a,w16 b)->w16&{return T[(size_t)a<<m|b];};
    // N_k=<g_k..g_{m-1}> durch zyklische Erweiterungen: (g^e y)(g^f y')=g^{e+f} y^{g^f} y'
    for(int k=m-1;k>=0;k--){int st=1<<(k+1);vector<w16> ph(n,0);for(int y=0;y<n;y+=st){w16 r=0;for(int x=y;x;x&=x-1)r=tm(r,kj[tief(x)][k]);ph[y]=r;} // y^{g_k}
      for(int y=0;y<n;y+=st)for(int z=0;z<n;z+=st){w16 a=tm(y,z),b=tm(ph[y],z);tm(y|1<<k,z)=a|1<<k;tm(y,z|1<<k)=b|1<<k;tm(y|1<<k,z|1<<k)=tm(qd[k],b);}}
    for(int x=0;x<n;x++)for(int k=0;k<m;k++){w16 q=tm(x,1<<k);for(int y=0;y<n;y++)SICHER(tm(tm(y,x),1<<k)==tm(y,q));} // Assoziativität
    vector<w16> iv(n);for(int x=0;x<n;x++)for(int y=0;y<n;y++)if(!tm(x,y))iv[x]=y;
    auto huelle=[&](vector<w16> e){vector<char> in(n,0);vector<w16> o{0};in[0]=1;for(size_t q=0;q<o.size();q++)for(w16 g:e){w16 y=tm(o[q],g);if(!in[y]){in[y]=1;o.push_back(y);}}return in;};
    // Reihe N_{i+1}=N_i^2[N_i,N], daran angepasste Basisfolge
    vector<vector<char>> Ni;Ni.push_back(vector<char>(n,1));while(count(Ni.back().begin(),Ni.back().end(),1)>1){vector<char> e(n,0);auto&A=Ni.back();for(int x=0;x<n;x++)if(A[x]){e[tm(x,x)]=1;for(int k=0;k<m;k++)e[tm(tm(iv[x],iv[1<<k]),tm(x,1<<k))]=1;}vector<w16> g;for(int x=1;x<n;x++)if(e[x])g.push_back(x);auto H=huelle(g);SICHER(H!=A);Ni.push_back(H);}
    R=Rechner();R.m=m;R.n=n;R.p=p;R.r=Ni.size()-1;vector<w16> bs;R.an={0};
    for(int i=0;i<R.r;i++){vector<w16> un;for(int x=1;x<n;x++)if(Ni[i+1][x])un.push_back(x);auto H=huelle(un);for(int x=1;x<n;x++)if(Ni[i][x]&&!H[x]){bs.push_back(x);un.push_back(x);H=huelle(un);}R.an.push_back(bs.size());R.prof.push_back(R.an[i+1]-R.an[i]);} SICHER((int)bs.size()==m);
    vector<w16> al(n),nw(n);for(int x=0;x<n;x++){w16 y=0;for(int z=x;z;z&=z-1)y=tm(y,bs[tief(z)]);al[x]=y;}{vector<char> da(n,0);for(int x=0;x<n;x++){SICHER(!da[al[x]]);da[al[x]]=1;nw[al[x]]=x;}}
    R.M.resize((size_t)n*n);R.iv.resize(n);for(int x=0;x<n;x++){R.iv[x]=nw[iv[al[x]]];for(int y=0;y<n;y++)R.M[(size_t)x<<m|y]=nw[tm(al[x],al[y])];} R.d=R.prof[0];R.VM=(1<<R.d)-1; int d=R.d;
    auto um=[&](const vector<w16>&im){vector<w16> f(n);for(int x=0;x<n;x++){w16 y=0;for(int z=x;z;z&=z-1)y=tm(y,im[tief(z)]);f[x]=y;}Bild b;b.fill(0);for(int k=0;k<m;k++)b[k]=nw[f[bs[k]]];w16 t[512];R.tafel(b,t);vector<char> da(n,0);for(int x=0;x<n;x++){SICHER(t[x]==nw[f[al[x]]]&&!da[t[x]]);da[t[x]]=1;for(int k=0;k<m;k++)SICHER(t[R.mal(x,1<<k)]==R.mal(t[x],t[1<<k]));}return b;};
    R.sig=um(sg);vector<Bild> sp{R.eins().g};for(int e=1;e<=p;e++){Bild b;b.fill(0);for(int k=0;k<m;k++)b[k]=R.wirk(R.sig,sp.back()[k]);sp.push_back(b);}SICHER(sp[p]==sp[0]);
    vector<w16> C;for(int x=0;x<n;x++)if(R.wirk(R.sig,x)==x)C.push_back(x);
    for(int i=0;i<R.r;i++){int f=0;for(w16 x:C)if(R.schicht(x)>=i)f++;int g=0;for(w16 x:C)if(R.schicht(x)>=i+1)g++;R.fixd.push_back(tief(f/g));}
    // Lambda
    Kette K;K.neu(&R);K.ziel=gam*C.size();vector<Paar> E;for(int e=0;e<ne;e++){Paar a;a.g=um(ga[e]);a.z=0;for(int k=0;k<m;k++)SICHER(R.wirk(a.g,R.sig[k])==R.wirk(sp[ex[e]],a.g[k]));E.push_back(a);} for(w16 x:C)if(x){Paar a=R.eins();a.z=x;E.push_back(a);}
    for(auto&a:E)K.nimm(a);{Paar x=E[0],y=E[E.size()-1];int i=0;K.auffuellen([&]{if(i++%2){x=R.mult(x,E[zz()%E.size()]);x=R.mult(x,y);return x;}y=R.mult(E[zz()%E.size()],y);y=R.mult(y,x);return y;});}
    for(int i=0;i<R.r;i++){eb[i].clear();ub[i].clear();Lin a,b;int l=R.an[i+1]-R.an[i];if(i)for(auto&q:K.pi)if(q.s==i){w64 v=Kette::vek(R,q.a,i)&((1ull<<(d*l))-1);if(v&&a.dazu(v,0)){Paar e=q.a;e.z=0;eb[i].push_back(e);}}for(w16 x:C)if(R.schicht(x)==i&&b.dazu(R.teil(x,i),0))ub[i].push_back(x);int z=0;for(auto&q:K.pi)if(q.s==i)z++;SICHER((int)(eb[i].size()+ub[i].size())==z&&(int)ub[i].size()==R.fixd[i]);}
    string kopf=to_string(id)+";"+to_string((p<<m)*2)+";";for(int i=0;i<R.r;i++)kopf+=(i?",":"")+to_string(R.prof[i]);kopf+=";";for(int i=0;i<R.r;i++)kopf+=(i?",":"")+to_string(R.fixd[i]);
    int a=R.fixd[0],b=(d-a)/2; if(R.r==1&&m>7){aus.clear();return "";}
    // Kandidaten: X auf V mit X^2=1, X sigma X = sigma^-1, X in T=Bild von Gamma
    auto mat=[&](const Paar&x){Mx A(d);for(int k=0;k<d;k++)A[k]=x.g[k]&R.VM;return A;}; Mx S(d);for(int k=0;k<d;k++)S[k]=R.sig[k]&R.VM;
    auto finde=[&](const Mx&X,Paar&u){Mx Y=X;u=R.eins();for(int k=0;k<d;k++){int i=K.st[k].wo[Y[k]];if(i<0)return false;if(i){Y=mm(mat(K.st[k].ui[i]),Y);u=R.mult(u,K.st[k].u[i]);}}return true;};
    w64 To=1;for(auto&q:K.st)To*=q.pt.size(); vector<Mx> kand; Paar u; Mx id1(d);for(int k=0;k<d;k++)id1[k]=1<<k;
    if(p==3){ Lin f1;vector<w16> bv;for(int x=1;x<=R.VM;x++)if(mv(S,x)==x&&f1.dazu(x,0))bv.push_back(x);SICHER((int)bv.size()==a);Lin f2=f1;for(int x=1;x<=R.VM;x++){w16 y=mv(S,x),z=mv(S,y);if((x^y^z)==0&&f2.dazu(x,0)){SICHER(f2.dazu(y,0));bv.push_back(x);bv.push_back(y);}}SICHER((int)bv.size()==d);Mx B(bv.begin(),bv.end()),Bi=mi(B);
      for(auto&X:invol(a))for(auto&Y:halb(b)){Mx Z(d);for(int k=0;k<a;k++)Z[k]=X[k];for(int k=0;k<2*b;k++)Z[a+k]=Y[k]<<a;Mx X2=mm(B,mm(Z,Bi));if(finde(X2,u))kand.push_back(X2);} }
    if(p!=3||To<=3000){vector<Mx> k2;function<void(int,const Mx&)> re=[&](int k,const Mx&A){if(k==d){if(mm(A,A)==id1&&mm(A,S)==mm(S,A))k2.push_back(A);return;}for(auto&q:K.st[k].u)re(k+1,mm(A,mat(q)));};SICHER(To<50000000);re(0,id1);if(p==3){SICHER(k2.size()==kand.size());sort(k2.begin(),k2.end());vector<Mx> k3=kand;sort(k3.begin(),k3.end());SICHER(k2==k3);}else kand=k2;}
    // Bahnen auf den Kandidaten
    unordered_map<w64,int> wo;for(size_t i=0;i<kand.size();i++)wo[mk(kand[i])]=i;SICHER(wo.size()==kand.size()); vector<Paar> G,Gi;vector<Mx> A,Ai;{map<Mx,int> da;da[id1]=1;for(auto&g:K.st[0].ez){Mx x=mat(g);if(da.emplace(x,1).second){G.push_back(g);Gi.push_back(R.kehr(g));A.push_back(x);Ai.push_back(mi(x));}}}
    vector<int> vo(kand.size(),-2),dg(kand.size());w64 sum=0;
    for(size_t x0=0;x0<kand.size();x0++)if(vo[x0]==-2){vector<int> o{(int)x0};vo[x0]=-1;for(size_t q=0;q<o.size();q++)for(size_t g=0;g<G.size();g++){auto it=wo.find(mk(mm(A[g],mm(kand[o[q]],Ai[g]))));SICHER(it!=wo.end());int y=it->second;if(vo[y]==-2){vo[y]=o[q];dg[y]=g;o.push_back(y);}}
      SICHER(finde(kand[x0],u));SICHER(mat(u)==kand[x0]);Kette D;D.neu(&R);SICHER(K.ziel%o.size()==0);D.ziel=K.ziel/o.size();
      D.auffuellen([&]{Paar a=K.zufall();Mx x=mat(a);int y=wo.at(mk(mm(x,mm(kand[x0],mi(x)))));while(vo[y]!=-1){a=R.mult(Gi[dg[y]],a);y=vo[y];}return a;}); sum+=stufe(0,u.g,0,D);}
    return aus; }
};
int main(int c,char**v){ ifstream f(v[1]);vector<string> z;string s;while(getline(f,s))if(!s.empty())z.push_back(s); size_t fertig=0;double t0=omp_get_wtime();int km=c>2?atoi(v[2]):1;
  #pragma omp parallel
  {zz.seed(777+omp_get_thread_num());Auf A;A.kmin=km;
   #pragma omp for schedule(dynamic,1)
   for(size_t i=0;i<z.size();i++){string o=A.lauf(z[z.size()-1-i]);
     #pragma omp critical(mel)
     {fertig++;fputs(o.c_str(),stdout);if(fertig%1000==0)fprintf(stderr,"%zu von %zu, %.0f s\n",fertig,z.size(),omp_get_wtime()-t0);}}} }
