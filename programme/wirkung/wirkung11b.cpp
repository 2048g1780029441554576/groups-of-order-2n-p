// wirkung11b.cpp (aus wirkung11.cpp; Rechnung unverändert, dazu Kopf, Elternkennungen und Schlussbilanz nach berichte/gegenlesen_wegA11.md, Abschnitt 6)
// Zählt die Gruppen G der Ordnung 2^n*p mit nicht normaler p-Sylowgruppe und G/O_2(G) = H_j = C_p:C_{2^j} (treu).
// Aufruf: wirkung11b P J N SCHWELLE D K T PROBE KENNDATEI   (alle Angaben Pflicht; nur über lauf11b.sh benutzen)      wirkung11b --kennung
// Mit |N|=2^{N-J} und Klasse 2 wird NICHT gezählt (klasse2_h0.py, klasse2_hj.py). D = dim N/Phi(N).
// Jedes Kind eines elementarabelschen Elternteils (Klasse 2, |N|<2^{N-J}) ist ein Kandidat mit fortlaufender Nummer 0,1,2,... Teil K verfolgt die Nummern = K mod T.
// Kennung eines Kandidaten: erste 16 Byte von SHA-256 über (d, sigma, tau, c, Schichtdimension s, feste Punkte, U^perp in normierter Basis, Faservertreter (delta,m)).
// Ausgabe: '# KOPF' (Parameter), Zeilen Ordnung;H<2^j>;Profil;feste Punkte;Anzahl, '# n=' Summen, '# KIND' fertig verfolgte Kandidaten je Profil,
//   '# FOLGE' Zahl und SHA-256 der Kennungen aller Kandidaten in Reihenfolge, '# SOLL r' dasselbe je Rest r mod T, '# IST K' dasselbe für die wirklich zu Ende verfolgten,
//   '# GEBAUT', '# ENDE zeilen= summe='. KENNDATEI erhält die Kennungen der zu Ende verfolgten Kandidaten (je 16 Byte). Doppelte Kennungen führen zum Abbruch.
// Mit -DMITKL2 übersetzt: zählt auch Klasse 2 mit |N|=2^{N-J} durch Aufzählung (nur für Vergleiche; große Profile dauern zu lange).
// Mit -DEXPORT übersetzt: schreibt statt der Zahlen alle Gruppen (N,sigma), |N|=2^{N}, j=0, mit Erzeugern von A in der Eingabeform von index2_zaehl11 (Zeile: Nummer p m |A|; Quadrate; Konjugierte; sigma; Erzeuger).
// Schichtweise Erweiterung: Kinder von G = Bahnen von A(G) auf Tripeln (U,delta,m), U H-stabil in Mult(N), U+Nuc=Mult.
#include <bits/stdc++.h>
#include <omp.h>
#include <immintrin.h>
using namespace std;
typedef uint64_t u64; typedef uint32_t u32; typedef uint16_t u16; typedef uint8_t u8; typedef unsigned __int128 u128;
static int P,J,Q,Rr,MT;
static const int MM=12;
#define CHECK(c) do{ if(!(c)){ fprintf(stderr,"FEHLER Zeile %d: %s\n",__LINE__,#c); fflush(stderr); _Exit(7);} }while(0)
static inline int par(u64 x){return __builtin_parityll(x);}
static inline int ctz(u64 x){return __builtin_ctzll(x);}
static thread_local mt19937_64 rng(12345);
struct Zufall{mt19937_64 alt;Zufall():alt(rng){} ~Zufall(){rng=alt;}}; // stellt den Zufallszustand beim Verlassen wieder her
static int DWAHL=0; static u64 TK=0,TT=1,PROBE=0; static bool TEIL2(const vector<int>&lay){return lay.size()==1;}
// SHA-256 (FIPS 180-4)
struct Sha{ u32 h[8]={0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19}; u8 p[64]; u64 n=0;
  static u32 dr(u32 x,int k){return x>>k|x<<(32-k);}
  void block(const u8*b){ static const u32 K[64]={0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
    u32 w[64],a[8];for(int i=0;i<16;i++)w[i]=(u32)b[4*i]<<24|b[4*i+1]<<16|b[4*i+2]<<8|b[4*i+3];for(int i=16;i<64;i++)w[i]=w[i-16]+(dr(w[i-15],7)^dr(w[i-15],18)^w[i-15]>>3)+w[i-7]+(dr(w[i-2],17)^dr(w[i-2],19)^w[i-2]>>10);
    memcpy(a,h,32);for(int i=0;i<64;i++){u32 t=a[7]+(dr(a[4],6)^dr(a[4],11)^dr(a[4],25))+((a[4]&a[5])^(~a[4]&a[6]))+K[i]+w[i],v=(dr(a[0],2)^dr(a[0],13)^dr(a[0],22))+((a[0]&a[1])^(a[0]&a[2])^(a[1]&a[2]));for(int k=7;k>0;k--)a[k]=a[k-1];a[4]+=t;a[0]=t+v;}
    for(int i=0;i<8;i++)h[i]+=a[i];}
  void dazu(const void*q,size_t l){const u8*b=(const u8*)q;while(l--){p[n++&63]=*b++;if(!(n&63))block(p);}}
  array<u8,32> ende()const{Sha c=*this;u64 bits=n*8;u8 x=0x80;c.dazu(&x,1);x=0;while((c.n&63)!=56)c.dazu(&x,1);for(int i=7;i>=0;i--){x=bits>>(8*i);c.dazu(&x,1);}array<u8,32> o;for(int i=0;i<32;i++)o[i]=c.h[i/4]>>(24-8*(i%4));return o;}
  string hex()const{string t;char z[3];for(u8 x:ende()){snprintf(z,3,"%02x",x);t+=z;}return t;} };
static int pw_(int b,int e,int m){long r=1%m;long x=b%m;while(e){if(e&1)r=r*x%m;x=x*x%m;e>>=1;}return r;}
static int invp(int a){return pw_(a,P-2,P);}

// ---------- kleine lineare Algebra über F2 ----------
template<class W> struct Ech{ // Zeilenstufenform mit Verfolgung (V: Kombination)
  struct R{W v;u128 t;int p;}; vector<R> r;
  static int low(W x){ if constexpr(sizeof(W)==16){u64 l=(u64)x; return l?ctz(l):64+ctz((u64)(x>>64));} else return ctz((u64)x);}
  void red(W&v,u128&t)const{for(auto&a:r)if((v>>a.p)&1){v^=a.v;t^=a.t;}}
  bool add(W v,u128 t=0){red(v,t);if(!v)return false;int p=low(v);for(auto&a:r)if((a.v>>p)&1){a.v^=v;a.t^=t;}r.push_back({v,t,p});return true;}
  bool in(W v)const{u128 t=0;red(v,t);return !v;}
};
// Kern: Vektoren b (Kombinationen) mit Bild 0
static vector<u128> kern(const vector<pair<u128,u128>>&g){ // (Bild, Urbild)
  Ech<u128> e; vector<u128> k; for(auto&x:g){u128 v=x.first,t=x.second;e.red(v,t);if(!v)k.push_back(t);else e.add(v,t);} return k;}

// Kreisteilung: primitive Idempotente von F2[x]/(x^p-1) (ohne den trivialen) = Atome der von den 2-Zykelsummen erzeugten Booleschen Algebra
static u128 zmul(u128 a,u128 b){u128 r=0;for(int i=0;i<P;i++)if(a>>i&1)for(int k=0;k<P;k++)if(b>>k&1)r^=(u128)1<<((i+k)%P);return r;}
static u128 zpot(u128 a,int w){u128 r=0;for(int i=0;i<P;i++)if(a>>i&1)r|=(u128)1<<(i*w%P);return r;}
static vector<u128> primid(){ vector<u128> at{1};vector<char> s(P,0);for(int x=0;x<P;x++)if(!s[x]){u128 S=0;int y=x;while(!s[y]){s[y]=1;S|=(u128)1<<y;y=2*y%P;}vector<u128> n;for(u128 e:at){u128 a=zmul(e,S);if(a)n.push_back(a);if(a!=e)n.push_back(a^e);}at=n;}
  vector<u128> r;for(u128 e:at){int g=0;for(int i=0;i<P;i++)g^=(int)(e>>i&1);if(!g)r.push_back(e);} int f=1,y=2%P;while(y!=1){y=2*y%P;f++;}CHECK((int)r.size()==(P-1)/f);return r;}
static vector<u128> IDEM; static void idembau(){set<u128> un;for(u128 S:primid()){set<u128> o;for(int e=0;e<Q;e++)o.insert(zpot(S,pw_(Rr,e,P)));u128 U=0;for(u128 x:o)U^=x;un.insert(U);}IDEM.assign(un.begin(),un.end());}
static const vector<u128>&idemp(){return IDEM;}

// ---------- Gruppe N mit sigma,tau,c ----------
struct Grp{ int m=0,d=0; vector<int> lay,fix; int lo[MM]; u16 pw[MM]; u16 cj[MM][MM]; int da[MM],db[MM]; u16 sg[MM],ta[MM]; u16 c=0; };
struct El{u16 x;u64 t;};
struct Au{u16 im[MM];u16 z;u8 i;};
struct SH{El e[MM];u64 M[64];};

struct Cov{
  const Grp*g; int m,d,mu; vector<array<u16,MM>> X; vector<array<u64,MM>> L; vector<int> fa,fb; u64 relT[MM][MM]; vector<u64> nuc;
  vector<SH> sp; SH tau; El c; vector<u64> Delta; u64 kappa; u16 sv[128][MM]; u16 tv[8][MM]; // Potenzen von sigma, tau auf V
  // angepasste Basis des Dualraums
  int k1,k10,nb; vector<u64> beta; Ech<u64> be; struct Comp{int st,g,nk,nk0;}; vector<Comp> comp; vector<u64> tauB; vector<vector<u64>> Zop;
  El mul(El a,El b)const{u16 y=b.x;while(y){int k=ctz(y);y&=y-1;a.t^=L[a.x][k];a.x=X[a.x][k];}a.t^=b.t;return a;}
  u16 mx(u16 a,u16 y)const{while(y){int k=ctz(y);y&=y-1;a=X[a][k];}return a;}
  El inv(El a)const{El y{0,a.t};u16 x=a.x;u64 t=0;while(x){int k=ctz(x);t^=L[x][k];x=X[x][k];y.x|=1<<k;}y.t^=t;return y;}
  u16 ix(u16 x)const{u16 y=0;while(x){int k=ctz(x);x=X[x][k];y|=1<<k;}return y;}
  static u64 lin(const u64*M,u64 t){u64 r=0;while(t){r^=M[ctz(t)];t&=t-1;}return r;}
  static u64 pull(const u64*M,int mu,u64 y){u64 r=0;for(int f=0;f<mu;f++)r|=(u64)par(y&M[f])<<f;return r;}
  El ap(const SH&h,El a)const{El r{0,lin(h.M,a.t)};u16 y=a.x;while(y){int k=ctz(y);y&=y-1;r=mul(r,h.e[k]);}return r;}
  SH comp_(const SH&a,const SH&b)const{SH r;for(int k=0;k<m;k++)r.e[k]=ap(a,b.e[k]);for(int f=0;f<mu;f++)r.M[f]=lin(a.M,b.M[f]);return r;}
  El relL(const SH&h,int a,int b)const{ if(a==b)return mul(h.e[a],h.e[a]); return mul(inv(h.e[b]),mul(h.e[a],h.e[b])); }
  u16 rhs(int a,int b)const{return a==b?g->pw[a]:g->cj[a][b];}
  El evw(const SH&h,u16 w)const{El r{0,0};while(w){int k=ctz(w);w&=w-1;r=mul(r,h.e[k]);}return r;}
  SH lift(const u16*im)const{ SH h; for(int k=0;k<d;k++)h.e[k]={im[k],0};
    for(int k=d;k<m;k++){int a=g->da[k],b=g->db[k];u16 w=rhs(a,b);h.e[k]=mul(inv(evw(h,w^(1<<k))),relL(h,a,b));CHECK(h.e[k].x==im[k]);}
    matM(h);return h;}
  void matM(SH&h)const{for(int f=0;f<mu;f++){El q=mul(inv(evw(h,rhs(fa[f],fb[f]))),relL(h,fa[f],fb[f]));CHECK(q.x==0);h.M[f]=q.t;}}
  // Hebung von gamma mit gamma*sigma=sigma^i*gamma auf N* so abändern, dass die Gleichung in N* gilt
  void korr(SH&h,int i)const{ int D=(1<<d)-1; u64 Dv[MM],D1[MM]; const SH&X_=sp[i%P];
    for(int k=0;k<d;k++){El q=mul(inv(ap(X_,h.e[k])),ap(h,sp[1].e[k]));CHECK(q.x==0);Dv[k]=q.t;}
    u16 gi[MM];u16 gv[MM];for(int k=0;k<d;k++)gv[k]=h.e[k].x&D; invV(gv,gi);
    for(int k=0;k<d;k++){u64 r=0;for(u16 y=gi[k];y;y&=y-1)r^=Dv[ctz(y)];D1[k]=lin(sp[(P-i%P)%P].M,r);} // g=X^{-1}D'
    u64 ep[MM];for(int k=0;k<d;k++){u64 r=0;for(int l=1;l<=P-2;l+=2){int ex=(int)((long)i*l%P);u64 s=0;for(u16 y=sv[ex][k];y;y&=y-1)s^=D1[ctz(y)];r^=lin(sp[(P-ex)%P].M,s);}ep[k]=r;}
    for(int k=0;k<d;k++){u64 r=0;for(u16 y=gv[k];y;y&=y-1)r^=ep[ctz(y)];h.e[k].t^=r;}
  }
  void invV(const u16*a,u16*r)const{Ech<u64> e;for(int k=0;k<d;k++)CHECK(e.add(a[k],(u128)1<<k));for(auto&q:e.r)r[q.p]=(u16)q.t;}
  El zentr(u16 x)const{El a{x,0};El ai=inv(a);u64 e=0;for(int k=0;k<P;k++){El q=mul(ai,ap(sp[k],a));CHECK(q.x==0);e^=q.t;}a.t^=e;return a;}
  u64 koord(u64 y)const{u128 t=0;be.red(y,t);CHECK(y==0);return (u64)t;}

  // nur N-Teil und Überlagerung; liefert Dimension des Nukleus
  int bau(const Grp&G){ g=&G;m=G.m;d=G.d; int tb[MM][MM],T=0; memset(tb,-1,sizeof tb);
    vector<pair<int,int>> rel; for(int a=0;a<m;a++)for(int b=0;b<=a;b++){bool df=false;for(int k=d;k<m;k++)if(G.da[k]==a&&G.db[k]==b)df=true;if(!df){tb[a][b]=T++;rel.push_back({a,b});}}
    CHECK(T<=64); auto bit=[&](int a,int b)->u64{return tb[a][b]<0?0:1ull<<tb[a][b];};
    X.assign(1<<m,{});L.assign(1<<m,{});
    for(int k=m-1;k>=0;k--)for(int x=0;x<(1<<m);x++){ if(!(x>>k)){X[x][k]=x|(1<<k);L[x][k]=0;continue;}
      int j=31-__builtin_clz(x);int x1=x^(1<<j); if(j==k){X[x][k]=x1|G.pw[k];L[x][k]=bit(k,k);} // x1 hat nur Bits < k
      else{El r{X[x1][k],L[x1][k]};El w{G.cj[j][k],bit(j,k)};r=mul(r,w);X[x][k]=r.x;L[x][k]=r.t;} }
    Ech<u64> e; auto diff=[&](El a,El b){CHECK(a.x==b.x);e.add(a.t^b.t);};
    auto E=[&](int k){return El{(u16)(1<<k),0};};
    for(int i=0;i<m;i++){diff(mul(mul(E(i),E(i)),E(i)),mul(E(i),mul(E(i),E(i))));
      for(int j=i+1;j<m;j++){diff(mul(mul(E(j),E(j)),E(i)),mul(E(j),mul(E(j),E(i))));diff(mul(E(j),mul(E(i),E(i))),mul(mul(E(j),E(i)),E(i)));
        for(int k=j+1;k<m;k++)diff(mul(mul(E(k),E(j)),E(i)),mul(E(k),mul(E(j),E(i))));}}
    vector<u64> mp(T,0);vector<char> pv(T,0);for(auto&q:e.r)pv[q.p]=1; mu=0;fa.clear();fb.clear();vector<int> ni(T,-1);
    for(int t=0;t<T;t++)if(!pv[t]){ni[t]=mu++;fa.push_back(rel[t].first);fb.push_back(rel[t].second);mp[t]=1ull<<ni[t];}
    for(auto&q:e.r){u64 r=0;for(u64 y=q.v^(1ull<<q.p);y;y&=y-1){CHECK(!pv[ctz(y)]);r|=1ull<<ni[ctz(y)];}mp[q.p]=r;}
    auto red=[&](u64 t){u64 r=0;while(t){r^=mp[ctz(t)];t&=t-1;}return r;};
    for(auto&a:L)for(int k=0;k<m;k++)a[k]=red(a[k]);
    for(int a=0;a<m;a++)for(int b=0;b<=a;b++)relT[a][b]=red(bit(a,b));
    // Nukleus: Quadrate und Kommutatoren der letzten Schicht
    Ech<u64> nu;int l0=m-G.lay.back(); for(int k=l0;k<m;k++){El q=mul(E(k),E(k));if(q.x==0)nu.add(q.t);else CHECK(G.lay.size()>1||q.x==0);
      for(int i=0;i<d;i++)if(i!=k){El c1=mul(mul(inv(E(k)),inv(E(i))),mul(E(k),E(i)));CHECK(c1.x==0);nu.add(c1.t);}}
    nuc.clear();for(auto&q:nu.r)nuc.push_back(q.v); return nuc.size(); }

  // Operatoren und angepasste Dualbasis
  void oper(){ const Grp&G=*g; int D=(1<<d)-1; SH s0=lift(G.sg); SH a=s0; for(int k=1;k<P+1;k++)a=comp_(a,s0); // sigma^{p+1}
    sp.assign(P,SH()); SH id;for(int k=0;k<m;k++)id.e[k]={(u16)(1<<k),0};for(int f=0;f<mu;f++)id.M[f]=1ull<<f; sp[0]=id; for(int k=1;k<P;k++)sp[k]=k==1?a:comp_(sp[k-1],a);
    SH t1=comp_(sp[P-1],a);for(int k=0;k<m;k++)CHECK(t1.e[k].x==id.e[k].x&&t1.e[k].t==0);
    for(int e=0;e<P;e++)for(int k=0;k<d;k++)sv[e][k]=sp[e].e[k].x&D;
    for(int k=0;k<d;k++)tv[0][k]=1<<k;
    if(J){ tau=lift(G.ta);korr(tau,Rr); for(int e=1;e<Q;e++)for(int k=0;k<d;k++){u16 r=0;for(u16 y=tv[e-1][k];y;y&=y-1)r^=tau.e[ctz(y)].x&D;tv[e][k]=r;}
      c=zentr(G.c); SH q=tau;for(int e=1;e<Q;e++)q=comp_(tau,q); Delta.assign(d,0); El ci=inv(c);
      for(int k=0;k<d;k++){El y{(u16)(1<<k),0};El w=mul(mul(ci,y),c);El r=mul(inv(w),q.e[k]);CHECK(r.x==0);Delta[k]=r.t;}
      El r=mul(ci,ap(tau,c));CHECK(r.x==0);kappa=r.t; }
    // Kreisteilungsklassen -> primitive Idempotente mit Nebenklassen von <r>
    const vector<u128>&idem=idemp();
    Ech<u64> np; vector<u64> nperp; {vector<pair<u128,u128>> g2;for(int f=0;f<mu;f++){u64 im=0;for(size_t k=0;k<nuc.size();k++)im|=(nuc[k]>>f&1)<<k;g2.push_back({im,(u128)1<<f});}for(u128 x:kern(g2))nperp.push_back((u64)x);}
    auto pk=[&](const u64*M,u64 y){return pull(M,mu,y);};
    auto fixT=[&](const vector<u64>&B){ if(!J)return B; vector<pair<u128,u128>> g2;for(size_t i=0;i<B.size();i++)g2.push_back({B[i]^pk(tau.M,B[i]),(u128)1<<i});vector<u64> r;for(u128 x:kern(g2)){u64 v=0;for(size_t i=0;i<B.size();i++)if(x>>i&1)v^=B[i];r.push_back(v);}return r;};
    auto proj=[&](u128 S,u64 y){u64 r=0;for(int k=0;k<P;k++)if(S>>k&1)r^=pk(sp[k].M,y);return r;};
    auto image=[&](u128 S,const vector<u64>&B){Ech<u64> e;for(u64 y:B)e.add(proj(S,y));vector<u64> r;for(auto&q:e.r)r.push_back(q.v);return r;};
    vector<u64> all;for(int f=0;f<mu;f++)all.push_back(1ull<<f);
    beta.clear();comp.clear(); u128 eins=((u128)1<<P)-1;
    // sigma-feste Funktionale, Fahne unter tau, Nuc^perp am Ende
    { Ech<u64> cur; vector<u64> rev; for(int st=0;st<2;st++){ vector<u64> Z=image(eins,st?all:nperp);
        while(1){ vector<pair<u128,u128>> g2; for(size_t i=0;i<Z.size();i++){u64 v=J?(Z[i]^pk(tau.M,Z[i])):0;u128 t=0;cur.red(v,t);g2.push_back({v,(u128)1<<i});}
          bool neu=false;for(u128 x:kern(g2)){u64 v=0;for(size_t i=0;i<Z.size();i++)if(x>>i&1)v^=Z[i];if(cur.add(v)){rev.push_back(v);neu=true;}} if(!neu)break; }
        CHECK(st==0||true); if(st==0)k10=rev.size(); else {k1=rev.size();k10=k1-k10;} }
      reverse(rev.begin(),rev.end());beta=rev; }
    auto za=[&](int a,u64 y){u64 r=0;for(int e=0;e<Q;e++)r^=pk(sp[a*pw_(Rr,e,P)%P].M,y);return r;};
    for(u128 S:idem){ Ech<u64> cur; vector<vector<u64>> bl;int n0=0; for(int st=0;st<2;st++){ vector<u64> Z=fixT(image(S,st?all:nperp));
        for(u64 v0:Z){ if(cur.in(v0))continue; vector<u64> b{v0};cur.add(v0); for(size_t q=0;q<b.size();q++)for(int a=1;a<P;a++){u64 w=za(a,b[q]);if(cur.add(w))b.push_back(w);} bl.push_back(b);} if(st==0)n0=bl.size(); }
      if(bl.empty())continue; int G_=bl[0].size();for(auto&b:bl)CHECK((int)b.size()==G_); comp.push_back({(int)beta.size(),G_,(int)bl.size(),(int)bl.size()-n0}); for(int i=(int)bl.size()-1;i>=0;i--)for(u64 v:bl[i])beta.push_back(v); }
    nb=beta.size();be=Ech<u64>();for(int i=0;i<nb;i++)CHECK(be.add(beta[i],(u128)1<<i));
    tauB.clear();for(int i=0;i<k1;i++)tauB.push_back(J?koord(pk(tau.M,beta[i])):1ull<<i);
    Zop.assign(P,{});for(int a=1;a<P;a++)for(int i=0;i<nb;i++)Zop[a].push_back(i<k1?0:koord(za(a,beta[i])));
  }
};

// ---------- Automorphismengruppe A(G) mit Siebkette ----------
struct Aug{
  const Cov*C;int d,m; struct Lv{vector<int> ix;vector<u16> pt;vector<Au> u,ui,gen;}; vector<Lv> L; struct Pv{Au a,ai;};
  vector<vector<int>> pi; vector<Pv> pv; vector<int> lo,len; u128 soll=0;
  Au eins()const{Au a{};for(int k=0;k<m;k++)a.im[k]=1<<k;a.z=0;a.i=1;return a;}
  u16 ev(const Au&a,u16 x)const{u16 r=0;while(x){int k=ctz(x);x&=x-1;r=C->mx(r,a.im[k]);}return r;}
  Au mul(const Au&a,const Au&b)const{Au r{};for(int k=0;k<m;k++)r.im[k]=ev(a,b.im[k]);r.z=C->mx(a.z,ev(a,b.z));r.i=(int)a.i*b.i%P;return r;}
  Au inv(const Au&a)const{static thread_local vector<u16> f,fi;f.resize(1<<m);fi.resize(1<<m);f[0]=0;fi[0]=0;for(int x=1;x<(1<<m);x++){int j=31-__builtin_clz(x);f[x]=C->mx(f[x^(1<<j)],a.im[j]);fi[f[x]]=x;}
    Au r{};for(int k=0;k<m;k++)r.im[k]=fi[1<<k];r.z=fi[C->ix(a.z)];r.i=invp(a.i);return r;}
  void init(const Cov*c){C=c;d=c->d;m=c->m;L.assign(d,Lv());Au e=eins();for(int k=0;k<d;k++){L[k].ix.assign(1<<d,-1);L[k].ix[1<<k]=0;L[k].pt={(u16)(1<<k)};L[k].u={e};L[k].ui={e};}
    lo.clear();len=C->g->lay;int s=0;for(int x:len){lo.push_back(s);s+=x;}pi.clear();for(size_t l=0;l<len.size();l++)pi.push_back(vector<int>((d+1)*len[l],-1));pv.clear();}
  u128 ord()const{u128 r=1;for(auto&l:L)r*=l.pt.size();return r<<pv.size();}
  bool sift(Au a){ int D=(1<<d)-1; for(int k=0;k<d;k++){u16 w=a.im[k]&D;if(w==(1<<k))continue;int i=L[k].ix[w]; if(i>=0){a=mul(L[k].ui[i],a);continue;}
      for(int j=0;j<=k;j++){Lv&l=L[j];l.gen.push_back(a);size_t old=l.pt.size();for(size_t q=0;q<l.pt.size();q++){size_t g0=q<old?l.gen.size()-1:0;for(size_t g=g0;g<l.gen.size();g++){u16 y=0;for(u16 x=l.pt[q];x;x&=x-1)y^=l.gen[g].im[ctz(x)]&D;if(l.ix[y]<0){l.ix[y]=l.pt.size();l.pt.push_back(y);Au u=mul(l.gen[g],l.u[q]);l.ui.push_back(inv(u));l.u.push_back(u);}}}}
      return true;}
    for(size_t l=0;l<len.size();l++){int b=len[l];u32 M=(1u<<b)-1; while(1){int p=-1;if(l>0)for(int i=0;i<d&&p<0;i++){u32 y=(a.im[i]>>lo[l])&M;if(y)p=i*b+ctz(y);} if(p<0){u32 y=(a.z>>lo[l])&M;if(y)p=d*b+ctz(y);} if(p<0)break;
        if(pi[l][p]<0){pi[l][p]=pv.size();pv.push_back({a,inv(a)});return true;} a=mul(a,pv[pi[l][p]].ai);} }
    return false;}
  Au zuf()const{Au a=eins();for(int k=0;k<d;k++)if(L[k].pt.size()>1){size_t i=rng()%L[k].pt.size();if(i)a=mul(a,L[k].u[i]);}for(auto&p:pv)if(rng()&1)a=mul(a,p.a);return a;}
  vector<Au> gens()const{vector<Au> r;if(d)r=L[0].gen;for(auto&p:pv)r.push_back(p.a);return r;}
  template<class F> void fuelle(F f){int n=0;while(ord()!=soll){CHECK(ord()<soll);sift(f());CHECK(++n<200000);}}
};

// ---------- Mengen von Teilräumen: Schlüssel, Aufzählung, Bahnen ----------
static u128 schl(const vector<u64>&r,int w){u128 k=0;for(size_t i=0;i<r.size();i++)k|=(u128)r[i]<<(i*w);return k;}
static vector<u64> unschl(u128 k,int w,int l){vector<u64> r(l);for(int i=0;i<l;i++)r[i]=(u64)(k>>(i*w))&((w==64)?~0ull:((1ull<<w)-1));return r;}
static void rref(u64*r,int l){int n=0;for(int i=0;i<l;i++){for(int j=0;j<n;j++)if(r[i]&(r[j]&-r[j]))r[i]^=r[j];CHECK(r[i]);u64 p=r[i]&-r[i];for(int j=0;j<n;j++)if(r[j]&p)r[j]^=r[i];u64 v=r[i];int q=n++;while(q>0&&(r[q-1]&-r[q-1])>p){r[q]=r[q-1];q--;}r[q]=v;}}
struct Hash{vector<u128> k;vector<u32> v;size_t n=0,ms;Hash(size_t c=64){size_t s=64;while(s<c)s<<=1;k.resize(s);v.assign(s,0);ms=s-1;}
  static size_t h(u128 x){u64 a=(u64)x*0x9E3779B97F4A7C15ull^((u64)(x>>64)+0x1234567)*0xC2B2AE3D27D4EB4Full;a^=a>>31;a*=0xD6E8FEB86659FD93ull;return a^(a>>29);}
  u32 find(u128 x)const{size_t i=h(x)&ms;while(v[i]){if(k[i]==x)return v[i]-1;i=(i+1)&ms;}return ~0u;}
  void ins(u128 x,u32 w){if(++n*10>(ms+1)*6){Hash b((ms+1)*2);for(size_t i=0;i<=ms;i++)if(v[i]){size_t j=h(k[i])&b.ms;while(b.v[j])j=(j+1)&b.ms;b.k[j]=k[i];b.v[j]=v[i];}b.n=n;*this=move(b);}size_t i=h(x)&ms;while(v[i])i=(i+1)&ms;k[i]=x;v[i]=w+1;}};
struct Bahn{u128 rep;u32 st,len;};
struct Raum{int w,l;vector<u128> key;vector<u32> pa;vector<u8> ge;Hash H;vector<Bahn> b;};
typedef vector<u64> Mat; // Bild jedes Basisvektors (Koordinaten)
static inline u64 ml(const Mat&M,u64 v){u64 r=0;while(v){r^=M[ctz(v)];v&=v-1;}return r;}
struct Tab{int w,nt;vector<u64> t;void set(const Mat&M,int w_){w=w_;nt=(w+7)/8;t.assign(nt*256,0);for(int b=0;b<w;b++)for(int x=0;x<256;x++)if(x>>(b&7)&1)t[(b>>3)*256+x]^=M[b];}
  u64 operator()(u64 v)const{u64 r=0;for(int i=0;i<nt;i++)r^=t[i*256+((v>>(8*i))&255)];return r;}};
static void bahnAb(Raum&R,u128 k0,const vector<Tab>&G){ if(R.H.find(k0)!=~0u)return; CHECK(G.size()<256&&R.key.size()<4000000000u); u32 s=R.key.size();R.key.push_back(k0);R.pa.push_back(~0u);R.ge.push_back(0);R.H.ins(k0,s);u64 r[64];u64 ms=(R.w==64)?~0ull:((1ull<<R.w)-1);
  for(u32 q=s;q<R.key.size();q++){u128 kk=R.key[q];for(size_t g=0;g<G.size();g++){for(int i=0;i<R.l;i++)r[i]=G[g]((u64)(kk>>(i*R.w))&ms);rref(r,R.l);u128 k=0;for(int i=0;i<R.l;i++)k|=(u128)r[i]<<(i*R.w);if(R.H.find(k)==~0u){R.H.ins(k,R.key.size());R.key.push_back(k);R.pa.push_back(q);R.ge.push_back(g);}}}
  R.b.push_back({k0,s,(u32)(R.key.size()-s)}); }
// tau-stabile l-dim. Teilräume von F2^k (Koordinatenfahne tau-stabil), Hauptstellen < k0
static void auf1(const Cov&C,int l,int k,int k0,const function<void(const vector<u64>&)>&f){
  vector<u64> rows; function<void(int,int)> rec=[&](int left,int mp){ if(!left){f(rows);return;} // rows aufsteigend nach Hauptstelle (vorn die kleinste)
    u64 pm=0;for(u64 r:rows)pm|=r&-r;
    for(int p=min(mp,k0)-1;p>=left-1;p--){ vector<int> fr;for(int x=p+1;x<k;x++)if(!(pm>>x&1))fr.push_back(x);
      vector<u64> sol;u64 pt=1ull<<p;
      if(J){ Ech<u64> Y;for(u64 r:rows)Y.add(r);auto im=[&](u64 v){u64 w=v^ml(C.tauB,v);u128 t=0;Y.red(w,t);return w;};
        Ech<u64> e;for(int x:fr){u64 v=im(1ull<<x);u128 t=(u128)1<<x;e.red(v,t);if(!v)sol.push_back((u64)t);else e.add(v,t);}
        u64 v=im(pt);u128 t=0;e.red(v,t);if(v)continue;pt|=(u64)t; } else for(int x:fr)sol.push_back(1ull<<x);
      u64 v=pt;vector<u64> old=rows; for(u64 q=0;;q++){rows=old;rows.insert(rows.begin(),v);rec(left-1,p);if(q+1>>sol.size())break;v^=sol[ctz(q+1)];} rows=old; } };
  rec(l,k); }
// K-Teilräume je Komponente; lb = Dimension über K
static void auf2(const Cov&C,const vector<int>&lb,const function<void(const vector<u64>&)>&f){
  vector<u64> rows; int k1=C.k1; function<void(size_t,int,int,u64)> rec=[&](size_t ci,int left,int mb,u64 pm){ while(ci<lb.size()&&!left){ci++;if(ci<lb.size()){left=lb[ci];mb=C.comp[ci].nk;pm=0;}} if(ci>=lb.size()){f(rows);return;}
    auto&c=C.comp[ci];int s0=c.st-k1; for(int b=min(mb,c.nk0)-1;b>=left-1;b--){ vector<int> fr;for(int y=b+1;y<c.nk;y++)if(!(pm>>y&1))for(int x=0;x<c.g;x++)fr.push_back(s0+y*c.g+x);
      vector<u64> old=rows;u64 v=1ull<<(s0+b*c.g); for(u64 q=0;;q++){ vector<u64> s{v};if(c.g>1){Ech<u64> e;e.add(v);for(size_t u=0;u<s.size()&&(int)s.size()<c.g;u++)for(int a=1;a<P;a++){u64 w=0;for(u64 y=s[u];y;y&=y-1)w^=C.Zop[a][ctz(y)+k1]>>k1;if(e.add(w))s.push_back(w);}CHECK((int)s.size()==c.g);}
        rows=old;for(u64 x:s)rows.push_back(x); rec(ci,left-1,b,pm|1ull<<b); if(q+1>>fr.size())break; v^=1ull<<fr[ctz(q+1)]; } rows=old; } };
  if(lb.empty()){f(rows);return;} rec(0,lb[0],C.comp[0].nk,0); }

// ---------- Ergebnis ----------
static map<vector<int>,u64> erg; static omp_lock_t lk; static map<string,double> offen;
static void zaehle(const vector<int>&lay,const vector<int>&fix,int s,int f,u64 n){ if(!n)return;vector<int> k=lay;if(s)k.push_back(s);k.push_back(-1);k.insert(k.end(),fix.begin(),fix.end());if(s)k.push_back(f);omp_set_lock(&lk);u64&q=erg[k];CHECK(!__builtin_add_overflow(q,n,&q));omp_unset_lock(&lk);}
static double gauss(int n,int k){double r=1;for(int i=0;i<k;i++)r*=(pow(2.,n-i)-1)/(pow(2.,k-i)-1);return r;}

// ---------- Faser über U: (delta,m) ----------
struct Univ{SH h;El zs;u64 a[MM];u64 b;u16 gi[MM];Au u;};
static Univ univ(const Cov&C,const Au&u){Univ r;r.u=u;r.h=C.lift(u.im);C.korr(r.h,u.i);u16 gv[MM];int D=(1<<C.d)-1;for(int k=0;k<C.d;k++)gv[k]=r.h.e[k].x&D;C.invV(gv,r.gi);if(!J)return r;
  r.zs=C.zentr(u.z);El w=C.inv(r.zs);
  for(int k=0;k<C.d;k++){El y=C.ap(r.h,C.tau.e[k]);El q=C.mul(C.mul(r.zs,y),w);El t=C.ap(C.tau,r.h.e[k]);El e=C.mul(C.inv(t),q);CHECK(e.x==0);r.a[k]=e.t;}
  El W=w,pr=w;for(int i=1;i<Q;i++){W=C.mul(C.mul(w,C.ap(C.tau,W)),r.zs);pr=C.mul(W,pr);} El q=C.mul(C.inv(C.c),C.mul(C.ap(r.h,C.c),pr));CHECK(q.x==0);r.b=q.t;return r;}
struct Faser{ const Cov&C;int d,s;vector<u64> Y;u64 sM[8],tM[8];bool ok=true;u64 e0=0;int h=0; Ech<u64> Be; vector<u64> comps; Ech<u64> Ce; vector<u64> kerP; int nPar=0;
  u64 pj(u64 t)const{u64 r=0;for(int k=0;k<s;k++)r|=(u64)par(t&Y[k])<<k;return r;}
  void matD(const u64*M,u64*o)const{ // Matrix auf M=Mult/U, Bild der Einheitsvektoren
    for(int k=0;k<s;k++)o[k]=0; for(int k=0;k<s;k++){u64 y=C.pull(M,C.mu,Y[k]),a=0;for(int l=0;l<s;l++)if(y>>ctz(Y[l])&1){a|=1ull<<l;} u64 z=0;for(int l=0;l<s;l++)if(a>>l&1)z^=Y[l];CHECK(z==y);for(int l=0;l<s;l++)if(a>>l&1)o[l]|=1ull<<k;} }
  u64 ds(u64 e,u16 u)const{u64 r=0;while(u){r^=e>>(s*ctz(u));u&=u-1;}return r&((1ull<<s)-1);}
  u64 mm(u64 e)const{return e>>(d*s);}
  static u64 lm(const u64*M,u64 v){u64 r=0;while(v){r^=M[ctz(v)];v&=v-1;}return r;}
  Faser(const Cov&C_,const vector<u64>&Y_):C(C_),d(C_.d),s(Y_.size()),Y(Y_){ rref(Y.data(),s); CHECK((d+1)*s<=64&&s<=8); int nv=(d+1)*s; matD(C.sp[1].M,sM); if(J)matD(C.tau.M,tM);
    // zulässige Parameter: sigma-äquivariant, m fest
    vector<pair<u128,u128>> g; for(int b=0;b<nv;b++){u64 e=1ull<<b;u128 im=0;for(int i=0;i<d;i++)im|=(u128)(ds(e,C.sv[1][i])^lm(sM,ds(e,1<<i)))<<(i*s);u64 m=mm(e);im|=(u128)(m^lm(sM,m))<<(d*s);g.push_back({im,e});}
    vector<u64> Par;for(u128 x:kern(g))if(J||mm((u64)x)==0)Par.push_back((u64)x); if(!J){Par.clear();vector<pair<u128,u128>> g2(g.begin(),g.begin()+d*s);for(u128 x:kern(g2))Par.push_back((u64)x);kerP=Par;return;}
    int D=(1<<d)-1;u16 cb=C.c.x&D;
    auto F=[&](u64 e){u128 r=0;for(int i=0;i<d;i++){u64 v=0;for(int k=0;k<Q;k++){u64 y=ds(e,C.tv[(Q-k)%Q][i]);for(int l=0;l<k;l++)y=lm(tM,y);v^=y;}r|=(u128)v<<(i*s);}u64 m=mm(e);r|=(u128)(ds(e,cb)^m^lm(tM,m))<<(d*s);return r;};
    u128 rhs=0;for(int i=0;i<d;i++)rhs|=(u128)pj(C.Delta[i])<<(i*s);rhs|=(u128)pj(C.kappa)<<(d*s);
    Ech<u128> e;vector<u64> Z;for(u64 x:Par){u128 v=F(x),t=x;e.red(v,t);if(!v)Z.push_back((u64)t);else e.add(v,t);} u128 t=0;e.red(rhs,t);if(rhs){ok=false;return;}e0=(u64)t;
    for(u64 x:Par){u64 im=0;for(int i=0;i<d;i++)im|=(ds(x,1<<i)^lm(tM,ds(x,C.tv[Q-1][i])))<<(i*s);u64 z=mm(x),nz=0;for(int k=0;k<Q;k++){nz^=z;z=lm(tM,z);}im|=(ds(x,cb)^nz)<<(d*s);CHECK(F(im)==0);u128 tt=x;Be.red(im,tt);if(!im)kerP.push_back((u64)tt);else Be.add(im,tt);}
    for(u64 z:Z){u128 q=0;Be.red(z,q);q=(u128)1<<h;u128 q0=0;Ce.red(z,q0);if(!z)continue;Ce.add(z,q);comps.push_back(z);h++;}
    // Ce-Kombinationen neu bestimmen (Koordinaten bezüglich comps)
    Ech<u64> C2;for(int i=0;i<h;i++)C2.add(comps[i],(u128)1<<i);Ce=C2; }
  // Zerlegung w = comps(idx) + trans(par)
  u32 zer(u64 w,u64&pr)const{ u128 t=0,q=0; // erst comps-Anteil über gemeinsame Reduktion
    // Be-Hauptstellen kommen in comps nicht vor (comps sind mod Be reduziert)
    Be.red(w,t);Ce.red(w,q);CHECK(w==0);pr=(u64)t;return (u32)q;}
  u64 push(const Univ&a,u64 e)const{ u64 g[8];matD(a.h.M,g);u64 r=0;u16 gt[MM]; // gi: gamma^{-1} auf V
    for(int i=0;i<d;i++){u16 u=a.gi[i];u16 w=0;for(u16 y=u;y;y&=y-1)w^=C.tv[Q-1][ctz(y)];(void)gt;u64 v=0;for(u16 y=w;y;y&=y-1)v^=pj(a.a[ctz(y)]);v^=lm(g,ds(e,u));r|=v<<(i*s);}
    int D=(1<<d)-1;u16 wb=C.inv(a.zs).x&D;u64 mu_=0,m=pj(a.b)^lm(g,mm(e));for(int i=1;i<Q;i++){u16 nw=0;for(u16 y=wb;y;y&=y-1)nw^=C.tv[1][ctz(y)];wb=nw;mu_=lm(tM,mu_)^ds(r,wb);m^=mu_;}
    return r|m<<(d*s);}
};

static void prozess(const Grp&G,const Cov&C,const Aug&A);
static map<vector<int>,u64> kinder; static u64 NR=0; static atomic<u64> gebaut{0};
typedef array<u8,16> Kenn; static Sha FOLGE,IST; static vector<Sha> SOLL; static vector<u64> SOLLn; static u64 ISTn=0; static vector<Kenn> ALLE; static FILE*KDAT=nullptr;
static u16 vm(const u16*M,u16 v){u16 r=0;while(v){r^=M[ctz(v)];v&=v-1;}return r;}

// Kind zu (Y,e) bauen; zuf liefert gleichverteilte Elemente des Stabilisators von (Y,Klasse von e) in A(G), |Stab|=o
template<class Z> static void kind_(const Grp&G,const Cov&C,const Faser&F,u64 e,int s1,u128 o,Z zuf){
  Zufall schutz; int m=G.m,d=G.d,s=F.s;
  gebaut++; Grp K=G; K.m=m+s;K.lay.push_back(s);K.fix.push_back(s1);
  // Basis von M aus Bildern freier Schwänze
  Ech<u64> b;vector<int> fs;for(int f=0;f<C.mu&&(int)fs.size()<s;f++)if(b.add(F.pj(1ull<<f),(u128)1<<fs.size()))fs.push_back(f); CHECK((int)fs.size()==s);
  auto co=[&](u64 v){u128 t=0;b.red(v,t);CHECK(!v);return (u16)((u32)t<<m);};
  for(int a=0;a<m;a++)for(int q=0;q<=a;q++){u16 w=co(F.pj(C.relT[a][q]));if(a==q)K.pw[a]|=w;else K.cj[a][q]|=w;}
  for(int k=0;k<s;k++){int x=m+k;K.pw[x]=0;for(int i=0;i<x;i++)K.cj[x][i]=1<<x;K.da[x]=C.fa[fs[k]];K.db[x]=C.fb[fs[k]];}
  auto W=[&](El a){return (u16)(a.x|co(F.pj(a.t)));};
  auto bild=[&](const SH&h,u16*im){for(int k=0;k<m;k++)im[k]=W(h.e[k]);for(int k=0;k<s;k++)im[m+k]=co(F.pj(h.M[fs[k]]));};
  bild(C.sp[1],K.sg); if(J){SH t=C.tau;bild(t,K.ta);int D=(1<<d)-1;for(int k=0;k<d;k++)K.ta[k]^=co(F.ds(e,C.tau.e[k].x&D));K.c=W(C.c)^co(F.mm(e));} else {K.c=0;for(int k=0;k<K.m;k++)K.ta[k]=1<<k;}
#ifdef ORDNUNG // nur Probe: Ordnung von A(K) für jedes gebaute Kind auf stderr
  if(K.m==ORDNUNG){string t;for(int x:K.lay)t+=to_string(x)+",";t+=";";for(int x:K.fix)t+=to_string(x)+",";u128 w=o<<F.kerP.size();string z;while(w){z=char('0'+(int)(w%10))+z;w/=10;}t+=";"+z+"\n";fputs(t.c_str(),stderr);}
#endif
  Cov CK;int nk=CK.bau(K);
#ifdef EXPORT
  if(K.m<MT){if(!nk)return;CK.oper();}
#else
  if(nk==0)return; CK.oper();
#endif
  Aug A;A.init(&CK);A.soll=o<<F.kerP.size();
  int D=(1<<d)-1; auto heb=[&](const Univ&u,u64 pr){Au r{};bild(u.h,r.im);for(int k=0;k<d;k++)r.im[k]^=co(F.ds(pr,u.h.e[k].x&D));if(J)r.z=W(u.zs)^co(F.mm(pr)^F.ds(pr,u.zs.x&D));r.i=u.u.i;return r;};
  {Au id{};for(int k=0;k<m;k++)id.im[k]=1<<k;id.i=1;Univ ui=univ(C,id);for(u64 pr:F.kerP)CHECK(A.sift(heb(ui,pr)));}
  A.fuelle([&]{Au a=zuf();Univ u=univ(C,a);u64 pr=0;if(J){u64 w=F.push(u,e)^e;CHECK(F.zer(w,pr)==0);}return heb(u,pr);});
#ifdef EXPORT
  if(K.m==MT){ static u64 NX=0;auto z=[](u128 w){string t;do{t=char('0'+(int)(w%10))+t;w/=10;}while(w);return t;};printf("%lu %d %d %s",(unsigned long)++NX,P,MT,z(A.soll).c_str());for(int k=0;k<MT;k++)printf(" %d",K.pw[k]);for(int j=1;j<MT;j++)for(int i=0;i<j;i++)printf(" %d",K.cj[j][i]);for(int k=0;k<MT;k++)printf(" %d",K.sg[k]);
    auto G_=A.gens();printf(" %zu",G_.size());for(auto&a:G_){printf(" %d",a.i);for(int k=0;k<MT;k++)printf(" %d",a.im[k]);}puts("");return;}
#endif
  prozess(K,CK,A);
}

// Kennung aus Anfangstyp, U^perp (F.Y ist reduzierte Stufenform, hängt also nur von U ab) und Faservertreter e bezüglich dieser Basis
static Kenn kennung(const Grp&G,const Faser&F,u64 e,int s1){ vector<u64> q{(u64)G.d,(u64)F.s,(u64)s1,(u64)G.c,e};for(int k=0;k<G.d;k++)q.push_back((u64)G.sg[k]<<16|G.ta[k]);for(u64 y:F.Y)q.push_back(y);
  Sha h;h.dazu(q.data(),q.size()*8);auto o=h.ende();Kenn r;copy(o.begin(),o.begin()+16,r.begin());
#ifdef KENNTEXT
  fprintf(stderr,"KANDIDAT %lu",(unsigned long)NR);for(u64 x:q)fprintf(stderr," %lu",(unsigned long)x);fputs("\n",stderr);
#endif
  return r;}
template<class Z> static void kind(const Grp&G,const Cov&C,const Faser&F,u64 e,int s1,u128 o,Z zuf){
  if(!TEIL2(G.lay)){kind_(G,C,F,e,s1,o,zuf);return;}
  Zufall schutz; Kenn id=kennung(G,F,e,s1); u64 nr=NR++; FOLGE.dazu(id.data(),16);SOLL[nr%TT].dazu(id.data(),16);SOLLn[nr%TT]++;ALLE.push_back(id);
  if(nr%TT!=TK)return; if(PROBE&&(nr/TT)%PROBE)return;
  rng.seed((nr+1)*1000003+17); kind_(G,C,F,e,s1,o,zuf);
  IST.dazu(id.data(),16);ISTn++;CHECK(fwrite(id.data(),16,1,KDAT)==1); vector<int> k=G.lay;k.push_back(F.s);kinder[k]++; } // erst jetzt ist der ganze Zweig abgearbeitet

// ---------- Leiterverfahren: Bahnen von A auf tau-stabilen l-dim. Teilräumen von B1, die Nuc^perp nur in 0 treffen ----------
// Fahnen (Y_r < Y_{r+1}) werden als Punkte im Quotienten B1/Y_r durchlaufen und anschließend über alle stabilen Hyperebenen von Y_{r+1} verschmolzen.
// Rechtswirkung: Y.a = {y o a}. Au-Elemente und Matrizen laufen gemeinsam.
struct TM{Au a;Mat M;};
struct Leiter{
  const Cov&C;const Aug&A;int k,k0; function<Mat(const Au&)> mat;
  struct Knoten{vector<u64> y;u64 pm=0;Aug S;u128 o;vector<TM> g,gi;vector<Tab> T,Ti;vector<u8> ge;u64 np;map<u64,int> wurzel;};
  struct Fahne{int kn;u64 v,len;int kl=-1;TM h;};
  struct Klasse{vector<u64> y;u128 o;int fl;vector<TM> nk;}; // nk: Vertreter Y'_j -> y_i
  vector<vector<Knoten>> kn;vector<vector<Fahne>> fa;vector<vector<Klasse>> kl;
  Leiter(const Cov&c,const Aug&a,function<Mat(const Au&)> f):C(c),A(a),k(c.k1),k0(c.k10),mat(f){}
  TM id()const{TM t;t.a=A.eins();for(int i=0;i<k;i++)t.M.push_back(1ull<<i);return t;}
  TM mul(const TM&x,const TM&y)const{TM r;r.a=A.mul(x.a,y.a);for(u64 v:x.M)r.M.push_back(ml(y.M,v));return r;} // y.(x o y) = (y.x).y
  TM mk(const Au&a)const{return {a,mat(a)};}
  static u64 red(const Knoten&K,u64 v){for(u64 r:K.y)if(v&(r&-r))v^=r;return v;}
  u64 zu(const Knoten&K,u64 v)const{return _pext_u64(red(K,v),~K.pm&((1ull<<k)-1));}
  u64 auf(const Knoten&K,u64 x)const{return _pdep_u64(x,~K.pm&((1ull<<k)-1));}
  bool gut(const Knoten&K,u64 v)const{ // v reduziert: Bedingung an Nuc^perp und tau-Fixpunkt modulo Y
    if(!(v&((1ull<<k0)-1)))return false; return !J||red(K,v^ml(C.tauB,v))==0;}
  void punkte(Knoten&K,int r,int l){ // Bahnen auf den Punkten von B1/Y
    vector<Au> gs=K.S.gens(); int w=k-(int)K.y.size();
    if(w>=18&&gs.size()>4){ // wenige Erzeuger suchen; bewiesen durch die Ordnung
      for(int n=2;n<=4;n++){bool ok=false;for(int v=0;v<4&&!ok;v++){vector<Au> t;for(int i=0;i<n;i++)t.push_back(K.S.zuf());Aug B;B.init(&C);B.soll=K.o;Au x=t[0],y=t[1];for(int i=0;i<3000&&B.ord()!=B.soll;i++){x=A.mul(x,t[rng()%n]);y=A.mul(y,x);B.sift(i&1?x:y);if(i<n)B.sift(t[i]);}if(B.ord()==B.soll){gs=t;ok=true;}}if(ok)break;} }
    set<Mat> sn;sn.insert(id().M);for(auto&a:gs){TM t=mk(a);if(sn.insert(t.M).second){K.g.push_back(t);K.gi.push_back(mk(A.inv(a)));Tab q;q.set(t.M,k);K.T.push_back(q);q.set(K.gi.back().M,k);K.Ti.push_back(q);}} CHECK(K.g.size()<250);
    K.np=1ull<<w;K.ge.assign(K.np,255); vector<u32> o; CHECK(w<=30);
    for(u64 x=1;x<K.np;x++)if(K.ge[x]==255){u64 v=auf(K,x);if(!gut(K,v))continue;o.assign(1,(u32)x);K.ge[x]=254;for(size_t q=0;q<o.size();q++){u64 u=auf(K,o[q]);for(size_t g=0;g<K.T.size();g++){u64 z=zu(K,K.T[g](u));if(K.ge[z]==255){K.ge[z]=g;o.push_back((u32)z);}}}
      K.wurzel[x]=fa[r+1].size();Fahne f;f.kn=&K-&kn[r][0];f.v=v;f.len=o.size();f.h=id();fa[r+1].push_back(f);} (void)l; }
  // Y (r-dim., stabil) -> Klasse und Transporter
  static u64 reda(const vector<u64>&y,u64 v){for(u64 r:y)if(v&(r&-r))v^=r;return v;}
  vector<vector<u64>> hyper(const vector<u64>&Y,bool eine)const{ int n=Y.size();vector<vector<u64>> R;vector<u32> t(n,0);if(J)for(int i=0;i<n;i++){u64 z=Y[i]^ml(C.tauB,Y[i]);for(int j=0;j<n;j++)if(z&(Y[j]&-Y[j]))t[i]|=1u<<j;}
    for(u32 f=1;f<(1u<<n);f++){bool ok=true;for(int i=0;i<n;i++)if(par(f&t[i]))ok=false;if(!ok)continue;int q=ctz(f);vector<u64> H;for(int i=0;i<n;i++)if(i!=q)H.push_back(f>>i&1?Y[i]^Y[q]:Y[i]);if(n>1)rref(H.data(),n-1);R.push_back(H);if(eine)return R;}return R;}
  // Fahne (H<Y) -> Fahnenvertreter; t mit (H,Y).t = Vertreter
  int fahne(const vector<u64>&H,const vector<u64>&Y,TM&t)const{ int r=H.size();int i=klasse(H,t);const Knoten&K=kn[r][i];u64 v=0;for(u64 y:Y){v=red(K,ml(t.M,y));if(v)break;}CHECK(v);
    u64 x=zu(K,v);while(K.ge[x]!=254){CHECK(K.ge[x]!=255);int g=K.ge[x];t=mul(t,K.gi[g]);x=zu(K,K.Ti[g](auf(K,x)));}return K.wurzel.at(x);}
  int klasse(const vector<u64>&Y,TM&t)const{ if(Y.empty()){t=id();return 0;} auto H=hyper(Y,true);int f=fahne(H[0],Y,t);const Fahne&F=fa[Y.size()][f];t=mul(t,F.h);return F.kl;}
  void lauf(int l,bool stab){ kn.resize(l+1);fa.resize(l+1);kl.resize(l+1); Klasse w;w.o=A.soll;w.fl=-1;kl[0].push_back(w);
    for(int r=0;r<l;r++){ // Knoten zu den Klassen der Stufe r
      kn[r].resize(kl[r].size()); for(size_t c=0;c<kl[r].size();c++){Knoten&K=kn[r][c];Klasse&X=kl[r][c];K.y=X.y;for(u64 y:X.y)K.pm|=y&-y;K.o=X.o;if(!r)K.S=A;else gruppe(r,c,K.S);punkte(K,r,l);}
      for(size_t f=0;f<fa[r+1].size();f++)if(fa[r+1][f].kl<0){Fahne&F=fa[r+1][f];Knoten&K=kn[r][F.kn];Klasse X;X.y=K.y;X.y.push_back(F.v);rref(X.y.data(),r+1);X.fl=f;int c=kl[r+1].size();F.kl=c;u64 n=0;
          for(auto&H:hyper(X.y,false)){TM t;int g=fahne(H,X.y,t);if(g==(int)f){n++;X.nk.push_back(t);}else{Fahne&F2=fa[r+1][g];if(F2.kl<0){F2.kl=c;F2.h=mk(A.inv(t.a));}else CHECK(F2.kl==c);}}
          CHECK(n>=1);CHECK(K.o%F.len==0);X.o=K.o/F.len*n;kl[r+1].push_back(X);} }
    // Massensumme
    if(l){u128 s=0;for(auto&X:kl[l]){CHECK(A.soll%X.o==0);s+=A.soll/X.o;}bool tr=true;for(int i=0;i<k;i++)if(C.tauB[i]!=1ull<<i)tr=false;if(tr){u128 a=1,b=1;for(int i=0;i<l;i++){a*=(1ull<<(k0-i))-1;b*=(1ull<<(i+1))-1;}CHECK(a%b==0);CHECK(s==(a/b)<<(l*(k-k0)));}} (void)stab; }
  // Stabilisator der Klasse c auf Stufe r
  void gruppe(int r,int c,Aug&S)const{ const Klasse&X=kl[r][c];const Fahne&F=fa[r][X.fl];const Knoten&K=kn[r-1][F.kn];S=Aug();S.init(&C);S.soll=X.o;vector<Au> ni;for(auto&t:X.nk)ni.push_back(A.inv(t.a));
    S.fuelle([&]{Au a=K.S.zuf();Mat M=mat(a);u64 x=zu(K,ml(M,F.v));while(K.ge[x]!=254){int g=K.ge[x];a=A.mul(a,K.gi[g].a);x=zu(K,K.Ti[g](auf(K,x)));}CHECK(K.wurzel.at(x)==X.fl);return A.mul(a,ni[rng()%ni.size()]);}); }
};
static u64 LEITER=300000;

static void prozess(const Grp&G,const Cov&C,const Aug&A){
  int m=G.m,mu=C.mu; 
#if defined(EXPORT)||defined(MITKL2)
  const bool ohne=false;
#else
  const bool ohne=TEIL2(G.lay);
#endif
  if(ohne&&m+1>=MT)return; vector<Au> gA=A.gens();
  auto dual=[&](const SH&h){Mat M(C.nb);for(int i=0;i<C.nb;i++)M[i]=C.koord(C.pull(h.M,mu,C.beta[i]));return M;};
  vector<Mat> mA;for(auto&a:gA)mA.push_back(dual(C.lift(a.im)));
  int kF=C.nb-C.k1; auto teil=[&](const Mat&M,int st,int w){Mat r;for(int i=0;i<w;i++)r.push_back(M[st+i]>>st&((w==64)?~0ull:((1ull<<w)-1)));return r;};
  auto auswahl=[&](const vector<Mat>&mats,int st,int w,vector<Tab>&T,vector<int>&id){set<Mat> seen;Mat e;for(int i=0;i<w;i++)e.push_back(1ull<<i);seen.insert(e);for(size_t g=0;g<mats.size();g++){Mat t=teil(mats[g],st,w);if(seen.insert(t).second){Tab q;q.set(t,w);T.push_back(q);id.push_back(g);}}};
  vector<Tab> T1;vector<int> id1;auswahl(mA,0,C.k1,T1,id1);
  // Dimensionen der Komponenten: Vielfachheiten lb mit Summe g*q*lb
  vector<vector<int>> lbs;{vector<int> cur;function<void(size_t,int)> r=[&](size_t i,int left){if(i==C.comp.size()){lbs.push_back(cur);return;}auto&c=C.comp[i];for(int x=0;x<=c.nk0&&x*c.g*Q<=left;x++){cur.push_back(x);r(i+1,left-x*c.g*Q);cur.pop_back();}};r(0,MT-m);}
  map<int,vector<vector<int>>> nach; for(auto&l:lbs){int s=0;for(size_t i=0;i<l.size();i++)s+=l[i]*C.comp[i].g*Q;nach[s].push_back(l);}
  int smax=nach.rbegin()->first;
  for(int s1=0;s1<=min(C.k10,MT-m-(ohne?1:0));s1++){
    vector<vector<u64>> ly; Raum R1;R1.w=C.k1;R1.l=s1; bool lei=s1&&gauss(C.k1,s1)>(double)LEITER; unique_ptr<Leiter> LE;
    if(!lei){CHECK(C.k1*s1<=128); auf1(C,s1,C.k1,C.k10,[&](const vector<u64>&r){bahnAb(R1,schl(r,C.k1),T1);});}
    else { auto t0=omp_get_wtime();LE=make_unique<Leiter>(C,A,[&](const Au&a){return teil(dual(C.lift(a.im)),0,C.k1);});Leiter&Le=*LE; bool nz=MT-m-s1==0&&!J; Le.lauf(s1,!nz); R1.b.clear();
      for(size_t c=0;c<Le.kl[s1].size();c++){auto&X=Le.kl[s1][c];Bahn b;b.rep=0;b.st=c;b.len=A.soll==X.o?1:2;R1.b.push_back(b);ly.push_back(X.y);}
      if(omp_get_wtime()-t0>5){fprintf(stderr,"Leiter d=%d a=%d k=%d l=%d: %zu Bahnen, %.1f s\n",G.d,G.fix[0],C.k1,s1,R1.b.size(),omp_get_wtime()-t0);} }
    int rest=MT-m-s1; 
#ifdef EXPORT
    bool nurz=false;
#else
    bool nurz=rest==0&&!J;
#endif
    // letzter Schritt ohne S2
    if(nurz){zaehle(G.lay,G.fix,s1,s1,R1.b.size());continue;}
    vector<Au> gi;for(int g:id1)gi.push_back(A.inv(gA[g]));
    for(auto&b:R1.b){ vector<u64> y1=lei?ly[b.st]:unschl(b.rep,C.k1,s1);
      Aug A1s;const Aug*A1=&A; bool braucht=true; { // Stabilisator nur, wenn nötig
        if(lei){LE->gruppe(s1,b.st,A1s);A1=&A1s;}else if(b.len>1){A1s.init(&C);A1s.soll=A.soll/b.len;CHECK(A.soll%b.len==0);
          A1s.fuelle([&]{Au a=A.zuf();Mat M=dual(C.lift(a.im));vector<u64> r;for(u64 y:y1)r.push_back(ml(M,y));if(s1)rref(r.data(),s1);u32 q=R1.H.find(schl(r,C.k1));CHECK(q!=~0u&&q>=b.st&&q<b.st+b.len);while(R1.pa[q]!=~0u){a=A.mul(a,gi[R1.ge[q]]);q=R1.pa[q];}return a;});A1=&A1s;} (void)braucht; }
      vector<Au> gB;vector<Mat> mB;vector<Tab> T2;vector<int> id2;vector<Au> g2i;
      if(b.len>1){gB=A1->gens();if(kF)for(auto&a:gB)mB.push_back(dual(C.lift(a.im)));}else{gB=gA;mB=mA;}
      if(kF){auswahl(mB,C.k1,kF,T2,id2);for(int g:id2)g2i.push_back(A.inv(gB[g]));}
      for(auto&[s2,ll]:nach){ int s=s1+s2; if(s==0||m+s>MT)continue; 
#ifdef EXPORT
        bool letzt=false;
#else
        bool letzt=m+s==MT;
#endif
        if(letzt&&ohne)continue; int l2=s2/Q;
        Raum R2;R2.w=max(kF,1);R2.l=l2;CHECK(kF*l2<=128); for(auto&lb:ll)auf2(C,lb,[&](const vector<u64>&r0){vector<u64> r=r0;if(l2)rref(r.data(),l2);bahnAb(R2,schl(r,R2.w),T2);});
        if(letzt&&!J){zaehle(G.lay,G.fix,s,s1,R2.b.size());continue;}
        u64 anz=0;
        for(auto&b2:R2.b){ vector<u64> y2=unschl(b2.rep,R2.w,l2); Ech<u64> E;for(u64 y:y1){u64 v=0;for(;y;y&=y-1)v^=C.beta[ctz(y)];E.add(v);}
          for(u64 y:y2){u64 v=0;for(;y;y&=y-1)v^=C.beta[C.k1+ctz(y)];for(int k=0;k<P;k++)E.add(C.pull(C.sp[k].M,mu,v));} CHECK((int)E.r.size()==s);
          vector<u64> Y;for(auto&q:E.r)Y.push_back(q.v); Faser F(C,Y); if(!F.ok)continue;
          auto z2=[&]{Au a=A1->zuf();if(b2.len==1)return a;Mat M=dual(C.lift(a.im));vector<u64> r;for(u64 y:y2)r.push_back(ml(M,y<<C.k1)>>C.k1);rref(r.data(),l2);u32 q=R2.H.find(schl(r,R2.w));CHECK(q!=~0u&&q>=b2.st&&q<b2.st+b2.len);while(R2.pa[q]!=~0u){a=A.mul(a,g2i[R2.ge[q]]);q=R2.pa[q];}return a;};
          CHECK(A1->soll%b2.len==0); u128 o2=A1->soll/b2.len;
          if(!J){anz++;kind(G,C,F,0,s1,o2,z2);continue;}
          if(F.h==0){anz++;if(!letzt)kind(G,C,F,F.e0,s1,o2,z2);continue;}
          Aug A2s;const Aug*A2=A1;if(b2.len>1){A2s.init(&C);A2s.soll=o2;A2s.fuelle(z2);A2=&A2s;}
          // Bahnen auf der Faser F2^h
          vector<Au> g3=A2->gens();vector<Au> g3u;vector<vector<u32>> af;CHECK(F.h<24); set<vector<u32>> sn;{vector<u32> e(F.h+1,0);for(int i=0;i<F.h;i++)e[i+1]=1u<<i;sn.insert(e);}
          for(auto&a:g3){Univ u=univ(C,a);vector<u32> M(F.h+1);u64 pr;M[0]=F.zer(F.push(u,F.e0)^F.e0,pr);for(int i=0;i<F.h;i++)M[i+1]=F.zer(F.push(u,F.e0^F.comps[i])^F.e0,pr)^M[0];if(sn.insert(M).second){af.push_back(M);g3u.push_back(a);}}
          vector<Au> g3i;if(!letzt)for(auto&a:g3u)g3i.push_back(A.inv(a));
          vector<int> pa(1u<<F.h,-2),ge(1u<<F.h,0);for(u32 x0=0;x0<(1u<<F.h);x0++)if(pa[x0]==-2){vector<u32> o{x0};pa[x0]=-1;for(size_t q=0;q<o.size();q++)for(size_t g=0;g<af.size();g++){u32 y=af[g][0];for(u32 x=o[q];x;x&=x-1)y^=af[g][1+ctz(x)];if(pa[y]==-2){pa[y]=o[q];ge[y]=g;o.push_back(y);}}
            anz++; if(letzt)continue; u64 e=F.e0;for(u32 x=x0;x;x&=x-1)e^=F.comps[ctz(x)]; CHECK(A2->soll%o.size()==0);
            kind(G,C,F,e,s1,A2->soll/o.size(),[&]{Au a=A2->zuf();if(o.size()==1)return a;Univ u=univ(C,a);u64 pr;u32 q=F.zer(F.push(u,e)^F.e0,pr);while(pa[q]!=-1){a=A.mul(g3i[ge[q]],a);q=pa[q];}CHECK(q==x0);return a;}); }
        }
        zaehle(G.lay,G.fix,s,s1,anz);
      } } }
  (void)smax;
}

// ---------- Anfang: N elementarabelsch ----------
static void anfang(){
  // Irreduzible: Nebenklassen O von <2,r> in (Z/p)^*, W_O in F2[x]/(1+..+x^{p-1}), sigma=x, tau: x->x^r
  vector<vector<int>> cos;vector<int> wo(P,-1);for(int x=1;x<P;x++)if(wo[x]<0){vector<int> o{x};wo[x]=cos.size();for(size_t q=0;q<o.size();q++)for(int f:{2%P,Rr}){int y=o[q]*f%P;if(wo[y]<0){wo[y]=cos.size();o.push_back(y);}}cos.push_back(o);}
  int nO=cos.size(),f=1;{int y=2%P;while(y!=1){y=2*y%P;f++;}} int dW=cos[0].size(); // dim W_O = |O| (je Nullstelle zeta^a eine Dimension)
  int gO=dW/Q; // Grad von K_O
  // Modul R'=F2[x]/Phi_p, Dimension p-1; W_O als Bild der Idempotente
  auto lo_=[](u128 v){return Ech<u128>::low(v);};
  auto rd=[&](u128 v){if(v>>(P-1)&1)v^=((u128)1<<P)-1;return v;}; auto mulx=[&](u128 v,int k){u128 r=0;for(;v;v&=v-1)r^=(u128)1<<((lo_(v)+k)%P);return rd(r);}; auto sub=[&](u128 v,int k){u128 r=0;for(;v;v&=v-1)r^=(u128)1<<(lo_(v)*k%P);return rd(r);};
  vector<vector<u128>> Wb; for(u128 S:idemp()){Ech<u128> e;for(int u=0;u<P;u++)e.add(mulx(rd(S),u));CHECK((int)e.r.size()==dW);vector<u128> b;for(auto&q:e.r)b.push_back(q.v);Wb.push_back(b);}
  CHECK((int)Wb.size()==nO);
  // Wirkung von i in (Z/p)^* auf den W_O: Bild unter x->x^i
  auto perm=[&](int i){vector<int> pm(nO,-1);for(int o=0;o<nO;o++){Ech<u128> e;for(u128 v:Wb[o])e.add(sub(v,i));for(int q=0;q<nO;q++){bool al=true;for(u128 v:Wb[q])al&=e.in(v);if(al)pm[o]=q;}CHECK(pm[o]>=0);}return pm;};
  vector<vector<int>> pm(P);for(int i=1;i<P;i++)pm[i]=perm(i);
  auto glq=[&](int n,int g){u128 r=1;u64 q=1ull<<g;for(int i=0;i<n;i++){u128 a=1,b=1;for(int k=0;k<n;k++)a*=q;for(int k=0;k<i;k++)b*=q;r*=a-b;}return r;};
  int DNR=0; for(int d=2;d<=MT;d++){ if(DWAHL&&d!=DWAHL)continue; vector<int> mult(nO,0); function<void(int,int)> rec=[&](int o,int left){ if(o<nO){for(int x=0;x*dW<=left;x++){mult[o]=x;rec(o+1,left-x*dW);}mult[o]=0;return;}
      int a=left; if(a==d)return; // C_p nichttrivial
      vector<int> I;for(int i=1;i<P;i++){vector<int> mi(nO);for(int q=0;q<nO;q++)mi[pm[i][q]]=mult[q];if(mi>mult)return;if(mi==mult)I.push_back(i);}
      // Jordantyp von tau auf V^sigma
      vector<int> jt;function<void(int,int)> jr=[&](int l,int mx){ if(l){for(int k=min(l,mx);k>=1;k--){jt.push_back(k);jr(l-k,k);jt.pop_back();}return;}
        vector<int> mk(Q+1,0);for(int k:jt)mk[k]++;
        for(int kc=0;kc<Q;kc++){ if(kc&&!mk[kc])continue; if(!J&&kc)break;
          Grp G;G.m=G.d=d;G.lay={d};G.fix={a};for(int k=0;k<d;k++){G.pw[k]=0;for(int i=0;i<k;i++)G.cj[k][i]=1<<k;G.sg[k]=G.ta[k]=1<<k;}G.c=0;
          int o0=0;bool cs=false;for(int k:jt){for(int i=0;i+1<k;i++)G.ta[o0+i]|=1<<(o0+i+1);if(k==kc&&!cs){G.c=1<<(o0+k-1);cs=true;}o0+=k;}
          for(int q=0;q<nO;q++)for(int x=0;x<mult[q];x++){Ech<u128> e;for(size_t k=0;k<Wb[q].size();k++)e.add(Wb[q][k],(u128)1<<k);for(size_t k=0;k<Wb[q].size();k++){u128 v=mulx(Wb[q][k],1);u128 t=0;e.red(v,t);CHECK(!v);G.sg[o0+k]=(u16)t<<o0;v=J?sub(Wb[q][k],Rr):Wb[q][k];t=0;e.red(v,t);CHECK(!v);G.ta[o0+k]=(u16)t<<o0;}o0+=dW;}
          zaehle(G.lay,G.fix,0,0,1); if(d==MT)continue;
          // Ordnung von A(G)
          u128 o=I.size();for(int q=0;q<nO;q++)o*=glq(mult[q],gO); if(J){int e=0;for(int k=1;k<=Q;k++)for(int l=1;l<=Q;l++)e+=min(k,l)*mk[k]*mk[l];for(int k=1;k<=Q;k++){e-=mk[k]*mk[k];}for(int k=1;k<=Q;k++)o*=glq(mk[k],1);o<<=e;
              if(kc){int l=0;for(int k=kc+1;k<Q;k++)l+=mk[k];u128 ob=(u128)((1ull<<mk[kc])-1)<<l;CHECK(o%ob==0);o/=ob;} o<<=(a-mk[Q]);} else o*=glq(a,1);
          
#if !defined(EXPORT)&&!defined(MITKL2)
          if(d+1>=MT)continue;
#endif
          Grp*g=new Grp(G);vector<int> I2=I; DNR++;
          { rng.seed(4711+DNR); Cov C;C.bau(*g);C.oper();Aug A;A.init(&C);A.soll=o;int d=g->d; int dn=d-a;
            // gamma = (Teil auf V^sigma) + (Teil auf V'), jeweils gleichverteilt aus dem Lösungsraum, Verwerfen bis invertierbar
            auto loes=[&](int st,int n,int i){ // X: n x n mit X sg = sg^i X, X ta = ta X  (X[k]=Bild von e_k)
              vector<pair<u128,u128>> r; vector<vector<u128>> B; vector<u16> S(n),Sa(n),Ta(n),Si(n);for(int k=0;k<n;k++){S[k]=g->sg[st+k]>>st;Ta[k]=g->ta[st+k]>>st;Si[k]=1<<k;}for(int e=0;e<i;e++)for(int k=0;k<n;k++)Si[k]=vm(S.data(),Si[k]);
              // Unbekannte X[k][l], Bit k*n+l; Gleichungen (X S)(k) = sum_{q in S[k]} X[q]; (Si X)(k)=Si(X[k])
              int nv=n*n;CHECK(nv<=128); Ech<u128> eq; for(int w=0;w<(J?2:1);w++)for(int k=0;k<n;k++)for(int l=0;l<n;l++){u128 z=0;u16 A1=w?Ta[k]:S[k];const vector<u16>&B1=w?Ta:Si;for(u16 y=A1;y;y&=y-1)z^=(u128)1<<(ctz(y)*n+l);for(int q=0;q<n;q++)if(B1[q]>>l&1)z^=(u128)1<<(k*n+q);if(z)eq.add(z);}
              vector<u128> ba;vector<char> pv(nv,0);for(auto&q:eq.r)pv[q.p]=1;for(int x=0;x<nv;x++)if(!pv[x]){u128 z=(u128)1<<x;for(auto&q:eq.r)if(q.v>>x&1)z|=(u128)1<<q.p;ba.push_back(z);}return ba;};
            vector<u128> LF=a?loes(0,a,1):vector<u128>();vector<vector<u128>> LV;for(int i:I2)LV.push_back(loes(a,dn,i));
            auto zi=[&](const vector<u128>&B,int n){while(1){u128 z=0;for(auto b:B)if(rng()&1)z^=b;vector<u16> r(n);Ech<u64> e;bool ok=true;for(int k=0;k<n;k++){r[k]=(u16)((z>>(k*n))&((1u<<n)-1));if(!e.add(r[k])){ok=false;break;}}if(ok)return r;}};
            Ech<u64> nm;vector<u64> nk;if(J)for(int k=0;k<a;k++){u16 v=1<<k,s=0;for(int e=0;e<Q;e++){s^=v;v=vm(g->ta,v);}u64 S=s;u128 t=(u128)1<<k;nm.red(S,t);if(!S)nk.push_back((u64)t);else nm.add(S,t);}
            A.fuelle([&]{while(1){Au x{};size_t ii=rng()%I2.size();x.i=I2[ii];if(a){auto r=zi(LF,a);for(int k=0;k<a;k++)x.im[k]=r[k];}auto r=zi(LV[ii],dn);for(int k=0;k<dn;k++)x.im[a+k]=r[k]<<a;x.z=0;
                if(J){u64 v=vm(x.im,g->c)^g->c;u128 t=0;nm.red(v,t);if(v)continue;for(u64 k:nk)if(rng()&1)t^=k;x.z=(u16)t;}return x;}});
            prozess(*g,C,A);delete g; }
        } };
      jr(a,Q);
    }; rec(0,d); }
}
#ifndef KENNUNG
#define KENNUNG "ohne"
#endif
static const char*SCHALTER=""
#ifdef MITKL2
 "MITKL2,"
#endif
#ifdef EXPORT
 "EXPORT,"
#endif
#ifdef ORDNUNG
 "ORDNUNG,"
#endif
#ifdef KENNTEXT
 "KENNTEXT,"
#endif
 "normal";
static u64 zahl(const char*t){CHECK(*t);u64 r=0;for(;*t;t++){CHECK(*t>='0'&&*t<='9'&&r<1000000000000ull);r=10*r+(*t-'0');}return r;}
int main(int argc,char**argv){
  if(argc==2&&!strcmp(argv[1],"--kennung")){printf("%s %s\n",KENNUNG,SCHALTER);return 0;}
  if(argc!=10){fprintf(stderr,"Aufruf: wirkung11b P J N SCHWELLE D K T PROBE KENNDATEI\n");return 2;}
  P=zahl(argv[1]);J=zahl(argv[2]);int N=zahl(argv[3]);LEITER=zahl(argv[4]);DWAHL=zahl(argv[5]);TK=zahl(argv[6]);TT=zahl(argv[7]);PROBE=zahl(argv[8]);
  CHECK(P>=3&&P<128);for(int q=2;q*q<=P;q++)CHECK(P%q); CHECK(J>=0&&J<=3); Q=1<<J;CHECK((P-1)%Q==0);CHECK(N>J&&N-J<MM);MT=N-J;CHECK(DWAHL>=2&&DWAHL<=MT);CHECK(TT>=1&&TT<=100000&&TK<TT);
  Rr=1;if(J){for(int r=2;r<P;r++){int o=1,y=r;while(y!=1){y=y*r%P;o++;}if(o==Q){Rr=r;break;}}}
  printf("# KOPF programm=wirkung11b kennung=%s schalter=%s p=%d j=%d n=%d schwelle=%lu d=%d k=%lu T=%lu probe=%lu\n",KENNUNG,SCHALTER,P,J,N,(unsigned long)LEITER,DWAHL,(unsigned long)TK,(unsigned long)TT,(unsigned long)PROBE);
  KDAT=fopen(argv[9],"wb");CHECK(KDAT); SOLL.resize(TT);SOLLn.assign(TT,0); omp_init_lock(&lk); idembau();
  anfang();
  CHECK(!fflush(KDAT)&&!ferror(KDAT)&&!fclose(KDAT));
#ifdef EXPORT
  fprintf(stderr,"# GEBAUT %lu\n",(unsigned long)gebaut);return 0;
#endif
  u64 ges=0,nz=0; map<int,u64> sum;for(auto&[k,v]:erg){string a,b;int m=0;bool w=false;for(int x:k){if(x<0){w=true;continue;}string&t=w?b:a;if(!t.empty())t+=",";t+=to_string(x);if(!w)m+=x;}printf("%ld;H%d;%s;%s;%lu\n",(long)P<<(m+J),Q,a.c_str(),b.c_str(),(unsigned long)v);u64&q=sum[m+J];CHECK(!__builtin_add_overflow(q,v,&q));CHECK(!__builtin_add_overflow(ges,v,&ges));nz++;}
  for(auto&[n,v]:sum)printf("# n=%d Ordnung %ld: Summe H%d = %lu\n",n,(long)P<<n,Q,(unsigned long)v); for(auto&[k,v]:kinder){printf("# KIND ");for(size_t i=0;i<k.size();i++)printf("%s%d",i?",":"",k[i]);printf(" %lu\n",(unsigned long)v);}
  for(auto&[k,v]:offen)printf("# OFFEN Eltern %s : %.3g Punkte\n",k.c_str(),v);
  CHECK(ALLE.size()==NR);sort(ALLE.begin(),ALLE.end());CHECK(adjacent_find(ALLE.begin(),ALLE.end())==ALLE.end()); // keine Kennung doppelt
  printf("# ACHTUNG Klasse 2 mit |N|=2^%d ist hier nicht gezählt\n",MT); printf("# FOLGE %lu %s\n",(unsigned long)NR,FOLGE.hex().c_str());
  for(u64 r=0;r<TT;r++)printf("# SOLL %lu %lu %s\n",(unsigned long)r,(unsigned long)SOLLn[r],SOLL[r].hex().c_str()); printf("# IST %lu %lu %s\n",(unsigned long)TK,(unsigned long)ISTn,IST.hex().c_str());
  printf("# GEBAUT %lu\n# ENDE zeilen=%lu summe=%lu\n",(unsigned long)gebaut,(unsigned long)nz,(unsigned long)ges); CHECK(!fflush(stdout)&&!ferror(stdout)); return 0;
}
