// kern3: aus kern2.cpp (gruppen-lean/ketten/kern). Neu: J-Bahnen als Zahlenschluessel, Stabilisator mit Ordnungsnachweis,
// reine Verschiebungen vor der Bahnzaehlung herausgeteilt, OpenMP. Fall II, drei Einsen: Quotienten Q = V x W x F mit Marken (A,B,C), Masken skalarer Erweiterungen von U = ker a,
// Bahnen unter Automorphismen von Q, die a erhalten. Aufruf: kern d e [dump i]. Kein Sollwert im Programm.
#include <bits/stdc++.h>
using namespace std;typedef unsigned long long U;typedef vector<U> M;
int d,e,nq;int par(U x){return __builtin_parityll(x);}
mt19937_64 rng(5);typedef unsigned __int128 UU;
// Quadratische Form: Bitmaske ueber i<=j
int qi[8][8];
int qval(U q,U x){int r=0;for(int i=0;i<d;i++)if(x>>i&1)for(int j=i;j<d;j++)if(x>>j&1)r^=q>>qi[i][j]&1;return r;}
U prodl(U a,U b){U r=0;for(int i=0;i<d;i++)if(a>>i&1)for(int j=0;j<d;j++)if(b>>j&1)r^=1ull<<qi[min(i,j)][max(i,j)];return r;}
int bil(U q,U x,U y){int r=0;for(int i=0;i<d;i++)if(x>>i&1)for(int j=i;j<d;j++)if(y>>j&1)r^=q>>qi[i][j]&1;return r;}
struct Q{U A,B,C;vector<U> c;// c: weitere Formen
 // Element: x | w<<d | t<<(d+e); w0:a, w1:b
 U mul(U g,U h)const{U x=g&((1<<d)-1),y=h&((1<<d)-1),w=g>>d&((1<<e)-1);U r=g^h;
  if(par(C&x)){if(par(A&y))r^=1ull<<d;if(par(B&y))r^=1ull<<(d+1);}
  for(size_t i=0;i<c.size();i++)if(bil(c[i],x,y))r^=1ull<<(d+2+i);
  int t=((w&1)&par(B&y))^((w>>1&1)&par(A&y))^(par(C&x)&par(A&y)&par(B&y));return r^(U(t)<<(d+e));}
 U inv(U g)const{U r=0,p=g;for(int i=0;i<3;i++){r=r;p=p;}U g2=mul(g,g),g3=mul(g2,g),g4=mul(g2,g2);if(g4==0)return g3;U h=mul(mul(g4,g2),g);return h;}
};
// Sammeln mit Schwaenzen: Gruppe mit Erzeugern 0..n-1 (0 aussen), Relationen aus Q
struct PC{int n;vector<U> sq;vector<vector<U>> co;vector<int> sT;vector<vector<int>> cT;int nt;
 void add(U&e,U&T,int i)const{U s=e&~((2ull<<i)-1);e&=(2ull<<i)-1;U todo=s;
  if(e>>i&1){e^=1ull<<i;T^=1ull<<sT[i];word(e,T,sq[i]);}else e|=1ull<<i;
  for(int j=i+1;j<n;j++)if(todo>>j&1){add(e,T,j);T^=1ull<<cT[i][j];word(e,T,co[i][j]);}}
 void word(U&e,U&T,U w)const{for(int j=0;j<n;j++)if(w>>j&1)add(e,T,j);}
 pair<U,U> mul(pair<U,U> a,pair<U,U> b)const{U e=a.first,T=a.second^b.second;word(e,T,b.first);return{e,T};}
 pair<U,U> inv(pair<U,U> a)const{pair<U,U> p=a,l={0,0};// Ordnung Zweierpotenz
  pair<U,U> r={0,0};int k=0;while(p.first){r=mul(r,p);p=mul(p,p);k++;}// a^(2^k)=Schwanz, r=a^(2^k-1)
  r.second^=p.second;return r;}
};
struct Lin{vector<U> b;U red(U x)const{for(U y:b)x=min(x,x^y);return x;}bool ins(U x){x=red(x);if(!x)return false;for(U&y:b)y=min(y,y^x);b.push_back(x);sort(b.rbegin(),b.rend());return true;}};

typedef array<unsigned char,8> K8;
struct Ord{// Schreier-Sims auf Vektoren, Fixpunktkette e_0,e_1,...
 int n;vector<K8> S[9];vector<int> orb[9];map<int,K8> tr[9];
 K8 one()const{K8 r{};for(int i=0;i<n;i++)r.at(i)=1<<i;return r;}
 int ap(const K8&g,int x)const{int r=0;for(;x;x&=x-1)r^=g[__builtin_ctz(x)];return r;}
 K8 mu(const K8&g,const K8&h)const{K8 r{};for(int i=0;i<n;i++)r.at(i)=ap(g,h.at(i));return r;}
 K8 in(const K8&g)const{K8 p=one(),q=g;while(q!=one()){p=q;q=mu(q,g);}return g==one()?g:p;}
 void bau(int k){tr[k].clear();orb[k]={1<<k};tr[k][1<<k]=one();for(size_t i=0;i<orb[k].size();i++)for(auto&g:S[k]){int y=ap(g,orb[k][i]);if(!tr[k].count(y)){tr[k][y]=mu(g,tr[k][orb[k][i]]);orb[k].push_back(y);}}}
 bool add(int k,K8 g){// true, wenn neu
  int j=k;for(;j<n;j++){int y=ap(g,1<<j);auto it=tr[j].find(y);if(it==tr[j].end())break;g=mu(in(it->second),g);}
  if(j==n)return false;for(int i=k;i<=j;i++)S[i].push_back(g);for(int i=j;i>=k;i--)schliess(i);return true;}
 void schliess(int k){bau(k);for(size_t i=0;i<orb[k].size();i++)for(size_t l=0;l<S[k].size();l++){int x=orb[k][i];K8 s=mu(in(tr[k][ap(S[k][l],x)]),mu(S[k][l],tr[k][x]));add(k+1,s);}}
 Ord(int n):n(n){for(int k=0;k<n;k++)bau(k);}
 U order()const{U r=1;for(int k=0;k<n;k++)r*=orb[k].size();return r;}
};
int main(int ac,char**av){assert(ac>=3);d=atoi(av[1]);e=atoi(av[2]);assert(d>=2&&d<=6&&e>=2&&e<=8-d);nq=0;for(int i=0;i<d;i++)for(int j=i;j<d;j++)qi[i][j]=nq++;int m=e-2;long total=0;long anz=0;int maxd=0,maxq=0;long gesamtoffen=0;
 for(int ty=1;ty<=3;ty++){U A=1,B=2,C=ty==1?1:ty==2?3:5;if(ty==3&&d<3)continue;int nm=ty==3?3:2;
  vector<M> G;auto id=[&]{M g;for(int i=0;i<d;i++)g.push_back(1ull<<i);return g;};
  for(int j=nm;j<d;j++)for(int i=0;i<d;i++)if(i!=j){M g=id();g[i]^=1ull<<j;G.push_back(g);}
  if(ty!=2){M g=id();g[0]^=2;G.push_back(g);}
  U go=ty==2?1:2;for(int k=0;k<d-nm;k++)go*=(1ull<<(d-nm))-(1ull<<k);go<<=nm*(d-nm);
  auto app=[&](const M&g,U x){U r=0;for(int i=0;i<d;i++)if(x>>i&1)r^=g[i];return r;};
  auto comp=[&](const M&g,const M&h){M r;for(U x:h)r.push_back(app(g,x));return r;};
  auto pull=[&](const M&g,U q){U r=0;for(int i=0;i<d;i++)for(int j=i;j<d;j++){int v=i==j?qval(q,g[i]):qval(q,g[i])^qval(q,g[j])^qval(q,g[i]^g[j]);if(v)r|=1ull<<qi[i][j];}return r;};
  auto k8=[&](const M&g){K8 r{};for(int i=0;i<d;i++)r.at(i)=g.at(i);return r;};
  Lin base;base.ins(prodl(C,A));base.ins(prodl(C,B));if(base.b.size()<2)abort();
  vector<int> fr;for(int k=0;k<nq;k++)if(base.red(1ull<<k)==(1ull<<k))fr.push_back(k);int c=fr.size();if(c!=nq-2)abort();
  auto eng=[&](U x){x=base.red(x);U r=0;for(int k=0;k<c;k++)if(x>>fr[k]&1)r|=1ull<<k;return r;};
  auto weit=[&](U x){U r=0;for(int k=0;k<c;k++)if(x>>k&1)r|=1ull<<fr[k];return r;};
  if(c*m>30){puts("zu gross");return 1;}
  // Schluessel: reduzierte Basis, absteigend, je c Bits
  typedef array<unsigned,4> V4;auto nor=[&](V4 v){for(int i=0;i<m;i++){int p=i;for(int j=i+1;j<m;j++)if(v[j]>v[p])p=j;swap(v[i],v[p]);if(!v[i])return v;unsigned h=1u<<(31-__builtin_clz(v[i]));for(int j=0;j<m;j++)if(j!=i&&(v[j]&h))v[j]^=v[i];}return v;};
  auto key=[&](const V4&v){U k=0;for(int i=0;i<m;i++)k=k<<c|v[i];return k;};
  vector<vector<vector<unsigned>>> tab;for(auto&g:G){vector<vector<unsigned>> t(2,vector<unsigned>(1<<(c/2+1)));vector<unsigned> co;for(int k=0;k<c;k++)co.push_back(eng(pull(g,weit(1ull<<k))));int h=c/2;for(int s=0;s<2;s++)for(unsigned x=1;x<(1u<<(s?c-h:h));x++)t[s][x]=t[s][x&(x-1)]^co[__builtin_ctz(x)+(s?h:0)];tab.push_back(t);}
  auto wirk=[&](int g,unsigned x){int h=c/2;return tab[g][0][x&((1u<<h)-1)]^tab[g][1][x>>h];};
  vector<unsigned> pos(m?1ull<<(c*m):1,0);// 1+Index in der laufenden Bahn, danach gesehen
  struct Auf{M J;vector<M> St;size_t bahn;};vector<Auf> auf;U zahl=0;mt19937_64 rr(7);
  if(m==0){auf.push_back({{},G,1});zahl=1;}
  else{vector<V4> all;V4 v{};function<void(int,unsigned)> rec;
   // alle reduzierten Basen: Spitzen p1>p2>..., Nullen in den Spitzenspalten
   vector<int> sp;function<void(int)> wahl=[&](int bis){if((int)sp.size()==m){unsigned sm=0;for(int p:sp)sm|=1u<<p;function<void(int)> f=[&](int i){if(i==m){U k=key(v);if(pos[k])return;
       vector<V4> q{v};vector<pair<int,int>> her{{-1,-1}};pos[k]=1;for(size_t a=0;a<q.size();a++)for(size_t g=0;g<G.size();g++){V4 w{};for(int j=0;j<m;j++)w[j]=wirk(g,q[a][j]);w=nor(w);U kk=key(w);if(!pos[kk]){pos[kk]=q.size()+1;q.push_back(w);her.push_back({(int)a,(int)g});}}
       zahl+=q.size();if(go%q.size())abort();U soll=go/q.size();
       auto weg=[&](int a){vector<int> w;while(a>0){w.push_back(her[a].second);a=her[a].first;}M r=id();for(int i=w.size();i--;)r=comp(r,G[w[i]]);return r;};
       auto inv=[&](const M&g){M p=id(),n=g;if(g==p)return g;while(n!=id()){p=n;n=comp(n,g);}return p;};
       Ord O(d);vector<M> St;long ver=0;
       auto probe=[&](size_t a,size_t g){V4 w{};for(int j=0;j<m;j++)w[j]=wirk(g,q[a][j]);w=nor(w);M s=comp(comp(weg(a),G[g]),inv(weg(pos[key(w)]-1)));if(O.add(0,k8(s)))St.push_back(s);};
       for(size_t g=0;g<G.size()&&O.order()<soll;g++)probe(0,g);
       while(O.order()<soll){if(++ver>2000000){puts("Stabilisator unvollstaendig");exit(1);}probe(rr()%q.size(),rr()%G.size());}
       if(O.order()!=soll){puts("Ordnung falsch");exit(1);}
       M J;for(int j=0;j<m;j++)J.push_back(weit(v[j]));for(auto&s:St){Lin l=base;for(U x:J)l.ins(x);for(U x:J)if(l.red(pull(s,x))){puts("Stab falsch");exit(1);}}
       auf.push_back({J,St,q.size()});return;}
      unsigned fre=((1u<<sp[i])-1)&~sm;for(unsigned x=fre;;x=(x-1)&fre){v[i]=1u<<sp[i]|x;f(i+1);if(!x)break;}};f(0);return;}
     for(int p=bis-1;p>=0;p--){sp.push_back(p);wahl(p);sp.pop_back();}};wahl(c);}
  vector<unsigned>().swap(pos);
  fprintf(stderr,"%d,%d Typ %d: %llu Raeume, %zu Bahnen\n",d,e,ty,zahl,auf.size());
  if(getenv("NURJ"))continue;
  vector<long> erg(auf.size(),-1);static atomic<long> offen{0};long fertig=0;double t0=time(0);
  #pragma omp parallel for schedule(dynamic)
  for(size_t jj=0;jj<auf.size();jj++){const M&J=auf[jj].J;const vector<M>&St=auf[jj].St;
   Q H{A,B,C,J};
   if(jj==0)for(int r=0;r<20000;r++){U a=rng()%(1ull<<(d+e+1)),b=rng()%(1ull<<(d+e+1)),c=rng()%(1ull<<(d+e+1));if(H.mul(H.mul(a,b),c)!=H.mul(a,H.mul(b,c))){puts("nicht assoziativ");exit(1);}}
   int N=d+e+1;
   // PC-Daten: Normalwort g_0^e0 g_1^e1 ... ; Umrechnung Element <-> Wort
   auto elt=[&](U w){U r=0;for(int i=0;i<N;i++)if(w>>i&1)r=H.mul(r,1ull<<i);return r;};
   vector<U> toW(1<<N);for(U w=0;w<(1ull<<N);w++)toW[elt(w)]=w;
   auto mkpc=[&](int lo){PC p;p.n=N-lo;p.nt=0;p.sq.resize(p.n);p.co.assign(p.n,vector<U>(p.n));p.sT.resize(p.n);p.cT.assign(p.n,vector<int>(p.n));
    for(int i=0;i<p.n;i++){p.sT[i]=p.nt++;p.sq[i]=toW[H.mul(1ull<<(lo+i),1ull<<(lo+i))]>>lo;}
    for(int i=0;i<p.n;i++)for(int j=i+1;j<p.n;j++){p.cT[i][j]=p.nt++;U a=1ull<<(lo+i),b=1ull<<(lo+j);p.co[i][j]=toW[H.mul(H.inv(b),H.mul(H.inv(a),H.mul(b,a)))]>>lo;}return p;};
   PC p=mkpc(1),full=mkpc(0);int n=p.n;typedef pair<U,U> E;auto gen=[&](int i){return E{1ull<<i,0};};
   // Konsistenz
   Lin Z;auto chk=[&](E a,E b){if(a.first!=b.first){puts("PC falsch");exit(1);}Z.ins(a.second^b.second);};
   for(int i=0;i<n;i++)for(int j=0;j<n;j++)for(int k=0;k<n;k++)chk(p.mul(p.mul(gen(i),gen(j)),gen(k)),p.mul(gen(i),p.mul(gen(j),gen(k))));
   // Masken: tau in F^nt mit <z,tau>=0 fuer z in Z; Raender: Hebungswechsel x_i -> x_i v
   auto comm=[&](E a,E b){return p.mul(p.inv(p.mul(b,a)),p.mul(a,b));};
   vector<U> cob;for(int i=0;i<n;i++){U r=0;for(int a=0;a<n;a++){if((p.sq[a]>>i&1))r|=1ull<<p.sT[a];for(int b=a+1;b<n;b++)if(p.co[a][b]>>i&1)r|=1ull<<p.cT[a][b];}cob.push_back(r);}
   Lin BB;for(U x:cob)BB.ins(x);
   // Loesungsraum
   vector<U> sol;{vector<int> piv;for(U z:Z.b)piv.push_back(63-__builtin_clzll(z));for(int f=0;f<p.nt;f++)if(find(piv.begin(),piv.end(),f)==piv.end()){U x=1ull<<f;for(size_t k=0;k<Z.b.size();k++)if(Z.b[k]>>f&1)x|=1ull<<piv[k];sol.push_back(x);}}
   Lin T=BB;vector<U> cb;for(U x:sol){U y=BB.red(x);Lin t2;t2.b=T.b;if(t2.ins(y)){T=t2;cb.push_back(y);}}
   // Rise: [t, z^2] mit z = e_0
   U z2=toW[H.mul(1,1)]>>1;E zz{0,0};p.word(zz.first,zz.second,z2);U rise=comm(gen(n-1),zz).second;
   // Bezugspunkt und lineare Koordinaten in Z/B, Rise als letzte Koordinate = 1
   vector<U> lin;U off=0;for(U x:cb)if(par(x&rise)){if(!off)off=x;else lin.push_back(x^off);}else lin.push_back(x);
   // Automorphismen von Q ueber g, unbekannt f (d*e) und l (e)
   vector<vector<U>> aut;// Bilder der N Erzeuger als Elemente von Q
   auto lift=[&](const M&g,bool hom){int nu=d*e+e;// W-Matrix
     vector<U> forms{prodl(C,A),prodl(C,B)};for(U x:J)forms.push_back(x);
     // q_i∘g = sum MW[i]_k q_k
     vector<U> MW(e);for(int i=0;i<e;i++){U t=pull(g,forms[i]);bool ok=false;for(U s=0;s<(1ull<<e);s++){U y=0;for(int k=0;k<e;k++)if(s>>k&1)y^=forms[k];if(y==t){MW[i]=s;ok=true;break;}}if(!ok)abort();}
     auto build=[&](U un){vector<U> im(N);for(int i=0;i<d;i++)im[i]=g[i]|(un>>(i*e)&((1<<e)-1))<<d;for(int k=0;k<e;k++){U w=0;for(int i=0;i<e;i++)if(MW[i]>>k&1)w|=1ull<<i;im[d+k]=w<<d|(un>>(d*e+k)&1)<<(d+e);}im[N-1]=1ull<<(N-1);return im;};
     auto eval=[&](const vector<U>&im,U w){U r=0;for(int i=0;i<N;i++)if(w>>i&1)r=H.mul(r,im[i]);return r;};
     auto res=[&](U un){auto im=build(un);bitset<128> r;int k=0;for(int i=0;i<N;i++){U a=H.mul(im[i],im[i])^eval(im,full.sq[i]);if(a&~(1ull<<(N-1))){fprintf(stderr,"W falsch\n");exit(1);}r[k++]=a>>(N-1)&1;}
      for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){U a=H.mul(im[j],im[i]),b=H.mul(H.mul(im[i],im[j]),eval(im,full.co[i][j]));a^=b;if(a&~(1ull<<(N-1))){fprintf(stderr,"W2 falsch\n");exit(1);}r[k++]=a>>(N-1)&1;}return r;};
     auto r0=res(0);vector<pair<bitset<128>,U>> rows;vector<U> ker;
     auto redu=[&](bitset<128>&v,U&c){for(auto&r:rows){int f=r.first._Find_first();if(v[f]){v^=r.first;c^=r.second;}}};
     for(int k=0;k<nu;k++){auto v=res(1ull<<k)^r0;U c=1ull<<k;redu(v,c);if(v.any()){rows.push_back({v,c});}else ker.push_back(c);}
     if(hom){for(U c:ker){auto im=build(c);if(res(c)!=r0)abort();aut.push_back(im);}for(int i=0;i<d;i++){auto im=build(0);im[i]^=1ull<<(N-1);aut.push_back(im);}return true;}
     U c=0;auto v=r0;redu(v,c);if(v.any())return false;if(res(c).any())return false;aut.push_back(build(c));return true;};
   lift(id(),true);size_t nk=aut.size();int bad=0;for(auto&g:St)if(!lift(g,false))bad++;if(bad){fprintf(stderr,"nicht hebbar\n");exit(1);}
   // Wirkung auf Masken
   int dim=lin.size();vector<vector<U>> act;vector<U> trans;size_t kact=0,ai=0;
   vector<U> allb=lin;// Koordinaten von x in Z: reduziere mod B, dann in off,lin
   vector<pair<U,U>> ech;{for(int k=0;k<=dim;k++){U v=k<dim?lin[k]:off,c=1ull<<k;for(auto&r:ech)if(v>>(63-__builtin_clzll(r.first))&1){v^=r.first;c^=r.second;}if(!v){if(off)abort();continue;}ech.push_back({v,c});}}
   auto coord=[&](U x){x=BB.red(x);U c=0;for(auto&r:ech)if(x>>(63-__builtin_clzll(r.first))&1){x^=r.first;c^=r.second;}if(x)abort();return c;};
   if(!off){erg[jj]=0;continue;}
   for(auto&im:aut){if(ai++==nk)kact=act.size();vector<E> wi(n);for(int i=0;i<n;i++){U w=toW[im[i+1]];if(w&1)abort();wi[i]={0,0};p.word(wi[i].first,wi[i].second,w>>1);}
     auto ev=[&](U w){E r{0,0};for(int i=0;i<n;i++)if(w>>i&1)r=p.mul(r,wi[i]);return r;};
     vector<U> F(p.nt);for(int i=0;i<n;i++){E a=p.mul(wi[i],wi[i]),b=ev(p.sq[i]);if(a.first!=b.first)abort();F[p.sT[i]]=a.second^b.second;for(int j=i+1;j<n;j++){E a=p.mul(wi[j],wi[i]),b=p.mul(p.mul(wi[i],wi[j]),ev(p.co[i][j]));if(a.first!=b.first)abort();F[p.cT[i][j]]=a.second^b.second;}}
     auto map1=[&](U x){U r=0;for(int k=0;k<p.nt;k++)if(par(F[k]&x))r|=1ull<<k;return r;};
     vector<U> col;for(int k=0;k<dim;k++)col.push_back(coord(map1(lin[k])));U tr=coord(map1(off));if(!(tr>>dim&1))abort();tr^=1ull<<dim;bool triv=tr==0;for(int k=0;k<dim;k++){if(col[k]>>dim&1)abort();triv&=col[k]==(1ull<<k);}
     // Produktwirkung auf der Kohomologie und V*. Nullmarke separat abziehen.
     if(getenv("MARKE")){
        assert(dim+d<64);
        for(int i=0;i<d;i++){
           U v=0;for(int j=0;j<d;j++)if(im[j]>>i&1)v|=1ull<<(dim+j);
           col.push_back(v);triv&=(v==(1ull<<(dim+i)));
        }
     }
     if(triv)continue;bool du=false;for(size_t k=0;k<act.size();k++)du|=act[k]==col&&trans[k]==tr;if(!du){act.push_back(col);trans.push_back(tr);}}
   if(getenv("MARKE"))dim+=d;
   assert(dim<64);
   // Reine Verschiebungen: Spann, abgeschlossen unter allen linearen Teilen, dann Bahnen auf dem Quotienten
   auto lap=[&](const vector<U>&a,U x){U r=0;for(;x;x&=x-1)r^=a[__builtin_ctzll(x)];return r;};
   Lin Tr;vector<int> rest;for(size_t k=0;k<act.size();k++){bool tv=true;for(int i=0;i<dim;i++)tv&=act[k][i]==(1ull<<i);if(tv)Tr.ins(trans[k]);else rest.push_back(k);}
   for(bool neu=true;neu;){neu=false;auto b=Tr.b;for(U x:b)for(int k:rest)if(Tr.ins(lap(act[k],x)))neu=true;}
   U piv=0;for(U x:Tr.b)piv|=1ull<<(63-__builtin_clzll(x));vector<int> fq;for(int i=0;i<dim;i++)if(!(piv>>i&1))fq.push_back(i);int dq=fq.size();
   {static int mx=getenv("MAXDQ")?atoi(getenv("MAXDQ")):31;if(getenv("NURDIM")||dq>mx){
     #pragma omp critical
     {printf("GROSS ty=%d jj=%zu dim=%d dq=%d rest=%zu kact=%zu bahn=%zu\n",ty,jj,dim,dq,rest.size(),kact,auf[jj].bahn);fflush(stdout);}erg[jj]=0;offen++;continue;}}
   auto ein=[&](U x){x=Tr.red(x);unsigned r=0;for(int i=0;i<dq;i++)if(x>>fq[i]&1)r|=1u<<i;return r;};
   static int bfsab=getenv("BFSAB")?atoi(getenv("BFSAB")):29;
   if(dq>=bfsab){// Breitensuche mit Bitfeld statt Vereinigungsstruktur: 2^dq Bit + Front
    set<vector<unsigned>> da;vector<array<array<unsigned,256>,4>> tb;vector<unsigned> vs;for(int k:rest){vector<unsigned> c;for(int i:fq)c.push_back(ein(act[k][i]));unsigned y=ein(trans[k]);c.push_back(y);if(!da.insert(c).second)continue;array<array<unsigned,256>,4> t{};for(int b=0;b<4;b++)for(int x=1;x<256;x++){int f=8*b+__builtin_ctz(x);t[b][x]=t[b][x&(x-1)]^(f<dq?c[f]:0);}tb.push_back(t);vs.push_back(y);}
    U NN=1ull<<dq;vector<U> bes((NN+63)>>6,0);vector<unsigned> a,b;long orb=0;U ges=0;double t1=time(0);size_t maxf=0;
    for(U w=0;w<bes.size();w++)while(~bes[w]){U x0=w<<6|__builtin_ctzll(~bes[w]);if(x0>=NN)break;orb++;bes[w]|=1ull<<(x0&63);ges++;a.assign(1,x0);while(!a.empty()){b.clear();for(unsigned x:a)for(size_t k=0;k<tb.size();k++){auto&t=tb[k];unsigned y=t[0][x&255]^t[1][x>>8&255]^t[2][x>>16&255]^t[3][x>>24]^vs[k];U&z=bes[y>>6];U m=1ull<<(y&63);if(!(z&m)){z|=m;b.push_back(y);ges++;}}maxf=max(maxf,b.size());swap(a,b);}
      if(ges>>28!=0&&getenv("V"))fprintf(stderr,"BFS dq=%d erz=%zu orb=%ld %.4f %.0fs front=%zu\n",dq,tb.size(),orb,double(ges)/NN,time(0)-t1,maxf);}
    if(ges!=NN)abort();erg[jj]=orb;fprintf(stderr,"BFS ty=%d jj=%zu dim=%d dq=%d erz=%zu orb=%ld %.0fs front=%zu\n",ty,jj,dim,dq,tb.size(),orb,time(0)-t1,maxf);
    #pragma omp critical
    {maxd=max(maxd,dim);maxq=max(maxq,dq);fertig++;}
    continue;}
   vector<unsigned> uf(1ull<<dq);iota(uf.begin(),uf.end(),0u);auto find_=[&](unsigned x){while(uf[x]!=x){uf[x]=uf[uf[x]];x=uf[x];}return x;};long orb=1l<<dq;
   set<vector<unsigned>> da;for(int k:rest){vector<unsigned> c;for(int i:fq)c.push_back(ein(act[k][i]));unsigned y=ein(trans[k]);c.push_back(y);if(!da.insert(c).second)continue;unsigned g=0;for(U s=0;;){unsigned a=find_(g),b=find_(y);if(a!=b){uf[max(a,b)]=min(a,b);orb--;}s++;if(s>>dq)break;int f=__builtin_ctzll(s);g^=1u<<f;y^=c[f];}}
   erg[jj]=orb;
   #pragma omp critical
   {maxd=max(maxd,dim);maxq=max(maxq,dq);fertig++;if(getenv("V")||fertig%2000==0)fprintf(stderr,"ty=%d %ld/%zu dim=%d dq=%d orb=%ld %.0fs\n",ty,fertig,auf.size(),dim,dq,orb,time(0)-t0);}
  }
  assert(!offen);gesamtoffen+=offen;offen=0;long tt=0;for(long x:erg){if(x<0)abort();tt+=x;}printf("Typ %d: Q=%zu Summe=%ld\n",ty,auf.size(),tt);fflush(stdout);total+=tt;anz+=auf.size();}
 printf("%d,%d,1,1,1: Q=%ld maxdim=%d maxdq=%d FallII=%ld%s\n",d,e,anz,maxd,maxq,total,gesamtoffen?" UNVOLLSTAENDIG":"");}
