// Satz 3.15: Beitrag der Modulpaare zu b_j beim Profil [d,e,1]; Aufruf: satz315 p j d e [variante] [pruefzahl]
// Varianten (Falschproben): 1 = M als elementarabelsche Gruppe addiert (Uebertrag weggelassen); 2 = im Nenner ohne den Faktor 2 bei b;
// 3 = nur je eine Hebung von h statt aller; 0 = Formel (20); 4 = w modulo RF, v modulo (1-T)F mit den beiden Faktoren
// pruefzahl: so viele zufaellige Kernordnungen werden zusaetzlich ueber Z/4 bestimmt und die Additivitaet der Fehler geprueft
#include "w5.hpp"
typedef bitset<512> Z;
struct Kontext{int d,e,D0,var;u32 s;vector<u32> B;u32 wm,zb;const Mat*D,*T,*Dw,*Tw,*g,*h;
  vector<u32> Bs; // Bs[x]=B_2(x,-)
  void setz(const Kopplung&L){s=L.s;B=L.B;wm=(1u<<e)-1;zb=1u<<e;Bs.assign(1u<<d,0);for(u32 x=1;x<(1u<<d);x++)Bs[x]=Bs[x&(x-1)]^B[__builtin_ctz(x)];}
  u32 add(u32 a,u32 b)const{return a^b^(var==1?0:(par(a&b&s)<<e));}
  u32 neg(u32 a)const{return a^(var==1?0:(par(a&s)<<e));}
  u32 rho(u32 x,u32 a)const{return a^(par(Bs[x]&a&wm)<<e);}
};
struct El{u32 x,m;};
struct Aut{vector<El> x;vector<u32> M;}; // Bilder der x_i und der Basisurbilder von W (Z fest)
struct Rech{const Kontext&K;vector<u32> t; // Relationswerte t_{ki}
  vector<u32> co; // co[x*d+i]: X_x x_i = X_{x^i} co
  Rech(const Kontext&k,const vector<u32>&tt):K(k),t(tt.begin(),tt.begin()+k.D0),co((1u<<k.d)*k.d){
    for(u32 x=0;x<(1u<<K.d);x++)for(int i=0;i<K.d;i++){u32 r=0;u32 hoch=x>>(i+1)<<(i+1);
      if(x>>i&1)r=K.add(r,K.rho(hoch,t[paarnr(i,i)]));
      for(int k=i+1;k<K.d;k++)if(x>>k&1)r=K.add(r,K.rho(x>>(k+1)<<(k+1),t[paarnr(k,i)]));co[x*K.d+i]=r;}}
  El mul(El a,El b)const{u32 y=b.x;while(y){int i=__builtin_ctz(y);y&=y-1;a.m=K.add(co[a.x*K.d+i],K.rho(1u<<i,a.m));a.x^=1u<<i;}a.m=K.add(a.m,b.m);return a;}
  El inv(El a)const{El c=mul(a,El{a.x,0});return El{a.x,K.neg(c.m)};}
  u32 aufM(const vector<u32>&A,u32 m)const{u32 r=m&K.zb;for(int l=0;l<K.e;l++)if(m>>l&1)r=K.add(r,A[l]);return r;}
  El bild(const Aut&f,El a)const{El r{0,0};u32 y=a.x;while(y){int i=__builtin_ctz(y);y&=y-1;r=mul(r,f.x[i]);}r.m=K.add(r.m,aufM(f.M,a.m));return r;}
};
static vector<u32> hebung(const Mat&A,u32 c,int e){vector<u32> r(e);for(int l=0;l<e;l++)r[l]=A[l]|((c>>l&1)<<e);return r;}
struct Aufgabe{const Kontext&K;int p,m,r,a;u32 w,v;vector<u32> A,Bb,G; // drei Hebungen auf M
  // alle Fehler zur Belegung u aus M^t (Reihenfolge: D0 Relationswerte, d Zusaetze je alpha,beta,u, dann z,b)
  vector<u32> fehler(const vector<u32>&u)const{const int d=K.d,D0=K.D0;Rech R(K,u);Aut al,be,ga;al.M=A;be.M=Bb;ga.M=G;
    for(int i=0;i<d;i++){al.x.push_back({(*K.D)[i],u[D0+i]});be.x.push_back({(*K.T)[i],u[D0+d+i]});ga.x.push_back({(*K.g)[i],u[D0+2*d+i]});}
    El z{w,u[D0+3*d]},b{v,u[D0+3*d+1]};vector<u32> E;
    auto gl=[&](El x,El y){A_ISSE(x.x==y.x,"V-Teil");E.push_back(K.add(x.m,K.neg(y.m)));};
    for(const Aut*f:{&al,&be,&ga})for(int k=0;k<d;k++)for(int i=0;i<=k;i++){u32 tk=R.aufM(f->M,u[paarnr(k,i)]);
      if(i==k){El q=R.mul(f->x[k],f->x[k]);gl(q,El{0,tk});}else{El q=R.mul(R.mul(f->x[i],f->x[k]),El{0,tk});gl(R.mul(f->x[k],f->x[i]),q);}}
    auto hoch=[&](const Aut&f,El x,int k){while(k--)x=R.bild(f,x);return x;};
    El zi=R.inv(z),bi=R.inv(b);
    for(int i=0;i<d;i++){El x{1u<<i,0};
      gl(hoch(al,x,p),x);gl(R.bild(be,R.bild(al,x)),hoch(al,R.bild(be,x),r));
      gl(hoch(be,x,m),R.mul(R.mul(z,x),zi));
      gl(R.bild(ga,R.bild(al,x)),hoch(al,R.bild(ga,x),a));
      gl(R.bild(ga,R.bild(be,x)),R.mul(R.mul(b,R.bild(be,R.bild(ga,x))),bi));}
    gl(R.bild(al,z),z);gl(R.bild(be,z),z);gl(R.bild(al,b),b);
    El pr{0,0},y=b;for(int i=0;i<m;i++){pr=R.mul(pr,y);y=R.bild(be,y);}gl(R.bild(ga,z),R.mul(pr,z));
    return E;}
};
// Ordnung der von den Zeilen erzeugten Untergruppe von (Z/4)^n
static int ord4(vector<vector<int>> Z4){int lg=0;if(Z4.empty())return 0;size_t n=Z4[0].size();
  for(size_t c=0;c<n;c++){int k=-1;for(size_t i=0;i<Z4.size();i++)if(Z4[i][c]&1){k=i;break;}
    if(k>=0){auto P=Z4[k];int iv=P[c];for(int&x:P)x=x*iv%4;Z4.erase(Z4.begin()+k);for(auto&z:Z4){int f=z[c];for(size_t j=0;j<n;j++)z[j]=(z[j]+(4-f)*P[j])%4;}lg+=2;continue;}
    for(size_t i=0;i<Z4.size();i++)if(Z4[i][c]){k=i;break;}
    if(k>=0){auto P=Z4[k];Z4.erase(Z4.begin()+k);for(auto&z:Z4)if(z[c])for(size_t j=0;j<n;j++)z[j]=(z[j]+4-P[j])%4;lg+=1;
      vector<int> D2(n);bool nz=false;for(size_t j=0;j<n;j++){D2[j]=2*P[j]%4;nz|=D2[j]!=0;}if(nz)Z4.push_back(D2);}}
  return lg;}
int main(int c,char**vv){int p=atoi(vv[1]),j=atoi(vv[2]),d=atoi(vv[3]),e=atoi(vv[4]),var=c>5?atoi(vv[5]):0;long pruef=c>6?atol(vv[6]):0,gepr=0,geprC4=0,addi=0;
  Welt W(p,j);int m=W.m,D0=d*(d+1)/2,t=D0+3*d+2;mt19937 zz(11);A_ISSE(e*t<=512,"Bits");
  map<pair<int,int>,pair<i128,i128>> S;auto VV=W.alle(d),WW=W.alle(e);long paare=0,raenge=0,leerR=0;
  for(auto&V:VV)for(auto&U:WW){if(!V.typ[0])continue;int per=W.K.f;{bool in=false;int x=1;for(int i=0;i<W.f;i++){if(x==W.r)in=true;x=2*x%p;}if(!in)per*=2;}
    int fV=d-V.typ[0]*per,fW=e-U.typ[0]*per;paare++;
    vector<vector<Mat>> G(p),H(p);u64 np=0;for(int a=1;a<p;a++){G[a]=wechsel(V,a);H[a]=wechsel(U,a);np+=(u64)G[a].size()*H[a].size();}
    map<int,i128> anz; // Exponent -> gewichtete Anzahl
    Kontext K;K.d=d;K.e=e;K.D0=D0;K.var=var;K.D=&V.D;K.T=&V.T;K.Dw=&U.D;K.Tw=&U.T;
    vector<u32> F,FT;for(u32 x=0;x<(1u<<d);x++)if(ap(V.D,x)==x){F.push_back(x);if(ap(V.T,x)==x)FT.push_back(x);}
    A_ISSE(F.size()==1u<<fV,"F");
    auto Rn=[&](u32 x){u32 r=0;for(int i=0;i<m;i++){r^=x;x=ap(V.T,x);}return r;};
    vector<u32> F0=F,FT0=FT;long fak=1;
    if(var==4){set<u32> RF,TF;for(u32 x:F){RF.insert(Rn(x));TF.insert(x^ap(V.T,x));}fak=RF.size()*TF.size();
      auto rep=[](const vector<u32>&X,const set<u32>&N){vector<u32> r;set<u32> da;for(u32 x:X){if(da.count(x))continue;r.push_back(x);for(u32 n:N)da.insert(x^n);}return r;};FT0=rep(FT,RF);F0=rep(F,TF);}
    for(int a=1;a<p;a++){auto KG=klassen(G[a],G[1]),KH=klassen(H[a],H[1]);
      for(auto&g:KG)for(auto&h:KH){auto Lk=kopplungen(d,e,{{V.D,U.D},{V.T,U.T},{g.first,h.first}});if(Lk.empty())continue;
        K.g=&g.first;K.h=&h.first;auto Vb=verband(e,{transp(U.D),transp(U.T),transp(h.first)});i128 gew=(i128)g.second*h.second*fak;
        for(auto&L:Lk){K.setz(L);auto ku=kubisch<512>(d,e,L);
          for(u32 w:FT0)for(u32 v:F0){if((ap(g.first,w)^w)!=Rn(v))continue;
            // Menge R der drei Hebungen
            vector<u32> ein(D0+3*d+2,0);Rech R0(K,ein);
            auto mal=[&](const vector<u32>&X,const vector<u32>&Y){vector<u32> r(e);for(int l=0;l<e;l++)r[l]=R0.aufM(X,Y[l]);return r;};
            auto pw=[&](const vector<u32>&X,int k){vector<u32> r(e);for(int l=0;l<e;l++)r[l]=1u<<l;while(k--)r=mal(X,r);return r;};
            auto rh=[&](u32 x,const vector<u32>&Y){vector<u32> r(e);for(int l=0;l<e;l++)r[l]=K.rho(x,Y[l]);return r;};
            vector<u32> id(e);for(int l=0;l<e;l++)id[l]=1u<<l;bool leer=true;
            for(u32 c1=0;c1<(1u<<e);c1++){auto A=hebung(U.D,c1,e);if(pw(A,p)!=id)continue;
              for(u32 c2=0;c2<(1u<<e);c2++){auto Bb=hebung(U.T,c2,e);if(mal(Bb,A)!=mal(pw(A,W.r),Bb))continue;if(pw(Bb,m)!=rh(w,id))continue;
                bool erst=true;
                for(u32 c3=0;c3<(1u<<e);c3++){auto Gm=hebung(h.first,c3,e);if(mal(Gm,A)!=mal(pw(A,a),Gm))continue;if(mal(Gm,Bb)!=rh(v,mal(Bb,Gm)))continue;
                  leer=false;if(var==3&&!erst)continue;erst=false;
                  Aufgabe Q{K,p,m,W.r,a,w,v,A,Bb,Gm};
                  // Schritt 1: modulo Z
                  vector<Z> gl(ku);size_t nk=gl.size();size_t nf=0;
                  for(int o=0;o<t;o++)for(int l=0;l<e;l++){vector<u32> u(t,0);u[o]=1u<<l;auto E=Q.fehler(u);if(!nf){nf=E.size();gl.resize(nk+nf*e);}
                    for(size_t q=0;q<nf;q++)for(int b=0;b<e;b++)if(E[q]>>b&1)gl[nk+q*e+b].set(o*e+l);}
                  {auto E=Q.fehler(vector<u32>(t,0));for(u32 x:E)A_ISSE(x==0,"Nullbelegung");}
                  auto Bk=kern<512>(gl,t*e);int l=Bk.size();
                  // Schritt 2: Fehler auf den Hebungen und den zentralen Erzeugern
                  vector<Z> sp;vector<vector<u32>> erz;
                  for(auto&b:Bk){vector<u32> u(t,0);for(int o=0;o<t;o++)for(int x=0;x<e;x++)if(b[o*e+x])u[o]|=1u<<x;erz.push_back(u);}
                  for(int o=0;o<t;o++){vector<u32> u(t,0);u[o]=K.zb;erz.push_back(u);}
                  for(auto&u:erz){auto E=Q.fehler(u);Z b;for(size_t q=0;q<nf;q++){A_ISSE(!(E[q]&K.wm),"Fehler nicht in Z");if(E[q])b.set(q);}sp.push_back(b);}
                  raenge++;
                  // Vollstaendige Aufzaehlung von M^t (nur bei 2^{(e+1)t}<=2^22 und Umgebungsvariable VOLL)
                  long voll=-1;vector<long> vz(Vb.size(),0);
                  if(getenv("VOLL")&&(e+1)*t<=22&&raenge%3==0){voll=0;for(u32 B0=0;B0<(1u<<((e+1)*t));B0++){vector<u32> u(t);for(int o=0;o<t;o++)u[o]=B0>>(o*(e+1))&(2*K.zb-1);
                      bool ok=true;for(auto&k:ku){int f=0;for(int o=0;o<D0;o++)f^=par((u32)((k>>(o*e)).to_ulong()&K.wm)&u[o]);if(f){ok=false;break;}}
                      if(!ok)continue;for(u32 x:Q.fehler(u))if(x){ok=false;break;}if(!ok)continue;
                      for(size_t i=0;i<Vb.size();i++){bool o2=true;for(u32 y:Vb[i].b)for(int o=0;o<D0;o++)if(par(y&u[o]&K.wm))o2=false;if(o2)vz[i]++;}}}
                  for(auto&X:Vb){if(!X.mu)continue;auto s2=sp;size_t q=nf;for(u32 y:X.b)for(int o=0;o<D0;o++,q++)for(size_t i=0;i<erz.size();i++)if(par(y&erz[i][o]&K.wm))s2[i].set(q);
                    A_ISSE(q<=512,"Breite");int rU=rangB<512>(s2);if(voll==0){long z=vz[&X-&Vb[0]];printf("voll: s=%u a=%d w=%u v=%u dim U=%zu l=%d t=%d r_U=%d 2^(l+t-r_U)=%ld gezaehlt %ld\n",K.s,a,w,v,X.b.size(),l,t,rU,1l<<(l+t-rU),z);A_ISSE(z==1l<<(l+t-rU),"Vollzaehlung");}anz[l+t-rU]+=gew*X.mu;
                    // Pruefung ueber Z/4
                    if(pruef>gepr&&zz()%((K.s?3:40))==0){ // Einbettung M -> (Z/4)^e: Basis so, dass genau eine Koordinate C4 ist
                      int l0=K.s?__builtin_ctz(K.s):-1;
                      auto koo=[&](u32 x,vector<int>&aus){ // additive Einbettung: w_l mit s(w_l)=1, l!=l0, durch w_l-w_l0 ersetzen
                        if(l0<0){for(int b=0;b<=e;b++)aus.push_back(2*(x>>b&1));return;}
                        // x = Summe u_l w_l + z ; w_l = w'_l + w_{l0}
                        int c4=0,z=x>>e&1;for(int b=0;b<e;b++)if(x>>b&1)if(K.s>>b&1)c4++;
                        for(int b=0;b<e;b++)if(b!=l0)aus.push_back(2*(x>>b&1));aus.push_back((c4+2*z)%4);};
                      vector<vector<int>> Z4;int ges=0;
                      for(int o=0;o<t;o++)for(int b=0;b<=e;b++){vector<u32> u(t,0);u[o]=1u<<b;auto E=Q.fehler(u);vector<int> z;for(u32 x:E)koo(x,z);
                        for(auto&k:ku){int f=0;if(b<e&&o<D0)f=k[o*e+b];z.push_back(2*f);}
                        for(u32 y:X.b)for(int o2=0;o2<D0;o2++)z.push_back(o2==o&&b<e&&(y>>b&1)?2:0);Z4.push_back(z);}
                      ges=(e+1)*t-ord4(Z4);A_ISSE(ges==l+t-rU,"Kernordnung ueber Z/4");gepr++;if(K.s)geprC4++;
                      for(int q=0;q<20;q++){vector<u32> u(t),u2(t),u3(t);for(int o=0;o<t;o++){u[o]=zz()&(2*K.zb-1);u2[o]=zz()&(2*K.zb-1);u3[o]=K.add(u[o],u2[o]);}
                        auto E1=Q.fehler(u),E2=Q.fehler(u2),E3=Q.fehler(u3);for(size_t i=0;i<nf;i++)A_ISSE(E3[i]==K.add(E1[i],E2[i]),"Additivitaet");addi++;}}
                  }}}}
            if(leer)leerR++;}}}}
    // Nenner |P| 2^{(e+1)d+e+1+f1+f2}
    int ne=(e+1)*d+e+(var==2?0:1)+fV+fW;int mn=min(ne,anz.empty()?ne:anz.begin()->first);i128 z=0;for(auto&x:anz)z+=x.second<<(x.first-mn);
    i128 n=(i128)np<<(ne-mn);if(var==0)A_ISSE(z%n==0,"Beitrag nicht ganz");
    auto&s=S[{fV,fW}];if(s.second==0)s={0,1};s={s.first*n+z*s.second,s.second*n};i128 A=s.first<0?-s.first:s.first,B=s.second;while(B){i128 q=A%B;A=B;B=q;}if(A){s.first/=A;s.second/=A;}}
  for(auto&s:S)if(s.second.first!=0)printf("%d;%d;%d,%d,1;%d,%d,1;%s\n",p,j,d,e,s.first.first,s.first.second,bruch(s.second.first,s.second.second).c_str());
  fprintf(stderr,"p=%d j=%d [%d,%d,1] Modulpaare %ld Systeme %ld leere Hebungsmengen %ld Z/4-Pruefungen %ld (C4: %ld) Additivitaet %ld\n",p,j,d,e,paare,raenge,leerR,gepr,geprC4,addi);
}
