// Satz 3.14: Beitrag der Modulpaare zu b_0 beim Profil [d,e,1]; Aufruf: satz314 p d e [variante]
// variante 0 = Formel (19); 1 = ohne E (nur J); 2 = ohne J (beides Falschproben)
// 4 = Elternzahl [d,e] (ohne Kopplung, kubische Gleichung, Fasergewicht); 5 = getrennte Untergruppen, Summe ueber alle relativen Potenzen (Rechnung 3.19)
#include "w5.hpp"
int main(int c,char**v){int p=atoi(v[1]),d=atoi(v[2]),e=atoi(v[3]),var=c>4?atoi(v[4]):0;Welt W(p,0);int D0=d*(d+1)/2;A_ISSE(D0*e<=128,"q");
  map<pair<int,int>,pair<i128,i128>> S;auto VV=W.alle(d),WW=W.alle(e);set<vector<int>> da;long paare=0;
  for(auto&V:VV)for(auto&U:WW){int bv=0;for(int x:V.typ)bv+=x;if(!bv)continue;int bw=0;for(int x:U.typ)bw+=x;
    // Normalform unter gemeinsamer Potenz
    vector<int> best;for(int a=1;a<p;a++){int k=W.rep.size();vector<int> t(2*k);for(int i=0;i<k;i++){int n=W.klasse(W.rep[i]*a%p);t[n]=V.typ[i];t[k+n]=U.typ[i];}if(best.empty()||t<best)best=t;}
    u64 nenner5=0;
    if(var==5){ // V und U je fuer sich bis auf Potenz, danach alle k; Nenner = Produkt der Normalisatorordnungen
      auto eigen=[&](const vector<int>&T){vector<int> b;for(int a=1;a<p;a++){int k=W.rep.size();vector<int> t(k);for(int i=0;i<k;i++)t[W.klasse(W.rep[i]*a%p)]=T[i];if(b.empty()||t<b)b=t;}return b==T;};
      if(!eigen(V.typ)||!eigen(U.typ))continue;}
    else if(!da.insert(best).second)continue;
    paare++;int kmax=(var==5&&bw)?p-1:1;
    for(int kk=1;kk<=kmax;kk++){Modul U0=U;Modul Uk=U;Uk.D=mpow(U0.D,kk);Modul&U=Uk;
    if(var==5){u64 x=0,y=0;for(int a=1;a<p;a++){x+=wechsel(V,a).size();if(bw)y+=wechsel(U,a).size();}if(!bw)y=wechsel(U,1).size();nenner5=x*y;}
    vector<vector<Mat>> G(p),H(p);u64 np=0;for(int a=1;a<p;a++){G[a]=wechsel(V,a);H[a]=wechsel(U,a);np+=G[a].size()*H[a].size();}
    if(var==5){np=nenner5;}
    // Zaehler mit gemeinsamem Faktor 2^e
    i128 z=0;
    for(int a=1;a<p;a++){auto KG=klassen(G[a],G[1]),KH=klassen(H[a],H[1]);
      for(auto&g:KG)for(auto&h:KH){auto Lk=var==4?vector<Kopplung>{Kopplung{0,vector<u32>(d,0)}}:kopplungen(d,e,{{V.D,U.D},{g.first,h.first}});if(Lk.empty())continue;
        auto R=verband(e,{transp(U.D),transp(h.first)});auto sD=sym2(V.D),sg=sym2(g.first);
        // Vertauschungsgleichungen: fuer jede Zeile y=Basisform l: (l q) D_Q = l D' q -> D^*(q_l)=sum_k D'[k]_l q_k
        vector<bitset<128>> gl;auto vert=[&](const vector<bitset<64>>&s2,const Mat&Y){Mat t=transp(Y);for(int l=0;l<e;l++)for(int b=0;b<D0;b++){bitset<128> r;for(int x=0;x<D0;x++)if(s2[x][b])r.flip(x*e+l);for(int k=0;k<e;k++)if(t[l]>>k&1)r.flip(b*e+k);if(r.any())gl.push_back(r);}};
        vert(sD,U.D);vert(sg,h.first);
        for(auto&L:Lk){auto g2=gl;auto ku=kubisch<128>(d,e,L);g2.insert(g2.end(),ku.begin(),ku.end());auto B=kern<128>(g2,D0*e);if(B.empty())continue;
          vector<bitset<64>> Hz;
          if(var!=2)for(int w=0;w<e;w++)for(int l=0;l<d;l++){bitset<64> b;for(int i=0;i<d;i++)if(L.B[i]>>w&1)b.flip(paarnr(max(i,l),min(i,l)));if(L.s>>w&1)b.flip(paarnr(l,l));Hz.push_back(b);}
          for(int x=0;x<D0;x++){auto b=sD[x];b.flip(x);Hz.push_back(b);b=sg[x];b.flip(x);Hz.push_back(b);}
          auto An=kern<64>(Hz,D0);int f0=An.size(); // Funktionale, die auf H verschwinden
          i128 t=0;
          for(u32 y=0;y<(var==1||var==4?1u:1u<<e);y++){ // yq in H
            vector<bitset<64>> F;for(auto&n:An){bitset<64> r;for(size_t j=0;j<B.size();j++){int w=0;for(int x=0;x<D0;x++)if(n[x])for(int l=0;l<e;l++)if(y>>l&1)w^=(int)B[j][x*e+l];if(w)r[j]=1;}F.push_back(r);}
            for(auto&X:R){if(!X.mu)continue;auto F2=F;for(u32 u:X.b)for(int x=0;x<D0;x++){bitset<64> r;for(size_t j=0;j<B.size();j++){int w=0;for(int l=0;l<e;l++)if(u>>l&1)w^=(int)B[j][x*e+l];if(w)r[j]=1;}F2.push_back(r);}
              A_ISSE(B.size()<=64,"Loesungen");int dim=B.size()-rangB<64>(F2);t+=(i128)X.mu*(((i128)1<<dim)-1);}}
          if(var==1||var==4)t<<=e; // Gewicht 2^{f0} statt 2^{f0-e}*Anzahl y
          z+=(var==4?t:(t<<f0))*(i128)g.second*(i128)h.second;}}}
    auto&s=S[{d-bv*W.f,e-bw*W.f}];if(s.second==0)s={0,1};i128 n=(i128)np<<e;
    // Beitrag je Modulpaar muss ganz sein
    if(var==0||var==4)A_ISSE(z%n==0,"Beitrag nicht ganz");
    s={s.first*n+z*s.second,s.second*n};{i128 a=s.first<0?-s.first:s.first,b=s.second;while(b){i128 c=a%b;a=b;b=c;}if(a){s.first/=a;s.second/=a;}}
    }}
  for(auto&s:S)if(s.second.first!=0)printf(var==4?"%d;0;%d,%d;%d,%d;%s\n":"%d;0;%d,%d,1;%d,%d,1;%s\n",p,d,e,s.first.first,s.first.second,bruch(s.second.first,s.second.second).c_str());
  fprintf(stderr,"p=%d [%d,%d,1] Modulpaare %ld\n",p,d,e,paare);
}
