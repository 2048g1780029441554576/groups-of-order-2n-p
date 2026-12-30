"""anfang11b.py P J N : Kontrolle vor der Teilung. Prüft die Anfangsgruppen (N=V elementarabelsch, sigma, tau, c), die wirkung11b.cpp für jedes d=2..N-J anlegt.
Dafür wird die Quelle unverändert gelesen, an zwei Stellen um eine Abfrage ergänzt, in einem Wegwerfordner übersetzt und nach der Anlage der Anfangsgruppen beendet; gezählt wird nichts.
Geprüft wird: jedes angelegte (V,sigma,tau,c) erfüllt die Relationen; sein Typ, nur aus den fertigen Matrizen und c neu bestimmt, kommt kein zweites Mal vor; die Zahl der Typen je
(d, dim V^sigma) ist die Zahl aus der Formel typzahl in gemein11b.py; an den Aufbau ab Schicht 2 (d<=N-J-2) geht genau dieselbe Gruppe weiter. Zusammen: jeder Anfangstyp genau einmal."""
import sys,os,subprocess,tempfile
from gemein11b import *
TYP=r'''// Kennzahlen, alle unter Isomorphie unverändert und zusammen vollständig (Satz 3): dim V^sigma; Vielfachheiten der bewegten Typen bis auf gemeinsame Potenz; Ränge von (tau+1)^k auf V^sigma;
// Lage von c: 0, wenn c im Bild der Norm von V^sigma liegt, sonst 1+max{h : c in (tau+1)^h V^sigma}.
static set<vector<int>> TYPEN;
static void typ_pruefen(const Grp&G){ int d=G.d; vector<u16> S(G.sg,G.sg+d),T(G.ta,G.ta+d); auto hoch=[&](const vector<u16>&M,int k,u16 v){while(k--)v=vm(M.data(),v);return v;};
  for(int k=0;k<d;k++){u16 e=1<<k;CHECK(hoch(S,P,e)==e&&hoch(T,Q,e)==e&&vm(T.data(),S[k])==hoch(S,Rr,T[k]));} CHECK(vm(S.data(),G.c)==G.c&&vm(T.data(),G.c)==G.c);
  auto rang=[&](const vector<u16>&v){Ech<u64> e;for(u16 x:v)e.add(x);return (int)e.r.size();};
  vector<pair<u128,u128>> g;for(int k=0;k<d;k++)g.push_back({(u128)(S[k]^(1<<k)),(u128)1<<k}); vector<u16> F;for(u128 x:kern(g))F.push_back((u16)x);
  vector<int> t{d,(int)F.size()};CHECK(G.fix.size()==1&&G.fix[0]==(int)F.size()&&G.lay==vector<int>{d}&&(int)F.size()<d);
  const auto&I=idemp();int n=I.size(),f=1;{int y=2%P;while(y!=1){y=2*y%P;f++;}} int u=(P-1)/n;CHECK(u%f==0); vector<int> mu;
  for(u128 q:I){vector<u16> b;for(int k=0;k<d;k++){u16 v=0,y=1<<k;for(int i=0;i<P;i++){if(q>>i&1)v^=y;y=vm(S.data(),y);}b.push_back(v);}int r=rang(b);CHECK(r%u==0);mu.push_back(r/u);}
  vector<int> best;for(int i=1;i<P;i++){vector<int> m(n,-1);for(int o=0;o<n;o++)for(int z=0;z<n;z++)if(zpot(I[o],i)==I[z])m[z]=mu[o];best=max(best,m);}
  int s=0;for(int x:best){CHECK(x>=0);s+=x*u;}CHECK(s+t[1]==d);t.insert(t.end(),best.begin(),best.end());
  auto in=[&](const vector<u16>&v,u16 x){Ech<u64> e;for(u16 y:v)e.add(y);return e.in(x);}; vector<u16> B=F,N;for(u16 x:F){u16 v=0;for(int l=0;l<Q;l++)v^=hoch(T,l,x);N.push_back(v);}
  int lage=0;bool frei=!in(N,G.c);for(int h=0;h<=Q;h++){t.push_back(rang(B));if(frei&&in(B,G.c))lage=h+1;for(u16&x:B)x^=vm(T.data(),x);}CHECK(t.back()==0);t.push_back(lage); CHECK(TYPEN.insert(t).second);printf("TYP %d %d\n",d,t[1]);}'''
def ersetze(s,a,b):pruefe(s.count(a)==1,'Stelle in der Quelle nicht genau einmal vorhanden:',a);return s.replace(a,b)
def main():
    pruefe(len(sys.argv)==4,__doc__);p,j,n=map(int,sys.argv[1:4]);pruefe(n-j>=2,'n-j muss mindestens 2 sein')
    with open(QUELLE) as g:s=g.read()
    k=sha(QUELLE);s=ersetze(s,'static void anfang(){\n',TYP+'static void anfang(){\n');s=ersetze(s,'zaehle(G.lay,G.fix,0,0,1); if(d==MT)continue;','zaehle(G.lay,G.fix,0,0,1); typ_pruefen(G); if(d==MT)continue;')
    s=ersetze(s,'            prozess(*g,C,A);delete g; }','            CHECK(g->m==G.m&&g->d==d&&g->lay==G.lay&&g->fix==G.fix&&g->c==G.c&&equal(G.sg,G.sg+d,g->sg)&&equal(G.ta,G.ta+d,g->ta));printf("WEITER %d %d\\n",d,G.fix[0]);delete g; }')
    s=ersetze(s,'  anfang();\n','  anfang(); CHECK(!fflush(stdout)&&!ferror(stdout)); fclose(KDAT); return 0;\n')
    with tempfile.TemporaryDirectory() as W:
        q=os.path.join(W,'anfang.cpp');b=os.path.join(W,'anfang')
        with open(q,'w') as g:g.write(s)
        r=subprocess.run(['g++','-O1','-std=c++20','-fopenmp','-DKENNUNG="'+k+'"','-o',b,q],stdin=subprocess.DEVNULL,capture_output=True,text=True);pruefe(r.returncode==0,'Übersetzen misslungen',r.stderr[-300:])
        ges=0
        for d in range(2,n-j+1):
            r=subprocess.run([b]+[str(x) for x in (p,j,n,300000,d,0,1,0,os.path.join(W,'ids'))],stdin=subprocess.DEVNULL,capture_output=True,text=True,env=dict(os.environ,OMP_NUM_THREADS='1'))
            pruefe(r.returncode==0,'Anfangsgruppe falsch oder doppelt: d =',d,r.stderr.strip()[-200:]);L=r.stdout.split('\n');pruefe(L[0].startswith('# KOPF ') and L[-1]=='','Ausgabe unvollständig');z={'TYP':{},'WEITER':{}}
            for x in L[1:-1]:t,e,a=x.split();pruefe(int(e)==d,'falsches d');a=int(a);z[t][a]=z[t].get(a,0)+1
            s={a:x for a in range(d) if (x:=typzahl(p,j,d,a))};pruefe(z['TYP']==s,'Anfangstypen: d =',d,'angelegt',z['TYP'],'Formel',s);pruefe(z['WEITER']==(s if d<=n-j-2 else {}),'weitergereicht: d =',d,z['WEITER'],'erwartet',s if d<=n-j-2 else {});ges+=sum(s.values())
    print(f'p={p} j={j} n={n}: {ges} Anfangstypen für d=2..{n-j}, paarweise verschieden, Zahl je (d, dim V^sigma) nach Formel. Quelle {k}')
if __name__=='__main__':
    try:main()
    except Fehler as e:print('ABBRUCH',e,file=sys.stderr);sys.exit(1)
