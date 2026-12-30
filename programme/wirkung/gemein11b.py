"""gemein11b.py : gemeinsame Prüfungen für lauf11b.py, klasse2b.py, teile11b.py, zusammen11b.py. Keine assert-Anweisungen, damit auch python3 -O alles prüft.
Laufplan (JSON, im Laufordner plan_p<P>_j<J>.json): programm, kennung (SHA-256 der Quelle), schalter, binaer (SHA-256 des Programms), p, j, n, schwelle, probe=0, d={d:T}."""
import hashlib,json,math,os,re,subprocess
HIER=os.path.dirname(os.path.abspath(__file__));PROG=os.path.join(HIER,'wirkung11b');QUELLE=os.path.join(HIER,'wirkung11b.cpp')
class Fehler(Exception):pass
def pruefe(ok,*text):
    if not ok:raise Fehler(' '.join(map(str,text)))
def sha(f):
    h=hashlib.sha256()
    with open(f,'rb') as g:
        while b:=g.read(1<<20):h.update(b)
    return h.hexdigest()
def programm():
    pruefe(os.access(PROG,os.X_OK),'Programm fehlt:',PROG,'(bau11b.sh)')
    r=subprocess.run([PROG,'--kennung'],capture_output=True,text=True);pruefe(r.returncode==0,'Kennung nicht lesbar');k,s=r.stdout.split()
    pruefe(k==sha(QUELLE),'Programm passt nicht zur Quelle, bitte bau11b.sh');pruefe(s=='normal','Programm mit Sonderschaltern übersetzt:',s)
    return dict(programm='wirkung11b',kennung=k,schalter=s,binaer=sha(PROG))
def mache_plan(p,j,n,schwelle,ds):
    m=n-j;pruefe(sorted(ds)==list(range(2,m+1)),'Laufplan braucht jedes d von 2 bis',m,'genau einmal, ist',sorted(ds));pruefe(all(t>=1 for t in ds.values()),'T>=1 nötig')
    return dict(programm(),p=p,j=j,n=n,schwelle=schwelle,probe=0,d={str(d):ds[d] for d in sorted(ds)})
def lies_plan(f):
    with open(f) as g:q=json.load(g)
    pruefe(set(q)=={'programm','kennung','schalter','binaer','p','j','n','schwelle','probe','d'},'Laufplan unvollständig',f)
    pruefe(q['probe']==0 and q['schalter']=='normal' and q['programm']=='wirkung11b','kein regulärer Laufplan',f)
    pruefe([int(d) for d in q['d']]==list(range(2,q['n']-q['j']+1)) and all(isinstance(t,int) and t>=1 for t in q['d'].values()),'Laufplan: d-Liste falsch',f)
    return q
def name(q,d,k):return f"w_p{q['p']}_j{q['j']}_d{d}_{k}_{q['d'][str(d)]}"
def zahl(t):
    pruefe(re.fullmatch('0|[1-9][0-9]*',t),'keine Zahl:',t);return int(t)
def liste(t):
    r=tuple(zahl(x) for x in t.split(','));pruefe(r,'leere Liste');return r
def zeile(z,p,j): # Ordnung;Typ;Profil;feste Punkte;Anzahl streng lesen -> (n,Profil,Fix),Anzahl
    x=z.split(';');pruefe(len(x)==5,'Zeile falsch:',z);o,a,f,c=zahl(x[0]),liste(x[2]),liste(x[3]),zahl(x[4])
    pruefe(x[1]==f'H{1<<j}','Typ falsch:',z);n=sum(a)+j;pruefe(o==p<<n,'Ordnung passt nicht zum Profil:',z);pruefe(len(a)==len(f) and all(s>=1 and 0<=g<=s for s,g in zip(a,f)) and c>0,'Profil oder Anzahl falsch:',z)
    pruefe(f[0]<a[0],'sigma trivial auf V:',z);return (n,a,f),c
# ---- Sollwerte, die ohne die Aufzählung in wirkung11b.cpp gewonnen sind
def einheit(p,j): # kleinste Dimension eines Moduls mit nichttrivialem sigma: Ordnung von <2,r> in der zyklischen Gruppe (Z/p)^*
    f=1;y=2%p
    while y!=1:y=2*y%p;f+=1
    return math.lcm(f,1<<j)
def typzahl(p,j,d,a):
    """Zahl der elementarabelschen Typen (V,sigma,tau,c) mit dim V=d, dim V^sigma=a<d: Vielfachheiten der (p-1)/u bewegten Typen bis auf gemeinsame Potenz (Burnside für die
    zyklische Vertauschung) mal Summe über die Partitionen von a in Teile <=2^j von 1+Zahl der verschiedenen Teile <2^j (Wahl von c)."""
    u=einheit(p,j);q=1<<j
    if (d-a)%u or a>=d:return 0
    b=(d-a)//u;n=(p-1)//u;s=0
    for i in range(n):
        c=math.gcd(i,n);l=n//c
        if b%l==0:s+=math.comb(b//l+c-1,c-1)
    pruefe(s%n==0,'Typzahl nicht ganz')
    def part(r,m):
        if r==0:yield ();return
        for x in range(min(r,m),0,-1):
            for y in part(r-x,x):yield (x,)+y
    return s//n*sum(1+len({x for x in y if x<q}) for y in part(a,q))
def klasse2_leer(p,j,n):
    """Klasse 2 mit |N|=2^(n-j) ist für n-j<=u leer: d>=u, sonst wäre sigma trivial, und dazu mindestens eine Dimension in Schicht 2.
    Für j>=1 (und p=3, j=0) gilt auch die Umkehrung, siehe bericht_wirkung.md, Abschnitt 31."""
    return n-j<=einheit(p,j)
def schluessel_p3(n):
    """p=3, j=0: genau diese (d,e),(a,a2) kommen in Klasse 2 der Ordnung 2^n*3 vor. S^2(V*) hat für V=F4^b+F2^a genau x=a(a+1)/2+b^2 triviale und y=(d(d+1)/2-x)/2 bewegte
    einfache Summanden; jeder Quotient der Dimension e=a2+2k mit a2<=x, k<=y ist möglich."""
    S=set()
    for d in range(2,n):
        e=n-d
        for b in range(1,d//2+1):
            a=d-2*b;x=a*(a+1)//2+b*b;y=(d*(d+1)//2-x)//2
            S|={(n,(d,e),(a,e-2*k)) for k in range(min(y,e//2)+1) if e-2*k<=x}
    return S
def kopf(z):
    x=z.split();pruefe(x[:2]==['#','KOPF'],'erste Zeile ist kein KOPF:',z[:80]);r=dict(y.split('=',1) for y in x[2:]);pruefe(len(r)==len(x)-2,'KOPF doppelt belegt');return r
def lies_teil(q,d,k,ordner,datei=None,kennungen=None):
    """prüft eine Teildatei gegen den Laufplan und in sich; liefert Zeilen, KIND, FOLGE, SOLL, Kennungen (bytes)"""
    p,j,n=q['p'],q['j'],q['n'];T=q['d'][str(d)];f=datei or os.path.join(ordner,name(q,d,k)+'.txt');kf=kennungen or f[:-4]+'.ids'
    pruefe(os.path.isfile(f),'Teil fehlt:',f);pruefe(os.path.isfile(kf),'Kennungsdatei fehlt:',kf)
    with open(f) as g:t=g.read()
    pruefe(t.endswith('\n'),'Datei bricht ab:',f);L=t[:-1].split('\n');K=kopf(L[0])
    soll=dict(programm=q['programm'],kennung=q['kennung'],schalter=q['schalter'],p=p,j=j,n=n,schwelle=q['schwelle'],d=d,k=k,T=T,probe=0)
    pruefe(K=={a:str(b) for a,b in soll.items()},'KOPF passt nicht zum Laufplan:',f,{a:(K.get(a),str(b)) for a,b in soll.items() if K.get(a)!=str(b)})
    Z={};kind={};S=[];w={}
    for z in L[1:]:
        if not z.startswith('#'):
            s,c=zeile(z,p,j);pruefe(s not in Z,'Schlüssel doppelt:',f,z);pruefe(s[1][0]==d and s[0]<=n,'d oder Ordnung falsch:',f,z);pruefe(not(len(s[1])==2 and s[0]==n),'Klasse 2 der Zielordnung gehört nicht hierher:',f,z);Z[s]=c;continue
        x=z.split();t1=x[1] if len(x)>1 else '';laenge={'KIND':4,'FOLGE':4,'SOLL':5,'IST':5,'GEBAUT':3}.get(t1);pruefe(laenge is None or len(x)==laenge,'Zeile falsch:',f,z)
        if t1=='KIND':a=liste(x[2]);pruefe(a not in kind,'KIND doppelt:',f);kind[a]=zahl(x[3])
        elif t1=='SOLL':pruefe(zahl(x[2])==len(S),'SOLL-Liste falsch:',f);S.append((zahl(x[3]),x[4]))
        elif laenge:pruefe(t1 not in w,t1,'doppelt:',f);w[t1]=(zahl(x[2]),x[3]) if t1=='FOLGE' else (zahl(x[2]),zahl(x[3]),x[4]) if t1=='IST' else zahl(x[2])
        else:pruefe(t1.startswith('n=') or t1 in ('ACHTUNG','ENDE'),'unerwartete Zeile (auch OFFEN):',f,z)
    pruefe(all(x in w for x in ('FOLGE','IST','GEBAUT')),'Schlusszeilen fehlen:',f);folge=w['FOLGE'];geb=w['GEBAUT'];pruefe(w['IST'][0]==k,'IST falsch:',f);ist=w['IST'][1:]
    e={}
    for (m,_,_),c in Z.items():e[m]=e.get(m,0)+c
    # Die ganze Datei muss Zeichen für Zeichen aus den gelesenen Zahlen wieder entstehen: Reihenfolge, Ordnungssummen, ACHTUNG- und ENDE-Zeile eingeschlossen.
    neu=[L[0]]+[f"{p<<m};H{1<<j};{','.join(map(str,a))};{','.join(map(str,b))};{c}" for (m,a,b),c in sorted(Z.items(),key=lambda s:s[0][1]+(-1,)+s[0][2])]
    neu+=[f'# n={m} Ordnung {p<<m}: Summe H{1<<j} = {e[m]}' for m in sorted(e)]+[f"# KIND {','.join(map(str,a))} {c}" for a,c in sorted(kind.items())]+[f'# ACHTUNG Klasse 2 mit |N|=2^{n-j} ist hier nicht gezählt',f'# FOLGE {folge[0]} {folge[1]}']
    neu+=[f'# SOLL {r} {a} {b}' for r,(a,b) in enumerate(S)]+[f'# IST {k} {ist[0]} {ist[1]}',f'# GEBAUT {geb}',f'# ENDE zeilen={len(Z)} summe={sum(Z.values())}']
    pruefe(L==neu,'Datei hat nicht den vollständigen erwarteten Inhalt:',f,next(((i+1,x,y) for i,(x,y) in enumerate(zip(L,neu)) if x!=y),('Zeilenzahl',len(L),len(neu))))
    pruefe(max(e.values(),default=0)<1<<63,'Zähler zu nah am Überlauf')
    t={b[0]:c for (_,a,b),c in Z.items() if len(a)==1};s={a:x for a in range(d) if (x:=typzahl(p,j,d,a))};pruefe(t==s,'Anfangstypen unvollständig (dim V^sigma: Zahl):',f,'gezählt',t,'Formel',s)
    pruefe(len(S)==T and folge[0]==sum(a for a,_ in S) and [a for a,_ in S]==[(folge[0]-r+T-1)//T for r in range(T)],'SOLL-Zahlen passen nicht zur Folge:',f)
    pruefe(ist==S[k],'verfolgte Kandidaten sind nicht die erwarteten:',f,'erwartet',S[k],'fertig',ist)
    with open(kf,'rb') as g:B=g.read()
    pruefe(len(B)==16*ist[0] and hashlib.sha256(B).hexdigest()==S[k][1],'Kennungsdatei passt nicht zu SOLL:',kf)
    pruefe(sum(kind.values())==ist[0],'KIND-Summe ungleich Zahl der fertigen Kandidaten:',f)
    b=ist[0]+sum(c for (m,a,_),c in Z.items() if len(a)>=3 and m<n);pruefe(geb==b,'Bilanz falsch:',f,'GEBAUT',geb,'erwartet',b)
    return Z,kind,folge,S,B
