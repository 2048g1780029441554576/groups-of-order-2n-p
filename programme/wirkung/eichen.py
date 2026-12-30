"""Vergleicht Ausgaben von wirkung mit daten/eichung/soll_*.csv nach Profil und festen Punkten. Aufruf: eichen.py P J DATEI [NMAX]"""
import sys,os,glob
D='./daten/eichung/'
P,J,f=int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]
ist={}
for z in open(f):
    if z[0] in '#\n':continue
    o,t,a,b,n=z.strip().split(';');ist[int(o),a,b]=int(n)
ords={o for o,_,_ in ist};gut=True
for o in sorted(ords):
    s=next((q for q in (f'{D}soll_{o}.csv','./daten/wirkung/soll/soll_%d.csv'%o) if os.path.exists(q)),'')
    if not s:continue
    soll={}
    for z in open(s):
        x=z.strip().split(';')
        if x[1]==f'H{2**J}':soll[o,x[2],x[3]]=soll.get((o,x[2],x[3]),0)+int(x[4])
    i={k:v for k,v in ist.items() if k[0]==o}
    fehl=[(k,soll.get(k,0),i.get(k,0)) for k in sorted(set(soll)|set(i)) if soll.get(k,0)!=i.get(k,0)]
    print(f'p={P} H{2**J} Ordnung {o}: Soll {sum(soll.values())}, Ist {sum(i.values())}, Zeilen {len(i)}, Abweichungen {len(fehl)}')
    for k,a,b in fehl[:12]:print('   ',k[1],'|',k[2],'Soll',a,'Ist',b)
    gut&=not fehl
print('ALLES GLEICH' if gut else 'ABWEICHUNG')
