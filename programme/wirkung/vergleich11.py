"""vergleich11.py ZUSAMMEN ALT : Zeilen aus teile11.py gegen eine Ausgabe von wirkung (ohne Klasse 2 der größten Ordnung)."""
import sys
g=lambda f:{tuple(l.strip().split(';')[:4]):int(l.split(';')[4]) for l in open(f) if l.strip() and l[0]!='#'}
a=g(sys.argv[1]);b=g(sys.argv[2]);m=max(int(k[0]) for k in b);b={k:v for k,v in b.items() if not(int(k[0])==m and k[2].count(',')==1)}
f=[(k,a.get(k),b.get(k)) for k in sorted(set(a)|set(b)) if a.get(k)!=b.get(k)]
print(sys.argv[1].split('/')[-1],len(b),'Zeilen, Abweichungen',len(f),f[:5]);sys.exit(len(f)>0)
