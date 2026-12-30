"""Einen Grundtyp vor der Übergabe an den Gruppenzähler verdoppeln."""
from pathlib import Path
import shutil
D=Path('daten/marke/l9')
P=D/'test/programme/wirkung'
B=D/'doppelt/programme/wirkung'
B.mkdir(parents=True,exist_ok=True)
for f in ('lauf11b.py','gemein11b.py','bau11b.sh','teile11b.py','zusammen11b.py','klasse2_hj.py','klasse2b.py'):
    shutil.copy(P/f,B)
(B.parent.parent/'ergebnisse').mkdir(exist_ok=True)
shutil.copy(D/'test/ergebnisse/wirkung.csv',B.parent.parent/'ergebnisse')
s=(P/'wirkung11b.cpp').read_text()
a='          zaehle(G.lay,G.fix,0,0,1);'
assert s.count(a)==1
s=s.replace(a,r'''
          if(d==MT-1 && a==1 && getenv("L9_DOPPELT")){
            fprintf(stderr,"d=%d a=%d kc=%d vorher=%d nachher=0\n",d,a,kc,G.c);
            G.c=0;
          }
'''+a)
(B/'wirkung11b.cpp').write_text(s)
s=(P/'klasse2_h0.py').read_text().replace('Pool(4)','Pool(1)')
(B/'klasse2_h0.py').write_text(s.replace('if v:print(', 'if v and d==n-1 and __import__("os").getenv("L9_ERFOLG"):return\n                        if v:print('))
