"""Instrumentierung vor der Teilung. Fehlerfall vor dem Beginn von Klasse zwei in eigener Kopie."""
import shutil
from pathlib import Path
assert __debug__
D=Path('daten/marke/l9')
P=D/'test/programme/wirkung'
def ersetze(s,p,q):
    assert s.count(p)==1,p
    return s.replace(p,q)
s=(P/'wirkung11b.cpp').read_text()
# Der Ausgang der ersten Stufe geht vor der Bildung einer Kennung an Python.
t=ersetze(s,'  Zufall schutz; Kenn id=kennung(G,F,e,s1);',r'''
  CHECK(G.d==DWAHL && G.lay.size()==1);
  const u16 dim[4]={u16(G.d),u16(F.s),u16(s1),u16(G.c)};
  CHECK(fwrite(dim,2,4,stdout)==4 && fwrite(&e,8,1,stdout)==1);
  for(int x=0;x<G.d;x++){u16 col[2]={u16(G.sg[x]),u16(G.ta[x])};CHECK(fwrite(col,2,2,stdout)==2);}
  CHECK(fwrite(F.Y.data(),8,F.s,stdout)==(size_t)F.s);
  return;
  Zufall schutz; Kenn id=kennung(G,F,e,s1);''')
t=ersetze(t,'  anfang();','  anfang(); CHECK(!fflush(stdout)&&!ferror(stdout)&&!fclose(KDAT));return 0;')
(D/'spur.cpp').write_text(t)
# Ein Rechenfehler beim Starttyp. Die Ausgabe und alle Kontrollen bleiben unverändert.
B=D/'fehler/programme/wirkung'
B.mkdir(parents=True,exist_ok=True)
for f in ('lauf11b.py','gemein11b.py','bau11b.sh','teile11b.py','zusammen11b.py','klasse2_hj.py'):
    shutil.copy(P/f,B)
(B.parent.parent/'ergebnisse').mkdir(exist_ok=True)
shutil.copy(D/'test/ergebnisse/wirkung.csv',B.parent.parent/'ergebnisse')
s=ersetze(s,'          zaehle(G.lay,G.fix,0,0,1);',r'''
          if(auto modus=getenv("L9_TEST")){
            if(string(modus)=="vor" && d==4 && a==0)continue;
            if(string(modus)=="end" && d==MT && a==0)continue;
          }
          zaehle(G.lay,G.fix,0,0,1);''')
(B/'wirkung11b.cpp').write_text(s)
