"""Neuer Aufruf der Kopien der Klasse-2-Zähler. Vergleich der vollständigen Schlüssel."""
from pathlib import Path
import csv, subprocess, sys
assert __debug__
D=Path('daten/marke/l9').resolve()
O=D/'test'
W=O/'programme/wirkung'
def ref(n,p,j):
    f=O/'ergebnisse'/('wirkung11.csv' if n==11 and p==3 else 'wirkung.csv')
    r={}
    for z in csv.DictReader(f.open(),delimiter=';'):
        if (int(z['n']),z['Teil'])!=(n,f'H{j} p={p}') or z['Profil']=='SUMME':continue
        a,b=z['Profil'].split('|')
        if a.count(',')==1:
            assert (a,b) not in r
            r[a,b]=int(z['Anzahl'])
    return r
def check(n,p,j,rows):
    actual={}
    for row in rows:
        ord_,typ,a,b,x=row.split(';')
        assert (ord_,typ)==(str(p<<n),f'H{1<<j}') and (a,b) not in actual
        actual[a,b]=int(x)
    assert actual==ref(n,p,j),(n,p,j,actual,ref(n,p,j))
    print(p,j,n,len(actual),sum(actual.values()),flush=True)
def main():
    j,L,H=map(int,sys.argv[1:]);p=3
    if not j:
        # Der unveränderte Zähler benutzt fest vier Arbeiter. Nur Poolgröße verkleinern.
        a=(W/'klasse2_h0.py').read_text()
        assert a.count('Pool(4)')==1
        z=D/'h0_ein.py';z.write_text(a.replace('Pool(4)','Pool(1)'))
        raw=subprocess.check_output([sys.executable,'-B',z,*map(str,range(L,H+1))],text=True).splitlines()
        for n in range(L,H+1):
            rows=[r for r in raw if r.startswith(str(p<<n)+';')]
            check(n,p,j,rows)
            if n==11:
                assert sorted(rows)==sorted((D/'stand/klasse2b_p3_j0.txt').read_text().splitlines()[1:-1])
    else:
        for n in range(L,H+1):
            f=D/f'n{n}/klasse2b_p3_j1.txt'
            if not f.exists():
                subprocess.run([sys.executable,'-B',W/'klasse2b.py','3','1',str(n),f.parent],check=True)
            rows=f.read_text().splitlines()[1:-1]
            check(n,p,j,rows)
            if n==11:assert rows==(D/'stand/klasse2b_p3_j1.txt').read_text().splitlines()[1:-1]
if __name__=='__main__':main()
