"""Alle M4-Kontrollen. Die gemeinsamen Zielzeilen werden nur in M3 addiert."""
from vergleich import compare,D,out,csv,Path
from kerntest import check
import hashlib
def main():
    assert __debug__
    src=D/'eigen.csv'
    checksum=(D/'eigen.sha256').read_text().split()[0]
    assert hashlib.sha256(src.read_bytes()).hexdigest()==checksum
    results=compare()
    raw=[(int(n),int(j),q,int(v),w) for n,j,q,v,w in list(csv.reader(src.open(),delimiter=';'))[1:]]
    assert len(raw)==len(results) and all(results[n,j,q]==(v,w) for n,j,q,v,w in raw)
    for r in range(8):check(r)
    rows=[]
    for n,j,q,v,w in raw:
        p=tuple(map(int,q.split(',')))
        paths=[w]
        if n-j<=7:paths.append('Kern und äußere Wirkung')
        if len(p)==2:paths.append('M3 Birkhoff')
        elif p[1]==1:paths.append('M3 Burnside')
        elif len(p)==3:paths.append('M3 affine Gleichungen auf Q/E')
        else:paths.append('M3 ANUPQ')
        if 3<=n<=7:paths.append('AutPGrp direkt')
        rows.append([n,f'B{j}',q,v,'bestätigt',' + '.join(paths)])
    with (D/'bestaetigt.csv').open('w') as f:
        t=csv.writer(f,delimiter=';',lineterminator='\n')
        t.writerow(['n','Teil','Profil','Anzahl','Status','Weg'])
        t.writerows(rows)
    print(len(rows),'bestätigte Profil-Ziel-Paare, davon',sum(r[3]==0 for r in rows),'Nullen')
    seen=set()
    for path in ['ergebnisse/marke.csv','ergebnisse/rahmen.csv']:
        for n,t,p,v,s,w in list(csv.reader(open(path),delimiter=';'))[1:]:
            k=(n,t,p)
            assert k not in seen and s=='bestätigt' and int(v)>=0 and w
            seen.add(k)
    print('Ergebnisdateien disjunkt',len(seen))
if __name__=='__main__':main()
