"""M1-Klassen bei n=11 und separate Kontrolldaten der Klasse 4."""
from export import D, Path, check, fmt, write_csv, weg, csv, sums
from decimal import Decimal
rows=check(11)
ref={p:int(x) for n,t,p,x,status,w in list(csv.reader(open('ergebnisse/rahmen.csv'),delimiter=';'))[1:]
     if n=='11' and t=='B1' and p.count(',')==3}
def data(p):
    if len(p)<4 or p[1]==1:return ['bestätigt',weg(p)]
    method='Fall I/II' if p[2]==1 else 'Vier-Schicht-Kollektor'
    if fmt(p) in ref:
        assert ref[fmt(p)]==rows[p][1]
        return ['bestätigt',method+' und M4']
    return ['vorläufig',method]
cols=['n','Teil','Profil','Anzahl','Status','Weg']
allrows=[[11,'B1',fmt(p),b,*data(p)] for p,(a,b) in sorted(rows.items(),key=lambda z:(len(z[0]),z[0])) if len(p)<=4]
write_csv(D/'elf.csv',cols,allrows)
dest=Path('ergebnisse/marke.csv')
old=list(csv.reader(dest.open(),delimiter=';'))
assert old[0]==cols and sum(r[0:2]==['10','B1'] for r in old[1:])==22
write_csv(dest,cols,[r for r in old[1:] if r[:2]!=['11','B1']]+[r for r in allrows if r[2].count(',')<3])
print('| Klasse | unmarkiert | B₁ |')
print('|---|---:|---:|')
for c in range(1,5):
    a,b=sums(rows,c)
    print(f'| {c} | {a} | {b} |')
print('Summe Klassen 1 bis 3',sum(b for p,(a,b) in rows.items() if len(p)<4))
times=[p.read_text().split() for p in D.glob('zeit_*_11_11_0')]
assert len(times)==9
print('CPU-s',sum(Decimal(u)+Decimal(s) for u,s,w,m in times),'RSS',max(int(m) for u,s,w,m in times))
