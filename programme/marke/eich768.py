"""Summiert abgeschlossene GAP-Blöcke für A und B2 auch vor Aktualisierung der zentralen Tabelle."""
import csv,sys
from collections import Counter
from pathlib import Path
src=Path('daten/eichung')
out=Path('daten/marke/eich768.csv')
def blocks(limit=None):
    total=Counter()
    next_id=1
    for line in (src/'gross.txt').read_text().splitlines():
        size,lo,hi=map(int,line.split())
        if size!=768:continue
        if limit and lo>limit:break
        assert lo==next_id
        piece=src/f'e_768_{lo}'
        assert int(piece.with_suffix('.ok').read_text())==hi-lo+1
        assert f'ORD:=768;;VON:={lo};;BIS:={hi};;' in piece.with_suffix('.g').read_text()
        tally=0
        for o,t,p,f,x in csv.reader(piece.with_suffix('.txt').open(),delimiter=';'):
            assert o=='768' and t in ('A','B2') and not f and sum(map(int,p.split(',')))==8
            total[t,p]+=int(x)
            tally+=int(x)
        assert tally==hi-lo+1
        next_id=hi+1
    if limit:return
    assert next_id==1083473
    assert sum(x for (t,p),x in total.items() if t=='A')==56092
    assert sum(x for (t,p),x in total.items() if t=='B2')==1027380
    with open(out,'w') as f:
        for (t,p),x in sorted(total.items()):print(f'768;{t};{p};;{x}',file=f)
    print(len(total),'GAP-Zeilen für A/B2',next_id-1,'IDs')
if __name__=='__main__':blocks(int(sys.argv[1]) if len(sys.argv)>1 else None)
