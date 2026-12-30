"""L8 im Projektordner. Eichung der neuen Aufrufkette und Prüfung vorhandener Teile.
Kein Neuaufbau für n=11. Eigene Arbeitskopie unter daten/rahmen/l8/tmp.
"""
from pathlib import Path
import shutil
import sys
import tempfile
sys.path.insert(0,str(Path('programme').resolve()))
import nachpruefen as ctx
from rahmen.l5 import neu
from rahmen.l5.neu import PW, W, PY
from wirkung.gemein11b import Fehler

tmp = Path('daten/rahmen/l8/tmp').resolve()
tmp.mkdir(parents=True,exist_ok=True)
ctx.work = work = Path(tempfile.mkdtemp(dir=tmp,prefix='test-'))
ctx.log(f'Test in {work.name}')
ctx.FULL = True
ctx.prepare()
ctx.FULL = False
(work/'ergebnisse').mkdir()
shutil.copyfile('ergebnisse/wirkung.csv',work/'ergebnisse/wirkung.csv')
ctx.run('Bau-wirkung11b','bash',PW/'bau11b.sh')
previous = ctx.check.h_tables()
for j in (0,1):
    values = neu.split(ctx,10,j,previous)
    ctx.log(f'Eichung n=10 j={j} · {len(values)} Zeilen, Summe {sum(values.values())}')

# Negative Proben nur an eigenen frisch erzeugten Daten.
folder = work/W/'aufbau-10'
part = next(folder.glob('w_p3_j1_d4_0_*.txt'))
def reject(label):
    try:
        neu.checked_parts(folder,10,1,work/PW/'wirkung11b.cpp')
    except (Fehler,ValueError) as err:
        ctx.log(f'{label} abgewiesen · {str(err).replace(str(work),".")}')
    else:
        raise AssertionError(label)
saved = part.read_text()
part.write_text(saved.replace('# n=', '# n=7 Ordnung 999: Summe H4 = 123\n# n=',1))
reject('Doppelte Ordnungssumme')
part.write_text(saved)
for file in folder.glob('w_p3_j1_d4_*.txt'):
    text = file.read_text()
    record = next(line for line in text.splitlines() if line.startswith('# FOLGE '))
    file.write_text(text.replace(record,record[:-64]+'0'*64))
reject('Übereinstimmende falsche Gesamtfolge')

# Nur die vorhandenen 74 Teile lesen. Klasse zwei und beide Vereinigungen
# mit den unveränderten Zählern in der Arbeitskopie frisch ausführen.
origin = neu.stored(ctx)
folder = work/W/'aufbau-11'
folder.mkdir()
ref = ctx.werte.operators()
for j in (0,1):
    tag = f'p3_j{j}'
    for f in [origin/f'plan_{tag}.json',*origin.glob(f'w_{tag}_*')]:
        (folder/f.name).symlink_to(f)
    ctx.run(f'Teile-11-{j}', *PY, PW/'teile11b.py', folder, 3, j)
    ctx.run(f'Klasse2-11-{j}', *PY, PW/'klasse2b.py', 3, j, 11, folder)
    cells = neu.merged(ctx,folder,11,j,ctx.ROOT/'ergebnisse/wirkung11.csv',ref)
    for name in (f'zus_{tag}.txt',f'ergebnis_{tag}.txt'):
        if (folder/name).read_bytes() != (origin/name).read_bytes():
            raise ValueError(name)
    ctx.log(f'n=11 j={j} · {len(cells)} Zeilen, Summe {sum(cells.values())}, beide Dateien bytegleich')
print('OK')
shutil.rmtree(work)
