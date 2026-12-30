"""Prüfung bis n=11. Einstieg über nachpruefen.sh aus beliebigem Verzeichnis."""
import csv
import os
from pathlib import Path
import resource
import shutil
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from time import monotonic, strftime

import anzahl
from rahmen.l5 import werte, neu
from marke import nachweise as check
from marke.nachweise import M, R, W, OP, compare, equal, put, plan, profiles

ROOT = Path.cwd()
FULL = sys.argv[1:] == ['--neu']
PY = [sys.executable, '-B']
RUN = Path('lauf')
LOG = RUN/'neulauf.log'
P = Path('programme')
PR = P/'rahmen'
PO = PR/'op'
PM = P/'marke'
PW = P/'wirkung'
FLAGS = ['g++', '-std=c++20', '-O3', '-march=native', '-fopenmp', '-Ibasis4096/basis2048/eltern']
START = monotonic()


def log(text):
    line = f'{strftime("%Y-%m-%d %H:%M:%S")}  {text}'
    print(line, flush=True)
    if FULL:
        with LOG.open('a') as f:
            print(line, file=f)


def prepare():
    # Positivliste der Eingaben. Insbesondere keine alten Binärdateien,
    # Summen oder fortsetzbaren Protokolle an die Zähler weiterreichen.
    def copy(path):
        dest = work/path
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, dest)

    for path in P.rglob('*'):
        if path.suffix in ('.hpp', '.cpp', '.py', '.sh') and path.is_file():
            copy(path)
    for name in (P/'basisdateien.txt').read_text().splitlines():
        copy(Path('basis4096')/name)
    for pattern in ('daten/eichung/soll_*.csv', 'daten/rahmen/m4/eich17.*.csv',
                    'daten/rahmen/m7/gap*.csv', 'daten/marke/gap_*.txt'):
        for path in Path('.').glob(pattern):
            copy(path)
    for path in [R/'m4/vertreter.txt', OP/'paar.norm', OP/'paar.dir']:
        copy(path)
    if FULL:
        for path in [R/'m4/512.txt', OP/'qs', *(OP/f'paar.{i}' for i in range(1, 4))]:
            copy(path)
        for order in check.INDEX:
            copy(W/f'index2_L/L_{order}.txt')
        (work/R/'epi').mkdir()
        neu.inputs(copy, work)
    # Diese beiden Zeilen bestimmen nur den Ganzzahltyp der Rangformel.
    path = work/PO/'rang.cpp'
    old = '#include <gmpxx.h>\nusing Z=mpz_class;'
    code = path.read_text()
    equal(path, 1, code.count(old))
    path.write_text(code.replace(old, '#include "../../marke/rangzahl.hpp"'))


def run(label, *cmd, threads=1, output=None, cwd=None):
    out = work/(output or (label+'.out'))
    err = work/(label+'.err')
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_THREAD_LIMIT=str(threads),
               JOBS=str(threads))
    with out.open('w') as f, err.open('w') as e:
        proc = subprocess.run(list(map(str, cmd)), cwd=cwd or work, env=env, stdout=f, stderr=e)
    if proc.returncode:
        # Das historische Prüfshellskript verwendet cmp. Hier die betroffene
        # Zeile zusätzlich mit beiden Zahlen anzeigen.
        if label == 'Operatorrahmen':
            for name in check.OP_FILES + ['r9', 'r10']:
                if (work/OP/(name+'.neu')).exists():
                    check_op(name)
        raise RuntimeError(f'{label} — erwartet Status 0, erhalten {proc.returncode}\n'
                           + out.read_text()[-700:] + '\n' + err.read_text()[-1600:])
    return out


def parallel(*jobs):
    # Pro Auftrag ein Rechenthread. Der aufrufende Thread wartet.
    with ThreadPoolExecutor(max_workers=4) as pool:
        pending = {pool.submit(job): job for job in jobs}
        for job in as_completed(pending):
            try:
                job.result()
            except BaseException:
                for other in pending:
                    other.cancel()
                raise


def build(target, source=None, *flags):
    run('Bau-'+target.parent.name+'-'+target.name, *FLAGS, *flags, source or target.with_suffix('.cpp'), '-o', target)


def check_op(name):
    path = OP/name
    compare(f'{path}.neu', check.op_file(path), check.op_file(work/OP/(name+'.neu')))


def small_ab(lo, hi, data):
    run(f'klein-{hi}', *PY, PM/'lauf.py', 'klein', *range(lo, hi+1))
    for n in range(lo, hi+1):
        data.update(check.mark_file(work, ab, 'klein', n))


def small_j(lo, hi, data):
    run(f'klein-j-{hi}', *PY, PM/'nachrechnen_klein.py', lo, hi)
    path = work/M/f'klein_j.{hi}'
    part = {}
    for line in path.read_text().splitlines():
        n, j, s, v = line.split()
        put(part, (int(n), int(j), s), int(v), path)
    compare(path, {k: v for k, v in ab.items() if lo <= k[0] <= hi and k[1] >= 2
                   and check.small(plan[k])}, part)
    data.update(part)


def low():
    data, higher = {}, {}

    def ranks():
        build(PO/'rang')
        for lo, hi in [(2, 9), (10, 10)]:
            run(f'rang-{hi}', PO/'rang', lo, hi, output=OP/f'r{hi}.neu')
            check_op(f'r{hi}')

    def two():
        for lo, hi, name in [(2, 9, 'klein2'), (10, 10, 'gross2')]:
            run(name, *PY, PO/'zwei.py', lo, hi, name+'.neu')
            check_op(name)

    def easy():
        for lo, hi in [(1, 9), (10, 10)]:
            small_ab(lo, hi, data)

    def targets():
        for lo, hi in [(2, 9), (10, 10)]:
            small_j(lo, hi, higher)

    def records():
        run('Elternvergleich', *PY, PR/'epi/vergleich.py', cwd=ROOT)
        run('Kernvergleich', *PY, PR/'epi/kerntest.py', *range(8), cwd=ROOT)

    if FULL:  # zwei und rang führt hier op/pruefen.sh aus
        parallel(easy, targets, records, lambda: build(PO/'rang'))
    else:
        parallel(easy, targets, records, ranks, two)
    return data | higher


def edge(data):
    # Für die Zerlegung werden nur die unmarkierten Zahlen bis 2^5
    # benötigt. Im Neulauf stammen auch diese aus dem neuen Verzeichnis.
    with (work/M/'profile.csv').open('w') as f:
        print('n;Profil;A;B1;Status', file=f)
        for n, s in profiles:
            if n <= 5:
                print(n, s, data[n, 0, s], data[n, 1, s], 'bestätigt', sep=';', file=f)
    run('Rand', *PY, PR/'m7/rand.py', 10)
    path = R/'m7/rand10.csv'
    compare('rand.py', check.border(path), check.border(work/path))


def large_ab(data):
    log('Übersetzung für Klasse drei, höhere Klassen und höhere Ziele')
    parallel(lambda: build(PM/'e_eins'), lambda: build(PM/'eltern'),
             lambda: build(PR/'hoch', PR/'vier/hoch.cpp', '-DCOMPLETE'),
             lambda: build(PR/'epi/epi', PR/'epi/hoch.cpp'))
    run('Plan', *PY, PR/'epi/steuer.py', 3, 10)
    names = {s.replace(',', ''): n for (n, s), p in profiles.items() if len(p) >= 4}
    (work/R/'hoch_plan').write_text(''.join(f'{q} -\n' for q in names))
    for lo, hi in [(1, 9), (10, 10)]:
        log(f'a₀, a₁ · Klasse drei und höher · n={lo}…{hi}')
        for name, first in [('e_eins', 3), ('eltern', 6)]:
            ns = range(max(first, lo), hi+1)
            run(f'{name}-{hi}', *PY, PM/'lauf.py', name, *ns, threads=5)
            for n in ns:
                data.update(check.mark_file(work, ab, name, n))
        qs = ' '.join(q for q, n in names.items() if lo <= n <= hi)
        run(f'hoch-{hi}', PR/'hoch', 'hoch_m_', qs, threads=5)
        data.update(check.high(work, ab, lo, hi))
        log(f'aⱼ · j ≥ 2 · n={max(2,lo)}…{hi}')
        run(f'epi-{hi}', *PY, PR/'epi/reihe.py', max(2, lo), hi, threads=5)
        for k, p in plan.items():
            n, j, s = k
            if lo <= n <= hi and j >= 2 and len(p) >= 3 and p[0] <= 7:
                q = s.replace(',', '')
                path = work/R/f'epi/hoch_j_{j}_{q}.txt'
                tag, v, *_ = path.read_text().split()
                equal(path, q, tag)
                equal(f'{path} {k}', ab[k], int(v))
                data[k] = int(v)
        compare(f'aⱼ bis n={hi}', {k: v for k, v in ab.items() if k[0] <= hi},
                {k: v for k, v in data.items() if k[0] <= hi})
    with (work/'a.csv').open('w') as f:
        print('n;j;Profil;Anzahl', file=f)
        for k, v in sorted(data.items()):
            print(*k, v, sep=';', file=f)
    log('aⱼ vollständig · 70 Profile für a₁ und 242 höhere Ziele bei n=10')


def operators():
    log('bⱼ · Übersetzung von op, wirkung und index2_zaehl')
    parallel(lambda: build(PO/'op'), lambda: build(PW/'wirkung'), lambda: build(PW/'index2_zaehl'))
    # pruefen.sh schreibt nur .neu und verwendet die übrigen Ausgaben zum Vergleich.
    for name in check.OP_FILES + ['r9', 'r10']:
        shutil.copyfile(OP/name, work/OP/name)
    (work/'ergebnisse').mkdir()
    for name in ('wirkung.csv', 'rahmen.csv'):
        shutil.copyfile(Path('ergebnisse')/name, work/'ergebnisse'/name)
    log('bⱼ · Operatorrahmen einschließlich Eichung, zwei.py und rang')
    run('Operatorrahmen', 'bash', PO/'pruefen.sh', threads=5)
    new = check.border(work/R/'m7/rand10.csv')
    for name in check.OP_FILES:
        for k, v in check.op_file(work/OP/(name+'.neu')).items():
            put(new, k, v, name)
    compare('Operatorrahmen und Rand', h, new)
    return new


def actions(ref):
    for hi in (9, 10):
        for level in (0, 300000):
            log(f'bⱼ · Wirkung bis n={hi}, Schwelle {level}')
            new = {}
            for p, j in check.PAIRS:
                label = f'a{level}_p{p}_j{j}_n{hi}'
                path = run(label, PW/'wirkung', p, j, hi, level, threads=5, output=W/(label+'.txt'))
                check.action(path, ref, p, j, hi)
                new.update(check.h_file(path))
            compare(f'Wirkung bis {hi}', {k: v for k, v in ref.items() if k[0] <= hi}, new)
        log(f'b₁ · Erweiterungen vom Index zwei bis n={hi}')
        for order in check.INDEX:
            n, p = check.split_order(2*order)
            if (n == 10) != (hi == 10):
                continue
            path = W/f'index2_{order}.txt'
            run(path.stem, PW/'index2_zaehl', W/f'index2_L/L_{order}.txt', threads=5, output=path)
            compare(path, check.index2(path, ref, order), check.index2(work/path, ref, order))
    with (work/'b.csv').open('w') as f:
        print('n;p;j;Profil|Fix;Anzahl', file=f)
        for k, v in sorted(new.items()):
            print(*k, v, sep=';', file=f)


def main():
    global work, ab, h
    if not __debug__ or sys.argv[1:] not in ([], ['--neu']):
        raise SystemExit('bash programme/nachpruefen.sh [--neu]')
    RUN.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix='neu-' if FULL else 'kurz-', dir=RUN)).resolve()
    log(f'{"Neulauf" if FULL else "Kurzprüfung"} in {work.relative_to(ROOT)}')
    if FULL:
        run('NumPy', *PY, '-c', 'import numpy')
    ab, h = check.ab_tables(), check.h_tables()
    check.saved_ab(ab)
    check.saved_h(h)
    files = check.calibrate(ab, h)
    log(f'Profilregeln und gespeicherte Wege · {len(ab)} aⱼ, {len(h)} bⱼ, {files} Eichdateien')
    a11, b11 = werte.normal(), werte.operators()
    a, b = werte.totals(a11,b11)
    equal('aⱼ(11)', a, anzahl.AB[11])
    compare('bⱼ(11)', b, {k:seq[11] for k,seq in anzahl.H.items() if seq[11]})
    stored = neu.stored(sys.modules[__name__])
    for j in (0,1):
        neu.merged(sys.modules[__name__], stored, 11, j,
                   ROOT/'ergebnisse/wirkung11.csv', b11, saved=True)
    for p,j in b:
        if p!=3:
            check.action(W/f'n11_p{p}_j{j}.txt',h|b11,p,j,11)
    log(f'n=11 · {len(a11)} normale Werte und {len(b11)} positive nichtnormale Werte · beide Wege gleich')
    log('Ohne Summenzeilen · p=3: 271 + 161 = 432 · p≥5: 191')
    prepare()
    log('Kleine Klassen und zyklische Frattinigruppe, Eltern- und Kernvergleich, Rangformel')
    data = low()
    if FULL:
        large_ab(data)
    edge(data if FULL else ab)
    if FULL:
        actions(operators())
        ctx = sys.modules[__name__]
        neu.normal11(ctx,ab,data)
        neu.actions(ctx,h,neu.fixed(ctx,h))
    log('Tabellen, Existenzkriterium, Katalog bis 50000 und Kommandozeile')
    run('Drucktabellen',*PY,'beweis/tabellen.py','--check',cwd=ROOT)
    tables = run('Katalog', *PY, PR/'m7/test.py', 50000, cwd=ROOT)
    catalogue = next(s for s in tables.read_text().splitlines() if s.startswith('bis 50000 '))
    equal('Katalogabdeckung', 'bis 50000 gleich 11163 unbekannt 22', catalogue)
    log(catalogue)
    output = run('Endzahl', *PY, P/'anzahl.py', 10, 3)
    total = int(output.read_text().splitlines()[-1].split()[1])
    equal('anzahl.py 10 3', 3183693114638, total)
    equal('Tabellensumme', total, anzahl.anzahl(10, 3))
    log(f'3072 · {total}')
    output = run('Endzahl11', *PY, P/'anzahl.py', 11, 3)
    total = int(output.read_text().splitlines()[-1].split()[1])
    equal('anzahl.py 11 3',214600161159712839,total)
    equal('Tabellensumme 11',total,sum(a[:2])+b[3,0]+b[3,1])
    if not FULL:
        shutil.rmtree(work)
    u = resource.getrusage(resource.RUSAGE_CHILDREN)
    log(f'OK · {monotonic()-START:.2f} s Wandzeit, größter Kindprozess {u.ru_maxrss} KiB · 6144 · {total}')


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        log(f'ABBRUCH · {exc}')
        sys.exit(1)
