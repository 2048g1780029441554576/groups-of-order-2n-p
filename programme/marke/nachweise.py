"""Profilweise Vergleiche. Alle Zahlen sind ganze Zahlen, j ist der Exponent."""
import csv
import runpy
from collections import Counter
from pathlib import Path

import anzahl

M = Path('daten/marke')
R = Path('daten/rahmen')
W = Path('daten/wirkung')
OP = R/'op'
OP_FILES = 'klein2 klein9 gross2 h30 h31 h5 h7 h17'.split()
INDEX = (12, 24, 48, 96, 192, 384, 768, 1536, 80, 160, 320, 640, 1280, 448, 896, 1792)
PAIRS = sorted({k for k, row in anzahl.H.items() if any(row[:11])} | {(13, 0), (31, 1), (127, 1)})
profile = runpy.run_path('basis4096/profile.py')['profile']
profiles = {(n, ','.join(map(str, p))): p for n in range(1, 11) for p in profile(n)}
plan = {(n, j, s): p for (n, s), p in profiles.items() for j in range(len(p)+1)}


def equal(step, want, got):
    if want != got:
        raise ValueError(f'{step} — erwartet {want}, erhalten {got}')


def compare(step, want, got):
    # Counter behandelt fehlende Schlüssel wie Null. Hier sind explizite
    # Nullen in a_j ebenso nachzuweisen wie die positiven Einträge.
    for k in sorted(want.keys() | got.keys()):
        equal(f'{step} {k}', want.get(k, 'fehlt'), got.get(k, 'fehlt'))


def put(data, k, v, path):
    if k in data:
        raise ValueError(f'{path} {k} doppelt — zuerst {data[k]}, dann {v}')
    data[k] = v


def rows(path):
    with open(path) as f:
        for r in csv.DictReader(f, delimiter=';'):
            if int(r['n']) <= 10:
                if 'Status' in r:
                    equal(f"{path} {r['Profil']}", 'bestätigt', r['Status'])
                yield r


def checked_keys(step, data, pred):
    compare(step, {k: 1 for k, p in plan.items() if pred(k, p)}, dict.fromkeys(data, 1))


def ab_tables():
    ab = {}
    for path, pred in ((M/'profile.csv', lambda p: len(p) <= 4 or p[1] == 1),
                       (R/'kontrolle.csv', lambda p: len(p) >= 4)):
        part = {}
        for r in rows(path):
            for j, field in enumerate(('A', 'B1')):
                key = int(r['n']), j, r['Profil']
                v = int(r[field])
                put(part, key, v, path)
                equal(f'{path} {key}', ab.setdefault(key, v), v)
        checked_keys(path, part, lambda k, p: k[1] < 2 and pred(p))
    for path in (M/'m3.csv', R/'epi/bestaetigt.csv', R/'epi/eigen.csv', R/'epi/neu.csv'):
        part = {}
        for r in rows(path):
            j = int(r['j'] if 'j' in r else r['Teil'][1:])
            put(part, (int(r['n']), j, r['Profil']), int(r['Anzahl']), path)
        checked_keys(path, part, lambda k, p: k[1] >= 2)
        if path == M/'m3.csv':
            ab.update(part)
        else:
            compare(path, {k: v for k, v in ab.items() if k[1] >= 2}, part)
    for name in ('marke', 'rahmen'):
        path = Path('ergebnisse')/(name+'.csv')
        export = {}
        for r in rows(path):
            if r['Teil'].startswith('B'):
                key = int(r['n']), int(r['Teil'][1:]), r['Profil']
                put(export, key, int(r['Anzahl']), path)
        want = {k: v for k, v in ab.items() if
                (k[0] == 10 and k[1] == 1 and (len(plan[k]) < 4) == (name == 'marke'))
                or (name == 'marke' and k[0] >= 9 and k[1] >= 2)}
        compare(path, want, export)
    sums = Counter({(0, 0): 1})
    for (n, j, s), v in ab.items():
        sums[n, j] += v
    compare('anzahl.AB', sums, {(n, j): v for n, seq in enumerate(anzahl.AB[:11])
                                for j, v in enumerate(seq)})
    return ab


def small(p):
    return len(p) <= 2 or p[1] == 1


def mark_file(base, ab, name, n):
    path = base/M/f'{name}.{n}'
    part = {}
    for line in path.read_text().splitlines():
        s, a, b = line.split()
        for j, v in enumerate((a, b)):
            put(part, (n, j, s), int(v), path)
    selectors = {
        'klein': small,
        'e_eins': lambda p: len(p) == 3 and p[2] == 1,
        'eltern': lambda p: len(p) == 3 and p[2] >= 2,
        'zwei': lambda p: len(p) == 3 and p[2] == 2,
        'vier': lambda p: len(p) == 4 and p[1] >= 2,
        'ketten': lambda p: len(p) == 4 and p[1] >= 2 and p[2] == 1,
    }
    test = selectors[{'dual': 'e_eins', 'tafel': 'eltern', 'omega': 'zwei'}.get(name, name)]
    compare(path, {k: v for k, v in ab.items() if k[0] == n and k[1] < 2 and test(plan[k])}, part)
    return part


def high(base, ab, lo, hi, prefix='hoch_m_'):
    out = {}
    for (n, s), p in profiles.items():
        if not lo <= n <= hi or len(p) < 4:
            continue
        q = s.replace(',', '')
        path = base/R/(prefix+q+'.txt')
        tag, a, b, _, size, done, *_ = path.read_text().split()
        equal(path, q, tag)
        equal(path, size, done)
        totals = [0, 0]
        seen = {}
        for line in path.with_suffix('.log').read_text().splitlines():
            _, i, order, x, y, *_ = line.split()
            put(seen, i, order, path)
            for j, v in enumerate((x, y)):
                amount, rem = divmod(int(v), int(order))
                equal(f'{path} Rest {i},{j}', 0, rem)
                totals[j] += amount
        equal(f'{path} Eltern', int(size), len(seen))
        for j, v in enumerate((a, b)):
            key = n, j, s
            equal(f'{path} {key}', ab[key], int(v))
            equal(f'{path.with_suffix(".log")} {key}', ab[key], totals[j])
            out[key] = int(v)
    return out


def saved_ab(ab):
    for n in range(1, 11):
        for name in 'klein dual e_eins eltern tafel zwei omega vier ketten'.split():
            mark_file(Path('.'), ab, name, n)
    for prefix in ('hoch_m_', 'hoch_w_'):
        high(Path('.'), ab, 4, 10, prefix)
    for name, length in [('vier', 4), ('k5_main', 5), ('hoch', 0), ('wechsel', 0)]:
        results = {}
        ranges = range(4, 11) if name == 'wechsel' else ('4-8', '9-9', '10-10')
        for part in ranges:
            path = R/f'{name}.{part}.txt'
            for line in path.read_text().splitlines():
                q, a, b, *_ = line.split()
                n = sum(map(int, q))
                for j, v in enumerate((a, b)):
                    put(results, (n, j, ','.join(q)), int(v), path)
                if length:
                    record = R/('vk'[length-4]+'_'+q+'.txt')
                    equal(record, [q, a, b], record.read_text().split()[:3])
        compare(name, {k: v for k, v in ab.items() if k[1] < 2 and len(plan[k]) >= 4
                       and (not length or len(plan[k]) == length)}, results)
    other_frames(ab)
    other_targets(ab)


def other_frames(ab):
    """Frühere Rechnungen der Klassen drei bis zehn mit eigenen Eingaben."""
    for name in ('ketten', 'm4/ketten'):
        values = {}
        paths = [R/'m4/ketten.log'] if '/' in name else [
            R/f'ketten.{part}.log' for part in ('4-8', '9', '10')]
        for path in paths:
            for line in path.read_text().splitlines():
                *prefix, q, a, b = line.split()
                n = sum(map(int, q))
                if prefix:
                    equal(path, [str(n)], prefix)
                if n <= 10:
                    for j, v in enumerate((a, b)):
                        put(values, (n, j, ','.join(q)), int(v), path)
        compare(name, {k: ab[k] for k, p in plan.items() if k[1] < 2 and len(p) >= 4
                       and p[2] == 1 and (p[1] == 1 or len(p) <= 5)}, values)
    values = {}
    for part in [*(f'klasse3.{n}' for n in range(3, 11)), 'vier.10', 'k5.10', 'hoch.10']:
        path = R/'m4'/(part+'.txt')
        for line in path.read_text().splitlines():
            q, a, b, *_ = line.split()
            prefix = {3: 'hoch_d_', 4: 'v_', 5: 'k_'}.get(len(q), 'hoch_n_')
            entry = R/'m4'/(prefix+q+'.txt')
            equal(entry, [q, a, b], entry.read_text().split()[:3])
            for j, v in enumerate((a, b)):
                put(values, (sum(map(int, q)), j, ','.join(q)), int(v), path)
    compare('Zweiter Rahmen', {k: ab[k] for k, p in plan.items() if k[1] < 2
                               and (len(p) >= 4 or len(p) == 3 and sum(p[:2]) <= 8)}, values)
    path = R/'m4/standB1.csv'
    export = {}
    for r in rows(path):
        put(export, (int(r['n']), int(r['Teil'][1:]), r['Profil']), int(r['Anzahl']), path)
    compare(path, {k: ab[k] for k, p in plan.items() if k[:2] == (10, 1) and len(p) >= 4}, export)
    for r in rows(R/'kontrolle.csv'):
        n, s = int(r['n']), r['Profil']
        q = s.replace(',', '')
        path = R/f'anbau/{q}.txt'
        if int(r['ANUPQ-Eltern']):
            parents = {}
            for line in path.read_text().splitlines():
                i, *_, a, b = map(int, line.split())
                put(parents, i, (a, b), path)
            equal(path, int(r['ANUPQ-Eltern']), len(parents))
            for j in (0, 1):
                equal(f'{path} j={j}', ab[n, j, s], sum(pair[j] for pair in parents.values()))
        if len(q) in (4, 5):
            path = R/('vk'[len(q)-4]+'_'+q+'.parents')
            ref = {}
            for line in path.read_text().splitlines():
                i, a, b, *_ = map(int, line.split())
                put(ref, i, (a, b), path)
            parents = {}
            for line in (R/f'hoch_m_{q}.log').read_text().splitlines():
                _, i, order, a, b, *_ = line.split()
                put(parents, int(i), (int(a)//int(order), int(b)//int(order)), path)
            compare(path, ref, parents)


def other_targets(ab):
    for name in ('norm', 'frei'):
        totals = {}
        for n in range(4, 11):
            path = M/f'm3_{name}_{n}_0.txt'
            for line in path.read_text().splitlines():
                q, *tail = line.split()
                for j in range(2, len(q)+1):
                    put(totals, (n, j, ','.join(q)), int(tail[j-2]), path)
        compare(name, {k: ab[k] for k, p in plan.items() if k[1] >= 2 and len(p) >= 3
                       and 2 <= p[0] <= 7}, totals)
    for k, p in plan.items():
        n, j, s = k
        if j < 2 or len(p) < 3 or p[0] > 7:
            continue
        q = s.replace(',', '')
        path = R/f'epi/hoch_j_{j}_{q}.txt'
        equal(path, [q, str(ab[k])], path.read_text().split()[:2])


def exp(m):
    j = int(m).bit_length()-1
    equal('Zweierpotenz', 1 << j, int(m))
    return j


def split_order(order):
    o = int(order)
    n = (o & -o).bit_length()-1
    return n, o >> n


def op_file(path):
    values = {}
    for line in path.read_text().splitlines():
        n, p, m, s, t, v = line.split()
        put(values, (int(n), int(p), exp(m), s+'|'+t), int(v), path)
    return values


def border(path):
    values = {}
    for r in rows(path):
        k = int(r['n']), int(r['p']), int(r['j']), r['Profil']+'|'+r['Fix']
        put(values, k, int(r['Anzahl']), path)
    return values


def h_tables():
    h = {}
    for path in [OP/name for name in OP_FILES] + [R/'m7/rand10.csv']:
        for k, v in (border(path) if path.suffix == '.csv' else op_file(path)).items():
            put(h, k, v, path)
    sums = Counter()
    for (n, p, j, s), v in h.items():
        sums[n, p, j] += v
    for name, lo in [('wirkung', 1), ('rahmen', 10)]:
        path = Path('ergebnisse')/(name+'.csv')
        cells, total = {}, {}
        for r in rows(path):
            if not r['Teil'].startswith('H'):
                continue
            t, p = r['Teil'].split(' p=')
            k = int(r['n']), int(p), int(t[1:])
            if r['Profil'] == 'SUMME':
                put(total, k, int(r['Anzahl']), path)
            else:
                put(cells, (*k, r['Profil']), int(r['Anzahl']), path)
        for ref, actual in ((h, cells), (sums, total)):
            compare(path, {k: v for k, v in ref.items() if k[0] >= lo}, actual)
    compare('anzahl.H', sums, {(n, p, j): v for (p, j), seq in anzahl.H.items()
                               for n, v in enumerate(seq[:11]) if v})
    for hi in (9, 10):
        path = OP/f'r{hi}'
        compare(path, {k: v for k, v in h.items() if (k[0] == 10) == (hi == 10)
                       and k[2] and k[3].split('|')[0].count(',') == 1}, op_file(path))
    return h


def h_file(path):
    result, totals = {}, {}
    for line in path.read_text().splitlines():
        if line.startswith('# n='):
            _, n, _, order, _, part, _, v = line.split()
            m, p = split_order(order.rstrip(':'))
            equal(path, m, int(n[2:]))
            put(totals, (m, p, exp(part[1:])), int(v), path)
            continue
        if line.startswith('#'):
            raise ValueError(f'{path} — erwartet vollständige Rechnung, erhalten {line}')
        o, t, s, fix, v = line.split(';')
        equal(path, 'H', t[0])
        put(result, (*split_order(o), exp(t[1:]), s+'|'+fix), int(v), path)
    if path.name != 'k2_h0.txt':
        sums = Counter()
        for k, v in result.items():
            sums[k[:3]] += v
        compare(f'{path} Summen', sums, totals)
    return result


def action(path, h, p, j, hi):
    compare(path, {k: v for k, v in h.items() if k[0] <= hi and k[1:3] == (p, j)}, h_file(path))


def index2(path, h, order):
    n, p = split_order(2*order)
    ids = {}
    with (W/f'index2_L/L_{order}.txt').open() as f:
        for line in f:
            i, prime, rank, aut, *_ = line.split()
            equal(path, (p, n-1), (int(prime), int(rank)))
            put(ids, int(i), int(aut), path)
    got, values = {}, Counter()
    for line in path.read_text().splitlines():
        i, o, s, t, v, aut = line.split(';')
        equal(path, 2*order, int(o))
        put(got, int(i), (int(aut), s, t, int(v)), path)
        if int(v):
            values[n, p, 1, s+'|'+t] += int(v)
    compare(f'{path} ID/Aut', ids, {i: x[0] for i, x in got.items()})
    compare(path, {k: v for k, v in h.items() if k[:3] == (n, p, 1)}, values)
    return got


def saved_h(h):
    path = R/'m7/rand9.csv'
    compare(path, {k: v for k, v in h.items() if k[0] < 10 and k[1] in (11, 31, 73, 127)},
            border(path))
    path = OP/'H10.csv'
    actual = {}
    with path.open() as f:
        for r in csv.DictReader(f, delimiter=';'):
            k = (*split_order(r['Ordnung']), exp(r['Typ'][1:]), r['Profil']+'|'+r['Fix'])
            put(actual, k, int(r['Anzahl']), path)
    compare(path, {k: v for k, v in h.items() if k[0] == 10 and k[1] in (3, 5, 7, 17)}, actual)
    for p, j in PAIRS:
        for level in (0, 300000):
            for hi in (9, 10):
                action(W/f'a{level}_p{p}_j{j}_n{hi}.txt', h, p, j, hi)
    for order in INDEX:
        index2(W/f'index2_{order}.txt', h, order)
    compare('k2_h0', {k: v for k, v in h.items() if k[0] >= 4 and k[1:3] == (3, 0)
                      and k[3].split('|')[0].count(',') == 1}, h_file(W/'k2_h0.txt'))


def calibrate(ab, h):
    files = [Path(f'daten/eichung/soll_{o}.csv') for o in
             (48, 96, 192, 384, 768, 1536, 80, 160, 320, 640, 112, 224, 448, 896, 1792)]
    files += [W/f'soll/soll_{o}.csv' for o in (992, 1280, 1984)]
    files += [M/'eich768.csv', R/'eich768.csv'] + [R/f'm4/eich17.{n}.csv' for n in range(3, 7)]
    files += [R/f'm7/gap{o}.csv' for o in (56, 992, 1984, 3968, 7936, 16256, 32512)]
    for path in files:
        found = Counter()
        with path.open() as f:
            for o, t, s, fix, v in csv.reader(f, delimiter=';'):
                found[int(o), t, s, fix] += int(v)
        o = next(iter(found))[0]
        n, p = split_order(o)
        # Manche Exporte sind ausdrücklich auf nichtnormale Sylowgruppen
        # beschränkt. Sonst sind alle möglichen Ziele vollständig enthalten.
        has_ab = (path.name == 'eich768.csv' or path.name.startswith('eich17.')
                  or path.parent.name == 'eichung' and o not in (1536, 1792)
                  or path.parent.name == 'soll' and o != 1280
                  or path.name in ('gap56.csv', 'gap992.csv'))
        want = {(o, 'A' if not j else f'B{1<<j}', s, ''): v
                for (m, j, s), v in ab.items() if m == n and v and has_ab and (p-1) % (1 << j) == 0}
        if path.name != 'eich768.csv':
            want.update({(o, f'H{1<<j}', *s.split('|')): v
                         for (m, q, j, s), v in h.items() if (m, q) == (n, p)})
        compare(path, want, found)
    return len(files)
