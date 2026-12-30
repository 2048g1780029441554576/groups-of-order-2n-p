"""Neue Rechnungen für n=11. Aufruf aus nachpruefen.py im frischen Arbeitsbaum."""
from array import array
from collections import Counter
from hashlib import sha256
from pathlib import Path
import shutil
import sys
from wirkung import gemein11b as w11
from .werte import normal, operators, small, compare, profiles, put, prof

M = Path('daten/marke')
R = Path('daten/rahmen')
W = Path('daten/wirkung')
PM = Path('programme/marke')
PR = Path('programme/rahmen')
PW = Path('programme/wirkung')
PY = [sys.executable, '-B']
K2 = Path('k2_p3_j1/daten/wirkung/k2/kl_p3_j1.txt')
SEEDS = {10: W/'eich11b/p3_j1'/K2, 11: W/'n11b'/K2}


def inputs(copy, work):
    # Die beiden Additionen sind in wirkung11b.cpp schon abgesichert.
    p = work/PW/'wirkung.cpp'
    code = p.read_text()
    for lhs,rhs in [('erg[k]','n'), ('sum[m+J]','v')]:
        expr = f'{lhs}+={rhs};'
        assert code.count(expr)==1
        code = code.replace(expr, f'CHECK({lhs}<=~u64(0)-{rhs});'+expr)
    p.write_text(code)

    # In der Arbeitskopie nur den Starter anpassen. Die Zähler mit den im
    # Tabellenkopf geprüften Quellkennungen bleiben byteweise unverändert.
    p = work/PW/'klasse2b.py'
    code = p.read_text()
    anchor = 'shutil.copy(os.path.join(HIER,prog),A)'
    assert code.count(anchor)==code.count('a=[p,j,n-j]')==1
    seeds = {n:str(path) for n,path in SEEDS.items()}
    code = code.replace(anchor, anchor+f'\n    if j: shutil.copy({seeds!r}[n],T)')
    p.write_text(code.replace('a=[p,j,n-j]', 'a=[p,j,n-j,4]'))
    for path in (M/'m3_neun',
                 *SEEDS.values(), R/'l3/paar.norm', R/'l3/paar.dir',
                 M/'l4/qs', M/'l4/paar.dir', *(M/f'l4/paar.{i}' for i in range(1,4))):
        copy(path)
    for sub in (M/'l2', M/'m5'):
        (work/sub).mkdir(parents=True,exist_ok=True)
    for sub in (PM/'l4', PR/'l3'):
        p = work/sub/'rang.cpp'
        source = p.read_text()
        old = '#include <gmpxx.h>\nusing Z=mpz_class;'
        assert source.count(old)==1
        p.write_text(source.replace(old, '#include "../../rahmen/l5/zahl.hpp"'))


def frames(ctx, ref):
    work,run = ctx.work,ctx.run
    p,d = PR/'m4', R/'m4'
    progs = [('vier','plan','v_',4),('k5_main','k5_plan','k_',5),('hoch','hoch_plan','hoch_n_',6)]
    ctx.parallel(*(lambda name=name:ctx.build(p/name,None,'-DCOMPLETE') for name,*_ in progs))
    for lo,hi in [(4,10),(11,11)]:
        out={}
        for name,plan,prefix,c in progs:
            jobs=[q for n in range(lo,hi+1) for q in prof(n) if min(len(q),6)==c and q[1]>1]
            with (work/d/plan).open('w') as f:
                for q in jobs:
                    print(('' if c==6 else ' ').join(map(str,q)),'-',file=f)
            path=run(f'{name}-bis-{hi}','env','GROSS=1',p/name,prefix,'all',threads=5)
            for line in path.read_text().splitlines():
                q,a,b,*_=line.split()
                for j,v in enumerate([a,b]):
                    put(out,(sum(map(int,q)),j,','.join(q)),int(v),path)
        compare('Rahmen ab Klasse vier', {k:v for k,v in ref.items() if lo<=k[0]<=hi
                and k[1]<2 and k[2].count(',')>=3 and k[2].split(',')[1]!='1'},out)
    return out


def targets(ctx, ref, prev):
    work,run=ctx.work,ctx.run
    p,d = PM/'m5', M/'m5'
    ctx.parallel(*(lambda name=name:ctx.build(p/name,None,'-Iprogramme/marke')
                   for name in ('eins','drei','vier','hoch')))
    run('Plan-zyklisch',*PY,p/'plan.py')
    for n in range(5,12):
        ctx.log(f'Zyklische Ziele · n={n}, Klasse drei und höher')
        out={}
        path=run(f'eins-{n}',p/'eins',n,1,threads=5)
        for line in path.read_text().splitlines():
            q,v=line.split()
            put(out,(n,2,','.join(q)),int(v),path)
            put(out,(n,3,','.join(q)),prev[n-1,2,','.join(q[:-1])],path)
        if n==11:ctx.log('Zyklische Ziele · dritte Gerade abgeschlossen')
        path=run(f'drei-{n}',p/'drei',n,0,threads=5)
        subtotal=Counter()
        seen=set()
        for line in path.read_text().splitlines():
            q,i,o,a,b=line.split()
            assert (q,i) not in seen and int(o)>0
            seen.add((q,i))
            for j,v in enumerate([a,b],2):
                subtotal[n,j,','.join(q)]+=int(v)
        for k,v in subtotal.items():
            put(out,k,v,path)
        if n>=6:
            jobs=[line.split()[0] for line in (work/d/f'plan{n}').read_text().splitlines()]
            four=[q for q in jobs if len(q)==4]
            for j in (2,3,4):
                if n==11:ctx.log(f'Zyklische Ziele · Klasse vier, j={j}')
                path=run(f'vier-{n}-{j}','env',f'ZIEL={j}',p/'vier',0,d/f'v{j}_',*four,threads=5)
                for line in path.read_text().splitlines():
                    q,v,a,b,*_=line.split()
                    assert a==b
                    assert int(v)==sum(int(x.split()[1]) for x in (work/d/f'v{j}_{q}.eltern').read_text().splitlines())
                    put(out,(n,j,','.join(q)),int(v),path)
            if n==11:ctx.log('Zyklische Ziele · ab Klasse fünf')
            run(f'lang-{n}',p/'hoch',n,0,threads=5)
            for q in jobs:
                if len(q)<5:continue
                path=work/d/('norm_'+q+'.txt')
                data=path.read_text().split()
                lines=path.with_suffix('.log').read_text().splitlines()
                assert data[0]==q and int(data[len(q)])==int(data[len(q)+1])==len(lines)
                for j in range(2,len(q)+1):
                    v=int(data[j-1])
                    assert v==sum(int(x.split()[j+1]) for x in lines)
                    put(out,(n,j,','.join(q)),v,path)
        compare('Höhere Ziele',{k:v for k,v in ref.items() if k[0]==n and k[1]>=2
                and k[2].count(',')>=2 and k[2].split(',')[1]!='1'},out)
    return out


def normal11(ctx, old, prev):
    ctx.log('n=11 · normale Sylowgruppe')
    ref=normal()
    out={}
    for name in ('klein','e_eins','eltern'):
        ctx.run('elf-'+name,*PY,PM/'lauf.py',name,11,threads=5)
        small(ctx.work/M/(name+'.11'),out)
    ctx.run('elf-j',*PY,PM/'nachrechnen_klein.py',11,11)
    for line in (ctx.work/M/'klein_j.11').read_text().splitlines():
        n,j,q,v=line.split()
        put(out,(int(n),int(j),q),int(v),'klein_j')
    compare('Kleine Klassen',{k:v for k,v in ref.items() if len(profiles[k[2]])<=2
             or profiles[k[2]][1]==1 or len(profiles[k[2]])==3 and k[1]<2},out)
    out.update(frames(ctx,old|ref))
    out.update(targets(ctx,old|ref,prev))
    compare('a_j(11)',ref,out)
    with (ctx.work/'a11.csv').open('w') as f:
        print('n;j;Profil;Anzahl',file=f)
        for k,v in sorted(out.items()):print(*k,v,sep=';',file=f)
    ctx.log(f'aⱼ(11) · {len(out)} Werte stimmen')


def fixed(ctx, previous):
    run,work=ctx.run,ctx.work
    l2,l3,l4=PM/'l2',PR/'l3',PM/'l4'
    d2,d3,d4=M/'l2',R/'l3',M/'l4'
    ctx.log('Fixpunkte · Einzelmodule, Kopplungen und Oberräume')
    ctx.parallel(*(lambda path=path:ctx.build(path) for path in (l2/'rang',l4/'null',l4/'op',l3/'lauf')))
    ctx.parallel(lambda:ctx.build(l3/'rang'),lambda:ctx.build(l4/'rang'),
                 lambda:run('Module-3',*PY,l2/'moduleingabe.py'),
                 lambda:run('Module-5',*PY,l4/'modules0.py'))
    ref=operators()
    for n in (10,11):
        ctx.log(f'Fixpunkte · p≥5 und dritte Gerade bei p=3 · bis n={n}')
        lo,hi,p,name=(3,9,0,'eich9.txt') if n==10 else (10,10,3,'neu10.txt')
        run('Gerade'+str(n),l2/'rang',lo,hi,p,'test',output=d2/name,threads=4)
        run('Gerade-Prüfung'+str(n),*PY,l2/'vergleich.py',name,lo,hi,p,*(['--export'] if n==11 else []))
        run(f'null{n}',l4/'null',3,n,0,'test',output=d4/f'null{n}')
        run(f'op{n}',l4/'op',3,n,0,0,3,10,output=d4/f'op{n}',threads=4)
        run(f'pos{n}',l4/'rang',3,n,output=d4/f'pos{n}',threads=4)
        run(f'Auswertung{n}',*PY,l4/'auswertung.py',n,'--export')
        ctx.log(f'Fixpunkte · p=3, Klassen 1, 2 und Rahmen bis n={n}')
        lo=2 if n==10 else 11
        run(f'Kerne{n}',*PY,l3/'zwei.py',lo,n,f'zwei{n}',3)
        run(f'Rang{n}',l3/'rang',lo,n,3,output=d3/f'rang{n}',threads=5)
        for m in (1,2):
            run(f'Rahmen{n}-{m}','bash',l3/'start.sh',n,3,m,3,10,threads=5)
        path=run(f'Blöcke{n}',*PY,PR/'l5/bloecke.py',n)
        cells={}
        for line in path.read_text().splitlines():
            i,p,m,s,t,v=line.split()
            put(cells,(int(i),int(p),ctx.check.exp(m),s+'|'+t),int(v),path)
        if n==10:
            compare('Fixpunkte p=3 bis 10',{k:v for k,v in previous.items()
                     if k[1]==3 and (k[0]==10 or k[3].split('|')[0].count(',')<2)},cells)
    from .werte import rows
    for name in ('marke11_h0','marke11_p'):
        for t,s,v in rows(work/'ergebnisse'/(name+'.csv')):
            a,p=t.split(' p=')
            put(cells,(11,int(p),int(a[1:]),s),v,name)
    compare('Fixpunkte bis 11',ref,cells)
    ctx.log(f'Fixpunkte · {len(cells)} Werte stimmen')
    return cells


def distribution(n, j):
    # Die vollständige Eichung durchläuft ebenfalls geteilte Listen.
    parts = ({8:4,7:8,6:6}, {8:2,7:6,6:28,5:8})[j] if n==11 else {}
    return {d:parts.get(d,1 if n==11 else 3) for d in range(2,n-j+1)}


def checked_parts(folder, n, j, source, binary=None):
    """Ergänzt die Kontrollen in gemein11b und teile11b (Gegenlesen L9).
    Aus .ids die Gesamtfolge, aus den Daten alle Summenzeilen und zus
    rekonstruieren. Auch auf den gespeicherten Tabellen ohne NumPy lauffähig.
    """
    tag = f'p3_j{j}'
    plan = folder/f'plan_{tag}.json'
    q = w11.lies_plan(plan)
    ds = distribution(n,j)
    expected = dict(p=3, j=j, n=n, schwelle=300000, kennung=w11.sha(source),
                    d={str(d):t for d,t in ds.items()})
    if binary is not None:
        expected['binaer'] = w11.sha(binary)
    compare(plan, expected, {key:q[key] for key in expected})
    files = {w11.name(q,d,i)+ext for d,t in ds.items() for i in range(t)
             for ext in ('.txt','.ids')}
    found = {f.name for f in folder.glob(f'w_{tag}_*') if f.suffix!='.log'}
    w11.pruefe(files==found, plan, 'falscher Dateisatz', sorted(files^found)[:5])
    combined = Counter()
    count = 0
    for d,t in ds.items():
        children = Counter()
        for i in range(t):
            path = folder/(w11.name(q,d,i)+'.txt')
            z,kind,seq,targets,blob = w11.lies_teil(q,d,i,folder)
            low = {k:v for k,v in z.items() if len(k[1])<=2}
            if i==0:
                first = low,seq,targets
                combined.update(low)
                # Je 16 Bytes in zwei Maschinenwörtern ohne Konvertierung.
                order = array('Q',[0])*(2*seq[0])
                w11.pruefe(order.itemsize==8, 'unerwartete Wortbreite')
            w11.pruefe(first==(low,seq,targets), path, 'abweichende Folge oder Eltern')
            words = array('Q',blob)
            for offset in (0,1):
                order[2*i+offset::2*t] = words[offset::2]
            sums = Counter()
            built = len(blob)//16
            for key,v in z.items():
                m,a,f = key
                sums[m] += v
                if len(a)>2:
                    combined[key] += v
                    if m<n:
                        built += v
            # Auch doppelte oder falsch beschriftete Kommentare abweisen.
            tail = [f'# n={m} Ordnung {3<<m}: Summe H{1<<j} = {v}'
                    for m,v in sorted(sums.items())]
            for a,v in sorted(kind.items()):
                w11.pruefe(len(a)==2 and a[0]==d and sum(a)+j<n and v>0,
                           path, 'ungültiges Kind', a)
                tail.append(f"# KIND {','.join(map(str,a))} {v}")
            children.update(kind)
            tail += [f'# ACHTUNG Klasse 2 mit |N|=2^{n-j} ist hier nicht gezählt',
                     f'# FOLGE {seq[0]} {seq[1]}']
            tail += [f'# SOLL {k} {v} {digest}' for k,(v,digest) in enumerate(targets)]
            tail += [f'# IST {i} {len(blob)//16} {sha256(blob).hexdigest()}',
                     f'# GEBAUT {built}', f'# ENDE zeilen={len(z)} summe={sum(z.values())}']
            w11.pruefe(path.read_text().splitlines()[1+len(z):]==tail,
                       path, 'Summen oder Schlusszeilen falsch')
        w11.pruefe(sha256(order).hexdigest()==seq[1], plan, 'Gesamtfolge falsch, d =', d)
        count += seq[0]
        parents = Counter()
        for (_,a,_),v in low.items():
            if len(a)==2:
                parents[a] += v
        compare(f'{plan} d={d} Kinder',parents,children)
    path = folder/f'zus_{tag}.txt'
    rows = {}
    for line in path.read_text().splitlines()[1:-1]:
        k,v = w11.zeile(line,3,j)
        put(rows,k,v,path)
    compare(path,combined,rows)
    return sum(ds.values()),count


def stored(ctx):
    """Im ZIP steht je Kennung eine Zeile Hextext. Nur im Arbeitsordner
    zurückverwandeln. lies_teil prüft die Originalbytes gegen die IST-Zeile.
    """
    source = ctx.ROOT/W/'n11b'
    if not any(source.glob('*.ids.hex')):
        return source
    dest = ctx.work/'eingabe-n11b'
    dest.mkdir()
    for path in source.iterdir():
        if not path.is_file():
            continue
        if path.name.endswith('.ids.hex'):
            data = bytes.fromhex(path.read_text(encoding='ascii'))
            with (dest/path.stem).open('xb') as f:
                f.write(data)
        else:
            with (dest/path.name).open('xb') as f:
                f.write(path.read_bytes())
    return dest


def merged(ctx, folder, n, j, target, ref, saved=False):
    """Zielvergleich immer einschalten. Im Kurzlauf nur in eine Kopie schreiben."""
    root = ctx.ROOT if saved else ctx.work
    src = root/PW
    pieces,count = checked_parts(folder,n,j,src/'wirkung11b.cpp',
                                 None if saved else src/'wirkung11b')
    ctx.log(f'Aufbau · n={n}, j={j}, {pieces} Teile, {count} Kennungen in Originalfolge')
    tag = f'p3_j{j}'
    dest = folder
    if saved:
        dest = ctx.work/f'gespeichert-{tag}'
        dest.mkdir()
        for name in (f'plan_{tag}.json',f'zus_{tag}.txt',f'klasse2b_{tag}.txt'):
            shutil.copyfile(folder/name,dest/name)
    ctx.run(f'Vereinigt-{n}-{j}', *PY, src/'zusammen11b.py', dest, 3, j, target)
    path = dest/f'ergebnis_{tag}.txt'
    if saved:
        ctx.equal(path, (folder/path.name).read_bytes(), path.read_bytes())
    cells = {}
    for line in path.read_text().splitlines():
        pr,f,v = line.split('|')
        put(cells,(n,3,j,pr+'|'+f),int(v),path)
    compare(path, {k:v for k,v in ref.items() if k[:3]==(n,3,j)}, cells)
    return cells


def split(ctx, n, j, ref):
    folder = ctx.work/W/f'aufbau-{n}'
    spec = ' '.join(f'{d}:{t}' for d,t in distribution(n,j).items())
    ctx.log(f'Schichtweiser Aufbau · p=3, j={j}, bis n={n} · {folder.name}/zeiten_p3_j{j}.txt')
    ctx.run(f'Anbau-{n}-{j}', *PY, PW/'lauf11b.py', 3, j, n, spec, 5, folder, 300000)
    ctx.run(f'Teile-{n}-{j}', *PY, PW/'teile11b.py', folder, 3, j)
    ctx.run(f'Klasse2-{n}-{j}', *PY, PW/'klasse2b.py', 3, j, n, folder)
    target = ctx.work/f'Vergleich-{n}-{j}.csv'
    with target.open('w') as stream:
        print('n;Teil;Profil;Anzahl;Status',file=stream)
        for (m,p,r,s),v in sorted(ref.items()):
            if (m,p,r)==(n,3,j):
                print(f'{m};H{j} p=3;{s};{v};Fixpunkte',file=stream)
    return merged(ctx,folder,n,j,target,ref)


def actions(ctx, previous, ref):
    run,work=ctx.run,ctx.work
    out={}
    ctx.log('Schichtweiser Aufbau · alle p≥5 bis n=11')
    for p,j in sorted({k[1:3] for k in ref if k[1]!=3}):
        path=run(f'Anbau-{p}-{j}',PW/'wirkung',p,j,11,300000,threads=5)
        ctx.check.action(path,previous|ref,p,j,11)
        out.update({k:v for k,v in ctx.check.h_file(path).items() if k[0]==11})
    run('Bau-wirkung11b','bash',PW/'bau11b.sh')
    for n in (10,11):
        for j in (0,1):
            values = split(ctx,n,j,previous if n==10 else ref)
            if n==11:
                out.update(values)
    compare('Aufbau n=11',ref,out)
    with (work/'b11.csv').open('w') as f:
        print('n;p;j;Profil|Fix;Anzahl',file=f)
        for k,v in sorted(out.items()):print(*k,v,sep=';',file=f)
    ctx.log(f'Aufbau · {len(out)} Werte stimmen')
