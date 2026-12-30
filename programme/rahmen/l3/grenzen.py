"""L3. Keine scheinbar vollständige Ausgabe für nicht freigegebene Eingaben."""
from pathlib import Path
import resource, subprocess, sys
from tempfile import TemporaryDirectory
from summen import D,P

def check():
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    with TemporaryDirectory(dir=D) as tmp:
        for p in (5,17,0):
            for args,msg in [
                ([P/'op',11,11,p,4,3,10],'Eingabe'),
                ([P/'lauf',11,p,4,3,10,tmp+'/versuch','probe'],'Eingabe'),
                ([P/'rang',11,11,p],'m=4'),
                ([sys.executable,'-B',P/'zwei.py',11,11,'gesperrt',p],'n=11 nur'),
                ([sys.executable,'-B',P/'direkt.py',11,p],'n=11 nur')]:
                cp=subprocess.run(list(map(str,args)),capture_output=True,text=True)
                if cp.returncode==0 or msg not in cp.stderr or cp.stdout:
                    raise RuntimeError(cp)
        assert not list(Path(tmp).iterdir()) and not (D/'gesperrt').exists()
    print("Alle 15 unerlaubten Eingaben wurden abgewiesen")
    # Gleiche Matrizen wie im verwendeten GAP-Lauf, ohne Dateien zu überschreiben.
    import direkt
    with TemporaryDirectory(dir=D) as tmp:
        direkt.dir=Path(tmp)
        direkt.prepare(11,3)
        assert (direkt.dir/'dir.in').read_bytes()==(D/'dir.in').read_bytes()
    print('Vorbereitung 11 3 unverändert')
    cls=0
    with (D/'paar.dir').open() as pair:
        for s in (D/'dir.in').read_text().splitlines():
            p,m,d,o,*mat=map(int,s.split())
            q,t,a,z,h,*raw=map(int,next(pair).split())
            assert (p,m,d)==(q,t,a) and raw==mat[:2*d] and o%z==0
            assert sum(int(next(pair).split()[1]) for _ in range(h))==z
            cls+=h
        assert not pair.read()
    print('Rangformel, alle Eingabeblöcke erfasst, Klassen',cls)

    # Absturz am Ende eines Datensatzes simulieren. Der letzte Teilblock
    # muss genau einmal neu berechnet werden, alle früheren unverändert.
    with TemporaryDirectory(dir=D) as tmp:
        rows=(D/'journal.10.3.2.3.10').read_bytes().splitlines(keepends=True)
        name=Path(tmp)/'journal'
        name.write_bytes(b''.join(rows[:-1])+rows[-1][:15])
        cmd=[P/'lauf','10','3','2','3','10',name,rows[0].decode().split()[6]]
        subprocess.run(cmd,check=True,capture_output=True)
        new=name.read_bytes().splitlines(keepends=True)
        assert new[:-1]==rows[:-1]
        def result(line):
            fields=line.split()
            return fields[:11+len(fields[0])]+fields[12+len(fields[0]):]
        assert result(new[-1])==result(rows[-1])
        bad=subprocess.run(cmd[:-1]+['andereVersion'],capture_output=True)
        assert bad.returncode and b'geaendert' in bad.stderr
        assert name.read_bytes()==b''.join(new)
    print('Unterbrechung und geänderte Eingabe geprüft')

if __name__=='__main__':check()
