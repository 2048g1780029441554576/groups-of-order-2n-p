"""Lies die gebauten Eltern in der regulären Darstellung aus und bestimme ihre Katalognummern mit GAP."""
import os,subprocess,sys
from collections import Counter
from pathlib import Path
assert __debug__
P=Path(__file__).resolve().parent
R=P.parents[2]
D=R/'daten/marke/l6'
mode=sys.argv[1]
if mode=='bau':
    src=(R/'programme/wirkung/wirkung11.cpp').read_text()
    mark='  Cov CK;int nk=CK.bau(K);'
    assert src.count(mark)==1
    # Rechtsmultiplikation auf t^a s^b v mit v in N.
    code=r"""
  CHECK(P==3&&J==1&&K.m==5&&K.d==4&&G.lay.size()==1);
  auto bildN=[&](const u16*h,int v){int x=0;while(v){x=CK.mx(x,h[ctz(v)]);v&=v-1;}return x;};
  cerr<<"Eltern(schwelle,"<<TK<<","<<NR-1<<",[";
  for(int i=0;i<7;i++){
    if(i)cerr<<",";
    cerr<<"[";
    for(int a=0;a<2;a++)for(int b=0;b<3;b++)for(int v=0;v<32;v++){
      if(a||b||v)cerr<<",";
      int A=a,B=b,V;
      if(i<5)V=CK.mx(v,1<<i);
      else if(i==5){B=(b+1)%3;V=bildN(K.sg,v);}
      else{A=1-a;B=(2*b)%3;V=CK.mx(a?K.c:0,bildN(K.ta,v));}
      cerr<<1+(A*3+B)*32+V;
    }
    cerr<<"]";
  }
  cerr<<"]);\n";
"""
    (D/'eltern.cpp').write_text(src.replace(mark,mark+code))
    sys.exit()
assert mode in ('probe','alle')
def katalog(n,profil):
    return [int(x[2]) for r in (D/f'klein{n}.txt').read_text().splitlines()
            if (x:=r.split())[0:2]==['G',str(3<<n)] and x[3:5]==['H2',profil]]
s="""LoadPackage("smallgrp");;
Eltern:=function(l,k,i,r)
 local g;
 g:=Group(List(r,PermList));
 if Size(g)<>192 or not IsTransitive(g,[1..192]) then Error("Eltern");fi;
 Print("E ",l," ",k," ",i," ",IdGroup(g)[2],"\\n");
end;;
Kind:=function(i)
 local g,n,m,u;
 g:=SmallGroup(384,i);n:=PCore(g,2);m:=FrattiniSubgroup(n);
 u:=ClosureGroup(FrattiniSubgroup(m),CommutatorSubgroup(m,n));
 if Size(u)<>2 then Error("Schicht");fi;
 Print("K ",i," ",IdGroup(g/u)[2],"\\n");
end;;
"""
for sch in (300000,0):
    for k in range(3):
        q=subprocess.run([P/'eltern','3','1','7',str(sch),'4',str(k),'3'],capture_output=True,check=True,text=True)
        assert q.stdout==(D/f'teil_3_1_4_{k}_3_{sch}_0.txt').read_text()
        assert q.stderr.count('Eltern(')==(17 if k==0 else 16)
        s+=f"schwelle:={sch};;\n"
        s+=q.stderr if mode=='alle' else q.stderr.splitlines()[0]+'\n'
kinder=katalog(7,'4,1,1')
if mode=='probe':kinder=kinder[:3]
s+=''.join(f'Kind({i});\n' for i in kinder)+'QUIT;\n'
fn=D/f'eltern_{mode}.g'
fn.write_text(s)
q=subprocess.run([Path.home()/'.local/share/gruppen-lean/ketten/gap/gaprun','-q','-A','-T',fn],stdin=subprocess.DEVNULL,check=True,capture_output=True,text=True)
(D/f'eltern_{mode}.txt').write_text(q.stdout)
plan={300000:{},0:{}}
cnt={}
for row in q.stdout.splitlines():
    t=row.split()
    if t[0]=='E':
        sch,k,i,num=map(int,t[1:])
        assert i%3==k and i not in plan[sch]
        plan[sch][i]=num
    else:
        assert t[0]=='K'
        i,num=map(int,t[1:])
        assert i not in cnt
        cnt[i]=num
assert set(kinder)==set(cnt),q.stderr[-500:]
base=Counter(katalog(6,'4,1'))
assert len(base)==sum(base.values())==49 and set(cnt.values())<=base.keys()
counts=Counter(cnt.values())
for sch,a in plan.items():
    if mode=='alle':assert set(a)==set(range(49)) and Counter(a.values())==base
    else:assert set(a)==set(range(3)) and set(a.values())<=base.keys()
    print('Schwelle',sch,'Eltern',len(a),'Kinder', [sum(counts[v] for i,v in a.items() if i%3==k) for k in range(3)])
if mode=='alle':
    mix=Counter(plan[0 if i%3==0 else 300000][i] for i in range(49))
    assert max(mix.values())==2 and sum(counts.values())==80 and sum(counts[v]*n for v,n in mix.items())==48
    for name,l in [('fehlen',base-mix),('doppelt',mix-base)]:
        print(name,len(l),'Elternnummern und Kinderzahlen',[(v,counts[v]) for v in sorted(l)],'Summe',sum(counts[v] for v in l))
