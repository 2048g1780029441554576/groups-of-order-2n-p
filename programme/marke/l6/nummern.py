"""Nur die Aufteilung nachrechnen. Die Kopie kehrt vor dem Abstieg zurück."""
from pathlib import Path
src=Path('programme/wirkung/wirkung11.cpp').read_text()
mark='if(TEIL2(G.lay)){ if(NR++%TT!=TK)return;'
assert src.count(mark)==1
lines=src.splitlines(keepends=True)
i=next(i for i,l in enumerate(lines) if mark in l)
lines[i]='  CHECK(TEIL2(G.lay)); ++folge[{NR++%TT,s}];return;\n'
src=''.join(lines).replace('static map<vector<int>,u64> kinder;', 'static map<pair<u64,int>,u64> folge; static map<vector<int>,u64> kinder;')
src=src.replace('  anfang();','  anfang(); for(auto [k,v]:folge)cout<<"# PLAN "<<k.first<<" "<<k.second<<" "<<v<<endl;')
assert src.count('# PLAN')==1
Path('daten/marke/l6/nummern.cpp').write_text(src)
