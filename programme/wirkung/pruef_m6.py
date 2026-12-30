"""Baut aus programme/rahmen/op/op.cpp (nur gelesen) eine Prüffassung: zufällige Basis von V je Block, zufällige Kernbasis in lines,
Prüfung der Zahl der b-Wechsel, der Blockgestalt der Diagonale und der Bilanz dim(Gesetze)=f+rang; zählt die durchlaufenen Unterräume."""
import re
B='./';O=B+'programme/rahmen/op/'
s=open(O+'op.cpp').read()
def r(a,b):
    global s
    assert s.count(a)==1,(s.count(a),a);s=s.replace(a,b)
r('#include "hoch_pc.hpp"','#include "pruef_m6_pc.hpp"')
r('#include "lift.hpp"','#include "../rahmen/op/lift.hpp"')
r('    int peak[12]{};\n    Engine(','    int peak[12]{};u64 raum=0,stabil=0;int tmax=0;\n    Engine(')
# Fixraum der reinen Diagonale unabhängig bestimmt
r('vector<u32> fix;fp(O.s,t+1,&fix);','''vector<u32> fix;fp(O.s,t+1,&fix);
        {Piv<u32> e;u32 M=(unit(start[t+2])-1)&~(unit(start[t+1])-1);for(int i=start[t+1];i<start[t+2];i++)e.add((u32(O.s[i])&M)^unit(i),0);
         if((int)fix.size()!=dim[t+1]-e.rank)abort();Piv<u32> g;for(u32 y:fix){if(y&~M)abort();g.add(y);}if(g.rank!=(int)fix.size())abort();
         for(int j=0;j<n;j++)if(u32(diag[j])>>start[wt[j]+1]||u32(diag[j])&(unit(start[wt[j]])-1))abort();}
        int frei=q;for(int i=0;i<q;i++)frei-=!!eq.row[i];''')
r('        if(eq.bad){clear(t);return 0;}\n        Lift lift;','''        if(eq.bad)abort(); // Normierung einer nichtleeren Lösungsmenge darf nie scheitern
        {int f0=q;for(int i=0;i<q;i++)f0-=!!eq.row[i];if(f0+rank!=frei)abort();}
        Lift lift;''')
r('            Map s=gs.front().s,h=gs.front().h;\n            if(!lift(s)||!lift(h))return;','            Map s=gs.front().s,h=gs.front().h;raum++;\n            if(!lift(s)||!lift(h))return;stabil++;')
r('        assert(!(limit>>64));','        assert(!(limit>>64));tmax=max(tmax,t);')
# zufällige Basis von V
r('        auto gs=B.gs;\n','''        auto gs=B.gs;
        if(getenv("SAAT")){ mt19937_64 z(atoi(getenv("SAAT"))*1000003ull+b);int d=B.d;Map M{},I{};
            for(;;){Piv<u32> e;for(int i=0;i<d;i++){M[i]=z()&(unit(d)-1);e.add(M[i],unit(i));}if(e.rank<d)continue;for(int i=0;i<d;i++)I[i]=e.coords(unit(i));break;}
            auto con=[&](Map&g){Map o{};for(int i=0;i<d;i++)o[i]=app(M.data(),u64(app(g.data(),u64(I[i]))));g=o;};
            auto mon=[&](int i,int j){if(i>j)swap(i,j);return i==j?i:d+i*(2*d-i-1)/2+j-i-1;};
            auto eval=[&](u32 x){u64 a=0;BITS(b,x)BITS(y,b)a|=one(mon(low(b),low(y)));return a;};
            for(auto&q:B.Q){u64 x=0;for(int i=0;i<d;i++)for(int j=i;j<d;j++){u64 y=i==j?eval(I[i]):eval(I[i]^I[j])^eval(I[i])^eval(I[j]);if(par(y&q))x|=one(mon(i,j));}q=x;}
            for(auto&g:gs){con(g.s);con(g.h);con(g.g);} }
''')
r('auto s=base.two(B.Q,gs[0].s),h=base.two(B.Q,gs[0].h);','auto s=base.two(B.Q,gs[0].s),h=base.two(B.Q,gs[0].h);')
r('struct Stats{u64 blocks=0,frames=0,nodes=0,calls[12]{};','struct Stats{u64 raum=0,stabil=0;int tmax=0;u64 blocks=0,frames=0,nodes=0,calls[12]{};')
r('auto& r=stats[tag];','auto& r=stats[tag];r.raum+=E.raum;r.stabil+=E.stabil;r.tmax=max(r.tmax,E.tmax);')
r('        if(!R.nodes)continue;','        cerr<<"R "<<n<<" "<<p<<" "<<m<<" "<<x<<" t<="<<R.tmax<<" Unterraeume "<<R.raum<<" stabil "<<R.stabil<<" s "<<R.seconds<<"\\n";if(!R.nodes)continue;')
open(B+'programme/wirkung/pruef_m6.cpp','w').write(s)
h=open(O+'hoch_pc.hpp').read()
h=h.replace('#include "hoch_input.hpp"','#include "../rahmen/op/hoch_input.hpp"')
a='        u32 mask=0;for(int i=0;i<m;i++)if(wt[R[w][i].j]==w-1)mask|=unit(i);'
assert h.count(a)==1
h=h.replace(a,'        if(getenv("SAAT")){static thread_local mt19937_64 z(atoi(getenv("SAAT"))+17);for(int k=0;k<4*t;k++){int i=z()%t,j=z()%t;if(i!=j){a[i]^=a[j];if(z()&1)swap(a[i],a[j]);}}}\n'+a)
open(B+'programme/wirkung/pruef_m6_pc.hpp','w').write(h)
