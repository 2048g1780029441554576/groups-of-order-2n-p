"""satz5_pruef.py P J M : prüft die berichtigte Fassung von Satz 5 (bericht_wirkung.md, Abschnitt 23) an allen Daten D mit d<M, d+e=M und allen Moduln W, dim W=e.
Benutzt Überlagerung und Moduln aus klasse2_hj.py, der Transport F_g ist hier neu geschrieben. Geprüft wird auf einer Basis von L(W), also für alle Tripel, auch nicht surjektive:
(1) F_g bildet L(W) in L(W^) ab (Gleichungen (I),(II) und Modulbedingungen);  (2) F_g theta(eps,y) = theta(eps', omega y + eps'(z)), eps'=omega eps gamma^-1;
(3) F_g F_h + F_gh hat Werte in theta(T);  (4) wie oft (3) ungleich 0 ist, dann ist F keine Wirkung auf L(W) selbst.  Die Paare (g,h) sind zufällig, feste Startzahl."""
import sys,random
import klasse2_hj as k
from collections import Counter
P,J,M=k.P,k.J,k.MT;Q=k.Q;rng=random.Random(20261230);Z=Counter()
nach,ap,plus,inv,pot,E=k.nach,k.ap,k.plus,k.inv,k.pot,k.E
class Lage:
    def __init__(s,m,b,l0,mw,bw):
        s.S,s.T=k.modul(m,b);s.d=len(s.S);s.c=k.cvek(m,l0);s.C=k.Cover(s.S,s.T,s.c);s.SW,s.TW=k.modul(mw,bw);s.e=len(s.SW);s.a=sum((l+1)*x for l,x in enumerate(m))
        C,D,d,e=s.C,s.C.D,s.d,s.e;n0,n1=[0]*D,[0]*d
        s.PI=k.homs(C.SM,s.SW,C.TM,s.TW);s.HS=k.homs(s.S,s.SW);s.WS=k.komb(k.kern(plus(s.SW,E(e))),E(e))
        roh=[(p,n1,0) for p in s.PI]+[(n0,h,0) for h in s.HS]+[(n0,n1,w) for w in s.WS];s.L=[]
        for t in k.kern([k.enc(*s.gl(x),D,d,e) for x in roh]):
            x=(n0,n1,0)
            for i,r in enumerate(roh):
                if t>>i&1:x=(plus(x[0],r[0]),plus(x[1],r[1]),x[2]^r[2])
            s.L.append(x)
        s.TH=k.stufen([s.enc(s.theta(h,0)) for h in s.HS]+[s.enc(s.theta(n1,w)) for w in s.WS])
        s.m,s.l0=m,l0
    def enc(s,x):return k.enc(*x,s.C.D,s.d,s.e)
    def gl(s,x): # Fehler in (I),(II); erste Stelle unbenutzt
        pi,de,m=x;r=nach(pi,s.C.Delta)
        for l in range(Q):r=plus(r,nach(pot(s.TW,l),nach(de,pot(s.T,(Q-l)%Q))))
        return [0]*s.C.D,r,ap(de,s.c)^ap(s.TW,m)^m^ap(pi,s.C.kappa)
    def theta(s,ep,y):
        n=0
        for l in range(Q):n^=ap(pot(s.TW,l),y)
        return [0]*s.C.D,plus(ep,nach(s.TW,nach(ep,pot(s.T,Q-1)))),ap(ep,s.c)^n
    def inL(s,x):
        pi,de,m=x;return nach(pi,s.C.SM)==nach(s.SW,pi) and nach(pi,s.C.TM)==nach(s.TW,pi) and nach(de,s.S)==nach(s.SW,de) and ap(s.SW,m)==m and s.gl(x)[1:]==([0]*s.d,0)
    def element(s): # zufälliges g=((gamma,z,i),omega)
        I=[i for i in range(1,P) if all(len(k.homs(A,pot(A,i),B,B))==len(k.homs(A,A,B,B)) for A,B in ((s.S,s.T),(s.SW,s.TW)))]
        while 1:
            i=rng.choice(I);BA=k.homs(s.S,pot(s.S,i),s.T,s.T);BW=k.homs(s.SW,pot(s.SW,i),s.TW,s.TW)
            for _ in range(60):
                g=k.zufall(BA,s.d,rng) if BA else None
                N=k.nu(s.T);fix=k.kern(plus(s.S,E(s.d)));z=k.loese([ap(N,f) for f in fix],ap(g,s.c)^s.c)
                if z is None:continue
                z=k.komb([z],fix)[0]
                for f in k.kern([ap(N,f) for f in fix]):
                    if rng.random()<.5:z^=k.komb([f],fix)[0]
                return g,z,i,k.zufall(BW,s.e,rng)
    def mal(s,g,h): # erst h, dann g: t -> t z_h -> t z_g gamma_g(z_h)
        return nach(g[0],h[0]),ap(g[0],h[1])^g[1],g[2]*h[2]%P,nach(g[3],h[3])
    def F(s,g):
        ga,z,i,om=g;assert nach(ga,s.S)==nach(pot(s.S,i),ga) and nach(ga,s.T)==nach(s.T,ga) and ap(s.S,z)==z and ap(k.nu(s.T),z)==ap(ga,s.c)^s.c
        h,a,b,w=s.C.alpha(ga,z,i);gi=inv(ga);hM=inv(h[2]);u=nach(gi,pot(s.T,Q-1)) # gamma^-1 tau^-1
        def f(x):
            pi,de,m=x;p2=nach(om,nach(pi,hM));d2=plus(nach(p2,nach(a,u)),nach(om,nach(de,gi)));m2=ap(p2,b)^ap(om,m);mu=0;y=w
            for _ in range(1,Q):y=ap(s.T,y);mu=ap(s.TW,mu)^ap(d2,y);m2^=mu
            return p2,d2,m2
        return f
def add(x,y):return plus(x[0],y[0]),plus(x[1],y[1]),x[2]^y[2]
def pruefe(L,paare):
    n1=[0]*L.d
    for _ in range(paare):
        g,h=L.element(),L.element();F,H,FH=L.F(g),L.F(h),L.F(L.mal(g,h));Z['Paare']+=1;un=False
        for x in L.L:
            y=H(x);assert L.inL(x) and L.inL(y),'(1)'
            r=L.enc(add(F(y),FH(x)));assert k.rest(L.TH,r)==0,'(3)';un|=r!=0;Z['Verkettungen']+=1
        Z['Paare ohne Wirkung auf L selbst']+=un
        for ep,y in [(q,0) for q in L.HS]+[(n1,w) for w in L.WS]:
            e2=nach(g[3],nach(ep,inv(g[0])));assert F(L.theta(ep,y))==L.theta(e2,ap(g[3],y)^ap(e2,g[1])),'(2)';Z['Verschiebungen']+=1
if __name__=='__main__':
    if (P,J)==(3,1): # Gegenbeispiel aus berichte/gegenlesen_wegA11.md, Abschnitt 2
        L=Lage((1,1),(1,),1,(1,0),(0,));g=([5,2,4,8,16],2,1,[1]);x=([int(i in (4,5)) for i in range(L.C.D)],[0,0,1,0,0],0);F=L.F(g);assert L.S==[1,2,4,24,8] and L.T==[1,6,4,8,24] and L.c==1
        y=F(x);w=F(y);print('Gegenbeispiel: g*g =',L.mal(g,g),' x,Fx,FFx:',*[([i for i,v in enumerate(t[0]) if v],t[1],t[2]) for t in (x,y,w)]);assert all(map(L.inL,(x,y,w))) and L.mal(g,g)==(E(5),0,1,[1]) and w!=x and add(w,x)==L.theta([1,0,0,0,0],0)
        print('F_g F_g x + x = theta(X0,0), also keine Wirkung auf L(W) selbst; auf den Restklassen gleich')
    for d in range(2,M):
        e=M-d
        if e>d*(d+1)//2:continue
        for nb in range(1,d//k.DW+1):
            for b in k.btypen(nb):
                for m in k.typen(d-k.DW*nb):
                    for l0 in range(Q):
                        if l0 and not m[l0-1]:continue
                        for nw in range(e//k.DW+1):
                            for bw in k.btypen(nw):
                                for mw in k.typen(e-k.DW*nw):Z['Lagen']+=1;pruefe(Lage(m,b,l0,mw,bw),6)
    print(f'p={P} j={J} |N|=2^{M}:',dict(Z),'alle Prüfungen bestanden')
