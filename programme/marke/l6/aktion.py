"""Verkettungstest zur in Satz 5 behaupteten Wirkung auf L selbst."""
import sys
sys.path.insert(0,'programme/wirkung')
sys.argv=['klasse2_hj.py','3','1','6']
import klasse2_hj as k  # nur Matrix- und Überlagerungsfunktionen, keine Klassendateien
S,T=k.modul((1,1),(1,))
c=1
z=2
g=[5,2,4,8,16]
C=k.Cover(S,T,c)
assert k.nach(g,g)==k.E(5) and k.ap(g,z)==z
assert k.nach(g,T)==k.nach(T,g) and k.nach(g,S)==k.nach(S,g)
assert k.ap(S,z)==z and k.ap(g,c)^c==z^k.ap(T,z)
h,a,b,w=C.alpha(g,z,1)
print('S,T,c,g,z',S,T,c,g,z)
print('Delta,kappa,a,b,w',C.Delta,C.kappa,a,b,w)
print('Quadrat g*',C.o(h,h)[1])

def check(x):
    pi,de,m=x
    assert k.nach(pi,C.SM)==pi==k.nach(pi,C.TM) and any(pi)
    assert k.nach(de,S)==de
    assert k.plus(de,k.nach(de,T))==k.nach(pi,C.Delta)
    assert k.ap(de,c)==k.ap(pi,C.kappa)
    print('pi,delta,m',[i for i,v in enumerate(pi) if v],de,m)

def transport(x):
    pi,de,m=x
    u=k.inv(g)
    q=k.nach(pi,k.inv(h[2]))
    v=k.nach(a,k.nach(u,k.inv(T)))
    de2=k.plus(k.nach(q,v),k.nach(de,u))
    return q,de2,k.ap(q,b)^m^k.ap(de2,k.ap(T,w))

x=([int(i in {4,5}) for i in range(C.D)],[0,0,1,0,0],0)
y=transport(x)
zz=transport(y)
for v in (x,y,zz):check(v)
assert zz!=x and zz[:2]==x[:2]
eps=[1,0,0,0,0]
assert k.nach(eps,S)==eps==k.nach(eps,T)
assert k.ap(eps,c)==x[2]^zz[2]==1
print('g^2=1, F_g^2(x) = x + theta(eps,0) != x')
