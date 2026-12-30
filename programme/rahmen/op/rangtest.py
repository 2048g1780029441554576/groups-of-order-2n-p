from ausgabe import *
hi=int(sys.argv[1])
c=dataset()
ref=Counter({k:v for k,v in c.items() if k[3].count(',')==1 and k[2]>1 and k[0]<=hi})
x=read(*sys.argv[2:])
assert x==ref,(x-ref,ref-x)
print('Rangformel',len(x),sum(x.values()))
if hi<=9:
    check(x,lambda n,p,m,s:n<=hi and s.count(',')==1 and m>1)
