from reihe import *
def eigen():
    values={}
    for n in range(2,11):
        sums=[]
        for j in range(2,n+1):
            v=daten(n,j)
            for p in profile(n):
                if len(p)<j:continue
                q=name(p)
                method='Rangzerlegung' if len(p)==2 else 'Angepasste PC-Erzeuger'
                if len(p)>2 and p[1]==1:method=('' if p[0]>7 else method+' + ')+'Radikalformel'
                values[n,j,','.join(q)]=v.get(q,0),method
            sums.append(sum(v.values()))
        print(n,*sums,flush=True)
    return values
if __name__=='__main__':
    data=eigen()
    dest=D/'eigen.csv'
    with (D/'neu.csv').open('w') as f:
        writer=csv.writer(f,delimiter=';',lineterminator='\n')
        writer.writerow(['n','j','Profil','Anzahl','Weg'])
        for k,v in data.items():writer.writerow([*k,*v])
    if dest.exists():assert (D/'neu.csv').read_bytes()==dest.read_bytes()
    else:(D/'neu.csv').replace(dest)
    import hashlib
    digest=hashlib.sha256(dest.read_bytes()).hexdigest()
    assert digest=='0d0cd9136c400df1b5cc1e0d4bcc3333a76f3726c13fd63a33783aa95e0aedfc'
    (D/'eigen.sha256').write_text(f'{digest}  {dest}\n')
