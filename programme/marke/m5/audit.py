"""Erzeugt eine Prüfübersetzung mit zusätzlichen, deterministischen Invarianten."""
from pathlib import Path
src=Path('programme/wirkung/wirkung.cpp').read_text()
def repl(a,b):
    global src
    assert src.count(a)==1,a
    src=src.replace(a,b)
repl('static inline int par', '''enum {TMAX,MU,K1,KF,NB,S1,S2,NV,HMAX,GEN,SOLL,PV,NAUT,AUF2,SLIST,ENDM};
static atomic<unsigned long long> maxima[ENDM];
static void obs(int k,u64 v){if(v>maxima[k]){
    auto a=maxima[k].load();while(v>a&&!maxima[k].compare_exchange_weak(a,v)){} }}
static u128 prod128(u128 a,u128 b){u128 r;CHECK(!__builtin_mul_overflow(a,b,&r));return r;}
static void inc64(u64& a,u64 b){CHECK(!__builtin_add_overflow(a,b,&a));}
static u128 sh128(u128 a,int b){CHECK(b<128&&(a<<b)>>b==a);return a<<b;}
static int nbit(u128 n){return n>>64?128-__builtin_clzll((u64)(n>>64)):n?64-__builtin_clzll((u64)n):0;}
static inline int par''')
repl('CHECK(T<=64);','CHECK(T<=64);obs(TMAX,T);')
repl('nb=beta.size();','''nb=beta.size();obs(MU,mu);obs(K1,k1);obs(KF,nb-k1);obs(NB,nb);
    CHECK(nb<=mu);int allDim=k1;for(auto&c:comp)allDim+=c.g*Q*c.nk;CHECK(allDim==mu);
    CHECK(!J||Q<=8);''')
repl('r*=l.pt.size();return r<<pv.size();','r=prod128(r,l.pt.size());return sh128(r,pv.size());')
repl('erg[k]+=n;', 'inc64(erg[k],n);')
repl('sum[m+J]+=v;', 'inc64(sum[m+J],v);')
repl('A.soll=o<<F.kerP.size();','A.soll=sh128(o,F.kerP.size());')
repl('int nv=(d+1)*s;', 'int nv=(d+1)*s;obs(NV,nv);')
repl('Ce=C2;', 'Ce=C2;obs(HMAX,h);')
repl('r*=a-b;', 'r=prod128(r,a-b);')
repl('o*=glq(mult[q],gO);','o=prod128(o,glq(mult[q],gO));')
repl('o*=glq(mk[k],1);o<<=e;', 'o=prod128(o,glq(mk[k],1));o=sh128(o,e);')
repl('o<<=(a-mk[Q]);} else o*=glq(a,1);','o=sh128(o,a-mk[Q]);} else o=prod128(o,glq(a,1));')
repl('CHECK(G.size()<256&&R.key.size()<4000000000u);','obs(GEN,G.size());CHECK(G.size()<256&&R.key.size()<4000000000u);')
repl('R.b.push_back({k0','CHECK(R.key.size()<4000000000u);obs(SLIST,R.key.size());R.b.push_back({k0')
repl('s+=A.soll/X.o;', 'CHECK(!__builtin_add_overflow(s,A.soll/X.o,&s));')
repl('a*=(1ull<<(k0-i))-1;b*=(1ull<<(i+1))-1;', 'a=prod128(a,(1ull<<(k0-i))-1);b=prod128(b,(1ull<<(i+1))-1);')
repl('K.o/F.len*n;', 'prod128(K.o/F.len,n);CHECK(X.o<=A.soll);')
repl('K.np=1ull<<w;', 'CHECK(w<=30);K.np=1ull<<w;')
repl('R1.w=C.k1;', 'obs(S1,C.k1*s1);R1.w=C.k1;')
repl('CHECK(kF*l2<=128);', 'obs(S2,kF*l2);CHECK(kF*l2<=128);')
repl('if(letzt&&!J){zaehle(G.lay,G.fix,s,s1,R2.b.size());continue;}', '''{
            u128 mass=0;
            for(auto&lb:ll){
              u128 z=1;
              for(size_t i=0;i<lb.size();i++){
                auto t=C.comp[i];int b=lb[i];
                for(int l=1;l<=b;l++){
                  z=prod128(z,((u128)1<<(t.g*(t.nk0-b+l)))-1);
                  u128 den=((u128)1<<(t.g*l))-1;CHECK(z%den==0);z/=den;
                }
                z=sh128(z,t.g*b*(t.nk-t.nk0));
              }
              CHECK(!__builtin_add_overflow(mass,z,&mass));
            }
            CHECK(mass==R2.key.size());maxima[AUF2]++;
          }
          if(letzt&&!J){zaehle(G.lay,G.fix,s,s1,R2.b.size());continue;}''')
repl('vector<Au> gA=A.gens();','''vector<Au> gA=A.gens();obs(PV,A.pv.size());obs(SOLL,nbit(A.soll));CHECK(A.ord()==A.soll);
  const u16 D=(1<<G.d)-1;
  for(const Au& u:gA) {
    maxima[NAUT]++;
    CHECK(u.i>0&&u.i<P);
    auto ev=[&](const u16 *a,u16 y){u16 z=0;while(y){z=C.mx(z,a[ctz(y)]);y&=y-1;}return z;};
    Ech<u64> mat;for(int a=0;a<G.d;a++)CHECK(mat.add(u.im[a]&D));
    for(int a=0;a<m;a++){
       u16 x=u.im[a];
       CHECK(ev(u.im,G.pw[a])==C.mx(x,x));
       for(int b=0;b<a;b++)CHECK(C.mx(x,u.im[b])==C.mx(u.im[b],ev(u.im,G.cj[a][b])));
       u16 y=x;for(int t=0;t<u.i;t++)y=ev(G.sg,y);
       CHECK(ev(u.im,G.sg[a])==y);
       if(J)CHECK(C.mx(u.z,ev(u.im,G.ta[a]))==C.mx(ev(G.ta,x),u.z));
    }
    if(J){
       CHECK(ev(G.sg,u.z)==u.z);
       u16 z=0;for(int t=0;t<Q;t++)z=C.mx(ev(G.ta,z),u.z);
       CHECK(ev(u.im,G.c)==C.mx(G.c,z));
    }
  }''')
repl('for(auto&[n,v]:sum)printf','''cerr<<"T mu k1 kF nb s1bits s2bits nv h gen ordBits pv autTests massTests listMax"<<endl;
  for(auto& t:maxima)cerr<<t<<" ";cerr<<endl;
  for(auto&[n,v]:sum)printf''')
src=src.replace('anz++;','inc64(anz,1);')
Path('programme/marke/m5/test.cpp').write_text(src)
