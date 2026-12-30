#define RANG
#include "op.cpp"
int main(int argc,char** argv){
    mt19937 gen(2111);
    using Q=BinarySystem;
    for(int k=0;k<atoi(argv[1]);k++){
        int n=gen()%12+1,r=gen()%10+1,h=gen()%6;
        Q::Line L{};
        Q::Terms t;
        Q::Space lin;
        for(int i=0;i<h;i++)lin.add(gen()%unit(r));
        for(int i=0;i<=n;i++)L[i]=gen()%unit(r);
        for(int i=1;i<=n;i++)for(int j=i+1;j<=n;j++)
            if(gen()%3==0)t.push_back({i,j,gen()%unit(r)});
        U ref=0;
        for(int i=1;i<(1<<(n+1));i+=2){
            U z=0;
            BITS(b,unsigned(i))z^=L[low(b)];
            for(auto w:t)if((i>>w.i)&(i>>w.j)&1)z^=w.col;
            if(!lin.reduce(z))ref+=big(h-pop(lin.mask));
        }
        auto z=Q::count(L,t,one(n+1)-2,lin,h); if(ref!=z){ cerr<<k<<" "<<n<<" "<<r<<" "<<h<<" want "<<decimal(ref)<<" got "<<decimal(z)<<" mask "<<decimal(lin.mask)<<"\n"; for(int i=0;i<=n;i++)cerr<<decimal(lin.reduce(L[i]))<<" ";cerr<<"\n"; for(auto v:t)cerr<<v.i<<","<<v.j<<":"<<decimal(v.col)<<" ";cerr<<"\n";return 1;}
    }
    cout<<"OK "<<argv[1]<<" Systeme\n";
}
