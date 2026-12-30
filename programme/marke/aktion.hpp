#include "grund.hpp"
#include <numeric>
using uint=unsigned;
using Class=pair<u64,vector<int>>;
using Key=pair<int,int>;
map<Key,vector<Class>> classes;
void read_gap(){
    ifstream f("basis4096/basis2048/eltern/stabilisatoren.txt");
    int n,i,d,z;u64 o;
    while(f>>n>>i>>d>>o>>z){
        auto &v=classes[{n,i}];
        assert(v.empty());
        u64 mass=0;
        for(int j=0;j<z;j++){
            u64 a;f>>a;
            vector<int>g(d); for(auto&x:g)f>>x;
            v.emplace_back(a,g);mass+=a;
        }
        assert(mass==o);
    }
    assert(classes.size()==405);
}
int bit(uint x){return __builtin_ctz(x);}
template<class T> T apply_map(const T *a,uint x){
    T y=0;
    for(;x;x&=x-1)y^=a[bit(x)];
    return y;
}
struct Lin{
    u64 basis[64]={};
    int r=0;
    bool add(u64 x){
        while(x){
            auto& w=basis[__builtin_ctzll(x)];
            if(!w){w=x;++r;return true;}
            x^=w;
        }
        return false;
    }
};
struct Work {
    int a,d,e,D,m,t,h;
    uint syz[16]={},relation[32]={},index[8][8]={};
    uint B[8][8]={},S[8]={};
    uint selected[32]={},projection[32]={},wproj[32]={},synproj[32]={};
    uint lifts[16][24]={};
    uint T[16],C[16],A[32];
    int cols[32],rows[32];
    uint z[8],piv[8],R[8],RI[8];
    U sum;
    vector<uint> images;
    // At each pivot retain both the basis element and its coordinates.
    void prepare(const Job& j){
        a=j.a; d=j.d; e=a-d; t=j.t;
        D=d*(d+1)/2;m=D-e;
        assert(t<=16&&e<=6&&d<=7&&d*e<=24);
        int k=0;
        for(int i=0;i<d;i++){index[i][i]=k;cols[k]=i;rows[k++]=i;}
        for(int i=0;i<d;i++)for(int l=i+1;l<d;l++){
            index[i][l]=index[l][i]=k;cols[k]=i;rows[k++]=l;
        }
        const auto sy=syzygies(d,j.Q);
        // Separate echelon elimination for the tensor and quadratic spaces.
        uint pp[32]={},inv[32]={};
        for(int i=0;i<t;i++){
            syz[i]=sy[i];uint x=sy[i],r=1u<<i;
            while(x&&pp[bit(x)]){r^=inv[bit(x)];x^=pp[bit(x)];}
            assert(x);pp[bit(x)]=x;inv[bit(x)]=r;
            for(int j0=0;j0<e;j0++){
                for(int l=0;l<d;l++) if(sy[i]>>(j0*(d+1)+l)&1)B[l][j0]|=1u<<i;
                if(sy[i]>>(j0*(d+1)+d)&1) S[j0]|=1u<<i;
            }
        }
        for(int i=(d+1)*e-1;i>=0;i--)if(pp[i])
            synproj[i]=inv[i]^apply_map(synproj,pp[i]^(1u<<i));
        fill_n(pp,32,0);fill_n(inv,32,0);
        for(int i=0;i<e;i++){
            uint x=j.Q[i],r=1u<<i;
            for(uint y=x;y;y&=y-1)relation[bit(y)]|=1u<<i;
            while(x&&pp[bit(x)]){r^=inv[bit(x)];x^=pp[bit(x)];}
            assert(x);pp[bit(x)]=x;inv[bit(x)]=r;
        }
        int f=0;
        for(int i=D-1;i>=0;i--){
            if(pp[i]){
                projection[i]=apply_map(projection,pp[i]^(1u<<i));
                wproj[i]=inv[i]^apply_map(wproj,pp[i]^(1u<<i));
            }else{
                selected[f]=i;projection[i]=1u<<f++;
            }
        }
        assert(f==m);
        for(int i=0;i<t;i++)for(int j0=0;j0<e;j0++){
            uint l=sy[i]>>(j0*(d+1));
            for(int k0=0;k0<d;k0++){
                uint val=(l>>d&1)?projection[k0]:0;
                for(int u=0;u<d;u++)if(l>>u&1) val^=projection[index[u][k0]];
                lifts[i][j0*d+k0]=val;
            }
        }
        images.resize(1<<t);
    }
    uint pairing(uint x,uint v) const {
        uint b=0;
        for(;x;x&=x-1)b^=apply_map(B[bit(x)],v);
        return b;
    }
    // Normal form of the word x^a x^u. One bit of tag for every syzygy.
    pair<uint,uint> collect(uint x,uint u) const {
        uint v=0,tag=0;
        for(;u;u&=u-1){
            int i=bit(u);
            tag^=apply_map(B[i],v);
            for(int j=d-1;j>=i;j--)if(x>>j&1){
                uint q=relation[index[i][j]];
                tag^=pairing(x&(~1u<<j),q)^apply_map(S,q&v);
                v^=q;
            }
            x^=1u<<i;
        }
        return {v,tag};
    }
    void action(const vector<int>& g){
        uint w[8]={},tags[32]={},values[32]={};
        uint syact[16]={};
        fill_n(C,t,0);fill_n(A,m,0);
        for(int j=0;j<D;j++){
            int i=cols[j],l=rows[j];
            auto [u,z0]=collect(g[l],g[i]);
            if(i!=l){
                auto [v,y]=collect(g[i],g[l]);
                u^=v;z0^=y^apply_map(S,v&u);
            }
            values[j]=u;tags[j]=z0;
        }
        // wproj contains coefficient functionals dual to the independent Q.
        // Pulling back a coordinate quadratic produces its monomial vector.
        for(int i=0;i<e;i++){
            uint p=0;for(int j=0;j<D;j++)p|=((values[j]>>i)&1)<<j;
            assert(apply_map(projection,p)==0);
            for(uint b=apply_map(wproj,p);b;b&=b-1)w[bit(b)]|=1u<<i;
        }
        for(int j=0;j<D;j++){
            uint v=0;
            for(uint p=relation[j];p;p&=p-1){
                uint u=w[bit(p)];
                tags[j]^=apply_map(S,v&u);v^=u;
            }
            assert(v==values[j]);
            for(uint p=tags[j];p;p&=p-1)C[bit(p)]^=projection[j];
            int i=cols[j],l=rows[j];
            for(int k=0;k<m;k++){
                int r=cols[selected[k]],s=rows[selected[k]];
                int h0=((g[i]>>r)&(g[l]>>s))&1;
                if(r!=s && i!=l)h0^=((g[i]>>s)&(g[l]>>r))&1;
                if(r==s && i!=l)h0=0;
                if(h0) A[k]^=projection[j];
            }
        }
        for(int i=0;i<e;i++)for(int j=0;j<=d;j++){
            uint val=j==d?apply_map(S,w[i]):pairing(g[j],w[i]);
            for(;val;val&=val-1)syact[bit(val)]|=1u<<(i*(d+1)+j);
        }
        Span check;
        for(int i=0;i<t;i++){
            T[i]=apply_map(synproj,syact[i]);
            assert(apply_map(syz,T[i])==syact[i]);check.add(T[i]);
        }
        assert(check.rank==t);
        for(int k=1;k<(1<<t);k++)images[k]=images[k&(k-1)]^T[bit(k)];
    }
    // Work bis hierher aus basis4096/basis2048/eltern/klasse3.cpp (Pfad, Breite, Grenze).
};
