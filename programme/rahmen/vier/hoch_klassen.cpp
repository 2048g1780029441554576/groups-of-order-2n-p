#include <climits>
#include "hoch_input.hpp"
inline u32 bit(int i){return unit(i);}
inline int low(u32 x){return loBit(x);}
struct Conditions{Piv<u32> p;int rank=0;void put(u32 a){p.add(a);rank=p.rank;}};
struct Geometry{
    int d,n;u32 q[128]{},polar[128][128]{},color[128]{};
    explicit Geometry(const Parent& p):d(p.d),n(1<<d){
        int frequency[64]={};
        for(int x=0;x<n;x++){
            u32 mask=x;
            int k=d;
            for(int i=0;i<d;i++)for(int j=i+1;j<d;j++){
                if((x&bit(i))&&(x&bit(j)))mask|=bit(k);
                k++;
            }
            for(int s=0;s<int(p.q.size());s++)q[x]|=__builtin_parity(mask&p.q[s])<<s;
            frequency[q[x]]++;
        }
        for(int x=0;x<n;x++){
            int zero=0;bool contains=false;
            for(int y=0;y<n;y++){
                u32 w=polar[x][y]=q[x]^q[y]^q[x^y];
                zero+=w==0;contains|=w==q[x];
            }
            color[x]=frequency[q[x]]|(zero<<8)|(contains<<16)|((q[x]==0)<<17);
        }
    }
};
struct Op{
    u32 perm[128]{};
    u64 tag[128]{},sorted[128]{};
    u64 weight;
    Op(const Geometry& z,const vector<int>& g,u64 w):weight(w){
        bool seen[128]={};
        for(int x=0;x<z.n;x++){
            if(x)perm[x]=perm[x&(x-1)]^g[low(u32(x))];
            assert(perm[x]<u32(z.n)&&!seen[perm[x]]);seen[perm[x]]=true;
        }
        // Unabhängiger Test, dass q(Ax) einen invertierbaren linearen
        // Wechsel auf W definiert, auch auf allen abhängigen W-Werten.
        u32 dom[8]={},cod[8]={};Conditions check;int rank=0;
        for(int x=1;x<z.n;x++){
            u32 a=z.q[x],b=z.q[perm[x]];
            while(a&&dom[low(a)]){int s=low(a);a^=dom[s];b^=cod[s];}
            if(a){int s=low(a);dom[s]=a;cod[s]=b;rank++;check.put(b);}
            else assert(!b);
        }
        assert(check.rank==rank);
        // Konjugationsinvarianten eines Vektors. Ein Gleichstand in diesem
        // Filter wird immer mit der vollständigen Suche entschieden.
        u32 depth[128]={};
        for(int y=0;y<z.n;y++){
            int x=y;
            for(int i=0;i<z.d;i++){x^=perm[x];depth[x]|=bit(i);}
        }
        for(int x=1;x<z.n;x++){
            u32 base[7]={},pre[7]={};int j=0;u32 u=x,poly;
            while(true){
                u32 a=u,b=bit(j++);
                while(a&&base[low(a)]){int s=low(a);a^=base[s];b^=pre[s];}
                if(!a){poly=b;break;}
                int s=low(a);base[s]=a;pre[s]=b;u=perm[u];
            }
            tag[x]=z.color[x]|(u64(poly)<<18)|(u64(depth[x])<<26)|
                (u64(z.color[x^perm[x]])<<33)|(u64(!z.polar[x][perm[x]])<<51);
        }
        copy_n(tag,z.n,sorted);sort(sorted,sorted+z.n);
    }
};
struct Matcher{
    const Geometry& z;const Op& A;
    // x ist die geordnete Quellbasis. Innerhalb einer zyklischen Kette ist
    // x[i+1]=A x[i]. An ihrem Ende nennt link[i] die Linearkombination.
    u32 x[7],link[7]{},src[128]{},codes[7][8]{};
    u32 image[64]{},dst[128]{},y[7]{},allowed[7][128]{};
    bool occupied[128]{};int cnt[7]{};
    const Op* B=nullptr;
    const Geometry* dest=nullptr;
    Matcher(const Geometry& z_,const Op& a):z(z_),A(a){
        int idx[128],index[64],len=1;
        fill_n(idx,128,-1);fill_n(index,64,-1);index[0]=idx[0]=0;
        u32 pre[64]={};
        auto encode=[&](u32 w){
            if(index[w]>=0)return u32(index[w]);
            int v=len;
            for(int j=0;j<v;j++){pre[v+j]=pre[j]^w;index[pre[v+j]]=v+j;}
            len*=2;return u32(64+v);
        };
        for(int i=0;i<z.d;i++){
            if(i&&!link[i-1])x[i]=A.perm[x[i-1]];
            else{
                int best=INT_MAX;
                for(int v=1;v<z.n;v++)if(idx[v]<0){
                    int n=0;
                    for(int t=1;t<z.n;t++)n+=idx[t]<0&&A.tag[v]==A.tag[t];
                    int score=n*2+(idx[A.perm[v]]>=0||A.perm[v]==u32(v));
                    if(score<best){best=score;x[i]=v;}
                }
            }
            assert(idx[x[i]]<0);
            for(int j=0;j<(1<<i);j++){
                src[bit(i)+j]=src[j]^x[i];idx[src[bit(i)+j]]=bit(i)+j;
            }
            int q=idx[A.perm[x[i]]];if(q>=0)link[i]=q;
            codes[i][i]=encode(z.q[x[i]]);
            for(int j=0;j<i;j++)codes[i][j]=encode(z.polar[x[i]][x[j]]);
        }
        assert(link[z.d-1]);occupied[0]=true;
    }
    void target(const Op& other,const Geometry* dstGeom=nullptr){
        B=&other;
        dest=dstGeom?dstGeom:&z;
        assert(dest->d==z.d);
        for(int i=0;i<z.d;i++){
            cnt[i]=0;
            if(!i||link[i-1])for(int j=1;j<z.n;j++)
                if(A.tag[x[i]]==B->tag[j])allowed[i][cnt[i]++]=j;
        }
    }
    bool check(u32 code,u32 w){
        if(code<64)return image[code]==w;
        u32 m=code-64;
        for(u32 j=0;j<m;j++)if(image[j]==w)return false;
        for(u32 j=0;j<m;j++)image[m+j]=image[j]^w;
        return true;
    }
    bool accept(int i,u32 v){
        if(occupied[v]||A.tag[x[i]]!=B->tag[v])return false;
        if(!check(codes[i][i],dest->q[v]))return false;
        for(int j=0;j<i;j++)if(!check(codes[i][j],dest->polar[v][y[j]]))return false;
        y[i]=v;
        int p=bit(i);
        for(int t=0;t<p;t++){
            u32 r=v^dst[t];
            if(A.tag[src[p+t]]!=B->tag[r])return false;
            dst[p+t]=r;
        }
        return !link[i]||B->perm[v]==dst[link[i]];
    }
    void mark(int i,bool value){
        for(int j=1<<i;j<(2<<i);j++)occupied[dst[j]]=value;
    }
    bool extend(int i,u32 v){
        if(!accept(i,v))return false;
        mark(i,true);
        bool ok=exists(i+1);
        mark(i,false);return ok;
    }
    bool exists(int i){
        if(i==z.d)return true;
        if(i&&!link[i-1])return extend(i,B->perm[y[i-1]]);
        for(int j=0;j<cnt[i];j++)if(extend(i,allowed[i][j]))return true;
        return false;
    }
    u64 centralizer(){
        target(A);u64 value=1;
        for(int i=0;i<z.d;i++){
            if(!i||link[i-1]){
                u64 orbit=1;
                for(int j=0;j<cnt[i];j++)if(allowed[i][j]!=x[i])orbit+=extend(i,allowed[i][j]);
                assert(!__builtin_mul_overflow(value,orbit,&value));
            }
            assert(accept(i,x[i]));mark(i,true);
        }
        for(int i=0;i<z.d;i++)mark(i,false);
        return value;
    }
};
#ifndef HOCH_MASSE
int main(int argc,char** argv){
    read_data();int limit=argc>1?stoi(argv[1]):0;
    for(auto& [de,ps]:lists){
        int n=0;
        for(auto& p:ps){
            Key key={p.order,p.id};
            if(!table.contains(key))continue;
            assert(ord.at(key)==p.orderGL);
            if(limit&&n++>=limit)break;
            auto& data=table.at(key);Geometry geom(p);
            auto t=clock();
            u64 order=ord.at(key),mass=0,comparisons=0;
            vector<Op> done;done.reserve(data.size());
            for(auto& [w,g]:data){
                Op op(geom,g,w);Matcher m(geom,op);
                u64 c=m.centralizer();
                assert(order%c==0&&order/c==w);
                for(auto& b:done)if(b.weight==w&&equal(b.sorted,b.sorted+geom.n,op.sorted)){
                    comparisons++;m.target(b);assert(!m.exists(0));
                }
                done.push_back(op);mass+=w;
            }
            assert(mass==order);
            cout<<p.d<<" "<<p.q.size()<<" "<<p.id<<" "<<order<<" "<<done.size()<<" "<<comparisons<<" "<<double(clock()-t)/CLOCKS_PER_SEC<<endl;
        }
    }
    return 0;
}
#endif
