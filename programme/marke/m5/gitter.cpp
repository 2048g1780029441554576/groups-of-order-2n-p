#include "marke.hpp"
#include "e_rang.hpp"
using namespace Alt;
// A single nonzero row is a map W -> V* + F2. B uses the first b
// coordinate forms. S is zero, independent (P), or a graph functional (G).
struct Row{
    int d,e,r,b,k,D=0;
    char kind;
    u S,mask;
    w monmask;
    int m[10][10]{},i0[55]{},i1[55]{};
    vector<z> basis;
    Row(int d0,int e0,int r0,char tag):d(d0),e(e0),r(r0),b(r-(tag=='P')),k(e-r),kind(tag),
        S(tag=='P'?1u<<b:tag=='G'?1u:0u),mask((1u<<b)-1){
        assert(1<=r&&r<=6&&r<=e&&b<=d&&d<=10&&d+e<=11);
        auto put=[&](int i,int j){m[i][j]=m[j][i]=D;i0[D]=i;i1[D++]=j;};
        for(int i=0;i<d;i++)put(i,i);
        for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)put(i,j);
        assert(D*r<=112&&D*(k+1)<=112);monmask=(w(1)<<D)-1;
        // Polar identities on all grid points instead of formal cubics.
        assert(d<=8);
        Gauss<z,112> eq;
        for(int p=0;p<D;p++){
            int i=i0[p],j=i1[p];u x=(1u<<i)|(1u<<j);
            w eval=x|(i==j?0:w(1)<<p);
            for(int t=0;t<d;t++){
                w bracket=0;
                for(u v=x&~(1u<<t);v;v&=v-1)bracket^=w(1)<<m[t][bit0(v)];
                z a=0;
                for(u v=S^(x&mask);v;v&=v-1)a^=z(bracket)<<(D*bit0(v));
                if(t<b)a^=z(eval)<<(D*t);
                eq.add(a);
            }
        }
        basis=eq.kernel(D*r);assert(basis.size()<=64);
    }
    w part(z x,int j)const{return w(x>>(D*j))&monmask;}
    w multiply(u a,u h)const{
        w out=0;
        for(;a;a&=a-1)for(u y=h;y;y&=y-1)out^=w(1)<<m[bit0(a)][bit0(y)];
        return out;
    }
    z order()const{
        z size=product(gl(b),blockOrder(d,b));
        return kind=='G'?exact(size,(1u<<b)-1):size;
    }
    struct Motion{z g,a,size;};
    vector<Motion> motions()const{
        vector<Representative> small;
        if(kind=='G'){
            // Fix e_1 in the b-dimensional quotient, not its dual.
            small=lower(b,1,1);
            for(auto& x:small)x.mat=transpose(x.mat,b);
        }else for(auto& x:glclasses[b])small.push_back({x.mat,x.size});
        z all=0;
        vector<Motion> list;
        for(auto [h,u0]:small){
            z a0=transpose(inv(h,b),b);
            z a=0;
            for(int j=0;j<b;j++)a|=z(col(a0,b,j))<<(r*j);
            if(r>b)a|=z(1)<<(r*b+b);
            assert(inv(a,r)&&act(transpose(a,r),r,S)==S);
            for(auto [g,v]:lower(d,b,h)){
                z wt=product(u0,v);
                for(int i=0;i<d;i++)for(int j=0;j<r;j++)
                    assert(parity(col(g,d,i)&col(a,r,j)&mask)==(i==j&&i<b));
                list.push_back({g,a,wt});plusEq(all,wt);
            }
        }
        assert(all==order());return list;
    }
    struct Pull{
        z g,a;
        u v[10]{};
        w t[55]{};
        Pull(const Row& R,Motion h):g(h.g),a(h.a){
            int d=R.d;z gt=transpose(g,d);
            for(int i=0;i<d;i++)v[i]=col(g,d,i);
            for(int j=0;j<R.D;j++)t[j]=R.multiply(col(gt,d,R.i0[j]),col(gt,d,R.i1[j]));
        }
    };
    vector<z> fixed(const Pull& P)const{
        z pivot[112]={},source[112];
        vector<z> out;
        for(z x:basis){
            z y=0;
            for(int i=0;i<r;i++){
                w q=part(x,i);
                y^=z(applyCols(P.t,q))<<(D*i);
                for(u v=col(P.a,r,i);v;v&=v-1)y^=z(q)<<(D*bit0(v));
            }
            while(y){
                int j=bit0(y);
                if(!pivot[j]){pivot[j]=y;source[j]=x;break;}
                y^=pivot[j];x^=source[j];
            }
            if(!y)out.push_back(x);
        }
        return out;
    }
    // Quadrattafel mit zentraler Koordinate null auf dem Gitter.
    w shift(z q,const Pull& P)const{
        if(P.g==eye(d))return 0;
        u value[256]={},lift[256]={},rel[8][8]={};
        for(int a=0;a<r;a++)for(w v=part(q,a);v;v&=v-1){
            int p=bit0(v);rel[i1[p]][i0[p]]|=1u<<a;
        }
        auto B=[&](u x,u y){return parity(x&mask&y);};
        auto carry=[&](u x,u y){return parity(x&y&S);};
        for(int i=0;i<d;i++){
            int y=1<<i;value[y]=rel[i][i];
            // X(y) X(u) = p_y(u) X(u) X(y), correction on the left.
            u mid[256]={},tag[256]={};
            for(int v=1;v<y;v++){
                int j=topbit(v),a=1<<j,h=v^a;
                u l=rel[i][j];
                mid[v]=mid[h]^l;
                if(!h)tag[v]=carry(value[a],value[y])^carry(value[a]^value[y],l)^B(a,l);
                else tag[v]=tag[h]^tag[a]^carry(mid[h],l)^B(h,l);
                value[y|v]=value[v]^value[y]^mid[v];
                lift[y|v]=lift[v]^tag[v]^carry(value[v],value[y])^carry(value[v]^value[y],mid[v])^B(v,mid[v]);
                if(!h)assert(!lift[y|v]);
            }
        }
        w out=0;
        for(int p=0;p<D;p++){
            int i=i0[p],j=i1[p];u x=(1u<<i)|(1u<<j),gx=P.v[i]^(j==i?0:P.v[j]);
            // Since S is zero or a coordinate fixed by a, the map on
            // W with zero central correction is an additive lift.
            assert(value[gx]==act(P.a,r,value[x]));
            u z0=lift[gx];
            if(i!=j){
                u l=0;
                for(u v=P.v[i];v;v&=v-1)l^=applyCols(rel[bit0(v)],P.v[j]);
                z0^=parity(S&l)^B(gx,l)^((out>>i)&1)^((out>>j)&1);
            }
            out|=w(z0)<<p;
        }
        return out;
    }
    struct Trace{
        const Row& R;
        const Pull& P;
        Family& F;
        Big N;
        int r,D;
        z delta[64]{};
        Trace(const Row& row,const Pull& p,Family& f,u beta):R(row),P(p),F(f),r(f.r),D(R.D){
            assert(r==R.r||r==R.r+1);
            // Common quotient for (L,zeta), with ALL higher C4 bits free.
            for(int i=0;i<D;i++)N.add(P.t[i]^(w(1)<<i));
            for(int i=0;i<R.d;i++)N.add(z(P.t[i]^(w(1)<<i))<<D);
            for(int j=0;j<r;j++)for(int i=0;i<R.d;i++){
                z a=z(R.S>>j&1)<<i;
                if(j<R.b)a^=z(1)<<R.m[i][j];
                if(beta>>j&1)a^=z(1)<<(D+i);
                N.add(a);
            }
            for(int i=0;i<F.n;i++){
                w lambda=0;
                for(u v=beta;v;v&=v-1)lambda^=R.part(F.mats[i],bit0(v));
                assert(!(lambda>>R.d)&&applyCols(P.t,lambda)==lambda);
                z a=R.shift(F.mats[i],P);
                for(int l=0;l<R.d;l++)if(popcount(lambda&P.v[l])&2)a^=z(1)<<(D+l);
                delta[i]=N.reduce(a);
            }
        }
        z omega(int k,bool test)const{
            if(k<0)return 0;
            z total=0;
            for(auto h:extra[k]){
                Quotient M;M.b=N;
                for(int j=0;j<k;j++)for(int i=0;i<D;i++){
                    z x=z(P.t[i])<<(D*(j+1)+R.d);
                    for(u m=(col(h.K,k,j)<<1)|((h.pi>>j)&1);m;m&=m-1)x^=z(1)<<(D*bit0(m)+i+((m&1)?0:R.d));
                    M.b.add(x);
                }
                M.finish(D*(k+1)+R.d);
                Pencil W(F,(k+1)*r,M.f);
                for(int i=0;i<F.n;i++){
                    for(int j=0;j<r;j++){
                        z x=R.part(F.mats[i],j);
                        for(int b=0;b<=k;b++)W.ts[b*r+j][i]=M(x<<(D*b+(b?R.d:0)));
                    }
                    W.ts[(k+1)*r][i]=M(delta[i]);
                }
                plusEq(total,product(h.size,W.sum(test)));
            }
            return exact(total,gl(k)<<k);
        }
    };
    // Work with the augmented row (B,S,beta). Simultaneously impose
    // beta q pure for every fixed beta. No lambda or carry enumeration.
    z marked4(const Pull& P,const vector<z>& sol,bool test)const{
        z sum=0;
        auto weight=[&](int dim,u beta,vector<z> basis){
            Family F(dim,D,basis);if(!F.nonempty())return;
            Trace T(*this,P,F,beta);
            int l=e-dim;
            z a=T.omega(l,test),b=T.omega(l-1,test);
            assert(a>=b);plusEq(sum,a-b);
        };
        if(k>0){
            vector<z> extended=sol;
            Gauss<u,10> eq;
            for(int i=0;i<d;i++)eq.add(P.v[i]^(1u<<i));
            for(u v:eq.kernel(d))extended.push_back(z(v)<<(D*r));
            weight(r+1,1u<<r,extended);
        }
        Gauss<u,10> eq;
        for(int j=0;j<r;j++)eq.add(col(P.a,r,j)^(1u<<j));
        auto bs=eq.kernel(r);
        for(u l=1;l<(1u<<bs.size());l++){
            u beta=applyCols(bs.data(),l);
            Gauss<w,64> pure;
            for(int t=d;t<D;t++){
                w row=0;
                for(int j=0;j<int(sol.size());j++)for(u v=beta;v;v&=v-1)
                    if(part(sol[j],bit0(v))>>t&1)row^=w(1)<<j;
                pure.add(row);
            }
            vector<z> restricted;
            for(w x:pure.kernel(sol.size()))restricted.push_back(applyCols(sol.data(),x));
            weight(r,beta,restricted);
        }
        return sum;
    }
    z go(int stride,bool test)const{
        Family full(r,D,basis);
        if(!full.nonempty())return 0;
        auto list=motions();int len=list.size();
        z total=0;
        #pragma omp parallel
        {
            z partSum=0;
            #pragma omp for schedule(dynamic,4)
            for(int i=0;i<len;i+=stride){
                auto h=list[i];Pull P(*this,h);
                auto sol=fixed(P);Family F(r,D,sol);
                if(!F.nonempty())continue;
                plusEq(partSum,product(marked4(P,sol,test),h.size));
            }
            #pragma omp critical
            plusEq(total,partSum);
        }
        if(stride!=1)return 0;
        return exact(total,order());
    }
};
int main(int argc,char**argv){
    assert(argc==3||argc==4);prepare();
    int n=stoi(argv[1]),step=stoi(argv[2]);assert(n<=11&&step>0);
    for(int d=2;d<n-2;d++){
        int e=n-1-d;if(e>d*(d+1)/2)continue;
        z sum=0;
        for(int r=1;r<=min(e,d+1);r++)for(char tag:{'B','G','P'}){
            if(r>d&&tag!='P')continue;
            Row row(d,e,r,tag);z v=row.go(step,argc==4);
            plusEq(sum,v);
            cerr<<d<<e<<" "<<r<<" "<<tag<<" "<<str(v)<<endl;
        }
        cout<<d<<e<<1<<" "<<str(sum)<<endl;
    }
}
