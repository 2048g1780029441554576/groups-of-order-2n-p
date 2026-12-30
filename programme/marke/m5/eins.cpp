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
    int m[10][10]{},i0[55]{},i1[55]{},cubic[10][10][10]{};
    vector<z> basis;
    Row(int d0,int e0,int r0,char tag):d(d0),e(e0),r(r0),b(r-(tag=='P')),k(e-r),kind(tag),
        S(tag=='P'?1u<<b:tag=='G'?1u:0u),mask((1u<<b)-1){
        assert(1<=r&&r<=6&&r<=e&&b<=d&&d<=10&&d+e<=11);
        auto put=[&](int i,int j){m[i][j]=m[j][i]=D;i0[D]=i;i1[D++]=j;};
        for(int i=0;i<d;i++)put(i,i);
        for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)put(i,j);
        assert(D*r<=112&&D*(k+1)<=112);monmask=(w(1)<<D)-1;
        int n=0;
        for(int i=0;i<d;i++)for(int j=i;j<d;j++)for(int l=j;l<d;l++){
            int t[]={i,j,l};
            do{cubic[t[0]][t[1]][t[2]]=n;}while(next_permutation(t,t+3));n++;
        }
        assert(n<=220);
        // beta(S(q)) + sum x_i q_i = 0, with squares as formal monomials.
        z eq[220]={};
        for(int a=0;a<r;a++)for(int h=0;h<D;h++){
            z y=z(1)<<(D*a+h);int i=i0[h],j=i1[h];
            if(S>>a&1){eq[cubic[i][i][j]]^=y;eq[cubic[i][j][j]]^=y;}
            if(a<b)eq[cubic[a][i][j]]^=y;
        }
        Big E;
        for(int i=0;i<n;i++)E.add(eq[i]);
        basis=E.kernel(D*r);assert(basis.size()<=64);
        for(z v:basis)for(int j=0;j<n;j++)assert(!parity(v&eq[j]));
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
    // Compute the central error of lifting a change of generators. The
    // normal form puts the V letters first, then W and the final bit.
    w shift(z q,const Pull& P)const{
        if(P.g==eye(d))return 0;
        u rel[55]={};
        for(int i=0;i<r;i++)for(w x=part(q,i);x;x&=x-1)rel[bit0(x)]|=1u<<i;
        auto collect=[&](u x,u y){
            u mid=0,tag=0;
            for(;y;y&=y-1){
                int i=bit0(y);
                tag^=mid&mask&(1u<<i);
                for(int j=d-1;j>=i;j--)if(x>>j&1){
                    u add=rel[m[i][j]];
                    tag^=add&x&mask&(~1u<<j);
                    tag^=add&mid&S;mid^=add;
                }
                x^=1u<<i;
            }
            return pair(mid,tag);
        };
        w out=0;
        for(int j=0;j<D;j++){
            int i=i0[j],l=i1[j];
            auto [mid,tag]=collect(P.v[l],P.v[i]);
            if(i!=l){
                auto [other,tg]=collect(P.v[i],P.v[l]);
                mid^=other;tag^=tg^(mid&other&S);
            }
            u rhs=0;
            for(u bits=rel[j];bits;bits&=bits-1){
                u val=col(P.a,r,bit0(bits));
                tag^=rhs&val&S;rhs^=val;
            }
            assert(rhs==mid);
            out|=w(parity(tag))<<j;
        }
        return out;
    }
    struct Trace{
        const Row& R;
        const Pull& P;
        Family& F;
        Big N;
        int r,D;
        w delta[64]{};
        bool moved=false;
        Trace(const Row& row,const Pull& p,Family& f,u beta=0,u lam=0):R(row),P(p),F(f),r(f.r),D(R.D){
            assert(r==R.r||(!beta&&r==R.r+1));
            for(int i=0;i<D;i++)N.add(P.t[i]^(w(1)<<i));
            auto sh=[&](int j,int i)->w{
                return (w(R.S>>j&1)<<i)^(j<R.b?w(1)<<R.m[i][j]:0);
            };
            for(int j=0;j<R.r;j++)for(int i=0;i<R.d;i++)
                N.add(sh(j,i)^((beta>>j&1)?sh(bit0(beta),i):0));
            w offset=0;
            if(beta)for(int i=0;i<R.d;i++)if(__builtin_popcount(P.v[i]&lam)&2)
                offset^=sh(bit0(beta),i);
            for(int i=0;i<F.n;i++){
                w x=0;
                for(u v=beta;v;v&=v-1)x^=R.part(F.mats[i],bit0(v));
                assert(!x||x==lam);
                delta[i]=N.reduce(R.shift(F.mats[i],P)^(x?offset:0));
            }
        }
        z omega(int k,bool test)const{
            if(k<0)return 0;
            z total=0;
            for(auto h:extra[k]){
                Quotient M;M.b=N;
                for(int j=0;j<k;j++)for(int i=0;i<D;i++){
                    z x=z(P.t[i])<<(D*(j+1));
                    for(u m=(col(h.K,k,j)<<1)|((h.pi>>j)&1);m;m&=m-1)x^=z(1)<<(D*bit0(m)+i);
                    M.b.add(x);
                }
                M.finish(D*(k+1));
                Pencil W(F,(k+1)*r,M.f);
                for(int i=0;i<F.n;i++){
                    for(int j=0;j<r;j++){
                        z x=R.part(F.mats[i],j);
                        for(int b=0;b<=k;b++)W.ts[b*r+j][i]=M(x<<(D*b));
                    }
                    W.ts[(k+1)*r][i]=M(delta[i]);
                }
                plusEq(total,product(h.size,W.sum(test)));
            }
            return exact(total,gl(k)<<k);
        }
    };
    // Die lambda-Quadrik liegt entweder im minimalen Träger oder vergrößert
    // ihn um eine Dimension. Im ersten Fall erzwingt Injektivität das Bit 1.
    z marked4(const Pull& P,const vector<z>& sol,bool test)const{
        z sum=0;
        vector<u> fixedForms;
        z gt=transpose(P.g,d);
        for(u v=1;v<(1u<<d);v++)if(act(gt,d,v)==v)fixedForms.push_back(v);
        if(fixedForms.empty())return 0;
        auto weight=[&](Family& F,int l,u beta,u lambda){
            if(!F.nonempty())return;
            Trace T(*this,P,F,beta,lambda);
            z upper=T.omega(l,test),lower=T.omega(l-1,test);
            assert(upper>=lower);plusEq(sum,upper-lower);
        };
        if(k>0){
            vector<z> basis=sol;Gauss<u,10> span;
            for(u v:fixedForms)if(span.add(v))basis.push_back(z(v)<<(D*r));
            Family F(r+1,D,basis);weight(F,k-1,0,0);
        }
        z at=transpose(P.a,r);
        for(u beta=1;beta<(1u<<r);beta++)if(act(at,r,beta)==beta){
            w piv[55]={};z mat[55];vector<z> space;
            for(z y:sol){
                w x=0;
                for(u j=beta;j;j&=j-1)x^=part(y,bit0(j));
                while(x&&piv[bit0(x)]){int t=bit0(x);x^=piv[t];y^=mat[t];}
                if(x){piv[bit0(x)]=x;mat[bit0(x)]=y;}
                else space.push_back(y);
            }
            for(u v:fixedForms){
                w x=v;z y=0;
                while(x&&piv[bit0(x)]){int t=bit0(x);x^=piv[t];y^=mat[t];}
                if(x)continue;
                space.push_back(y);
                Family F(r,D,space);
                weight(F,k,beta,v);
                space.pop_back();
            }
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
