#pragma once
#include "aktion.hpp"
#include <chrono>
#include <omp.h>
#include <functional>
#include <bit>
#include <limits>
#include <cstdlib>

string dez(U x){
    if(x<10)return string(1,char('0'+x));
    return dez(x/10)+char('0'+x%10);
}
U divexact(U a,U b){assert(b && a%b==0);return a/b;}
U mul(U a,U b){U p; if(__builtin_mul_overflow(a,b,&p))abort();return p;}
void increase(U& a,U b){if(__builtin_add_overflow(a,b,&a))abort();}
U fr(int n,int r){U x=1;for(int i=0;i<r;i++)x=mul(x,(U(1)<<n)-(U(1)<<i));return x;}
U gauss(int n,int r){return divexact(fr(n,r),fr(r,r));}
int low(U x){return u64(x)?__builtin_ctzll(x):64+__builtin_ctzll(x>>64);}
template<class W,int N>struct Basis{
    W b[N]={};
    int r=0;
    bool add(W x){
        while(x){
            int k=low(x);
            W &y=b[k];
            if(!y){y=x;++r;return true;}
            x^=y;
        }
        return false;
    }
};
template<class F> void rref(int n,int left,uint free,int depth,uint *out,F &f){
    if(left==0){f(out);return;}
    if(n>left)rref(n-1,left,free|(1u<<(n-1)),depth,out,f);
    for(uint k=free;;k=(k-1)&free){
        out[depth]=(1u<<(n-1))|k;
        rref(n-1,left-1,free,depth+1,out,f);
        if(!k)break;
    }
}
template<class F>void spaces(int n,int k,F f){
    uint out[16];
    if(k<=n)rref(n,k,0,0,out,f);
}
struct Count: Work {
    // Beliebige Basis von U. R direkt als Bilder, z und images[z] in T.
    template<class W,int N> U score(){
        Basis<W,N> eq;
        W correction=0,sh[24]={};
        fill_n(RI,h,0);
        for(int i=0;i<h;i++)for(uint r=R[i];r;r&=r-1)RI[bit(r)]|=1u<<i;
        for(int i=0;i<h;i++){
            correction^=W(apply_map(C,z[i]))<<(m*i);
            for(uint k=images[z[i]];k;k&=k-1){
                auto row=lifts[bit(k)];
                for(int j=0;j<d*e;j++)sh[j]^=W(row[j])<<(m*i);
            }
            W coeff=0;
            for(uint k=RI[i];k;k&=k-1)coeff|=W(1)<<(bit(k)*m);
            for(int j=0;j<m;j++)eq.add((W(A[j])<<(i*m))^(coeff<<j));
        }
        for(int j=0;j<d*e;j++)eq.add(sh[j]);
        if(eq.add(correction))return 0;
        return U(1)<<(h*m-eq.r);
    }
    void addscore(){
        increase(sum, h*m<=64?score<u64,64>():score<U,128>());
    }
    void plain(uint *v){
        for(int i=0;i<h;i++){
            uint y=images[v[i]],r=0;
            for(int l=0;l<h;l++)if(y&(v[l]&-v[l])){y^=v[l];r|=1u<<l;}
            if(y)return;
            R[i]=r;z[i]=v[i];
        }
        addscore();
    }
    // Pointwise fixed U. Dual over coker(A-I). The character of the
    // affine translation C is retained in the extra bit d*e.
    U pointwise(const vector<uint>& fix){
        int p=fix.size();
        if(p<h)return 0;
        vector<uint> y;
        for(uint i=0;i<(1u<<m);i++){
            bool ok=true;
            for(int j=0;j<m;j++)if(__builtin_parity((A[j]^(1u<<j))&i)){ok=false;break;}
            if(ok)y.push_back(i);
        }
        int f=__builtin_ctz(y.size());
        assert(y.size()==(1u<<f) && f*h<=21 && (p+f)*h<127);
        vector<array<uint,16>> blocks(y.size());
        for(uint i=0;i<y.size();i++)for(int j=0;j<p;j++){
            uint b0=0;
            for(uint a0=fix[j];a0;a0&=a0-1){
                int r=bit(a0);
                b0^=__builtin_parity(C[r]&y[i])<<(d*e);
                for(int l=0;l<d*e;l++)b0^=__builtin_parity(lifts[r][l]&y[i])<<l;
            }
            blocks[i][j]=b0;
        }
        U ans[8]={1};
        auto rec=[&](auto&& self,int k,const Basis<uint,26>& P)->void{
            if(k==h)return;
            for(auto& row:blocks){
                auto Q=P;
                for(int j=0;j<p;j++)Q.add(row[j]);
                if(Q.b[d*e])continue; // sign nontrivial on kernel
                increase(ans[k+1],U(1)<<((k+1)*p-Q.r));
                self(self,k+1,Q);
            }
        };
        rec(rec,0,{});
        for(int k=1;k<=h;k++){
            for(int i=0;i<k;i++){
                U dep=mul(mul(fr(k,i),ans[i]),U(1)<<(f*(k-i)));
                assert(ans[k]>=dep);
                ans[k]-=dep;
            }
            ans[k]=divexact(ans[k],fr(k,k));
        }
        return ans[h];
    }
    // For h=2,3, enumerate the non-pointwise-fixed spaces from their
    // numerically smallest moved vector x, its image, and one coset.
    void moved(){
        vector<int> first(1<<t,-1),next(1<<t);
        if(h==3)for(int y=(1<<t)-1;y>=0;y--){
            int b=y^images[y];next[y]=first[b];first[b]=y;
        }
        for(uint x=1;x<images.size();x++){
            uint b=images[x],c=images[b];
            if(b<=x || ((x^b)<x && c!=x))continue;
            z[0]=x;z[1]=b;R[0]=2;
            uint a[4]={0,x,b,x^b};
            int pos=(c==x?1:c==(x^b)?3:0);
            if(h==2){
                if(pos){R[1]=pos;addscore();}
                continue;
            }
            if(!pos){
                uint v=images[c];
                int s=0;
                for(int j=1;j<8;j++){
                    uint y=a[j&3]^(j&4?c:0);
                    if(y<x && images[y]!=y){s=0;break;}
                    if(y==v)s=j;
                }
                if(s){z[2]=c;R[1]=4;R[2]=s;addscore();}
            }else{
                R[1]=pos;
                for(int j=0;j<4;j++)for(int b0=first[a[j]];b0!=-1;b0=next[b0]){
                    uint u=b0;
                    if(!u||u>(u^x)||u>(u^b)||u>(u^x^b))continue;
                    bool ok=true;
                    for(uint v:a)if((u^v)<x && images[u^v]!=(u^v)){ok=false;break;}
                    if(ok){z[2]=u;R[2]=4|j;addscore();}
                }
            }
        }
    }
    U fixed2(int h0,bool slow=false){
        h=h0;
        assert(h*m<128&&h<=7&&h<=t);
        sum=0;
        if(!slow && t>=7 && m*h<=21){
            vector<uint> fix;
            Span base;
            for(uint i=1;i<images.size();i++)if(i==images[i]){
                int rank=base.rank;base.add(i);
                if(base.rank>rank)fix.push_back(i);
            }
            if((int)fix.size()==t || h<=3){
                if(gauss(fix.size(),h)<(U(1)<<(m*h))){
                    spaces(fix.size(),h,[&](uint*v){
                        for(int i=0;i<h;i++){z[i]=apply_map(fix.data(),v[i]);R[i]=1<<i;}
                        addscore();
                    });
                }else sum=pointwise(fix);
                if((int)fix.size()!=t)moved();
                return sum;
            }
        }
        spaces(t,h,[&](uint*v){plain(v);});
        return sum;
    }
};
