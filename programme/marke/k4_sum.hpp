#pragma once
#include "k4_pc.hpp"
using I4=__int128_t;
inline U plus4(U a,U b){U v=a+b;assert(v>=a);return v;}
inline U times4(U a,v64 b){U v;bool overflow=__builtin_mul_overflow(a,U(b),&v);assert(!overflow);return v;}
inline U div4(U a,v64 b){assert(b&&a%b==0);return a/b;}
struct ProfileStats{
    v64 lower=0,frames=0,valid=0,fixes=0;
    int maxS=0,maxR=0,maxM=0,maxExp=0;
    void append(const ProfileStats& x){
        lower+=x.lower;frames+=x.frames;valid+=x.valid;fixes+=x.fixes;
        maxS=max(maxS,x.maxS);maxR=max(maxR,x.maxR);
        maxM=max(maxM,x.maxM);maxExp=max(maxExp,x.maxExp);
    }
};
struct Poly4{
    v64 c,lin[128],q[128][128];
    int s,r,m;
    bool id;
    // Compute the projected polynomial from evaluation lanes. Coordinates
    // are s fixed first-layer parameters followed by r free shears.
    void interpolate(PC4 &pc,const U *forms,const v64*proj){
        int n=s+r;
        U bits[128]{};int left[128],right[128],count=0;
        auto batch=[&](){
            for(int i=0;i<pc.N;i++){
                U x=(forms[i]&C0)?~U(0):0;
                BITS(a,forms[i]&~C0)x^=bits[loBit(a)];
                *pc.slots[i]=x;
            }
            U out[64];pc.last(out);
            v64 v[128]{};
            for(int j=0;j<m;j++){
                U a=0;
                BITS(b,proj[j])a^=out[loBit(b)];
                if(count<128)a&=bit128(count)-1;
                BITS(b,a)v[loBit(b)]|=one(j);
            }
            for(int l=0;l<count;l++){
                int i=left[l],j=right[l];
                if(i<0)c=v[l];
                else if(j<0)lin[i]=c^v[l];
                else q[i][j]=q[j][i]=v[l]^lin[i]^lin[j]^c;
            }
            count=0;fill_n(bits,n,0);
        };
        auto push=[&](int i,int j){
            if(i>=0)bits[i]|=bit128(count);
            if(j>=0)bits[j]|=bit128(count);
            left[count]=i;right[count]=j;
            if(++count==128)batch();
        };
        push(-1,-1);
        for(int i=0;i<n;i++){push(i,-1);q[i][i]=0;}
        for(int i=0;i<s;i++)for(int j=i+1;j<n;j++){
            if(id&&j<s)q[i][j]=q[j][i]=0;
            else push(i,j);
        }
        if(count)batch();
        if(id){assert(!c);for(int i=0;i<s;i++)assert(!lin[i]);}
#ifdef K4_CHECK
        // Evaluate unrelated assignments, including products of free shears.
        mt19937_64 rng(0x410000+pc.N+n);
        for(int i=0;i<n;i++)bits[i]=(U(rng())<<64)|rng();
        for(int i=0;i<pc.N;i++){
            U x=(forms[i]&C0)?~U(0):0;
            BITS(a,forms[i]&~C0)x^=bits[loBit(a)];
            *pc.slots[i]=x;
        }
        for(int jj=0;jj<pc.u;jj++)for(int ii=0;ii<=jj;ii++)for(int kk=0;kk<=ii;kk++){auto left=pc.pairword(jj,ii);pc.add(left,kk,~U(0));Word4 right{};right[jj]=~U(0);pc.mul(right,pc.pairword(ii,kk));if(right!=left){cerr<<"overlap "<<jj<<" "<<ii<<" "<<kk<<endl;abort();}}
        for(int jj=pc.d;jj<pc.u;jj++)for(int ii=0;ii<=jj;ii++)if(jj>=pc.z||(ii>=pc.d&&ii<jj)){Word4 a=pc.im[jj],b{};pc.mul(a,pc.im[ii]);if(ii!=jj){b=pc.im[ii];pc.mul(b,pc.im[jj]);}for(int l=pc.u;l<pc.n;l++)pc.mul(b,pc.im[l],pc.rel[jj][ii][l]);if(a!=b){cerr<<"higher "<<jj<<" "<<ii<<endl;abort();}}
        for(int mm=0;mm<pc.b.D;mm++){auto w=pc.error(pc.b.rows[mm],pc.b.cols[mm]);for(int zz=pc.z;zz<pc.u;zz++)if(w[zz]){cerr<<"first failed "<<mm<<" "<<zz<<" "<<id<<" "<<s<<" "<<r<<" "<<m<<" "<<pc.b.E[0]<<endl;abort();}}
        for(int j=pc.d;j<pc.z;j++)for(int i=0;i<=pc.d;i++){auto w=pc.error(j,i==pc.d?j:i);for(int l=pc.u;l<pc.n;l++)assert(!w[l]);}
        U out[64];pc.last(out);
        for(int l=0;l<m;l++){
            U a=(c>>l&1)?~U(0):0;
            BITS(b,proj[l])a^=out[loBit(b)];
            for(int i=0;i<n;i++){
                if(lin[i]>>l&1)a^=bits[i];
                if(i<s)for(int j=i+1;j<n;j++)if(q[i][j]>>l&1)a^=bits[i]&bits[j];
            }
            if(a){cerr<<"poly failed "<<id<<" "<<s<<" "<<r<<" "<<m<<" "<<pc.b.E[0]<<" "<<pc.b.E[1]<<" "<<pc.b.E[2]<<" "<<l<<" "<<v64(a)<<endl;abort();}
        }
#endif
    }
    // Replace the list of affine translations by a basis of its span
    // in the space of functions of s. This also removes inner automorphisms.
    void compress(){
        v64 temp[48][128];int pv[48],b=0;
        assert(r<=48);
        for(int j=0;j<r;j++){
            v64* a=temp[b];
            a[0]=lin[s+j];for(int i=0;i<s;i++)a[i+1]=q[i][s+j];
            for(int l=0;l<b;l++){
                int k=pv[l]/64;
                if(a[k]>>(pv[l]%64)&1)for(int i=k;i<=s;i++)a[i]^=temp[l][i];
            }
            int k=0;while(k<=s&&!a[k])k++;
            if(k>s)continue;
            pv[b]=64*k+loBit(a[k]);
            lin[s+b]=a[0];
            for(int i=0;i<s;i++)q[i][s+b]=q[s+b][i]=a[i+1];
            b++;
        }
        r=b;
    }
    // When L=0 and the equations are bilinear, either side can be
    // enumerated. The other side is counted by a rank computation.
    U direct(bool swapSides)const{
        int x=swapSides?r:s,y=swapSides?s:r;
        int a=swapSides?s:0,b=swapSides?0:s;
        assert(x<63&&(!swapSides||id));
        v64 col[128],delta[128],v=c;
        copy_n(lin+b,y,col);copy_n(lin+a,x,delta);
        U total=0;
        for(v64 i=0;i<one(x);i++){
            if(i){
                int j=loBit(i);
                for(int l=0;l<y;l++)col[l]^=q[a+j][b+l];
                if(!id||swapSides){
                    v^=delta[j];
                    if(!id)for(int l=0;l<x;l++)delta[l]^=q[j][l];
                }
            }
            v64 piv[64];v64 used=0;
            for(int l=0;l<y;l++){
                v64 u=col[l];
                while(u){
                    int j=loBit(u);
                    if(!(used&one(j))){piv[j]=u;used|=one(j);break;}
                    u^=piv[j];
                }
            }
            v64 target=v;
            while(target&&(used&(target&-target)))target^=piv[loBit(target)];
            if(!target)total=plus4(total,bit128(m-popcount(used)));
        }
        if(swapSides){
            assert(s>=r&&s-r<128&&total<=(~U(0)>>(s-r)));
            total<<=s-r;
        }
        return total;
    }
    // Binary quadratic character sum. Summing over x_i enforces a linear
    // equation. Eliminate its partner x_j and substitute in the other terms.
    static I4 gauss(U *rows,U linear,bool sign,int n){
        U todo=bit128(n)-1;
        int exp=0;
        while(todo){
            int i=loBit(todo);todo&=todo-1;
            U a=rows[i]&todo;bool u=linear>>i&1;
            if(!a){if(u)return 0;exp++;continue;}
            int j=loBit(a);todo^=bit128(j);
            a&=todo;U b=rows[j]&todo;bool v=linear>>j&1;
            sign^=u&&v;
            if(u)linear^=b;
            if(v)linear^=a;
            linear^=a&b;
            BITS(t,a)rows[loBit(t)]^=b;
            BITS(t,b)rows[loBit(t)]^=a;
            exp++;
        }
        assert(exp<127);return sign?-I4(bit128(exp)):I4(bit128(exp));
    }
    U dual()const{
        int n=s+r;
        assert(m+n<127);
        U mat[64][128],vec[64]{},rows[128]{},l=0;
        for(int i=0;i<m;i++)fill_n(mat[i],n,0);
        for(int i=0;i<n;i++){
            BITS(k,lin[i])vec[loBit(k)]^=bit128(i);
            if(i<s)for(int j=i+1;j<n;j++)BITS(k,q[i][j]){
                U *a=mat[loBit(k)];a[i]|=bit128(j);a[j]|=bit128(i);
            }
        }
        I4 total=I4(bit128(n));bool sign=false;
        for(v64 y=1;y<one(m);y++){
            int t=loBit(y);sign^=c>>t&1;l^=vec[t];
            U tmp[128];
            for(int i=0;i<n;i++){rows[i]^=mat[t][i];tmp[i]=rows[i];}
            total+=gauss(tmp,l,sign,n);
        }
        assert(total>=0&&!(U(total)&(bit128(r)-1)));
        return U(total)>>r;
    }
    U count(PC4& pc,const Lift& g,const Matrix& Q,ProfileStats& st){
        U forms[128];int n=pc.fixed(g,Q,forms,s);
        if(n<0)return 0;
        r=n-s;assert(r==pc.kernel);id=g.a->identity;
        v64 proj[64];m=pc.quotient(proj,forms);
        st.fixes++;st.maxS=max(st.maxS,s);st.maxM=max(st.maxM,m);
        if(!m)return bit128(s);
        interpolate(pc,forms,proj);
        int orig=r;
#ifdef K4_CHECK
        U check=0;
        if(s<=10)check=direct(false);
#endif
        compress();
        assert(r<=orig);
        st.maxR=max(st.maxR,r);
        int best=id?min(s,r):s;
        st.maxExp=max(st.maxExp,min(best,m));
        U x;
        if(id&&!r){assert(s+m<128);x=bit128(s+m);}
        else if(m+1<best)x=dual();
        else x=direct(id&&r<s);
#ifdef K4_CHECK
        if(s<=10)assert(x==check);
        if(m<=10)assert(x==dual());
#endif
        return x;
    }
};
