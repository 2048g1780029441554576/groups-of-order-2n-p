#pragma once
// Reine Auswertung der quadratischen Summe wie in k4_sum.hpp.
using I4=__int128_t;
inline U plus4(U a,U b){U v=a+b;assert(v>=a);return v;}
struct Falt {
    v64 c,lin[128],q[128][128];
    int s,r,m;
    bool id;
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
            if(!target)total=plus4(total,big(m-popcount(used)));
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
        U todo=big(n)-1;
        int exp=0;
        while(todo){
            int i=loBit(todo);todo&=todo-1;
            U a=rows[i]&todo;bool u=linear>>i&1;
            if(!a){if(u)return 0;exp++;continue;}
            int j=loBit(a);todo^=big(j);
            a&=todo;U b=rows[j]&todo;bool v=linear>>j&1;
            sign^=u&&v;
            if(u)linear^=b;
            if(v)linear^=a;
            linear^=a&b;
            BITS(t,a)rows[loBit(t)]^=b;
            BITS(t,b)rows[loBit(t)]^=a;
            exp++;
        }
        assert(exp<127);return sign?-I4(big(exp)):I4(big(exp));
    }
    U dual()const{
        int n=s+r;
        assert(m+n<127);
        U mat[64][128],vec[64]{},rows[128]{},l=0;
        for(int i=0;i<m;i++)fill_n(mat[i],n,0);
        for(int i=0;i<n;i++){
            BITS(k,lin[i])vec[loBit(k)]^=big(i);
            if(i<s)for(int j=i+1;j<n;j++)BITS(k,q[i][j]){
                U *a=mat[loBit(k)];a[i]|=big(j);a[j]|=big(i);
            }
        }
        I4 total=I4(big(n));bool sign=false;
        for(v64 y=1;y<one(m);y++){
            int t=loBit(y);sign^=c>>t&1;l^=vec[t];
            U tmp[128];
            for(int i=0;i<n;i++){rows[i]^=mat[t][i];tmp[i]=rows[i];}
            total+=gauss(tmp,l,sign,n);
        }
        assert(total>=0&&!(U(total)&(big(r)-1)));
        return U(total)>>r;
    }
    U result(){
        if(!m)return big(s);
        compress();
        int best=id?min(s,r):s;
        if(id&&!r){assert(s+m<128);return big(s+m);}
        if(m+1<best)return dual();
        return direct(id&&r<s);
    }
};
