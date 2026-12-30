// Wird in Engine::solve nach Stufe 1 eingesetzt. Kombinierte Lösevariablen
// der Relationen und aller freien Markenziffern, alle Belegungen bitparallel.
if(c==4 && t==1){
    assert(J<=3&&extra==(J==2?d:start[3]));
    Falt pol;
    int S=pol.s=dim0,R=pol.r=next.size();pol.id=trivial;
    int L=X[2].size(),M=L+(J==3?d:0),B=M+shift[2].size();
    assert(S+R<127&&M<64&&B<127&&R<=48);
    // Bei Abstand 1 ist das Produkt der Hebungen einfach Blockaddition.
    U changes[12][12]{};
    U subst[64]{};
    for(int j=0;j<q;j++)if(lift.piv&one(j)){
        U y=lift.right[j];
        subst[j]=bool(y&Aff::C);
        BITS(a0,y&~Aff::C)subst[j]^=forms[low(a0)];
        BITS(a0,lift.left[j]&~one(j))subst[j]^=subst[low(a0)];
    }
    for(int j=0;j<q;j++)if(subst[j]){
        auto [i,b]=moves[j];
        BITS(v,u32(b))BITS(w,u32(diag[low(v)]))changes[i][low(w)]^=subst[j];
    }
    for(int j=0;j<R;j++)for(int i=0;i<n;i++)
        BITS(v,u32(next[j][i]^id[i]))BITS(w,u32(diag[low(v)]))changes[i][low(w)]^=big(S+j+1);
    U bits[128]{};bits[0]=~U(0);
    U out[64]{};
    auto evaluate=[&](bool columns){
        for(int i=0;i<m0;i++)at(cols[i])=app(bits, u64(forms[i]))^app(bits+64,u64(forms[i]>>64));
        images(diag);
        for(auto [i,j]:shift[1]){
            U a=changes[i][j];im[i][j]=app(bits,u64(a))^app(bits+64,u64(a>>64));
        }
        if(columns){
            for(int i=0;i<L;i++)at(X[2][i])=big(i);
            int k=M;for(auto [i,j]:shift[2])im[i][j]=big(k++);
        }
        int r=0;
        errors(2,[&](U x,int){out[r++]=x;});assert(r==L);
        if(J==3){
            U v[12][3]{};
            for(int i=0;i<start[4];i++){
                v[i][wt[i]-1]=-U(bool(phi[i]));
                if(i<extra)v[i][wt[i]]=app(bits,u64(forms[m0+i]))^app(bits+64,u64(forms[m0+i]>>64));
                if(columns&&i<d)v[i][2]=big(L+i);
            }
            for(int i=0;i<d;i++){
                U x[3]{};
                for(int l=0;l<start[4];l++)if(im[i][l]){
                    U carry=0;
                    for(int j=0;j<3;j++){
                        U y=im[i][l]&v[l][j],a=x[j];
                        x[j]=a^y^carry;carry=(a&y)|((a^y)&carry);
                    }
                }
                assert(x[0]==v[i][0]&&x[1]==v[i][1]);
                out[r++]=x[2]^v[i][2];
            }
        }
        assert(r==M);
    };
    evaluate(true);
    Piv<U> pivot;
    u64 proj[64];pol.m=0;
    for(int i=0;i<M;i++){
        U x=Aff::form(out[i])&(big(B)-1);
        if(U y=pivot.add(x,big(i)))proj[pol.m++]=u64(y);
    }
    clear(2);
    int ix[128],iy[128],cnt=0;
    auto flush=[&](){
        evaluate(false);
        u64 values[128]{};
        for(int i=0;i<pol.m;i++){
            U x=app(out,proj[i]);
            if(cnt<128)x&=big(cnt)-1;
            BITS(b,x)values[low(b)]|=one(i);
        }
        for(int k=0;k<cnt;k++){
            int i=ix[k],j=iy[k];
            if(i<0)pol.c=values[k];
            else if(j<0)pol.lin[i]=values[k]^pol.c;
            else pol.q[i][j]=pol.q[j][i]=values[k]^pol.c^pol.lin[i]^pol.lin[j];
        }
        cnt=0;fill_n(bits+1,S+R,0);
    };
    auto put=[&](int i,int j){
        if(i>=0)bits[i+1]|=big(cnt);
        if(j>=0)bits[j+1]|=big(cnt);
        ix[cnt]=i;iy[cnt]=j;
        if(++cnt==128)flush();
    };
    if(pol.m){
        put(-1,-1);
        for(int i=0;i<S+R;i++){put(i,-1);pol.q[i][i]=0;}
        for(int i=0;i<S;i++)for(int j=i+1;j<S+R;j++){
            if(trivial&&j<S)pol.q[i][j]=pol.q[j][i]=0;
            else put(i,j);
        }
        if(cnt)flush();
        if(trivial){assert(!pol.c);for(int i=0;i<S;i++)assert(!pol.lin[i]);}
    }
    clear(1);
    return pol.result();
}
