// Gemeinsame Endsysteme für Klasse drei. Freie Parameter der ersten
// Stufe und der Zeugen, gefolgt von allen letzten Bildstellen und z,b.
// Division durch die Anzahl der vom Vorstabilisator ausgehenden Wechsel.
u64 batches=0,combined=0;
U endsum(const Obj& O,const Arrow& outer,const Group& gens,const Lift& lift,
         const Word& delta,const U* forms,int f){
    int l=X[1].size(),k=shift[1].size(),h=gens.size(),a1=f;
    int last=(3*d+2)*dim[3],den=h-__builtin_popcountll(lift.piv)+d*dim[3]+fp(O.s,3);
    auto subs=[&](U x){
        u64 v=x>>127;BITS(b,x&~Aff::C)v^=u64(forms[low(b)]);return v;
    };
    u64 y[64]{};
    for(int i=0;i<h;i++){
        if(lift.piv&one(i)){
            y[i]=subs(lift.right[i]);
            BITS(b,lift.left[i]^one(i))y[i]^=y[low(b)];
        }else y[i]=one(++a1);
    }
    assert(a1<62&&a1+last<127);
    // u, b bei Abstand 1 aus der Komposition. Die Quelle hat ersten Block 1.
    u64 u[12][12]{},b0[12]{};
    for(int j=start[2];j<start[3];j++)b0[j]=subs(Aff::form(delta[j]));
    for(int i=0;i<h;i++){
        for(int j=0;j<start[3];j++){
            u32 v=act(diag,gens[i].u[j]^id[j]);
            BITS(b,v)u[j][low(b)]^=y[i];
        }
        BITS(b,act(diag,gens[i].b))b0[low(b)]^=y[i];
    }
    // Werte der Gleichungen auf 0, den Einheitsvektoren und den Paaren.
    // Bei festem V-Anteil ist Schicht 2 affin und Schicht 3 quadratisch.
    using Sys=BinarySystem;
    Sys::Line L{}; Sys::Space linear; Sys::Terms terms;
    int pairs=a1*(a1-1)/2;
    terms.reserve(pairs);
    const int size=1+last+a1+pairs;
    int ii=1,jj=2,vi=1,vj=2;
    for(int pos=0;pos<size;pos+=128){
        int len=min(128,size-pos);
        U bits[64]{};bits[0]=~U(0);
        for(int j=0;j<len;j++){
            int t=j+pos-last;
            if(t>0&&t<=a1)bits[t]|=big(j);
            if(t>a1){
                bits[ii]|=big(j);bits[jj]|=big(j);
                if(++jj>a1){++ii;jj=ii+1;}
            }
        }
        auto packform=[&](u64 val){U r=0;BITS(b,val)r^=bits[low(b)];return r;};
        Morph S{},H{},A{};Word Z,B;
        pack(S,O.s);pack(H,O.h);pack(Z,O.z);pack(A,outer.u);pack(B,outer.b);
        for(int i=0;i<l;i++)at(X[1][i])=packform(forms[i]);
        for(int i=0;i<k;i++){
            auto [w,v]=shift[1][i];
            S[w][v]=packform(forms[l+i]);H[w][v]=packform(forms[l+k+i]);
            A[w][v]=packform(u[w][v]);
        }
        for(int i=start[2];i<start[3];i++){
            Z[i]=packform(forms[l+2*k+i-start[2]]);B[i]=packform(b0[i]);
        }
        if(!pos){
            int off=1;
            for(auto P:{&S,&H,&A})for(auto [j,v]:shift[2])(*P)[j][v]=big(off++);
            for(int j=start[3];j<n;j++){Z[j]=big(off++);B[j]=big(off++);}
            assert(off==1+last);
        }
        U out[128]{};int rows=0;
        auto put=[&](U x,int){
            assert(rows<128);
            if(len<128)x&=big(len)-1;
            BITS(b,x)out[low(b)]|=big(rows);
            rows++;
        };
        // Bei t=2 sind alle Relationen und sämtliche Überlappungen schon geprüft.
        for(int j=0;j<d;j++){
            Word x=S[j];for(int i=1;i<p;i++)x=image(S,x,3);
            diff(x,Word{},3,put);
            x=H[j];for(int i=0;i<r;i++)x=image(S,x,3);
            diff(image(H,S[j],3),x,3,put);
            x=H[j];for(int i=1;i<m;i++)x=image(H,x,3);
            mul(x,Z,~U(0),0,3);Word z=Z;add(z,j,~U(0),3);diff(x,z,3,put);
        }
        diff(image(S,Z,3),Z,3,put);diff(image(H,Z,3),Z,3,put);
        diff(image(S,B,3),B,3,put);
        arrow(2,S,H,Z,A,B,a,put);
        assert(rows==(5*d+4)*dim[3]);
        for(int j=0;j<len;j++){
            int t=pos+j-last;
            if(!pos&&!j)L[0]=out[j];
            else if(t<=0)linear.add(out[j]^L[0]);
            else if(t<=a1)L[t]=out[j]^L[0];
            else{
                U v=out[j]^L[0]^L[vi]^L[vj];
                if(v)terms.push_back({vi,vj,v});
                if(++vj>a1){++vi;vj=vi+1;}
            }
        }
    }
    clear(1);
    U z=Sys::count(L,terms,one(a1+1)-2,linear,last);
    assert(den<127&&!(z&(big(den)-1)));
    batches++;combined+=one(f);
    return z>>den;
}
