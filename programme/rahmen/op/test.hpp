    void audit(int t,const Obj& O,const Arrow& outer,const Group& kernel){
        Morph S{},H{};Word Z;pack(S,O.s);pack(H,O.h);pack(Z,O.z);
        Aff eq;
        laws(t,S,H,Z,eq);
        if(eq.bad){cerr<<"laws bad t="<<t<<endl;abort();}
        auto test=[&](const Arrow& g,int a){
            Morph A{};Word B;pack(A,g.u);pack(B,g.b);
            auto chk=[&](U x,int j){if(x){cerr<<"arrow bad t="<<t<<" j="<<j<<" outer="<<(&g==&outer)<<" a="<<a<<endl;abort();}};
            diff(image(S,B,t+1),B,t+1,chk);
            arrow(t,S,H,Z,A,B,a,chk);
        };
        if(t==c-1){
            for(int q=0;q<c;q++){
                Aff all; laws(q? q : 1,S,H,Z,all); if(all.bad){cerr<<"low law "<<q<<endl;abort();}
                copy_n(S.data(),n,im); errors(q,[&](U x,int j){if(x)abort();});
                copy_n(H.data(),n,im); errors(q,[&](U x,int j){if(x)abort();});
                for(int w=3;w<=c-q;w++)triple(w,w+q,[&](U x){if(x)abort();});
            }
        }
        test(outer,a);
        for(auto& h:kernel)test(h,1);
    }
