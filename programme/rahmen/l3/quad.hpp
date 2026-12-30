// Exakte Anzahl der Nullstellen vektorwertiger quadratischer Boolescher Funktionen.
// Spalten werden nach den Variablen indiziert, Bitpositionen nach den Gleichungen.
struct BinarySystem {
    struct Term{int i,j; U col;};
    using Terms=vector<Term>;
    struct Simple {
        u64 v[64]{}; // v[0] linear in den Bits 1..n, konstantes Bit 0
        long long walsh(u64 live) const{
            Simple p=*this; int exp=__builtin_popcountll(live);
            while(live){
                int i=low(live);live^=one(i);
                if(!p.v[i])continue;
                int j=low(p.v[i]);live^=one(j);
                // Summe über i,j mit ij+iA+jB ergibt 2*(-1)^(AB).
                u64 A=p.v[i]^one(j),B=p.v[j];p.v[j]=0;
                if(p.v[0]&one(i))A|=1;
                if(p.v[0]&one(j))B|=1;
                p.v[0]&=~(one(i)|one(j));
                for(int l=i+1;l<j;l++)if(p.v[l]&one(j)){
                    p.v[l]^=one(j);B|=one(l);
                }
                p.v[0]^=A&B;
                BITS(b,A|B){
                    int k=low(b);
                    if(A&one(k))p.v[k]^=B&~(2*one(k)-1);
                    if(B&one(k))p.v[k]^=A&~(2*one(k)-1);
                }
                --exp;
            }
            if(p.v[0]>>1)return 0;
            return p.v[0]?-int64_t(one(exp)):int64_t(one(exp));
        }
    };
    struct Space{
        U b[128]{},mask=0;
        U reduce(U x)const{
            while(x&mask)x^=b[low(x&mask)];
            return x;
        }
        void add(U x){
            while(x){
                int i=low(x);
                if(!b[i]){b[i]=x;mask|=big(i);return;}
                x^=b[i];
            }
        }
    };
    // lineare Variablen samt Vielfachheiten ausmitteln. Nur kleine Ränge
    // mittels Orthogonalität der Charaktere, sonst auf ein Bit verzweigen.
    using Line=array<U,64>;
    static U count(Line L,Terms& q,u64 live,Space& span,int extra){
        int degree[64]{};
        while(true){
            u64 used=0;size_t z=0;
            for(auto t:q)if((t.col=span.reduce(t.col))){
                used|=one(t.i)|one(t.j);q[z++]=t;
            }
            q.resize(z);
            if(!(live&~used))break;
            BITS(b,live&~used){span.add(L[low(b)]);extra++;}
            live=used;
        }
        int free=extra-pop(span.mask);assert(free>=0&&free<127);
        if(!live)return span.reduce(L[0])?0:big(free);
        Space left;
        for(auto t:q){degree[t.i]++;degree[t.j]++;left.add(t.col);}
        BITS(b,live){int i=low(b);L[i]=span.reduce(L[i]);left.add(L[i]);}
        L[0]=span.reduce(L[0]);if(left.reduce(L[0]))return 0;
        int r=pop(left.mask);
        if(r<=5){
            __int128 z=one(__builtin_popcountll(live));
            for(U mask=left.mask;mask;mask=(mask-1)&left.mask){
                Simple p;
                BITS(b,live|1)if(parity(L[low(b)]&mask))p.v[0]|=b&-b;
                for(auto t:q)if(parity(t.col&mask))p.v[t.i]|=one(t.j);
                z+=p.walsh(live);
            }
            assert(z>=0&&!(z&(big(r)-1))&&free+pop(live)<127);
            return (U(z)>>r)<<free;
        }
        int i=max_element(degree,degree+64)-degree;
        Line R=L;R[0]^=L[i];
        Terms sub;sub.reserve(q.size());
        for(auto t:q){
            if(t.i==i||t.j==i)R[t.i+t.j-i]^=t.col;
            else sub.push_back(t);
        }
        live^=one(i);auto second=sub;Space sp=span;
        U z=count(L,sub,live,span,extra);
        increment(z,count(R,second,live,sp,extra));return z;
    }
};
