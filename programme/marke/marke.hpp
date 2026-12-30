#pragma once
#include <cassert>
#include <cstdlib>
// Columns of g on V (or on its dual). Keep all off-diagonal blocks.
template<class Columns>
inline unsigned marks(int d, const Columns& g){
    assert(d>0 && d<=10);
    unsigned piv[10]={};
    int f=d;
    for(int i=0;i<d;i++){
        unsigned v=g[i]^(1u<<i);
        assert(v<(1u<<d));
        while(v){
            auto& x=piv[__builtin_ctz(v)];
            if(!x){x=v;--f;break;}
            v^=x;
        }
    }
    return (1u<<f)-1;
}
inline unsigned packedMarks(int d,__uint128_t mat){
    unsigned g[10];
    for(int j=0;j<d;j++,mat>>=d)g[j]=mat&((1u<<d)-1);
    assert(!mat);
    return marks(d,g);
}
inline const bool marked=std::getenv("MIT_MARKE")!=nullptr;
