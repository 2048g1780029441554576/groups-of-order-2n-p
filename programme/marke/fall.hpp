#pragma once
#include "marke.hpp"
// Dimensions through 8 suffice for the two final ones at n <= 12.
void readMatrices(){
    ifstream f("basis4096/daten/drei/gl");
    int n,c;
    U w,mat,u;
    Z mass[9]={};
    while(f>>n>>w>>mat>>c){
        assert(0<=n&&n<=8&&c>=0);
        V cols;
        for(int i=0;i<n;i++,mat>>=n)cols.push_back(mat&((1u<<n)-1));
        assert(!mat);
        for(int j=0;j<c;j++){f>>u;assert(f);}
        M[n].push_back(cols);Wt[n].push_back(w);
        mass[n]+=w;
    }
    assert(f.eof()&&d>=2&&d<=8);
    for(int j=0;j<=8;j++){
        Z gl=1;
        for(int i=0;i<j;i++)gl*=(1u<<j)-(1u<<i);
        assert(mass[j]==gl);
    }
}
Z term(Z value,Z mult){
    Z res;
    if(__builtin_mul_overflow(value,mult,&res))abort();
    return res;
}
void accumulateZ(Z& total,Z value){
    if(__builtin_add_overflow(total,value,&total))abort();
}
