// Gauß-Elimination aus programme/rahmen/m4/modell.hpp
#pragma once
#include <bits/stdc++.h>
using namespace std;
using u32=unsigned;using u64=uint64_t;using U=__uint128_t;
#include <tuple>
#include <numeric>
#include <fstream>
#include <chrono>
#include <cstring>
#include <iomanip>
#include <bit>
using v32=unsigned;
using v64=uint64_t;
inline int loBit(v64 x){return __builtin_ctzll(x);}
inline int loBit(U x){return v64(x)?__builtin_ctzll(v64(x)):64+__builtin_ctzll(v64(x>>64));}
inline int loBit(v32 x){return __builtin_ctz(x);}
inline int par(v64 x){return __builtin_parityll(x);}
inline v64 one(int i){return v64(1)<<i;}
inline v32 unit(int i){return v32(1)<<i;}
#define BITS(k,v) for(auto k=(v);k;k&=k-1)
template<class T> inline T app(const T* m,v64 val){T out=0;BITS(a,val)out^=m[loBit(a)];return out;}
template<class T> struct Piv {
    T b[8*sizeof(T)]={},repr[8*sizeof(T)]={};
    int rank=0;
    T add(T x,T u=0){
        while(x){
            int i=loBit(x);
            if(!b[i]){b[i]=x;repr[i]=u;rank++;return 0;}
            x^=b[i];u^=repr[i];
        }
        return u;
    }
    T project(T& x)const{
        T out=0;
        BITS(a,x){int i=loBit(a); x^=b[i];out^=repr[i];a^=(b[i]&~(T(1)<<i));}
        return out;
    }
    T coords(T x)const{T a=project(x);assert(!x);return a;}
    T rem(T x)const{project(x);return x;}
};
