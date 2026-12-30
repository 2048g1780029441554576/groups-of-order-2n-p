#pragma once
#include "../m4/modell.hpp"
#include <omp.h>
#include <random>
#include <filesystem>
#include <sys/resource.h>
using Key=pair<int,int>;
struct Profile{
    string name,ref;
    int d,e,c,n;
    Profile(string s,string v):name(s),ref(v),d(s[0]-'0'),e(s[1]-'0'),c(s.size()),n(0){
        for(char x:s)n+=x-'0';
        assert(n<=12&&c>=2);
    }
};
