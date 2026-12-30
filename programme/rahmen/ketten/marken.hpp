U factor(const vector<U>& p){
    if (!getenv("MARKE")) return 1;
    U z=0;
    for(U i=1;i<(1ULL<<p.size());++i) if(act(p,i)==i)++z;
    return z;
}
