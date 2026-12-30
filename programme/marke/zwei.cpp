#include "marke.hpp"
#include "faser.hpp"
struct Res{
    z ans=0,mass=0,weight=0;
    Stats s{};
};
Res run(const Quad& Q,const Input& x,bool test,int force){
    auto &p=x.p;
    Obj obj(Q,x);Res res;
    auto h=diagonal(p,x.order);
    res.weight=product(product(x.order,blockOrder(Q.d,p.b)),blockOrder(Q.e,p.r));
    for(auto y:h){
        auto aa=lower(Q.e,p.r,y.a);
        for(auto g:lower(Q.d,p.b,y.g)){
            Pull P(Q,g.mat);
            for(auto a:aa){
                z size=product(product(g.weight,a.weight),y.weight);
                if(test){
                    for(int i=0;i<Q.e;i++){
                        assert(act(y.c,2,obj.S[1<<i])==obj.S[col(a.mat,Q.e,i)]);
                        for(int j=0;j<Q.d;j++){
                            u v=0;
                            for(u b=P.v[j];b;b&=b-1)v^=obj.B[bit0(b)][col(a.mat,Q.e,i)];
                            assert(v==act(y.c,2,obj.B[j][1<<i]));
                        }
                    }
                }
                Fiber F(obj,P,a.mat,y.c);
                z v=F.count(res.s,test,force);
                plusEq(res.ans,product(size,product(v,marked?packedMarks(Q.d,g.mat):1)));plusEq(res.mass,size);
            }
        }
    }
    assert(res.mass==res.weight);
    if(!res.ans||res.ans%res.mass){
        #pragma omp critical
        cerr<<"Teilbarkeit: "<<Q.d<<" "<<Q.e<<" id "<<x.id<<" "<<p<<" sum "<<str(res.ans)<<" mass "<<str(res.mass)<<endl;
        abort();
    }
    res.ans=exact(res.ans,res.mass);
    return res;
}
int main(int argc,char**argv){
    assert(argc>=4);
    int d=atoi(argv[1]),e=atoi(argv[2]),stride=atoi(argv[3]);
    bool test=argc>4&&atoi(argv[4]);
    int force=argc>5?atoi(argv[5]):0;
    readgl();Quad Q(d,e);
    double st=omp_get_wtime();
    auto all=inputs(Q,true);
    int nn=all.size();
    vector<Res> res(nn);
    vector<int> idx;
    for(int j=0;j<nn;j++)if(stride==1||j%stride==0||all[j].id==1)idx.push_back(j);
    stable_sort(idx.begin(),idx.end(),[&](int a,int b){return all[a].order>all[b].order;});
    cerr<<"Auswahl "<<idx.size()<<" von "<<nn<<" nach "<<omp_get_wtime()-st<<endl;
    int ct=0;
    #pragma omp parallel for schedule(dynamic)
    for(int j:idx){
        auto& x=all[j];auto& r=res[j];
        r=run(Q,x,test,force);
        #pragma omp critical
        {
            cout<<x.p.r<<" "<<x.id<<" "<<x.p.b<<" "<<x.Q.size()<<" "<<str(x.cnt)<<" "<<str(r.mass)<<" "<<r.s.calls<<" "<<str(r.ans)<<"\n";
            if(++ct%500==0){cout.flush();cerr<<"fertig "<<ct<<" nach "<<omp_get_wtime()-st<<endl;}
        }
    }
    Stats s;z total=0;
    for(int i=2;i<=e;i++){
        z a=0;
        for(int j:idx)if(all[j].p.r==i){plusEq(a,res[j].ans);s.append(res[j].s);}
        if(stride==1)cerr<<"r "<<i<<" Summe "<<str(a)<<endl;
        plusEq(total,a);
    }
    cerr<<"Fix "<<s.calls<<" positiv "<<s.positive<<" direkt "<<s.direct<<" dual "<<s.dual<<" lambda "<<s.lambda
        <<" Versatz "<<s.sign<<" Linearität "<<s.linear<<" maxn "<<s.maxn<<" maxf "<<s.maxf<<" Zeit "<<omp_get_wtime()-st<<endl;
    if(stride!=1)return 0;
    ifstream csv("basis4096/basis2048/Klasse3.csv");
    string l;getline(csv,l);
    bool found=false;
    while(getline(csv,l)){
        replace(l.begin(),l.end(),',',' ');
        istringstream f(l);int n,d0,e0,h;w v;
        f>>n>>d0>>e0>>h>>v;assert(f);
        if(h==2&&d==d0&&e==e0){
            found=true;
            if(!marked&&total!=v){cerr<<"Fehler "<<str(total)<<" Soll "<<v<<endl;abort();}
        }
    }
    assert(found==(d+e<10));
    cerr<<d<<","<<e<<",2;"<<str(total)<<";"<<(found?"ok":"vorläufig")<<";Lösungspaare und affine Fixpunkte"<<endl;
}
