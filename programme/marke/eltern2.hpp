#pragma once
#include "rang.hpp"
#include "block.hpp"
namespace Alt {
struct Parent{
    int id,d,e,b,t;
    z q;
    vector<u> syn;
    vector<Representative> reduced;
    u value[128]={};
    void construct(const Points& T,int id0,int e0,const int* raw){
        d=T.d;e=e0;id=id0;
        u qval[128]={};
        for(int x=1;x<(1<<d);x++){
            u row=x;
            for(int i=0,k=d;i<d;i++)for(int j=i+1;j<d;j++,k++)
                if((x>>i&1)&&(x>>j&1))row|=1u<<k;
            for(int k=0;k<e;k++)qval[x]|=u(__builtin_parity(raw[k]&row))<<k;
        }
        // Choose coordinates that put the common radical with q=0 last.
        Gauss<u,8> basis;
        u base[8]={};
        int l=d;
        for(int x=1;x<(1<<d);x++)if(!qval[x]){
            bool ok=true;
            for(int i=0;i<d;i++)ok&=qval[x^(1<<i)]==qval[1<<i];
            if(ok&&basis.add(x))base[--l]=x;
        }
        b=l;int j=0;
        for(int i=0;i<d;i++)if(basis.add(1u<<i))base[j++]=1u<<i;
        assert(j==b&&b>0);
        for(int x=0;x<(1<<d);x++){
            value[x]=qval[applyCols(base,x)];
            assert(value[x]==value[x&((1<<b)-1)]);
        }
        q=0;
        Gauss<u,6> span;
        for(int k=0;k<T.D;k++){
            u v=value[T.v[k]];span.add(v);
            for(;v;v&=v-1)q|=z(1)<<(k+bit0(v)*T.D);
        }
        assert(span.rank==e);
        Upper<u,32> S;
        for(int i=0;i<T.D;i++)for(int j0=0;j0<d;j0++){
            u x=T.v[i],y=1u<<j0,polar=value[x]^value[y]^value[x^y];
            u a=(polar<<(e*d))^(value[x]<<(e*j0));
            for(u z0=x;z0;z0&=z0-1)a^=polar<<(e*bit0(z0));
            S.add(a);
        }
        syn=S.kernel((d+1)*e);t=syn.size();assert(t<=14);
    }
    w order()const{
        z a=0;
        for(auto g:reduced)a+=g.weight;
        return product(blockOrder(d,b),a);
    }
    z mass()const{return product(exact(gl(d),order()),frame(t,2));}
};
inline w hfun(w a){
    a+=0x9e3779b97f4a7c15ULL;a*=0xbf58476d1ce4e5b9ULL;
    a^=a>>29;a*=0x94d049bb133111ebULL;return a^(a>>30);
}
struct Colors{
    const Parent& p;
    int b,n;
    w color[128]={};
    u src[8]={};
    w sig=0;
    explicit Colors(const Parent& p0):p(p0),b(p.b),n(1<<b){
        auto v=p.value;
        int hist[64]={};
        for(int i=0;i<n;i++)hist[v[i]]++;
        w val[64]={};
        for(int j=0;j<(1<<p.e);j++)val[j]=hist[j]+(j?0:256);
        for(int i=1;i<n;i++){
            w c=0;
            for(int j=0;j<n;j++){
                u x=v[i],y=v[j],z0=v[i^j];
                w s=val[y]+(val[z0]<<10)+(val[x^y^z0]<<20)+(val[x^y]<<30);
                c+=hfun(s);
            }
            color[i]=c^hfun(val[v[i]]);
            sig+=hfun(color[i]);
        }
        int mult[128]={};
        for(int i=1;i<n;i++)for(int j=1;j<n;j++)if(color[i]==color[j])mult[i]++;
        Gauss<u,8> g;
        int k=0;
        for(int i=1;i<n&&k<b;i++)for(int j=1;j<n;j++)if(mult[j]==i&&g.add(j))src[k++]=j;
        assert(k==b);
    }
    bool visit(const Colors& to,auto emit)const{
        if(b!=to.b||sig!=to.sig)return false;
        int ix[128]={},iy[128]={},jv[64]={},jw[64]={};
        u dom[128]={},img[128]={},a[64]={},c[64]={};
        int m=1;
        auto pairUp=[&](u x,u y){
            if(!x||jv[x])return c[jv[x]]==y;
            if(!y||jw[y])return false;
            for(int j=0;j<m;j++){
                a[m+j]=x^a[j];c[m+j]=y^c[j];
                jv[a[m+j]]=m+j;jw[c[m+j]]=m+j;
            }
            m*=2;return true;
        };
        auto rec=[&](auto &&self,int i)->bool{
            if(i==b){
                assert(m==(1<<p.e));
                w g=0;
                for(int j=0;j<b;j++)g|=w(img[ix[1<<j]])<<(b*j);
                return emit(g);
            }
            int l=1<<i;
            for(int j=0;j<l;j++){
                dom[l+j]=src[i]^dom[j];ix[dom[l+j]]=l+j;
            }
            for(int y=1;y<n;y++)if(!iy[y]&&color[src[i]]==to.color[y]){
                int m0=m;int j=0;
                for(;j<l;j++){
                    u u0=dom[l+j],v=y^img[j];
                    if(color[u0]!=to.color[v]||!pairUp(p.value[u0],to.p.value[v]))break;
                    img[l+j]=v;iy[v]=l+j;
                }
                if(j==l&&self(self,i+1))return true;
                while(j>0)iy[img[l+(--j)]]=0;
                while(m>m0){--m;jv[a[m]]=jw[c[m]]=0;}
            }
            return false;
        };
        return rec(rec,0);
    }
};
inline vector<Representative> compress(int b,const vector<w>& H){
    vector<Representative> out;
    // Conjugation by a generating subset obtained by successive subgroup closure.
    unordered_map<w,bool> seen;seen.reserve(H.size());
    vector<pair<w,w>> gens;
    vector<w> subgroup={eye(b)};
    seen.emplace(eye(b),false);
    for(w g:H)if(!seen.contains(g)){
        gens.emplace_back(g,inv(g,b));
        for(u i=0;i<subgroup.size();i++)for(auto [x,_]:gens){
            w v=times(x,subgroup[i],b);
            if(seen.emplace(v,false).second)subgroup.push_back(v);
        }
    }
    assert(subgroup.size()==H.size());
    w mass=0;
    for(w g:H)if(!seen.at(g)){
        vector<w> orb={g};seen.at(g)=true;
        for(u i=0;i<orb.size();i++)for(auto [x,y]:gens){
            w v=times(x,times(orb[i],y,b),b);
            auto& flag=seen.at(v);
            if(!flag){flag=true;orb.push_back(v);}
        }
        out.push_back({g,orb.size()});mass+=orb.size();
    }
    assert(mass==H.size());return out;
}
inline vector<Parent> parents(int d,int step,int only=0){
    Points t(d);
    vector<Parent> v;
    for(int big=0;big<2;big++){
        if(big&&only<11)break;
        ifstream f(big?"basis4096/basis2048/eltern/eltern.txt":"basis4096/basis2048/eltern/klein.txt");
        string s;
        while(getline(f,s)){
            istringstream a(s);int n=9,id,d0,want=-1;
            if(!big)a>>n;
            a>>id>>d0;int e=n-d;
            if(d0!=d||e<2||n+2>only)continue;
            if(big)a>>want;
            int raw[6];assert(e<=6);
            for(int i=0;i<e;i++)a>>raw[i];
            assert(a);
            Parent p{};p.construct(t,id,e,raw);
            assert(want<0||p.t==want);
            if(p.t>=2)v.push_back(move(p));
        }
    }
    int autos=0,mx=0,comparisons=0;
    map<pair<int,w>,vector<int>> buckets;
    z masses[7]={};
    vector<int> picked;
    map<pair<int,int>,int> sub;
    for(int i=0;i<(int)v.size();i++){
        auto &p=v[i];
        if(step>1&&sub[{p.e,p.t}]++>=2&&i%step!=0)continue;
        picked.push_back(i);
    }
    #pragma omp parallel for schedule(dynamic,32)
    for(int i:picked){
        Parent &p=v[i];
        Colors c(p);vector<w> H;
        c.visit(c,[&](w g){H.push_back(g);return false;});
        assert(!H.empty());
        if(H.size()>6)p.reduced=compress(p.b,H);
        else for(auto g:H)p.reduced.push_back({g,1});
        #pragma omp critical
        {
            autos+=H.size();mx=max<int>(mx,H.size());
            auto& list=buckets[{p.e,c.sig}];
            for(int j:list){
                comparisons++;
                assert(!c.visit(Colors(v[j]),[](w){return true;}));
            }
            list.push_back(i);
            plusEq(masses[p.e],p.mass());
        }
    }
    cerr<<"d "<<d<<" parents "<<picked.size()<<" of "<<v.size()<<" reduced H "<<autos<<" largest H "<<mx<<" collisions "<<comparisons<<endl;
    if(step==1)for(int e=2;e<=6;e++)if(masses[e]){
        ifstream f("basis4096/daten/drei/omeich_"+to_string(d)+to_string(e)+".txt");
        int r,id,b,n;w cnt,ord,calls,val;z target=0;
        while(f>>r>>id>>b>>n>>cnt>>ord>>calls>>val){
            z weight=exact(product(6,frame(d,b)),ord);
            plusEq(target,product(product(weight,cnt),gr(t.D-r,e-r)));
        }
        assert(f.eof()&&masses[e]==target);
        cerr<<"Masse "<<d<<" "<<e<<" "<<str(target)<<" ok"<<endl;
    }
    vector<Parent> dest;
    for(int i:picked)if(!only||v[i].t>=only-d-v[i].e)dest.push_back(move(v[i]));
    return dest;
}
}
