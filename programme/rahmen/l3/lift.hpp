    struct Lift{
        u64 left[64]{},piv=0;U right[64]{};
        void put(u64 y,U v,Aff& eq){
            while(y){
                int j=high(y);
                if(!left[j]){left[j]=y;right[j]=v;piv|=one(j);return;}
                y^=left[j];v^=right[j];
            }
            eq.put(v);
        }
        u64 back(u64 a,U x)const{
            BITS(b,piv){
                int i=low(b);
                if(parity(x&right[i])^par(a&left[i]))a|=one(i);
            }
            return a;
        }
    };
