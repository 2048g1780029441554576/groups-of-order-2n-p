/* Epimorphismen auf dem letzten Elternteil, mit Fortsetzungsfunktional
   auf dem Multiplikator. Indizes der Buchstaben intern ab null. */
#include <stdint.h>
extern long long marked_sum[12];
typedef uint64_t Bits;
typedef struct { unsigned j, v[10], obstruction; } Hom;
typedef struct { Bits word; int square; } Rel;
typedef struct {
   int d,k,q,r;
   Rel eq[55];
   Bits inv[48],check[48];
} Data;
#define EACH(x,set) for(Bits x=(set);x;x&=x-1)
#define BIT(i) ((Bits)1<<(i))

static Bits mark_word(int ptr) {
   int *y=y_address;
#include "access.h"
   if(ptr>48)abort(); if(ptr>=0) return ptr?BIT(ptr-1):0;
   int t=1-ptr;
   Bits x=0;
   for(int a=1;a<=y[t];a++){
      int i=FIELD2(y[t+a]);
      if(FIELD1(y[t+a])!=1||i<=0||i>48||(x&BIT(i-1)))abort();
      x|=BIT(i-1);
   }
   return x;
}
static void equations(Data *h,struct pcp_vars *pcp) {
   int *y=y_address;
#include "access.h"
   for(int i=1;i<=h->k;i++){
      h->eq[h->r++]=(Rel){mark_word(y[pcp->ppower+i]),i-1};
      if(i==1)continue;
      int wt=WT(y[pcp->structure+i]),end=y[pcp->clend+pcp->cc-wt];
      for(int j=1;j<i&&j<=end;j++){
         int w=y[y[pcp->ppcomm+i]+j];
         if(w)h->eq[h->r++]=(Rel){mark_word(w),-1};
      }
   }
   for(int i=0;i<h->r;i++){
      Bits b=h->eq[i].word,a=BIT(i);
      if(b&(BIT(h->d)-1))abort();
      while(b){
         int j=__builtin_ctzll(b);
         if(!h->check[j]){h->check[j]=b;h->inv[j]=a;break;}
         b^=h->check[j];a^=h->inv[j];
      }
   }
   for(int i=h->k+h->q-1;i>=h->d;i--){
      if(!h->check[i])abort();
      EACH(b,h->check[i]^BIT(i))h->inv[i]^=h->inv[__builtin_ctzll(b)];
   }
}
/* Die führenden d Ziffern des nächsten Bits sind zunächst null.
   Alle 2^d Wahlen haben dasselbe Hindernis auf dem Multiplikator. */
static Bits extend(Data *h,const Hom *x) {
   Bits b=0,v=0;
   for(int i=0;i<h->r;i++){
      Rel r=h->eq[i];
      int t=r.square<0?0:2*x->v[r.square];
      EACH(u,r.word&(BIT(h->k)-1))t-=x->v[__builtin_ctzll(u)];
      if(t&((1<<x->j)-1))abort();
      if(t&(1<<x->j))b|=BIT(i);
   }
   for(int i=h->d;i<h->k+h->q;i++)if(__builtin_parityll(h->inv[i]&b))v|=BIT(i);
   for(int i=0;i<h->r;i++)if(__builtin_parityll(h->eq[i].word&v)!=((b>>i)&1))abort();
   return v;
}
static int chars(Data *h,Hom *xs,unsigned c) {
   int width=1;
   Hom cur[2048],next[2048],*l=cur,*r=next;
   int len=(1<<h->d)-1;
   for(int i=0;i<len;i++){
      l[i].j=1;
      for(int j=0;j<h->k;j++)l[i].v[j]=((i+1)>>j)&1;
   }
   for(unsigned j=1;j<c;j++){
      int z=0;
      for(int i=0;i<len;i++){
         Bits u=extend(h,&l[i]);
         unsigned b=u>>h->k;
         if(j==c-1){
            if(!b)abort();
            l[i].obstruction=b;
            continue;
         }
         if(b)continue;
         for(int s=0;s<(1<<h->d);s++){
            if(z>=2048||width>=2048)abort();
            Hom x={.j=j+1};
            for(int t=0;t<h->k;t++)x.v[t]=l[i].v[t]|((((u|s)>>t)&1)<<j);
            xs[width++]=r[z++]=x;
         }
      }
      if(j==c-1)for(int i=0;i<len;i++)xs[width-len+i].obstruction=l[i].obstruction;
      Hom *a=l;l=r;r=a;len=z;
   }
   return width;
}
static unsigned leader(unsigned *p,unsigned v){
   while(p[v]!=v){p[v]=p[p[v]];v=p[v];}
   return v;
}
static int allowed(int label,unsigned b,struct pga_vars *pga) {
   if(pga->s==1){
      int a=__builtin_ctz(b);
      for(int j=0;j<pga->nmr_def_sets;j++)if(pga->list[j]==(1<<a))
         return label==pga->offset[j]+1+(int)(b>>(a+1));
      return 0;
   }
   int i,*sub;
   int **M=label_to_subgroup(&i,&sub,label,pga);
   for(int j=0;j<pga->s;j++)if(b&(1u<<sub[j]))
      for(int l=0;l<pga->q;l++)b^=(unsigned)M[j][l]<<l;
   free_matrix(M,pga->s,0);free_vector(sub,0);
   return !b;
}
static int count_pairs(int ***auts,struct pga_vars *pga,struct pcp_vars *pcp) {
   int c=pcp->cc,n=pga->Degree,q=pga->q;
   Data data={.d=y_address[pcp->clend+1],.k=y_address[pcp->clend+c-1],.q=q};
   int k=data.k,d=data.d;
   if(c<4||c>10||d<1||d>k||k>10||q<1||q>30||k+q!=pcp->lastg||
      n<1||q!=pga->multiplicator_rank||pga->fixed||pga->p!=2||pga->s!=pga->step_size)abort();
   equations(&data,pcp);
   Hom xs[2048]={{0}};
   unsigned width=chars(&data,xs,c),size;
   if(__builtin_mul_overflow((unsigned)n,width,&size)||size>(1u<<30)){fprintf(stderr,"ZU GROSS %d %u %d %d\n",n,width,q,pga->m);fflush(stderr);abort();}
   unsigned *p=malloc(sizeof(*p)*size);
   if(!p)abort();
   for(unsigned i=0;i<size;i++)p[i]=i;
   int **A=allocate_matrix(q,q,0,FALSE);
   int *perm=allocate_vector(n,1,FALSE);
   for(int a=1;a<=pga->m;a++){
      assemble_matrix(A,q,auts[a],pcp);
      int move=!is_identity(A,q,0);
      if(move)compute_permutation(perm,A,pga);
      int diff=0;
      unsigned image[2048]={0};
      for(unsigned i=1;i<width;i++){
         Hom *x=&xs[i];
         unsigned v[10]={0};
         for(int l=0;l<d;l++){
            for(int t=0;t<k;t++)v[l]+=auts[a][l+1][t+1]*x->v[t];
            v[l]&=(1u<<x->j)-1;
         }
         unsigned z=1;
         while(z<width&&(xs[z].j!=x->j||memcmp(xs[z].v,v,d*sizeof(unsigned))))z++;
         if(z==width)abort();
         image[i]=z;diff|=(i!=z);
         if(x->obstruction){
            unsigned b=0;
            for(int l=0;l<q;l++)for(int t=0;t<q;t++)if(A[l][t]&(x->obstruction>>t))b^=1u<<l;
            if(b!=xs[z].obstruction)abort();
         }
      }
      if(!move&&!diff)continue;
      for(int i=1;i<=n;i++){
         int j=move?perm[i]:i;
         if(j<1||j>n)abort();
         if(!diff&&i==j)continue;
         unsigned x=(i-1)*width,y=(j-1)*width;
         for(unsigned m=0;m<width;m++){
            unsigned u=leader(p,x+m),v=leader(p,y+image[m]);
            if(u<v)p[v]=u;
            if(u>v)p[u]=v;
         }
      }
   }
   int plain=0;
   for(unsigned i=0;i<size;i++)if(p[i]==i){
      unsigned m=i%width;
      if(!m){plain++;continue;}
      int j=xs[m].j;
      if(__builtin_add_overflow(marked_sum[j],1,&marked_sum[j]))abort();
      if(j==c-1&&allowed(i/width+1,xs[m].obstruction,pga))
         if(__builtin_add_overflow(marked_sum[c],1,&marked_sum[c]))abort();
   }
   free_matrix(A,q,0);free_vector(perm,1);free(p);
   if(!plain||plain>n)abort();
   return plain;
}
