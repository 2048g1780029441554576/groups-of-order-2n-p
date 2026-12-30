/* Final class only. Vertices (label of allowed subgroup, functional on V).
   The zero functional gives the ordinary count. Simultaneously pull back
   both coordinates. Include every generator, even if it fixes all labels. */
#include <limits.h>
extern long long marked_sum;

static unsigned leader(unsigned *p, unsigned v)
{
   while (p[v] != v) {
      p[v] = p[p[v]];
      v = p[v];
   }
   return v;
}

static int count_pairs(int ***auts, struct pga_vars *pga, struct pcp_vars *pcp)
{
   int d = y_address[pcp->clend + 1], q = pga->q, n = pga->Degree;
   if (d < 1 || d > 9 || n < 1 || q != pga->multiplicator_rank ||
       pga->fixed || pga->p != 2 || pga->s != pga->step_size) abort();
   unsigned width = 1u << d, size;
   if (__builtin_mul_overflow((unsigned)n, width, &size) || size > (1u<<27)) abort();
   unsigned *p = malloc(sizeof(*p) * size);
   if (!p) abort();
   for (unsigned v=0; v<size; ++v) p[v]=v;
   unsigned plain=n, marked=size-n;
   int **A = allocate_matrix(q,q,0,FALSE);
   int *perm = allocate_vector(n,1,FALSE);
   for (int a=1; a<=pga->m; ++a) {
      assemble_matrix(A,q,auts[a],pcp);
      int move = !is_identity(A,q,0);
      if (move) compute_permutation(perm,A,pga);
      unsigned col[9]={0}, image[512]={0};
      int mark_move=0;
      for (int j=0; j<d; ++j) {
         for (int i=0; i<d; ++i) {
            unsigned bit=auts[a][i+1][j+1];
            if (bit>1) abort();
            col[j]|=bit<<i;
         }
         if (col[j]!=(1u<<j)) mark_move=1;
      }
      if (!mark_move && !move) continue;
      for (unsigned m=1; m<width; ++m) {
         image[m]=image[m&(m-1)]^col[__builtin_ctz(m)];
         if (!image[m]) abort();
      }
      for (int i=1; i<=n; ++i) {
         int j=move ? perm[i] : i;
         if (j<1 || j>n) abort();
         if (!mark_move && i==j) continue;
         unsigned x=(i-1)*width,y=(j-1)*width;
         for (unsigned m=0; m<width; ++m) {
            unsigned u=leader(p,x+m),v=leader(p,y+image[m]);
            if (u==v) continue;
            if (u<v) p[v]=u; else p[u]=v;
            if (m) --marked; else --plain;
         }
      }
   }
   free_matrix(A,q,0); free_vector(perm,1); free(p);
   if (!plain || plain>(unsigned)n || marked<plain || marked>plain*(width-1) ||
       __builtin_add_overflow(marked_sum,(long long)marked,&marked_sum)) abort();
   return (int)plain;
}
