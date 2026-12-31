/* Direction counts and the number of integral lifts of each residue.
   See docs/fractional-sections.md. Reuse the checked cube enumerator. */
#define main original_cube_main
#include "cube_carries.c"
#undef main

extern int getchar(void);
static W number(void) {
    int c;
    do { c=getchar(); check(c>=0); } while (c<=' ');
    W v=0;
    do {
        check('0'<=c && c<='9' && v<=100000000);
        v=v*10+(c-'0');
        c=getchar();
    } while (c>' ');
    return v;
}

int main(void) {
    check(sizeof(U)==8 && sizeof(W)==4);
    cyc=marginals=1;
    m=number();
    check(m>=4 && m<=(1u<<19) && (m&(m-1))==0);
    H=m/2;
    length=number();
    check(0<length && length<=MAX_SIZE);
    U *mask=alloc(m,sizeof(U));
    for (W i=0;i<length;i++) {
        letters[i]=number();
        check(letters[i]<32*m);
    }
    for (W i=0;i<length;i++) for (W j=0;j<length;j++){
        W v=letters[i]+32*m-letters[j];
        check(v<64*m && (i==j || (v&(m-1))));
        mask[v&(m-1)]|=(U)1<<(v/m);
    }
    printf("lifts");
    for(W i=0;i<=H;i++) {
        U v=mask[i];
        W count=0;
        while(v) { v&=v-1; count++; }
        printf(" %u",count);
    }
    printf("\n");
    free(mask);
    for(W i=0;i<length;i++) letters[i]&=m-1;
    count_cubes();
    moments();
    for(int k=3;k<=DEPTH;k++) {
        Big total=boxes[k-1];
        printf("direction %d %llu",k,boxes[k-1]);
        for(W d=1;d<=H;d++){
            int copies=(d==H)?1:2;
            U v=R[d];
            for(int j=2;j<=k;j++){
                U x=marked[j][d],q=(j-1)*copies;
                check(x%q==0);
                v+=binom(k-1,j-1)*(x/q);
            }
            check(v<=boxes[k-1]);
            total+=v*copies;
            printf(" %llu",v);
        }
        check(total==boxes[k]);
        printf("\n");
    }
    for(int j=2;j<=DEPTH;j++) free(marked[j]);
    free(R);
    return 0;
}
