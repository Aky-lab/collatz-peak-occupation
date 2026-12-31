/* Additive cubes of Collatz offsets and their one-direction marginals.
   See docs/cube-carries.md. Build with lake env leanc -O3.
   Unsigned 128-bit arithmetic is used for the accumulated counts. */
#include <stddef.h>
extern int printf(const char *, ...);
extern void *calloc(size_t,size_t);
extern void free(void *);
extern void exit(int);

typedef unsigned long long U;
typedef unsigned int W;
typedef unsigned __int128 Big;
static void check(int y) { if (!y) exit(9); }
static void *alloc(size_t n, size_t m) { void *p=calloc(n,m); check(p!=NULL); return p; }
static U narrow(Big x) { check((U)x==x); return (U)x; }

#define DEPTH 9
#define MAX_SIZE 7000
static int extra;
static W letters[MAX_SIZE], length, limit, startlo;
static W cap(int i) {
    if (!i) return limit;
    if (i==5 || i==6) return 2;
    return (i<5 ? i%2==1 : i%2==0) ? 2 : 1;
}
static void fill(int i, W maxh, W z, W power) {
    if (i==12) {
        check(length<MAX_SIZE);
        check((z%(1u<<(2-limit)))==0);
        letters[length++]=z>>(2-limit);
        return;
    }
    int a=(i==0 || i==5 || cap(i)==1) ? 2 : 1;
    for (W h=i?0:startlo; h<=cap(i) && h<=maxh; h++) {
        fill(i+1,h+a-1,3*z+(power<<(2-h)),power<<a);
        /* The next high start contributes half a modulus here. */
        if(extra && i==11 && h==1) fill(i+1,0,3*z+6*power,power<<a);
    }
}
static W cyc, m, H;
typedef struct {W x,prev;} Event;
typedef struct {W *head,*touched,*values,slots; Event *events;} Layer;
static Layer layer[DEPTH];
static Big pos[DEPTH+1];
static W prevdir[DEPTH];
static U *marked[DEPTH+1];
static int marginals;

/* Enumerate nonzero unoriented directions in increasing order. The
   multiplicity incorporates all axis permutations and sign choices.
   The final unrestricted nonzero step just picks two distinct origins. */
static void visit(int j, W *set, W n, W last, W repeat, U mult) {
    if (n<2) return;
    U add=mult*n*(n-1);
    pos[j+1]+=add;
    if (marginals) for (int i=0;i<j;i++) {
        U *p=marked[j+1]+prevdir[i];
        check(*p+add>=*p);
        *p+=add;
    }
    if (j==DEPTH-1) return;
    if (n==2 && j && (!cyc || ((set[0]-set[1])&(m-1))!=m/2)) return;
    Layer *a=layer+j;
    W slots=n*(n-1)/2+n+1;
    if(slots>a->slots){
        free(a->events);
        a->events=alloc(slots,sizeof(Event));
        a->slots=slots;
    }
    W *head=a->head,*touched=a->touched;
    Event *ev=a->events;
    W top=0,t=0;
    for(W i=1;i<n;i++) for(W k=0;k<i;k++) {
        W x=set[i],y=set[k];
        if(x>y) {W u=x;x=y;y=u;}
        W d=y-x;
        if(cyc && 2*d>m) {d=m-d; x=y;}
        if(d<last) continue;
        if(!head[d]) touched[t++]=d;
        ev[++top]=(Event){x,head[d]};head[d]=top;
        if(cyc && 2*d==m){ev[++top]=(Event){y,head[d]};head[d]=top;}
    }
    check(top<slots);
    W *child=a->values;
    while(t) {
        W d=touched[--t],e=head[d];
        head[d]=0;
        if(!ev[e].prev) continue;
        W z=0;
        for(;e;e=ev[e].prev) child[z++]=ev[e].x;
        W r=d==last?repeat+1:1;
        U w=mult*(j+1)*(cyc && 2*d==m ? 1:2);
        check(w%r==0);
        prevdir[j]=d;
        visit(j+1,child,z,d,r,w/r);
    }
}
static U binom(int n,int j){
    U u=1;
    for(int k=1;k<=j;k++) u=u*(n-k+1)/k;
    return u;
}
static U boxes[DEPTH+1];
static void count_cubes(void) {
    for(int j=0;j<DEPTH;j++) {
        layer[j].head=alloc(H+1,sizeof(W));
        layer[j].touched=alloc(H+1,sizeof(W));
        layer[j].values=alloc(length,sizeof(W));
    }
    if (marginals) for(int j=2;j<=DEPTH;j++) marked[j]=alloc(H+1,sizeof(U));
    pos[0]=length;
    visit(0,letters,length,1,0,1);
    printf("cubes");
    for(int j=0;j<=DEPTH;j++){
        Big v=0;
        for(int k=0;k<=j;k++) v+=binom(j,k)*pos[k];
        boxes[j]=narrow(v);
        printf(" %llu",boxes[j]);
    }
    printf("\n");
    for(int j=0;j<DEPTH;j++) {
        free(layer[j].head); free(layer[j].events);
        free(layer[j].touched); free(layer[j].values);
    }
}
static W *R;
static U triple;
static void moments(void){
    R=alloc(H+1,sizeof(W));
    for(W i=0;i<length;i++) for(W j=0;j<length;j++) {
        int d=(int)letters[i]-(int)letters[j];
        if(cyc) d&=m-1;
        if(d>=0 && (W)d<=H) R[d]++;
    }
    check(R[0]==length);
    U e=0;
    for(W d=0;d<=H;d++){
        U z=R[d],c=(d==0 || (cyc && d==H))?1:2;
        e+=z*z*c; triple+=z*z*z*c;
    }
    check(e==boxes[2]);
    printf("triples %llu\n",triple);
}
/* The jth histogram checks a translated pair of parallel edge families.
   At d=0 the section is the whole alphabet. For nonzero d, mark
   one of the first i-1 axes in an i-cube with no zero direction. */
static W upper_root(U x) {
    U y=(U)__builtin_sqrt((double)x);
    while (y*y<x) y++;
    while (y && (y-1)*(y-1)>=x) y--;
    check(y<((U)1<<31) && y*y>=x && (!y || (y-1)*(y-1)<x));
    return (W)y;
}
static U corr(const W *f, int h, int power) {
    int r=531441*h, l=cyc?0:-(int)H;
    int u=cyc?(int)m-1:(int)H-r;
    U z=0;
    for(int i=l;i<=u;i++){
        int j=i+r;
        if(cyc) j&=m-1;
        W a=f[i<0?-i:(cyc && i>(int)H?(int)m-i:i)];
        W b=f[j<0?-j:(cyc && j>(int)H?(int)m-j:j)];
        z+=(U)a*b*(power==3?a:1);
    }
    return z;
}
static void check_displacements(void) {
    check(limit==1);
    W *f=alloc(H+1,sizeof(W));
    for(int k=1;k<=DEPTH;k++) {
        if(k==2) continue;
        U high=0;
        int which=0;
        if(k>=3){
            Big total=boxes[k-1];
            check(boxes[k-1]<((U)1<<45) && boxes[k]<((U)1<<46));
            f[0]=upper_root(boxes[k-1]<<16);
            for(W d=1;d<=H;d++){
                int copies=(cyc && d==H)?1:2;
                U v=R[d];
                for(int j=2;j<=k;j++){
                    U t=marked[j][d], q=(j-1)*copies;
                    check(t%q==0);
                    v+=binom(k-1,j-1)*(t/q);
                }
                check(v<=boxes[k-1] && v<((U)1<<45));
                total+=v*copies;
                f[d]=upper_root(v<<16);
            }
            check(total==boxes[k]);
            check(corr(f,0,2)<2*(boxes[k]<<16));
        }
        for(int h=1;h<=80;h++){
            U y=k==1?corr(R,h,3):corr(f,h,2);
            if(y>high){high=y;which=h;}
        }
        printf("shift %d %llu %d\n",k,high,which);
    }
    free(f);
}
int main(int argc, char **argv){
    check(argc==3);
    check(sizeof(U)==8 && sizeof(W)==4);
    int kind=argv[1][0]-'0';
    extra=kind>4;
    if(extra) kind-=4;
    limit=kind==1?1:2;
    startlo=kind==3?2:0;
    check(kind==1 || kind==3);
    cyc=argv[2][0]=='1';
    check(!extra || cyc);
    marginals=!extra && kind==1;
    fill(0,limit,0,1);
    W lo=letters[0],hi=lo;
    for (W i=0;i<length;i++) {if (letters[i]<lo) lo=letters[i]; if (letters[i]>hi) hi=letters[i];}
    m=1u<<(18+limit);
    H=cyc?m/2:hi-lo;
    for(W i=0;i<length;i++) letters[i]=cyc? (letters[i]-lo)&(m-1):letters[i]-lo;
    printf("kind %d cyclic %u alphabet %u extent %u\n",kind+4*extra,cyc,length,H);
    count_cubes();
    moments();
    if(marginals) {
        check_displacements();
        for(int j=2;j<=DEPTH;j++) free(marked[j]);
    }
    free(R);
    return 0;
}
