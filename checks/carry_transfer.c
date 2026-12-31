/* Modular counts for a transfer through a balanced calendar.
   -DV=6 for three pairs, -DV=8 for cubes. Also -DCOMBINED to
   read A with its successor and -DQUARTET for four pairs.
   No floating point. See docs/carry-transfer.md and docs/octave-gaps.md. */
#include <stddef.h>
extern int printf(const char *,...);
extern void *calloc(size_t,size_t);
extern void exit(int);
extern void free(void *);

typedef unsigned long long U;
static void check(int y) { if (!y) exit(21); }
#ifdef QUARTET
#if V!=8 || !defined(COMBINED)
#error "four pairs use the eight-vertex combined transfer"
#endif
#define D 3
#elif V==6
#define D 2
#elif V==8
#define D 4
#else
#error "compile for 6 or 8 vertices"
#endif
#define L (1<<V)
#define SCALE (1ull<<25)
#ifdef COMBINED
#define LIMIT 4096
#define TYPES 5
#define BUCKETS 4096
#else
#define LIMIT 729
#define TYPES 3
#define BUCKETS 256
#endif

/* A tuple of digits carries its face values, the largest mask it can
   follow, and the mask in which it finishes. Input bit one excludes
   the smallest letter, except at B after a divisor-four step. */
typedef struct {int z[D],from,to,next;} Edge;
static Edge *edges[TYPES];
static int head[TYPES][BUCKETS],len[TYPES][BUCKETS];
static void faces(int *c,int *z){
#if D==4
    z[0]=c[3]-c[1]-c[2]+c[0];
    z[1]=c[5]-c[1]-c[4]+c[0];
    z[2]=c[6]-c[2]-c[4]+c[0];
    z[3]=c[7]-c[1]-c[2]-c[4]+2*c[0];
#else
    for(int r=0;r<D;r++)z[r]=c[2*r+2]-c[2*r+3]-c[0]+c[1];
#endif
}
/* Types A,B,D,AB,AD. In the last two a vertex contributes
   3c+2c', with c' >= c and c' >= 2 for AB. */
static int divisor(int type) {return type>=3?8:type?4:2;}
static void fill(int type) {
    int k=divisor(type), b=(int[]){3,2,3,5,6}[type];
    int total=1;
    for(int j=0;j<V;j++)total*=b;
    edges[type]=calloc(total+1,sizeof(Edge));
    check(edges[type]!=NULL);
    for(int j=0;j<total;j++) {
        int c[V],a=j,from=0,to=0,z[D]={0};
        for(int i=0;i<V;i++){
            int t=a%b; a/=b;
            if(type<3){
                c[i]=1<<((b==2)+t);
                if(t)from|=1<<i;
                if(c[i]==4)to|=1<<i;
            }else{
                int u=t+(b==5);
                c[i]=(int[]){5,7,11,10,14,20}[u];
                if(u>=3)from|=1<<i;
                if(u==2 || u>=4)to|=1<<i;
            }
        }
        faces(c,z);
        int key=0;
        for(int r=0;r<D;r++)
            key=k*key+((k==8?-z[r]:z[r])&(k-1));
        check(key>=0 && key<BUCKETS && len[type][key]<LIMIT);
        Edge *e=&edges[type][j+1];
        for(int r=0;r<D;r++)e->z[r]=z[r];
        e->from=from; e->to=to;
        e->next=head[type][key];head[type][key]=j+1;
        len[type][key]++;
    }
}

static int radius;
static int perms[48][V], maskperm[48][L], np,wt[L];
static void newperm(int *p) {
    check(np<48);
    for(int r=0;r<V;r++)perms[np][r]=p[r];
    for(int i=0;i<L;i++)for(int r=0;r<V;r++)
        if(i>>p[r]&1)maskperm[np][i]|=1<<r;
    np++;
}
/* Axis permutations and flips for the cube. For four pairs
   permute the pairs and optionally reverse all four at once. */
static void sym(void){
    int p[V];
    for(int i=1;i<L;i++)wt[i]=wt[i/2]+(i%2);
#if defined(QUARTET) && !defined(PLAIN)
    for(int flip=0;flip<2;flip++)for(int w=0;w<256;w++){
        int z=w,mask=0;
        for(int h=0;h<4;h++){
            int k=z%4;z/=4;
            p[2*h]=2*k+flip;p[2*h+1]=2*k+1-flip;
            mask|=1<<k;
        }
        if(mask==15)newperm(p);
    }
#elif V==8 && !defined(PLAIN)
    for(int a=1;a<=4;a*=2)for(int b=1;b<=4;b*=2)if(a!=b)for(int h=0;h<8;h++){
        for(int i=0;i<8;i++)p[i]=h^((i&1?a:0)|(i&2?b:0)|(i&4?7-a-b:0));
        newperm(p);
    }
#else
    for(int i=0;i<V;i++)p[i]=i;
    newperm(p);
#endif
}
static int num;
static int (*proto)[D];
static int *idx;
/* Return -1 outside the retained set. Test all six faces or pair differences for V=8. */
static int get(int *z) {
    int t=0;
    for(int j=0;j<D;j++){
        int r=(D==4&&j==3)?radius*3:radius;
        if(z[j]>r||z[j]<-r)return -1;
        t=(2*r+1)*t+z[j]+r;
    }
#if D==3
    for(int j=0;j<D;j++)for(int i=0;i<D;i++)
        if(z[j]-z[i]>radius)return -1;
#elif D==4
    for(int j=0;j<3;j++){
        int a=z[3]-z[(j+1)%3]-z[(j+2)%3];
        if(a>radius||a< -radius)return -1;
    }
#endif
    return t;
}
/* Use one representative for each discrepancy. Store the inverse
   permutation to transport masks back to the chosen representative. */
static void registerState(int *z) {
    int v=get(z);
    if(v<0||idx[v])return;
    for(int j=0;j<D;j++)proto[num][j]=z[j];
#if V==8
#if D==3
    int in[8]={0,0,z[0],0,z[1],0,z[2],0};
#else
    int in[8]={0,0,0,z[0],0,z[1],z[2],z[3]};
#endif
    for(int j=0;j<np;j++){
        int c[8],b[D];
        for(int i=0;i<8;i++)c[i]=in[perms[j][i]];
        faces(c,b);
        int w=get(b);check(w>=0);
        int a[8]={0};
        for(int i=0;i<8;i++)a[perms[j][i]]=i;
        int bidx=0;
        for(int i=0;i<8;i++) bidx|=1<<a[i];
        check(bidx==255);
        int q=0;
        for(;q<np;q++) {
            int ok=1;
            for(int i=0;i<8;i++)if(perms[q][i]!=a[i])ok=0;
            if(ok)break;
        }
        check(q<np);
        if(!idx[w])idx[w]=1+num*np+q;
    }
#else
    idx[v]=1+num*np;
#endif
    ++num;
}
static void regAll(int *z,int d){
    if(d==D){registerState(z);return;}
    int r=(D==4&&d==3)?radius*3:radius;
    for(int i=-r;i<=r;i++){
        z[d]=i;
        regAll(z,d+1);
    }
}
typedef struct {int input,output;} Arc;
static Arc *arc[TYPES];
static int *start[TYPES];
static void makeGraph(int type) {
    int k=divisor(type);
    fill(type);
    start[type]=calloc(num+1,sizeof(int));
    int *keytab=calloc(num,sizeof(int));
    check(start[type]&&keytab);
    int total=0;
    for(int j=0;j<num;j++){
        int key=0;
        for(int r=0;r<D;r++)key=key*k+(proto[j][r]&(k-1));
        start[type][j]=total;
        keytab[j]=key;
        total+=len[type][key];
    }
    start[type][num]=total;
    arc[type]=calloc(total+1,sizeof(Arc)); check(arc[type]!=0);
    for(int j=0;j<num;j++){
        int key=keytab[j],cur=start[type][j];
        for(int i=head[type][key];i;i=edges[type][i].next){
            Edge *e=&edges[type][i];
            int z[D]={0};
            for(int r=0;r<D;r++){
                int a=(k==8?9:3)*proto[j][r]+e->z[r];
                check(a%k==0);
                z[r]=a/k;
            }
            int dest=get(z);
            int next=0;
            if(dest>=0) {
                int entry=idx[dest]-1;
                check(entry>=0);
                next=L*(entry/np)+maskperm[entry%np][e->to];
            }else next=L*num+wt[e->to];
            Arc *p=&arc[type][cur++];
            p->input=next;
            p->output=e->from;
        }
        check(cur==start[type][j+1]);
    }
    free(edges[type]);
    free(keytab);
}
/* Least x on this grid with downward-rounded (x/SCALE)^V at
   least num/den. The complementary masks use upward rounding. */
static U rootUpper(U num,U den) {
    check(num<=den && den);
    U low=0, high=SCALE;
    while (low+1<high) {
        U x=(low+high)/2, r=SCALE;
        for(int i=0;i<V;i++) r=(r*x)/SCALE;
        if(r*den>=num*SCALE) high=x; else low=x;
    }
    return high;
}
int main(int argc,char **argv){
    check(argc==3 && sizeof(U)==8);
    char *rs=argv[2];
    for(int i=0;rs[i];i++){
        check('0'<=rs[i] && rs[i]<='9' && i<=1);
        radius=radius*10+rs[i]-'0';
    }
    check(radius>=1 && radius<=(V==6?32:17));
    sym();
    int z[D]={0},width=1;
    for(int j=0;j<D;j++)width*=2*((D==4&&j==3)?3*radius:radius)+1;
    idx=calloc(width,sizeof(int));proto=calloc(width,sizeof(*proto));
    check(idx&&proto);
    registerState(z);
    regAll(z,0);
    check(num>0 && num<60000 && idx[get((int[D]){0})]==1);
    char *s=argv[1];
    U *prev=calloc((num+1)*L,sizeof(U)),*next=calloc((num+1)*L,sizeof(U));
    check(prev&&next);
    for(int i=0;i<(num+1)*L;i++)prev[i]=SCALE;
    int n=0;
    while(s[n])n++;
    check(n>=1);
    printf("%d %d %d %d %llu\n",V,radius,num,n,SCALE);
    for(int t=n-1;t>=0;t--){
        check(s[t]=='A'||s[t]=='B'||s[t]=='D');
        int type=s[t]=='A'?0:s[t]=='B'?1:2;
#ifdef COMBINED
        check(type!=0);
        if(t && s[t-1]=='A'){type+=2;t--;}
        int unrestricted=type==1;
#else
        check(!t||s[t-1]!='A'||s[t]=='B');
        int unrestricted=type==1 && t>0 && s[t-1]!='A';
#endif
        if(!start[type])makeGraph(type);
        U factor=1;
        for(int j=0;j<num;j++){
            U *p=next+j*L;
            for(int i=0;i<L;i++)p[i]=0;
            for(int e=start[type][j];e<start[type][j+1];e++){
                Arc a=arc[type][e];
                p[unrestricted? L-1 : a.output]+=prev[a.input];
            }
            /* Sum over supersets of the prescribed input mask. */
            for(int u=1;u<L;u*=2)for(int w=0;w<L;w+=u*2)
                for(int i=w;i<w+u;i++) p[i]+=p[i+u];
            if(!j) {
                factor=p[0];
                check(factor>0 && factor<=LIMIT*SCALE);
                U x=rootUpper(p[L-1],factor);
                U *bounds=next+num*L;
                bounds[0]=SCALE;
                for(int i=1;i<=V;i++)
                    bounds[i]=(bounds[i-1]*x+SCALE-1)/SCALE;
            }
            /* The factor and all p[i] are at most LIMIT*SCALE.
               Consequently every integer product here fits in 64 bits. */
            for(int i=0;i<L;i++){
                U bound=next[num*L+wt[i]];
                U y=(p[i]*SCALE+factor-1)/factor;
                p[i]=y<bound?y:bound;
            }
        }
        U *p=prev;prev=next;next=p;
        printf("%llu\n",factor);
    }
    return 0;
}
