/* b993: program B. Linked into nauty's gentreeg (Li-Ruskey free tree generator) via OUTPROC.
 * For every tree (parent array par[1..n], edges {j,par[j]}), compute the independence polynomial
 * by the standard tree DP (no centroid logic), and accumulate: count, non-unimodal, non-log-concave,
 * order-independent hash sum, sum of I(T;1), alpha histogram. Non-log-concave polynomials are printed
 * to stdout as "NLC c0 c1 ...".  Summary is printed at exit on stderr (SUMMARY hook).
 * Build: gcc -O3 -march=native -o b993 gentreeg.c gtools.o b993.c -DOUTPROC=b993out -DSUMMARY=b993sum
 */
#include <stdio.h>
#include <stdint.h>
#include <string.h>
typedef uint64_t u64;
#define MX 40
static u64 cnt=0, nonuni=0, nonlc=0, hsum=0, isum=0, ahist[MX];

static inline u64 smix(u64 z){ z+=0x9E3779B97F4A7C15ULL; z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31); }

/* in[v][k]: independent sets of subtree(v) containing v with k vertices; out[v][k]: not containing v */
static u64 IN[MX][MX], OUT[MX][MX];
static int din[MX], dout[MX];

void b993out(FILE *f, int *par, int n)
{
    int head[MX], nxt[MX], order[MX], i, j, k, top, v;
    /* children lists rooted at vertex 1 (par[j] for j>=2); then order by BFS so parents precede children */
    for (i=1;i<=n;i++) head[i]=0;
    for (j=2;j<=n;j++){ nxt[j]=head[par[j]]; head[par[j]]=j; }
    order[0]=1; top=1;
    for (i=0;i<top;i++) for (j=head[order[i]]; j; j=nxt[j]) order[top++]=j;
    if (top!=n) { fprintf(stderr,"bad tree\n"); return; }
    for (i=n-1;i>=0;i--) {
        v=order[i];
        /* start: OUT = 1, IN = x */
        u64 a[MX], b[MX], t[MX]; int da=0, db=1;
        a[0]=1; b[0]=0; b[1]=1;
        for (j=head[v]; j; j=nxt[j]) {
            /* a *= (IN[j]+OUT[j]); b *= OUT[j] */
            int ds = din[j]>dout[j]?din[j]:dout[j];
            u64 s[MX];
            for (k=0;k<=ds;k++) s[k]=(k<=din[j]?IN[j][k]:0)+(k<=dout[j]?OUT[j][k]:0);
            memset(t,0,sizeof(u64)*(da+ds+1));
            for (k=0;k<=da;k++) for (int l=0;l<=ds;l++) t[k+l]+=a[k]*s[l];
            da+=ds; memcpy(a,t,sizeof(u64)*(da+1));
            memset(t,0,sizeof(u64)*(db+dout[j]+1));
            for (k=0;k<=db;k++) for (int l=0;l<=dout[j];l++) t[k+l]+=b[k]*OUT[j][l];
            db+=dout[j]; memcpy(b,t,sizeof(u64)*(db+1));
        }
        dout[v]=da; memcpy(OUT[v],a,sizeof(u64)*(da+1));
        din[v]=db;  memcpy(IN[v],b,sizeof(u64)*(db+1));
    }
    u64 P[MX]; int d = din[1]>dout[1]?din[1]:dout[1];
    for (k=0;k<=d;k++) P[k]=(k<=din[1]?IN[1][k]:0)+(k<=dout[1]?OUT[1][k]:0);
    while (d>0 && P[d]==0) d--;
    cnt++; ahist[d]++;
    u64 tot=0, h=0; for (k=0;k<=d;k++){ tot+=P[k]; h=smix(h^(P[k]+0x100000000ULL*(u64)k)); }
    isum+=tot; hsum+=smix(h^(u64)d);
    int dec=0, uni=1;
    for (k=1;k<=d;k++){ if (P[k]<P[k-1]) dec=1; else if (P[k]>P[k-1] && dec){ uni=0; break; } }
    if (!uni) nonuni++;
    int lc=1;
    for (k=1;k<d;k++){ unsigned __int128 x=(unsigned __int128)P[k]*P[k], y=(unsigned __int128)P[k-1]*P[k+1]; if (x<y){ lc=0; break; } }
    if (!lc || !uni) {
        if (!lc) nonlc++;
        printf("NLC");
        for (k=0;k<=d;k++) printf(" %llu",(unsigned long long)P[k]);
        printf("\n");
    }
}

void b993sum(unsigned long long nout, double cpu)
{
    fflush(stdout);
    fprintf(stderr,"B trees %llu nonunimodal %llu nonlogconcave %llu hashsum %016llx sumI1 %llu (gentreeg nout %llu)\n",
        (unsigned long long)cnt,(unsigned long long)nonuni,(unsigned long long)nonlc,(unsigned long long)hsum,(unsigned long long)isum,nout);
    fprintf(stderr,"alpha_hist");
    for (int i=0;i<MX;i++) if (ahist[i]) fprintf(stderr," %d:%llu",i,(unsigned long long)ahist[i]);
    fprintf(stderr,"\n");
}
