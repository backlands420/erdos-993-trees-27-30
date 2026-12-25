// a993: independence polynomials of ALL free trees on n vertices, via centroid decomposition.
// Program A (independent of nauty). Usage: ./a993 n [nonlc_out_file]
//
// Every free tree on n vertices is, uniquely, either
//  (1) a centroid vertex with a multiset of rooted branches, each of size < n/2, sizes summing to n-1; or
//  (2) (n even) an edge joining two rooted trees of size n/2 (unordered pair, repetition allowed).
// Rooted trees are generated as root + multiset of smaller rooted trees (nonincreasing global index).
// For a rooted tree R: Pin = sets containing root, Pout = sets not containing root.
//   Pin(R)  = x * prod_c Pout(c),   Pout(R) = prod_c (Pin(c)+Pout(c)).
// Case 1: I(T) = x*prod Pout(b) + prod (Pin(b)+Pout(b)).
// Case 2: I(T) = (Pin1+Pout1)(Pin2+Pout2) - Pin1*Pin2.
// Output: count, non-unimodal count, non-log-concave count, order-independent hash sum,
// sum of I(T;1), and every non-log-concave tree (parent array + polynomial) to the file.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <mutex>
#include <omp.h>
#include <functional>
#include <algorithm>
using namespace std;
typedef uint64_t u64;
const int D = 34; // max coefficients
struct Poly { int deg; u64 c[D]; };

static inline void mul(const Poly& a, const Poly& b, Poly& r) {
    r.deg = a.deg + b.deg;
    for (int i = 0; i <= r.deg; i++) r.c[i] = 0;
    for (int i = 0; i <= a.deg; i++) { u64 ai = a.c[i]; if (!ai) continue;
        for (int j = 0; j <= b.deg; j++) r.c[i + j] += ai * b.c[j]; }
}
static inline void addp(const Poly& a, const Poly& b, Poly& r) {
    r.deg = a.deg > b.deg ? a.deg : b.deg;
    for (int i = 0; i <= r.deg; i++) r.c[i] = (i <= a.deg ? a.c[i] : 0) + (i <= b.deg ? b.c[i] : 0);
}
static inline u64 smix(u64 z) { z += 0x9E3779B97F4A7C15ULL; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }
// hash spec: h=0; for k=0..deg: h = smix(h ^ (c[k] + 0x100000000ULL*k)); then h = smix(h ^ deg)
static inline u64 phash(const u64* c, int deg) { u64 h = 0; for (int k = 0; k <= deg; k++) h = smix(h ^ (c[k] + 0x100000000ULL * (u64)k)); return smix(h ^ (u64)deg); }

struct RT { int size; Poly pin, pout, tot; vector<int> ch; };
vector<RT> R; vector<int> firstOfSize, endOfSize; // index ranges per size
int n;

// generate rooted trees up to size S
void genRooted(int S) {
    R.clear(); firstOfSize.assign(S + 2, 0); endOfSize.assign(S + 2, 0);
    for (int s = 1; s <= S; s++) {
        firstOfSize[s] = R.size();
        // multisets of indices (nonincreasing) of trees with sizes summing to s-1
        vector<int> stk;
        // recursive lambda
        struct Fr { int maxi, rem; Poly po, pi; };
        vector<Fr> st; Fr f0; f0.maxi = (int)R.size() - 1; f0.rem = s - 1; f0.po.deg = 0; f0.po.c[0] = 1; f0.pi.deg = 0; f0.pi.c[0] = 1;
        std::vector<int> choice;
        std::function<void(int,int,const Poly&,const Poly&)> rec = [&](int maxi, int rem, const Poly& po, const Poly& pi) {
            if (rem == 0) {
                RT t; t.size = s; t.ch = choice; t.pout = po;
                t.pin.deg = pi.deg + 1; t.pin.c[0] = 0; for (int i = 0; i <= pi.deg; i++) t.pin.c[i + 1] = pi.c[i];
                addp(t.pin, t.pout, t.tot); R.push_back(t); return; }
            int hi = min(maxi, endOfSize[min(rem, (int)endOfSize.size() - 2)] - 1);
            for (int i = hi; i >= 0; i--) {
                Poly po2, pi2; mul(po, R[i].tot, po2); mul(pi, R[i].pout, pi2);
                choice.push_back(i); rec(i, rem - R[i].size, po2, pi2); choice.pop_back();
            }
        };
        if (s == 1) { rec(-1, 0, f0.po, f0.pi); }
        else rec((int)firstOfSize[s] - 1, s - 1, f0.po, f0.pi);
        endOfSize[s] = R.size();
    }
}

struct Stats { u64 cnt = 0, nonuni = 0, nonlc = 0, hsum = 0, isum = 0; u64 alphaHist[D] = {0}; };
mutex outmx; FILE* fout = nullptr;

// emit parent array for tree: build vertices
void buildRooted(int idx, int parent, vector<int>& par) {
    int me = par.size(); par.push_back(parent);
    for (int c : R[idx].ch) buildRooted(c, me, par);
}
void reportTree(const vector<int>& branches, int caseType, const Poly& P) {
    vector<int> par;
    if (caseType == 1) { par.push_back(-1); for (int b : branches) buildRooted(b, 0, par); }
    else { buildRooted(branches[0], -1, par); int r2 = par.size(); buildRooted(branches[1], 0, par); (void)r2; }
    lock_guard<mutex> g(outmx);
    if (!fout) return;
    fprintf(fout, "case%d parents", caseType);
    for (int p : par) fprintf(fout, " %d", p);
    fprintf(fout, " | poly");
    for (int i = 0; i <= P.deg; i++) fprintf(fout, " %llu", (unsigned long long)P.c[i]);
    fprintf(fout, "\n");
}

static inline void check(const Poly& P, Stats& S, const vector<int>& br, int caseType) {
    int d = P.deg; while (d > 0 && P.c[d] == 0) d--;
    S.cnt++; S.alphaHist[d]++;
    u64 tot = 0; for (int i = 0; i <= d; i++) tot += P.c[i]; S.isum += tot;
    S.hsum += phash(P.c, d);
    // unimodal: no strict increase after a strict decrease
    bool dec = false, uni = true;
    for (int i = 1; i <= d; i++) { if (P.c[i] < P.c[i - 1]) dec = true; else if (P.c[i] > P.c[i - 1] && dec) { uni = false; break; } }
    if (!uni) S.nonuni++;
    bool lc = true;
    for (int i = 1; i < d; i++) { unsigned __int128 a = (unsigned __int128)P.c[i] * P.c[i], b = (unsigned __int128)P.c[i - 1] * P.c[i + 1]; if (a < b) { lc = false; break; } }
    if (!lc || !uni) { if (!lc) S.nonlc++; Poly Q = P; Q.deg = d; reportTree(br, caseType, Q); }
}

int main(int argc, char** argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s n [nonlc_out]\n", argv[0]); return 1; }
    n = atoi(argv[1]);
    if (n < 3 || n > 32) { fprintf(stderr, "n in [3,32]\n"); return 1; }
    if (argc > 2) fout = fopen(argv[2], "w");
    int maxB = (n - 1) / 2;                 // branch size < n/2
    int S = (n % 2 == 0) ? n / 2 : maxB;
    genRooted(S);
    fprintf(stderr, "rooted trees up to size %d: %zu\n", S, R.size());
    int nb = endOfSize[maxB];               // branch candidates: indices [0, nb)
    Stats total;
    // case 1: parallel over the first (largest-index) branch
    #pragma omp parallel
    {
        Stats loc;
        vector<int> br;
        std::function<void(int,int,const Poly&,const Poly&)> rec = [&](int maxi, int rem, const Poly& po, const Poly& pi) {
            if (rem == 0) {
                Poly P; P.deg = max(po.deg, pi.deg + 1);
                for (int i = 0; i <= P.deg; i++) P.c[i] = (i <= po.deg ? po.c[i] : 0) + ((i >= 1 && i - 1 <= pi.deg) ? pi.c[i - 1] : 0);
                check(P, loc, br, 1); return; }
            int hi = min(maxi, endOfSize[min(rem, (int)endOfSize.size() - 2)] - 1);
            for (int i = hi; i >= 0; i--) {
                Poly po2, pi2; mul(po, R[i].tot, po2); mul(pi, R[i].pout, pi2);
                br.push_back(i); rec(i, rem - R[i].size, po2, pi2); br.pop_back();
            }
        };
        #pragma omp for schedule(dynamic,1)
        for (int k = nb - 1; k >= 0; k--) {
            if (R[k].size > n - 1) continue;
            br.clear(); br.push_back(k);
            rec(k, n - 1 - R[k].size, R[k].tot, R[k].pout);
        }
        #pragma omp critical
        { total.cnt += loc.cnt; total.nonuni += loc.nonuni; total.nonlc += loc.nonlc; total.hsum += loc.hsum; total.isum += loc.isum; for (int i = 0; i < D; i++) total.alphaHist[i] += loc.alphaHist[i]; }
    }
    u64 c1 = total.cnt;
    if (n % 2 == 0) {
        int h = n / 2, a = firstOfSize[h], b = endOfSize[h];
        #pragma omp parallel
        {
            Stats loc; vector<int> br(2);
            #pragma omp for schedule(dynamic,16)
            for (int i = a; i < b; i++) for (int j = a; j <= i; j++) {
                Poly t, u, P; mul(R[i].tot, R[j].tot, t); mul(R[i].pin, R[j].pin, u);
                P.deg = t.deg; for (int k = 0; k <= P.deg; k++) P.c[k] = t.c[k] - (k <= u.deg ? u.c[k] : 0);
                br[0] = i; br[1] = j; check(P, loc, br, 2);
            }
            #pragma omp critical
            { total.cnt += loc.cnt; total.nonuni += loc.nonuni; total.nonlc += loc.nonlc; total.hsum += loc.hsum; total.isum += loc.isum; for (int i = 0; i < D; i++) total.alphaHist[i] += loc.alphaHist[i]; }
        }
    }
    printf("n %d trees %llu (centroid %llu bicentroid %llu) nonunimodal %llu nonlogconcave %llu hashsum %016llx sumI1 %llu\n", n,
        (unsigned long long)total.cnt, (unsigned long long)c1, (unsigned long long)(total.cnt - c1), (unsigned long long)total.nonuni,
        (unsigned long long)total.nonlc, (unsigned long long)total.hsum, (unsigned long long)total.isum);
    printf("alpha_hist");
    for (int i = 0; i < D; i++) if (total.alphaHist[i]) printf(" %d:%llu", i, (unsigned long long)total.alphaHist[i]);
    printf("\n");
    if (fout) fclose(fout);
}
