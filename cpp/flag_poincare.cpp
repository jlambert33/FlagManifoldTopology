// flag_poincare.cpp
//
// Rational Poincare polynomials (and, with the 2-torsion theorem, integral homology)
// of the real flag manifolds G/P_Theta of split real forms, via the cellular
// chain complex of the Bruhat decomposition, as in
//   J. Lambert, L. Rabelo, "Integral Homology and Poincare Polynomials of classical
//   and exceptional Real Flag Manifolds", arXiv:2605.04944.
//
// AI disclaimer: this C++ implementation was written by Claude Opus 5.5 (Anthropic)
// in December 2026, at the request of Jordan Lambert. See cpp/README.md.
//
// Boundary coefficients (Theorem 6.1 of the paper):
//   c(w,w') = (-1)^I * deg(Phi_{w'}^{-1} o Phi_{w^_I}) * (1 + (-1)^{ht(gamma^vee)}),
// with NF = InverseShortLex normal form and the degree computed by Algorithm 1
// (insert the letters of w_L into w_R, factor (-1)^j per insertion).
// Partial flags: restriction to W^Theta (Theorem 6.2).
//
// Implementation
//  * w in W is stored as mu_w = w^{-1}(rho) in fundamental-weight coordinates
//    (one 64-bit key). Right descents of w = { i : mu_i < 0 };
//    w s_beta < w  <=>  <mu, beta^vee> < 0;  mu_{w s_beta} = mu - <mu,beta^vee> beta.
//  * Elements are generated level by level, each exactly once: w s_i is produced
//    from w only if i is the smallest right descent of w s_i. Storing the parent
//    and the last letter gives NF(w) (InverseShortLex) for free.
//  * Lower covers: hash lookup of mu_{w s_beta} in the previous level.
//  * Betti numbers: rank of each boundary matrix over F_p (default p = 2^31-1)
//    by sparse column reduction with "clearing". rank_Fp <= rank_Q, so each
//    b_k(F_p) >= b_k(Q); run with two primes.
//  * Nothing is read from or written to disk: everything is computed in memory.
//
// Sign modes
//   (default) Algorithm 1 of the paper.
//   --bfs     shortcut: a balanced signing of the Bruhat graph (in every length-2
//             interval the two paths get opposite signs), built by BFS over diamonds.
//             Equivalent to Algorithm 1 up to re-orientation of cells in all tested
//             cases (A2..E7), but this equivalence is not proved.
//   --z12     exact elimination over Z[1/2] plus ranks over F_2: exact Betti numbers and a certificate
//             that H_i(F_Theta; Z) = Z^b_i + (Z/2)^T_i (see cpp/README.md). The prime argument is ignored.
//   --both    compute both and report (i) diamonds where the paper's signs fail to
//             close and (ii) edges where they differ from --bfs up to re-orientation.
//
// Build:  make            (or: g++ -std=c++17 -O3 -fopenmp -o flag_poincare flag_poincare.cpp)
// Usage:  ./flag_poincare TYPE RANK [prime] [theta-masks|all] [--bfs|--both]
//         theta mask: bit i-1 <-> node i (Bourbaki/Sage labelling); "all" = every proper theta.
//         ONLY_THETA=mask (env): build only W^Theta for that single theta (cheap for large theta, e.g. E8).

#include <bits/stdc++.h>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace std;
typedef uint64_t u64;
typedef uint32_t u32;
typedef int64_t i64;

static int n;                       // rank
static vector<vector<int>> A;       // A[i][j] = <alpha_i^vee, alpha_j>
static vector<int> L2;              // squared lengths, scaled (long = 4, short = 2)

struct Root {
    vector<int> c;    // simple-root coordinates
    vector<int> w;    // fundamental-weight coordinates  w_i = <beta, alpha_i^vee>
    vector<int> cor;  // coroot in simple-coroot coordinates
    int par;          // parity of ht(beta^vee)
};
static vector<Root> roots;

// ---------------------------------------------------------------- Cartan data
static void setup(char T, int r) {
    n = r;
    vector<vector<int>> adj(n, vector<int>(n, 0));
    L2.assign(n, 4);
    auto bond = [&](int i, int j) { adj[i][j] = adj[j][i] = 1; };
    switch (T) {
    case 'A': for (int i = 0; i + 1 < n; i++) bond(i, i + 1); break;
    case 'B': for (int i = 0; i + 1 < n; i++) bond(i, i + 1); L2[n - 1] = 2; break;
    case 'C': for (int i = 0; i + 1 < n; i++) bond(i, i + 1); for (int i = 0; i < n - 1; i++) L2[i] = 2; break;
    case 'D': for (int i = 0; i + 2 < n; i++) bond(i, i + 1); bond(n - 3, n - 1); break;
    case 'E': // Bourbaki: 1-3-4-5-6-7-8, 2-4
        bond(0, 2); bond(1, 3); for (int i = 2; i + 1 < n; i++) bond(i, i + 1); break;
    case 'F': bond(0, 1); bond(1, 2); bond(2, 3); L2[2] = L2[3] = 2; break;
    case 'G': bond(0, 1); L2[0] = 4; L2[1] = 4; break; // handled below
    default: fprintf(stderr, "unknown type\n"); exit(1);
    }
    // symmetric form B
    vector<vector<int>> B(n, vector<int>(n, 0));
    for (int i = 0; i < n; i++) B[i][i] = L2[i];
    for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) if (adj[i][j]) {
        if (L2[i] == 2 && L2[j] == 2) B[i][j] = -1;  // short-short simple bond
        else B[i][j] = -2;                           // long-long or double bond
    }
    if (T == 'G') { // Sage: G2 Cartan [[2,-1],[-3,2]]  (alpha_1 long? we follow the matrix)
        A = {{2, -1}, {-3, 2}};
        L2 = {6, 2};
    } else {
        A.assign(n, vector<int>(n, 0));
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) A[i][j] = 2 * B[i][j] / B[i][i];
    }
    // positive roots by closure under simple reflections
    set<vector<int>> seen; deque<vector<int>> Q;
    for (int i = 0; i < n; i++) { vector<int> e(n, 0); e[i] = 1; seen.insert(e); Q.push_back(e); }
    while (!Q.empty()) {
        auto b = Q.front(); Q.pop_front();
        for (int i = 0; i < n; i++) {
            int p = 0; for (int j = 0; j < n; j++) p += b[j] * A[i][j];   // <b, alpha_i^vee>
            auto c = b; c[i] -= p;
            bool pos = true, nz = false;
            for (int x : c) { if (x < 0) pos = false; if (x) nz = true; }
            if (pos && nz && !seen.count(c)) { seen.insert(c); Q.push_back(c); }
        }
    }
    for (auto &c : seen) {
        Root R; R.c = c; R.w.assign(n, 0); R.cor.assign(n, 0);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) R.w[i] += c[j] * A[i][j];
        long nb = 0; // (beta,beta) in the scaled form (G2: use L2 directly)
        if (T == 'G') { // (beta,beta) via B' with L2 = {6,2}, (a1,a2) = -3
            vector<vector<int>> Bg = {{6, -3}, {-3, 2}};
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) nb += (long)c[i] * c[j] * Bg[i][j];
        } else {
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) nb += (long)c[i] * c[j] * B[i][j];
        }
        int ht = 0;
        for (int i = 0; i < n; i++) { int num = c[i] * L2[i]; assert(num % nb == 0); R.cor[i] = num / nb; ht += R.cor[i]; }
        R.par = ht & 1;
        roots.push_back(R);
    }
}

// ---------------------------------------------------------------- packing
// bits per coordinate of mu = w^{-1} rho: |mu_i| <= height of the highest coroot (set in main)
static int KB = 8, KOFF = 128; static u64 KMASK = 255;
static inline u64 pack(const int *mu) {
    u64 k = 0;
    for (int i = 0; i < n; i++) k |= (u64)(mu[i] + KOFF) << (KB * i);
    return k;
}
static inline void unpack(u64 k, int *mu) {
    for (int i = 0; i < n; i++) mu[i] = (int)((k >> (KB * i)) & KMASK) - KOFF;
}

// open-addressing hash map  key -> index
struct HMap {
    vector<u64> keys; vector<u32> vals; u64 mask = 0;
    static inline u64 h(u64 x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }
    void build(const vector<u64> &K) {
        u64 cap = 16; while (cap < 2 * K.size() + 16) cap <<= 1;
        keys.assign(cap, ~0ULL); vals.assign(cap, 0); mask = cap - 1;
        for (u32 i = 0; i < K.size(); i++) { u64 p = h(K[i]) & mask; while (keys[p] != ~0ULL) p = (p + 1) & mask; keys[p] = K[i]; vals[p] = i; }
    }
    inline i64 find(u64 k) const { u64 p = h(k) & mask; while (true) { if (keys[p] == k) return vals[p]; if (keys[p] == ~0ULL) return -1; p = (p + 1) & mask; } }
};

// CSR of covers of one level: for row p, entries [off[p], off[p+1])
// entry = (q << 2) | (sign_bit << 1) | parity     sign_bit: 1 means -1
struct Level {
    vector<u64> key;
    vector<u32> parent;         // index in previous level
    vector<uint8_t> last;       // last letter of NF (0-based)
    vector<uint8_t> orient;     // reorientation bit (check mode)
    vector<uint16_t> desc;      // right-descent mask
    vector<u32> off;            // level-local offsets (< 2^32 per level)
    vector<u32> ent;
};

static long peakMB() {   // VmHWM from /proc (Linux); -1 if unavailable
    FILE *f = fopen("/proc/self/status", "r"); if (!f) return -1; char line[256]; long v = -1;
    while (fgets(line, sizeof line, f)) if (!strncmp(line, "VmHWM:", 6)) { v = atol(line + 6) / 1024; break; }
    fclose(f); return v;
}
static double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }



// ---------------------------------------------------------------- paper's sign (Algorithm 1)
static unordered_map<u64, int> rootIndex;   // simple-root coords -> index
static inline u64 packRoot(const int *c) { u64 k = 0; for (int i = 0; i < n; i++) k |= (u64)(c[i] + 32) << (6 * i); return k; }   // root coefficients are in [-6, 6]
static vector<Level> *gLv;
static vector<vector<uint8_t>> *gThNF = nullptr;   // ONLY_THETA mode: stored normal forms per level
// NF of element (level k, index p) as 0-based letters
static void getNF(int k, u32 p, uint8_t *w) {
    if (gThNF) { memcpy(w, (*gThNF)[k].data() + (size_t)p * k, k); return; }
    for (int t = k; t >= 1; t--) { w[t - 1] = (*gLv)[t].last[p]; p = (*gLv)[t].parent[p]; }
}
// NF (InverseShortLex) of the element given by word s.u  (s a letter, u a word of length m); result length m+1
static void nfOfSU(int s, const uint8_t *u, int m, uint8_t *out) {
    int mu[16];
    for (int i = 0; i < n; i++) mu[i] = 1;
    auto refl = [&](int i) { int c = mu[i]; for (int j = 0; j < n; j++) mu[j] -= c * A[j][i]; };
    refl(s);                       // x^{-1} rho = u_m ... u_1 s rho
    for (int t = 0; t < m; t++) refl(u[t]);
    for (int pos = m; pos >= 0; pos--) {          // peel lowest right descent from the right
        int d = -1; for (int i = 0; i < n; i++) if (mu[i] < 0) { d = i; break; }
        if (d < 0) { fprintf(stderr, "NF length mismatch\n"); exit(5); }
        out[pos] = d; refl(d);
    }
}
// returns sign bit (1 means -1) of (-1)^I * deg(Phi_{w'}^{-1} o Phi_{w^_I}), I 1-based position
// pos = 0-based deleted position, nfw = NF(w) (length k), nfv = NF(w') (length k-1)
static int paperSign(const uint8_t *nfw, int k, int pos, const uint8_t *nfv, long &moveSteps) {
    int sbit = (pos + 1) & 1;
    int p0 = -1;
    for (int t = 0; t < pos; t++) if (nfw[t] != nfv[t]) { p0 = t; break; }
    if (p0 < 0) return sbit;                       // NF(w') = w^_I : degree 1
    uint8_t u[256], nu[256]; int m = k - pos - 1;
    memcpy(u, nfw + pos + 1, m);
    for (int t = pos - 1; t >= p0; t--) {
        nfOfSU(nfw[t], u, m, nu);
        int j = 0; while (j < m && nu[j] == u[j]) j++;
        sbit ^= (j & 1);
        memcpy(u, nu, m + 1); m++;
        moveSteps++;
    }
    return sbit;
}

// keep only even (nonzero-coefficient) entries of a level, after its odd ones are no longer needed
static void compactEven(Level &L) {
    size_t m = L.desc.size(); u64 w = 0, s = 0;
    for (size_t p = 0; p < m; p++) {
        u64 a = L.off[p], b = L.off[p + 1];
        L.off[p] = w;
        for (u64 e = a; e < b; e++) if (!(L.ent[e] & 1)) L.ent[w++] = L.ent[e];
        s = b;
    }
    L.off[m] = w; L.ent.resize(w); L.ent.shrink_to_fit();
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s TYPE RANK [prime] [theta-masks,comma-separated|all] [--bfs|--both] [--maxlevel K --nostore (dry run)]\n", argv[0]); return 1; }
    char T = argv[1][0]; int r = atoi(argv[2]);
    u64 P = (argc > 3) ? strtoull(argv[3], 0, 10) : 2147483647ULL;
    string which = (argc > 4) ? argv[4] : "all";
    bool nostore = false; int maxlevel = -1; int mode = 1; // 0 = bfs, 1 = paper, 2 = both + checks
    bool z12 = false;   // --z12: exact elimination over Z[1/2] (no prime); certifies absence of odd torsion
    for (int i = 1; i < argc; i++) if (string(argv[i]) == "--z12") z12 = true;
    for (int i = 1; i < argc; i++) { if (string(argv[i]) == "--bfs") mode = 0; if (string(argv[i]) == "--both") mode = 2; }
    long diamondBad = 0, orientBad = 0, totalMoveSteps = 0; u64 paperSignChecked = 0;
    for (int i = 1; i < argc; i++) { if (string(argv[i]) == "--nostore") nostore = true; if (string(argv[i]) == "--maxlevel") maxlevel = atoi(argv[i + 1]); }
    setup(T, r);
    int N = roots.size();
    for (int ri = 0; ri < N; ri++) rootIndex[packRoot(roots[ri].c.data())] = ri;
    {   // smallest number of bits per coordinate for the keys
        int maxht = 0; for (auto &R : roots) { int h = 0; for (int x : R.cor) h += x; maxht = max(maxht, h); }
        KB = 1; while ((1 << (KB - 1)) <= maxht + 1) KB++;
        KOFF = 1 << (KB - 1); KMASK = (1ULL << KB) - 1;
        if (KB * n > 64 || 6 * n > 64) { fprintf(stderr, "rank %d too large for 64-bit keys (%d bits per coordinate)\n", n, KB); return 1; }
    }
    if (maxlevel < 0) maxlevel = N;
    // ONLY_THETA=mask: build only W^Theta (no right descent in Theta) for this single Theta.
    // W^Theta is not closed under right prefixes, but it is closed under left ones (s_i w < w, w in W^Theta
    // => s_i w in W^Theta), so it is generated level by level by left multiplication; normal forms are
    // computed directly. Covers and Algorithm 1 signs are those of the full flag restricted to W^Theta
    // (Theorem 6.2). This makes Theta with small W^Theta (e.g. large Theta in E8) cheap.
    u32 onlyTheta = getenv("ONLY_THETA") ? (u32)atoi(getenv("ONLY_THETA")) : 0;
    vector<vector<u64>> thKeys; vector<vector<uint8_t>> thNF;
    if (onlyTheta) {
        which = to_string(onlyTheta);
        thKeys.assign(N + 1, {}); thNF.assign(N + 1, {});
        vector<int> rho(n, 1); thKeys[0].push_back(pack(rho.data()));
        // Minv[c*n + r]: coordinates (simple roots) of w^{-1}(alpha_c)
        vector<int8_t> Mcur(n * n, 0); for (int i = 0; i < n; i++) Mcur[i * n + i] = 1;
        for (int k = 1; k <= N; k++) {
            const vector<u64> &P = thKeys[k - 1];
            vector<array<u64, 2>> cand;   // (key, parent*16 + letter)
            for (size_t p = 0; p < P.size(); p++) {
                int mu[16]; unpack(P[p], mu); const int8_t *M = &Mcur[p * n * n];
                for (int i = 0; i < n; i++) {
                    const int8_t *b = M + i * n; bool pos = false;      // beta = w^{-1} alpha_i
                    for (int r = 0; r < n; r++) if (b[r]) { pos = b[r] > 0; break; }
                    if (!pos) continue;                                  // s_i w < w
                    int nu[16]; u32 d = 0;
                    for (int j = 0; j < n; j++) { int x = 0; for (int r = 0; r < n; r++) x += b[r] * A[j][r]; nu[j] = mu[j] - x; if (nu[j] < 0) d |= 1u << j; }
                    if (d & onlyTheta) continue;
                    cand.push_back({pack(nu), (u64)p * 16 + i});
                }
            }
            sort(cand.begin(), cand.end(), [](const array<u64,2> &a, const array<u64,2> &b) { return a[0] < b[0]; });
            vector<int8_t> Mnext; vector<u64> &K = thKeys[k]; vector<uint8_t> &W = thNF[k];
            for (size_t c = 0; c < cand.size(); c++) {
                if (c && cand[c][0] == cand[c - 1][0]) continue;
                K.push_back(cand[c][0]);
                u64 p = cand[c][1] / 16; int i = cand[c][1] % 16; const int8_t *M = &Mcur[p * n * n];
                size_t o = Mnext.size(); Mnext.resize(o + n * n);
                for (int j = 0; j < n; j++) {   // (s_i w)^{-1} alpha_j = w^{-1}(alpha_j - <alpha_j, alpha_i^vee> alpha_i)
                    int a = A[i][j];
                    for (int r = 0; r < n; r++) Mnext[o + j * n + r] = M[j * n + r] - a * M[i * n + r];
                }
                int mu[16]; unpack(cand[c][0], mu); size_t wo = W.size(); W.resize(wo + k);
                for (int pos = k - 1; pos >= 0; pos--) {   // InverseShortLex: peel the smallest right descent
                    int d = -1; for (int t = 0; t < n; t++) if (mu[t] < 0) { d = t; break; }
                    W[wo + pos] = d; int cc = mu[d]; for (int t = 0; t < n; t++) mu[t] -= cc * A[t][d];
                }
            }
            Mcur.swap(Mnext);
            if (K.empty()) break;
        }
        gThNF = &thNF;
        u64 tot = 0; for (auto &K : thKeys) tot += K.size();
        fprintf(stderr, "ONLY_THETA=%u: |W^Theta| = %llu\n", onlyTheta, (unsigned long long)tot);
    }
    fprintf(stderr, "Type %c%d: %d positive roots\n", T, r, N);
    double t0 = now();

    vector<Level> Lv(N + 1); gLv = &Lv;
    { vector<int> rho(n, 1); Lv[0].key.push_back(pack(rho.data())); Lv[0].orient.assign(1, 0); }
    HMap prevmap;
    u64 totalCells = 0, totalEdges = 0, evenEdges = 0;
    for (int k = 0; k <= maxlevel; k++) {
        double tl = now();
        Level &L = Lv[k];
        if (k > 0 && onlyTheta) { L.key = thKeys[k]; vector<u64>().swap(thKeys[k]); }
        else if (k > 0) {
            int mu[16], nu[16]; u32 pidx = 0;
            for (u64 key : Lv[k - 1].key) {
                unpack(key, mu);
                for (int i = 0; i < n; i++) if (mu[i] > 0) {
                    for (int j = 0; j < n; j++) nu[j] = mu[j] - mu[i] * A[j][i];
                    int md = -1; for (int j = 0; j < n; j++) if (nu[j] < 0) { md = j; break; }
                    if (md == i) { L.key.push_back(pack(nu)); L.parent.push_back(pidx); L.last.push_back((uint8_t)i); }
                }
                pidx++;
            }
        }
        size_t m = L.key.size();
        totalCells += m;
        L.desc.resize(m);
        for (size_t p = 0; p < m; p++) { int mu[16]; unpack(L.key[p], mu); uint16_t d = 0; for (int i = 0; i < n; i++) if (mu[i] < 0) d |= 1 << i; L.desc[p] = d; }
        L.off.assign(m + 1, 0);
        if (k == 0) { prevmap.build(L.key); continue; }
        const Level &Pv = Lv[k - 1];

        // covers + signs, in chunks (flat buffers, no per-element vectors)
        const size_t CH = 4096; size_t nch = (m + CH - 1) / CH;
        vector<vector<u32>> chunkEnt(nch);
        vector<u32> cntPer(m);
        #pragma omp parallel
        {
            vector<u32> cv; vector<int> cr; vector<array<u32, 4>> tri; uint8_t nfw[256], nfv[256]; int posOf[256]; long msteps = 0, dbad = 0; vector<int> eps, st; vector<vector<pair<int,int>>> g;
            #pragma omp for schedule(dynamic, 1)
            for (size_t c = 0; c < nch; c++) {
                auto &out = chunkEnt[c];
                for (size_t p = c * CH; p < min(m, (c + 1) * CH); p++) {
                    int mu_[16], nu_[16];
                    unpack(L.key[p], mu_);
                    cv.clear(); cr.clear();
                    for (int ri = 0; ri < N; ri++) {
                        const Root &R = roots[ri];
                        int x = 0; for (int i = 0; i < n; i++) x += R.cor[i] * mu_[i];
                        if (x >= 0) continue;
                        for (int i = 0; i < n; i++) nu_[i] = mu_[i] - x * R.w[i];
                        i64 q = prevmap.find(pack(nu_));
                        if (q >= 0) { cv.push_back(((u32)q << 3) | R.par); cr.push_back(ri); }
                    }
                    int mm = cv.size();
                    if (mode >= 1) {
                        // inversion roots beta_pos = s_{k-1}...s_{pos+1}(alpha_{w[pos]})  -> position
                        getNF(k, p, nfw);
                        int M[16][16]; for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) M[a][b] = (a == b); // M[col][row]
                        for (int pos = k - 1; pos >= 0; pos--) {
                            int i = nfw[pos];
                            auto it = rootIndex.find(packRoot(M[i])); if (it == rootIndex.end()) { fprintf(stderr, "root not found\n"); exit(6); }
                            posOf[it->second] = pos;
                            for (int j = 0; j < n; j++) if (j != i && A[i][j]) for (int r = 0; r < n; r++) M[j][r] -= A[i][j] * M[i][r];
                            for (int r = 0; r < n; r++) M[i][r] = -M[i][r];
                        }
                        for (int j = 0; j < mm; j++) {
                            getNF(k - 1, cv[j] >> 3, nfv);
                            int sb = paperSign(nfw, k, posOf[cr[j]], nfv, msteps);
                            cv[j] |= (u32)sb << 2;
                        }
                    }
                    if (mode != 1 && k >= 2) {
                        tri.clear();
                        for (int j = 0; j < mm; j++) {
                            u32 a = cv[j] >> 3;
                            for (u64 e = Pv.off[a]; e < Pv.off[a + 1]; e++) { u32 en = Pv.ent[e]; tri.push_back({en >> 3, (u32)j, (en >> 1) & 1u, (en >> 2) & 1u}); }
                        }
                        sort(tri.begin(), tri.end());
                        if ((int)g.size() < mm) g.resize(mm);
                        for (int j = 0; j < mm; j++) g[j].clear();
                        for (size_t t = 0; t + 1 < tri.size(); t += 2) {
                            if (tri[t][0] != tri[t + 1][0] || (t + 2 < tri.size() && tri[t + 2][0] == tri[t][0])) { fprintf(stderr, "non-diamond interval!\n"); exit(2); }
                            int j1 = tri[t][1], j2 = tri[t + 1][1]; int rel = 1 ^ tri[t][2] ^ tri[t + 1][2];
                            g[j1].push_back({j2, rel}); g[j2].push_back({j1, rel});
                            if (mode == 2) { // paper signs must close the diamond too
                                int pa = ((cv[j1] >> 2) & 1) ^ tri[t][3], pb = ((cv[j2] >> 2) & 1) ^ tri[t + 1][3];
                                if ((pa ^ pb) != 1) dbad++;
                            }
                        }
                        eps.assign(mm, -1); eps[0] = 0; st.assign(1, 0);
                        while (!st.empty()) {
                            int j = st.back(); st.pop_back();
                            for (auto [j2, rel] : g[j]) { int e2 = eps[j] ^ rel; if (eps[j2] < 0) { eps[j2] = e2; st.push_back(j2); } else if (eps[j2] != e2) { fprintf(stderr, "inconsistent signing!\n"); exit(3); } }
                        }
                        for (int j = 0; j < mm; j++) { if (eps[j] < 0) { fprintf(stderr, "disconnected!\n"); exit(4); } cv[j] |= (u32)eps[j] << 1; }
                    }
                    if (mode == 1) for (int j = 0; j < mm; j++) cv[j] |= ((cv[j] >> 2) & 1u) << 1;   // use paper sign
                    if (mode == 2 && k == 1) for (int j = 0; j < mm; j++) cv[j] |= 0;           // bfs sign + at level 1
                    cntPer[p] = mm;
                    out.insert(out.end(), cv.begin(), cv.end());
                }
            }
            #pragma omp atomic
            totalMoveSteps += msteps;
            #pragma omp atomic
            diamondBad += dbad;
        }
        { u64 tot = 0; for (size_t p = 0; p < m; p++) { tot += cntPer[p]; if (tot >= (1ULL << 32)) { fprintf(stderr, "level %d: too many covers for 32-bit offsets\n", k); exit(7); } L.off[p + 1] = (u32)tot; } }
        L.ent.resize(L.off[m]);
        { u64 w = 0; for (auto &ce : chunkEnt) { copy(ce.begin(), ce.end(), L.ent.begin() + w); w += ce.size(); vector<u32>().swap(ce); } }
        if (mode == 2) {
            L.orient.assign(m, 0);
            for (size_t p = 0; p < m; p++) {
                u64 a = L.off[p], b = L.off[p + 1];
                u32 e0 = L.ent[a]; int r0 = ((e0 >> 2) ^ (e0 >> 1)) & 1;
                L.orient[p] = r0 ^ Pv.orient[e0 >> 3];
                for (u64 e = a; e < b; e++) { u32 en = L.ent[e]; int r = ((en >> 2) ^ (en >> 1)) & 1; if ((r ^ Pv.orient[en >> 3]) != L.orient[p]) orientBad++; paperSignChecked++; }
            }
        }
        u64 ev = 0; for (u32 e : L.ent) if (!(e & 1)) ev++;
        evenEdges += ev; totalEdges += L.off[m];
        prevmap.build(L.key);
        vector<u64>().swap(Lv[k - 1].key);   // keys of level k-1 no longer needed (descents and NF data are kept)
        // level k-1 is no longer needed for signs: keep only its even entries (or nothing)
        if (nostore) { if (k >= 1) { vector<u32>().swap(Lv[k - 1].ent); vector<u32>().swap(Lv[k - 1].off); vector<u64>().swap(Lv[k - 1].key); vector<uint16_t>().swap(Lv[k - 1].desc); } }
        else compactEven(Lv[k - 1]);
        if (getenv("VERBOSE")) fprintf(stderr, "level %3d: %10zu cells, %11llu covers (%.1f/cell), %.2fs (%.2f us/cell/thread)\n", k, m, (unsigned long long)L.off[m], (double)L.off[m] / m, now() - tl,
#ifdef _OPENMP
            (now() - tl) * 1e6 * omp_get_max_threads() / m
#else
            (now() - tl) * 1e6 / m
#endif
        );
    }
    if (maxlevel == N && !nostore) compactEven(Lv[N]);
    // the rank phase needs only descents, offsets and even entries: free the rest
    for (auto &L : Lv) { vector<u64>().swap(L.key); vector<u32>().swap(L.parent); vector<uint8_t>().swap(L.last); vector<uint8_t>().swap(L.orient); }
    prevmap = HMap();
    double t1 = now();
    fprintf(stderr, "cells %llu, cover edges %llu, even edges %llu, build %.2fs  [signs: %s]\n",
            (unsigned long long)totalCells, (unsigned long long)totalEdges, (unsigned long long)evenEdges, t1 - t0, mode == 0 ? "bfs" : mode == 1 ? "paper Alg.1" : "both");
    if (mode >= 1) fprintf(stderr, "Algorithm 1: %ld insertion steps in total\n", totalMoveSteps);
    if (mode == 2) fprintf(stderr, "CHECK paper signs: diamonds violated %ld ; edges not matching bfs up to reorientation %ld of %llu\n", diamondBad, orientBad, (unsigned long long)paperSignChecked);
    fprintf(stderr, "peak memory after build: %ld MB\n", peakMB());
    if (nostore || maxlevel < N) return 0;

    // ------------------------------------------------------------ Betti numbers per theta
    if (getenv("FP_DUMP")) {   // debugging aid: write the full-flag boundary (k, row, col, coefficient) to the given file
        FILE *f = fopen(getenv("FP_DUMP"), "w");
        for (int k = 1; k <= N; k++) { const Level &L = Lv[k]; for (size_t p = 0; p < L.desc.size(); p++) for (u64 e = L.off[p]; e < L.off[p + 1]; e++) { u32 en = L.ent[e]; fprintf(f, "%d %zu %u %d %u %u\n", k, p, en >> 3, (en & 2) ? -2 : 2, (u32)L.desc[p], (u32)Lv[k - 1].desc[en >> 3]); } }
        for (int k = 0; k <= N; k++) { fprintf(f, "# %d %zu\n", k, Lv[k].desc.size()); for (size_t p = 0; p < Lv[k].desc.size(); p++) fprintf(f, "D %d %zu %u\n", k, p, (u32)Lv[k].desc[p]); }
        fclose(f);
    }
    vector<int> thetas;
    if (which == "all") { for (int t = 0; t < (1 << n); t++) if (t != (1 << n) - 1) thetas.push_back(t); }
    else { stringstream ss(which); string tok; while (getline(ss, tok, ',')) thetas.push_back(atoi(tok.c_str())); }
    vector<vector<long>> betti(thetas.size()); long gOdd = 0, gOverflow = 0, gNotZ = 0, gMod2Bad = 0, gThetaBad = 0; i64 gMaxAbs = 1;

    int rankThreads = 1;
#ifdef _OPENMP
    rankThreads = omp_get_max_threads();
#endif
    if (getenv("RANK_THREADS")) rankThreads = max(1, atoi(getenv("RANK_THREADS")));   // fewer threads = less memory in this phase
    fprintf(stderr, "rank phase: %d threads\n", rankThreads);
    #pragma omp parallel for schedule(dynamic, 1) num_threads(rankThreads)
    for (size_t ti = 0; ti < thetas.size(); ti++) {
        u32 th = thetas[ti];
        double ts = now();
        vector<long> cnt(N + 1, 0);
        for (int k = 0; k <= N; k++) for (auto d : Lv[k].desc) if (!(d & th)) cnt[k]++;
        auto makeLoc = [&](int k, vector<u32> &loc) {
            loc.assign(Lv[k].desc.size(), ~0u); u32 c = 0;
            for (size_t p = 0; p < Lv[k].desc.size(); p++) if (!(Lv[k].desc[p] & th)) loc[p] = c++;
        };
        vector<long> rk(N + 2, 0), rk2(N + 2, 0); long nnzIn = 0, nnzStore = 0, maxCol = 0, adds = 0; long oddPiv = 0, notOne = 0, scaled = 0; i64 maxOdd = 1, maxAbs = 1; bool overflow = false;
        // --z12: pass 0 = exact elimination over Z[1/2] (rational ranks + odd-torsion certificate),
        //        pass 1 = ranks of d/2 over F_2 (2-local certificate). Otherwise one pass mod P.
        for (int pass = 0; pass < (z12 ? 2 : 1); pass++) {
        const bool useZ = z12 && pass == 0;
        const u64 Pm = (z12 && pass == 1) ? 2 : P;
        vector<long> &R = (z12 && pass == 1) ? rk2 : rk;
        vector<u32> locHi, locLo; makeLoc(N, locHi);
        vector<char> cleared, nextCleared;
        for (int k = N; k >= 1; k--) {
            makeLoc(k - 1, locLo);
            if (cnt[k] == 0) { cleared.assign(cnt[k - 1], 0); swap(locHi, locLo); continue; }
            if ((long)cleared.size() != cnt[k]) cleared.assign(cnt[k], 0);
            nextCleared.assign(cnt[k - 1], 0);
            vector<int32_t> pivotOf(cnt[k - 1], -1);
            vector<u64> sOff = {0}; vector<pair<u32, u32>> sEnt;   // stored pivot columns (flat)
            const Level &L = Lv[k];
            if (useZ) {
            // ---- exact elimination over Z[1/2]: integer entries; a pivot must be a unit, i.e. +-2^k.
            //      col <- u*col - c*pivot (u = pivot's low entry, a unit), then divide out powers of 2.
            //      If every reduced column ends with a unit low entry, the image is a direct summand
            //      over Z[1/2] (unit maximal minor), so the homology has no odd torsion.
            vector<u64> zOff = {0}; vector<pair<u32, int32_t>> zEnt;   // stored pivot columns (32-bit entries)
            vector<pair<u32, i64>> col, tmp;
            auto odd = [](i64 v) { v = v < 0 ? -v : v; while (v && !(v & 1)) v >>= 1; return v; };
            for (size_t p = 0; p < L.desc.size(); p++) {
                u32 lp = locHi[p];
                if (lp == ~0u || cleared[lp]) continue;
                col.clear();
                for (u64 e = L.off[p]; e < L.off[p + 1]; e++) {
                    u32 en = L.ent[e];
                    u32 q = locLo[en >> 3]; if (q == ~0u) continue;
                    col.push_back({q, (en & 2) ? -1 : 1});      // coefficient +-2 divided by 2 (a unit)
                }
                nnzIn += col.size();
                sort(col.begin(), col.end());
                while (!col.empty()) {
                    i64 pv = pivotOf[col.back().first];
                    if (pv < 0) break;
                    adds++;
                    const pair<u32, int32_t> *pc = zEnt.data() + zOff[pv]; size_t pl = zOff[pv + 1] - zOff[pv];
                    i64 u = pc[pl - 1].second, c = col.back().second;
                    // make the pivot +-1 when possible: u = +-2^a, c = 2^b * c'; scale to cancel
                    __int128 mu = u, mc = c;
                    if (u != 1 && u != -1) scaled++;   // not a unimodular step over Z
                    { // remove common power of 2 from (u, c)
                        while (!(mu & 1) && !(mc & 1)) { mu >>= 1; mc >>= 1; }
                    }
                    tmp.clear(); size_t a = 0, b = 0;
                    while (a < col.size() || b < pl) {
                        __int128 v; u32 row;
                        if (b == pl || (a < col.size() && col[a].first < pc[b].first)) { row = col[a].first; v = mu * col[a].second; a++; }
                        else if (a == col.size() || pc[b].first < col[a].first) { row = pc[b].first; v = -mc * pc[b].second; b++; }
                        else { row = col[a].first; v = mu * col[a].second - mc * pc[b].second; a++; b++; }
                        if (v) {
                            if (v > (__int128)INT64_MAX / 4 || v < -(__int128)INT64_MAX / 4) overflow = true;
                            tmp.push_back({row, (i64)v});
                        }
                    }
                    swap(col, tmp);
                    // divide out the 2-content (a unit in Z[1/2])
                    if (!col.empty()) {
                        int t = 63; for (auto &x : col) { int z = __builtin_ctzll((u64)(x.second < 0 ? -x.second : x.second)); t = min(t, z); }
                        if (t > 0) { scaled++; for (auto &x : col) x.second >>= t; }
                    }
                }
                if (!col.empty()) {
                    i64 o = odd(col.back().second);
                    if (o != 1) { oddPiv++; maxOdd = max(maxOdd, o); }
                    if (col.back().second != 1 && col.back().second != -1) notOne++;
                    for (auto &x : col) maxAbs = max(maxAbs, x.second < 0 ? -x.second : x.second);
                    pivotOf[col.back().first] = zOff.size() - 1;
                    nextCleared[col.back().first] = 1;
                    for (auto &x : col) { if (x.second > INT32_MAX || x.second < -INT32_MAX) overflow = true; zEnt.push_back({x.first, (int32_t)x.second}); }
                    zOff.push_back(zEnt.size());
                    nnzStore += col.size(); maxCol = max(maxCol, (long)col.size());
                    R[k]++;
                }
            }
            } else {
            vector<pair<u32, u32>> col, tmp;
            for (size_t p = 0; p < L.desc.size(); p++) {
                u32 lp = locHi[p];
                if (lp == ~0u || cleared[lp]) continue;
                col.clear();
                for (u64 e = L.off[p]; e < L.off[p + 1]; e++) {
                    u32 en = L.ent[e];
                    u32 q = locLo[en >> 3]; if (q == ~0u) continue;
                    col.push_back({q, (en & 2) ? (u32)(Pm - 1) : 1u});
                }
                nnzIn += col.size();
                sort(col.begin(), col.end());
                while (!col.empty()) {
                    i64 pv = pivotOf[col.back().first];
                    if (pv < 0) break;
                    adds++;
                    const pair<u32,u32> *pc = sEnt.data() + sOff[pv]; size_t pl = sOff[pv + 1] - sOff[pv];
                    u64 f = col.back().second;
                    tmp.clear(); size_t a = 0, b = 0;
                    while (a < col.size() || b < pl) {
                        if (b == pl || (a < col.size() && col[a].first < pc[b].first)) tmp.push_back(col[a++]);
                        else if (a == col.size() || pc[b].first < col[a].first) { u64 v = (Pm - (f * pc[b].second) % Pm) % Pm; if (v) tmp.push_back({pc[b].first, (u32)v}); b++; }
                        else { u64 v = (col[a].second + Pm - (f * pc[b].second) % Pm) % Pm; if (v) tmp.push_back({col[a].first, (u32)v}); a++; b++; }
                    }
                    swap(col, tmp);
                }
                if (!col.empty()) {
                    u64 inv = 1, base = col.back().second, e = Pm - 2;
                    while (e) { if (e & 1) inv = inv * base % Pm; base = base * base % Pm; e >>= 1; }
                    for (auto &x : col) x.second = (u32)((u64)x.second * inv % Pm);
                    pivotOf[col.back().first] = sOff.size() - 1;
                    nextCleared[col.back().first] = 1;
                    sEnt.insert(sEnt.end(), col.begin(), col.end()); sOff.push_back(sEnt.size());
                    nnzStore += col.size(); maxCol = max(maxCol, (long)col.size());
                    R[k]++;
                }
            }
            }
            swap(cleared, nextCleared);
            swap(locHi, locLo);
        }
        }   // passes
        long mod2bad = 0; if (z12) for (int k = 1; k <= N; k++) if (rk[k] != rk2[k]) mod2bad++;
        vector<long> b(N + 1, 0);
        for (int k = 0; k <= N; k++) b[k] = cnt[k] - rk[k] - rk[k + 1];
        betti[ti] = b;
        if (z12) {
            #pragma omp critical(z12sum)
            { gOdd += oddPiv; gOverflow += overflow; gMaxAbs = max(gMaxAbs, maxAbs); gNotZ += notOne + scaled; gMod2Bad += mod2bad; gThetaBad += (oddPiv || overflow || mod2bad) ? 1 : 0;
              if (oddPiv || overflow || mod2bad) fprintf(stderr, "theta %u NOT certified: odd pivots %ld, overflow %d, levels where rank mod 2 < rank over Q: %ld\n", th, oddPiv, (int)overflow, mod2bad); }
        }
        {   // print as soon as this theta is done (partial results survive if a job is killed)
            string line = "[";
            bool first = true;
            for (int i = 0; i < n; i++) if (th >> i & 1) { line += (first ? "" : ", ") + to_string(i + 1); first = false; }
            line += "]\t";
            for (int k = 0; k <= N; k++) if (b[k]) line += to_string(k) + ":" + to_string(b[k]) + " ";
            #pragma omp critical(output)
            { printf("%s\n", line.c_str()); fflush(stdout); }
        }
        if (getenv("STATS")) {
            #pragma omp critical
            fprintf(stderr, "theta %u: %.2fs, nnz in %ld, stored %ld (ratio %.2f), max col %ld, column additions %ld\n", th, now() - ts, nnzIn, nnzStore, (double)nnzStore / max(1L, nnzIn), maxCol, adds);
            if (z12) fprintf(stderr, "theta %u Z[1/2]: non-unit pivots %ld (largest odd part %lld), largest entry %lld%s\n", th, oddPiv, (long long)maxOdd, (long long)maxAbs, overflow ? "  OVERFLOW RISK" : "");
        }
    }
    double t2 = now();
    if (z12) fprintf(stderr, "Z[1/2] CERTIFICATE: non-unit pivots %ld, overflow risks %ld, largest entry %lld  -> %s\n", gOdd, gOverflow, (long long)gMaxAbs, (gOdd == 0 && gOverflow == 0) ? "no odd torsion in any computed theta" : "NOT certified (inspect)");
    if (z12) fprintf(stderr, "Z CERTIFICATE (2-local): levels with rank_F2(d/2) < rank_Q(d) %ld  -> %s\n", gMod2Bad, gMod2Bad == 0 ? "no Z/4, Z/8, ...: the 2-torsion has order exactly 2" : "NOT certified");
    if (z12) fprintf(stderr, "RESULT: %s  (%ld of %zu thetas not certified; greedy steps with pivot 2^k: %ld, harmless)\n", (gOdd == 0 && gOverflow == 0 && gMod2Bad == 0) ? "H_i(F_Theta; Z) = Z^b_i + (Z/2)^T_i for every computed theta" : "see the lines above", gThetaBad, thetas.size(), gNotZ);
    fprintf(stderr, "ranks for %zu thetas: %.2fs   total %.2fs   peak memory %ld MB\n", thetas.size(), t2 - t1, t2 - t0, peakMB());
    return 0;
}
