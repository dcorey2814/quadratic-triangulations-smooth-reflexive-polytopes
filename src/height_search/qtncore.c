/* qtncore.c -- exact incremental engine for quadratic-triangulation search on an ARBITRARY lattice point set
 * (generalisation of the engine's first version, which was specific to T((5,5,5),(3,3,3,3,3))).
 *
 * qt_init_points(coords, n, d) takes the n lattice points (integer coordinates in Z^d), builds the degree-two
 * fibres (pairs grouped by sum), the cubic targets (all sums of three points), and everything else. Optional walls
 * (affine functionals): a pair whose endpoints lie strictly on opposite sides of a wall may never be a winner
 * (counted as "illegal" and reported together with the missing targets). Masks by affine functionals replace the
 * cell masks. State = integer heights (128-bit), fibre winners, adjacency bitsets, cubic carrier multiplicities.
 * Moves = exact wall crossings along integer directions in height space.
 *
 * Build:  cc -O3 -march=native -std=gnu11 -fPIC -shared -o libqtn.so qtncore.c
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef __int128 i128;
typedef int64_t i64;
typedef int32_t i32;
typedef uint64_t u64;

static int N = 0, W = 0, D = 0;  /* points, 64-bit words per adjacency bitset, dimension */
static i64 NF = 0, NP = 0, NT = 0; /* fibres, unordered pairs incl. squares, cubic targets */
static u64 hsize = 0, hmask = 0;

static int g_ready = 0;
static int *tab;                 /* N*D coordinates */
static i64 *key1;                /* N: mixed-radix key of the point (sums of up to 3 points stay digit-wise exact) */
static i64 *clo, *cbase, *cmul;  /* D: coordinate minimum, base (3*range+1), radix multiplier */

/* pairs grouped by fibre */
static i32 *pa, *pb;             /* NP */
static i32 *fib_start;           /* NF+1 */
static i32 *pair_fib;            /* NP */
static i32 *pidx;                /* N*N -> pair index of {v,w} */
static i32 *fib_square;          /* N: fibre index of square 2*v */
static i32 *sq_pair;             /* N: pair index of {v,v} */
static uint8_t *illegal = NULL;  /* NP: 1 = the pair crosses a wall */
static i64 g_illegal;            /* fibres whose winner is illegal */

/* cubic targets */
static i64 *hkeys;               /* hsize, -1 empty */
static i32 *hval;                /* hsize */
static i64 *tkeys;               /* NT sorted keys */
static uint8_t *cnt;             /* NT */
static i64 g_excess, g_missing, g_carriers;
static i32 *pen = NULL;          /* NT penalties */
static i64 g_pen;                /* sum pen[t]*max(cnt[t]-1,0) */
static uint8_t *tmask = NULL;    /* NT: 1 = target counted in the masked objective */
static i64 g_mexcess, g_mmissing; /* masked excess / missing */

/* state */
static i128 *h;                  /* N */
static i32 *winner;              /* NF -> pair index */
static u64 *adj;                 /* N*W */
#define ADJ(a) (adj + (size_t)(a) * W)
static i64 g_edges;
static i32 *tgt = NULL;          /* NF: target pair per fibre (-1 none) */
static i64 g_agree;
static u64 g_hash;
static i64 *dvec;                /* N */

static void refresh_all(void);
/* ---------------------------------------------------------------- utils */
static u64 splitmix(u64 *s) {
    u64 z = (*s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}
static inline u64 zob(i64 p) { u64 z = (u64)p * 0xD6E8FEB86659FD93ull + 0x1234567887654321ull; z ^= z >> 32; z *= 0x9E3779B97F4A7C15ull; z ^= z >> 29; return z; }
static inline u64 hmix(i64 k) {
    u64 z = (u64)k * 0x9E3779B97F4A7C15ull;
    z ^= z >> 29; z *= 0xBF58476D1CE4E5B9ull; z ^= z >> 32;
    return z;
}
static inline i32 hfind(i64 k) {
    u64 i = hmix(k) & hmask;
    for (;;) {
        i64 kk = hkeys[i];
        if (kk == k) return hval[i];
        if (kk < 0) return -1;
        i = (i + 1) & hmask;
    }
}
static void hinsert(i64 k, i32 v) {
    u64 i = hmix(k) & hmask;
    while (hkeys[i] >= 0) i = (i + 1) & hmask;
    hkeys[i] = k; hval[i] = v;
}

/* ---------------------------------------------------------- initialisation from a point set */
static int cmp_i64(const void *x, const void *y) { i64 a = *(const i64 *)x, b = *(const i64 *)y; return a < b ? -1 : a > b; }
typedef struct { i64 k; i32 a, b; } pk_t;
static int cmp_pk(const void *x, const void *y) {
    const pk_t *p = x, *q = y;
    if (p->k != q->k) return p->k < q->k ? -1 : 1;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    return p->b < q->b ? -1 : p->b > q->b;
}
/* growable open-addressing set of target keys (used during init) */
static void hash_alloc(u64 bits) {
    hsize = 1ull << bits; hmask = hsize - 1;
    hkeys = malloc(sizeof(i64) * hsize); hval = malloc(sizeof(i32) * hsize);
    for (u64 i = 0; i < hsize; i++) hkeys[i] = -1;
}
int qt_dim(void) { return D; }
/* coordinates of target key k (a sum of three points): x_i = digit_i + 3*lo_i */
static void key_to_coords(i64 k, i64 *out) {
    for (int i = D - 1; i >= 0; i--) { i64 dg = k / cmul[i]; k -= dg * cmul[i]; out[i] = dg + 3 * clo[i]; }
}
/* targets: the lattice points of 3P when facets are given (rows [b, a_1..a_D], b + a.x >= 0 on P) and the box of 3P is
 * small (<= 2^28 cells); otherwise the sumset P+P+P (which equals 3P cap Z^D exactly when P is IDP in degree 3). */
static int box_targets(const i64 *fac, int nfac) {
    i128 cells = 1; for (int i = 0; i < D; i++) cells *= cbase[i];
    if (nfac <= 0 || cells > ((i128)1 << 28)) return 0;
    i64 total = (i64)cells; i64 *x = malloc(sizeof(i64) * D); i64 cnt_t = 0;
    tkeys = malloc(sizeof(i64) * 1024); i64 cap = 1024;
    for (i64 c = 0; c < total; c++) {
        i64 k = c; for (int i = 0; i < D; i++) { x[i] = k % cbase[i] + 3 * clo[i]; k /= cbase[i]; }
        int ok = 1;
        for (int f = 0; f < nfac && ok; f++) { const i64 *r = fac + (size_t)f * (D + 1); i64 sv = 3 * r[0]; for (int i = 0; i < D; i++) sv += r[i + 1] * x[i]; if (sv < 0) ok = 0; }
        if (!ok) continue;
        if (cnt_t == cap) { cap *= 2; tkeys = realloc(tkeys, sizeof(i64) * cap); }
        tkeys[cnt_t++] = c;      /* c is exactly the mixed-radix key of x (digits x_i - 3*lo_i, place cmul) */
    }
    free(x);
    NT = cnt_t; qsort(tkeys, NT, sizeof(i64), cmp_i64);
    u64 bits = 20; while ((1ull << bits) < (u64)(2 * NT + 16)) bits++;
    hash_alloc(bits);
    for (i32 i = 0; i < NT; i++) hinsert(tkeys[i], i);
    return 1;
}
int qt_init_points2(const i32 *coords, int n, int d, const i64 *facets, int nfac);
int qt_init_points(const i32 *coords, int n, int d) { return qt_init_points2(coords, n, d, NULL, 0); }
int qt_init_points2(const i32 *coords, int n, int d, const i64 *facets, int nfac) {
    if (g_ready) return 0;
    N = n; D = d; W = (N + 63) / 64;
    tab = malloc(sizeof(int) * (size_t)N * D); memcpy(tab, coords, sizeof(int) * (size_t)N * D);
    clo = malloc(sizeof(i64) * D); cbase = malloc(sizeof(i64) * D); cmul = malloc(sizeof(i64) * D);
    for (int i = 0; i < D; i++) {
        i64 lo = tab[i], hi = tab[i];
        for (int v = 0; v < N; v++) { if (tab[(size_t)v * D + i] < lo) lo = tab[(size_t)v * D + i]; if (tab[(size_t)v * D + i] > hi) hi = tab[(size_t)v * D + i]; }
        clo[i] = lo; cbase[i] = 3 * (hi - lo) + 1;
    }
    { i128 m = 1; for (int i = 0; i < D; i++) { cmul[i] = (i64)m; m *= cbase[i]; if (m > ((i128)1 << 62)) { fprintf(stderr, "coordinate ranges too large for 64-bit keys\n"); return -1; } } }
    key1 = malloc(sizeof(i64) * N);
    for (int v = 0; v < N; v++) { i64 k = 0; for (int i = 0; i < D; i++) k += (tab[(size_t)v * D + i] - clo[i]) * cmul[i]; key1[v] = k; }
    /* distinct points required */
    { i64 *ks = malloc(sizeof(i64) * N); memcpy(ks, key1, sizeof(i64) * N); qsort(ks, N, sizeof(i64), cmp_i64);
      for (int v = 1; v < N; v++) if (ks[v] == ks[v - 1]) { fprintf(stderr, "duplicate point\n"); free(ks); return -2; } free(ks); }
    /* pairs */
    NP = (i64)N * (N + 1) / 2;
    pk_t *pk = malloc(sizeof(pk_t) * NP);
    i64 np = 0;
    for (int i = 0; i < N; i++) for (int j = i; j < N; j++) { pk[np].k = key1[i] + key1[j]; pk[np].a = i; pk[np].b = j; np++; }
    qsort(pk, NP, sizeof(pk_t), cmp_pk);
    pa = malloc(sizeof(i32) * NP); pb = malloc(sizeof(i32) * NP); pair_fib = malloc(sizeof(i32) * NP);
    fib_start = malloc(sizeof(i32) * (NP + 2));
    pidx = malloc(sizeof(i32) * (size_t)N * N);
    fib_square = malloc(sizeof(i32) * N); sq_pair = malloc(sizeof(i32) * N);
    i64 nf = 0;
    for (i64 p = 0; p < NP; p++) {
        if (p == 0 || pk[p].k != pk[p - 1].k) fib_start[nf++] = (i32)p;
        pa[p] = pk[p].a; pb[p] = pk[p].b; pair_fib[p] = (i32)(nf - 1);
        pidx[(size_t)pk[p].a * N + pk[p].b] = (i32)p; pidx[(size_t)pk[p].b * N + pk[p].a] = (i32)p;
        if (pk[p].a == pk[p].b) { fib_square[pk[p].a] = (i32)(nf - 1); sq_pair[pk[p].a] = (i32)p; }
    }
    fib_start[nf] = (i32)NP; NF = nf;
    fib_start = realloc(fib_start, sizeof(i32) * (NF + 2));
    /* cubic targets */
    if (box_targets(facets, nfac)) { free(pk); }
    else {
    /* all sums (fibre key + point key), deduplicated in a hash set */
    { i64 *fk = malloc(sizeof(i64) * NF); for (i64 f = 0; f < NF; f++) fk[f] = pk[fib_start[f]].k;
      free(pk);
      u64 bits = 20; while ((1ull << bits) < (u64)(4 * N)) bits++;
      hash_alloc(bits); i64 cnt_t = 0;
      for (i64 f = 0; f < NF; f++) for (int v = 0; v < N; v++) {
          i64 k = fk[f] + key1[v];
          u64 i = hmix(k) & hmask;
          for (;;) { if (hkeys[i] == k) break; if (hkeys[i] < 0) { hkeys[i] = k; hval[i] = 0; cnt_t++; break; } i = (i + 1) & hmask; }
          if ((u64)cnt_t * 2 > hsize) {   /* grow */
              i64 *ok = hkeys; u64 os = hsize; free(hval);
              hash_alloc(bits + 1); bits++;
              for (u64 j = 0; j < os; j++) if (ok[j] >= 0) { u64 ii = hmix(ok[j]) & hmask; while (hkeys[ii] >= 0) ii = (ii + 1) & hmask; hkeys[ii] = ok[j]; hval[ii] = 0; }
              free(ok);
          }
      }
      free(fk);
      NT = cnt_t; tkeys = malloc(sizeof(i64) * NT); i64 m = 0;
      for (u64 j = 0; j < hsize; j++) if (hkeys[j] >= 0) tkeys[m++] = hkeys[j];
      qsort(tkeys, NT, sizeof(i64), cmp_i64);
      for (u64 j = 0; j < hsize; j++) hkeys[j] = -1;
      for (i32 i = 0; i < NT; i++) hinsert(tkeys[i], i);
    }
    }
    cnt = calloc(NT, 1); pen = calloc(NT, sizeof(i32)); tmask = calloc(NT, 1);
    tgt = malloc(sizeof(i32) * NF); for (i32 f = 0; f < NF; f++) tgt[f] = -1; g_agree = 0;
    winner = calloc(NF, sizeof(i32));
    h = calloc(N, sizeof(i128)); adj = calloc((size_t)N * W, sizeof(u64)); dvec = calloc(N, sizeof(i64));
    illegal = calloc(NP, 1); g_illegal = 0;
    g_ready = 1;
    return 0;
}
/* walls: nw affine functionals rows [c0, a_1..a_D]; a pair is illegal when its endpoints are strictly on opposite sides */
i64 qt_set_walls(const i64 *rows, int nw) {
    i64 n = 0;
    memset(illegal, 0, NP);
    i64 *val = malloc(sizeof(i64) * N);
    for (int wi = 0; wi < nw; wi++) {
        const i64 *r = rows + (size_t)wi * (D + 1);
        for (int v = 0; v < N; v++) { i64 s = r[0]; for (int i = 0; i < D; i++) s += r[i + 1] * tab[(size_t)v * D + i]; val[v] = s; }
        for (i64 p = 0; p < NP; p++) if (!illegal[p] && ((val[pa[p]] > 0 && val[pb[p]] < 0) || (val[pa[p]] < 0 && val[pb[p]] > 0))) { illegal[p] = 1; n++; }
    }
    free(val);
    g_illegal = 0; if (winner) for (i32 f = 0; f < NF; f++) g_illegal += illegal[winner[f]];
    return n;
}
i64 qt_illegal(void) { return g_illegal; }
int qt_pair_illegal(i64 p) { return illegal[p]; }

/* ------------------------------------------------------------ accessors */
int qt_points(void) { return N; }
int qt_fibres(void) { return NF; }
i64 qt_pairs(void) { return NP; }
i64 qt_targets(void) { return NT; }
void qt_coords(int i, int *out) { memcpy(out, tab + (size_t)i * D, D * sizeof(int)); }
i64 qt_key(int i) { return key1[i]; }
i64 qt_excess(void) { return g_excess; }
i64 qt_penalty_energy(void) { return g_pen; }
i64 qt_mexcess(void) { return g_mexcess; }
i64 qt_mmissing(void) { return g_mmissing; }
/* masked objective by an affine functional: count only the targets t (sums of three points) with
 * lo <= 3*c0 + sum_i c_i x_i(t) <= hi  (the value of the functional summed over the three points). */
static void mask_recount(void) {
    g_mexcess = 0; g_mmissing = 0;
    for (i32 t = 0; t < NT; t++) if (tmask[t]) { if (cnt[t] == 0) g_mmissing++; else g_mexcess += cnt[t] - 1; }
}
static i64 mask_apply(const i64 *c, i64 lo, i64 hi, int add) {
    i64 n = 0; i64 *x = malloc(sizeof(i64) * D);
    for (i32 t = 0; t < NT; t++) {
        key_to_coords(tkeys[t], x); i64 s = 3 * c[0]; for (int i = 0; i < D; i++) s += c[i + 1] * x[i];
        int in = (s >= lo && s <= hi);
        if (add) { if (in) tmask[t] = 1; } else tmask[t] = (uint8_t)in;
        n += tmask[t];
    }
    free(x); mask_recount(); return n;
}
i64 qt_set_fmask(const i64 *c, i64 lo, i64 hi) { return mask_apply(c, lo, hi, 0); }
i64 qt_add_fmask(const i64 *c, i64 lo, i64 hi) { return mask_apply(c, lo, hi, 1); }
i64 qt_clear_mask(void) { memset(tmask, 0, NT); mask_recount(); return 0; }
/* value of an affine functional on point v */
i64 qt_fval(const i64 *c, int v) { i64 s = c[0]; for (int i = 0; i < D; i++) s += c[i + 1] * tab[(size_t)v * D + i]; return s; }
void qt_set_penalty(i32 t, i32 value) { i32 old = pen[t]; pen[t] = value; if (cnt[t] > 1) g_pen += (i64)(value - old) * (cnt[t] - 1); }
i32 qt_get_penalty(i32 t) { return pen[t]; }
i32 qt_count(i32 t) { return cnt[t]; }
i32 qt_target_index(i64 k) { return hfind(k); }
i64 qt_defect_targets(i32 *out, i64 cap) { i64 n = 0; for (i32 t = 0; t < NT; t++) if (cnt[t] > 1) { if (n < cap) out[n] = t; n++; } return n; }
i64 qt_defect_targets_masked(i32 *out, i64 cap) { i64 n = 0; for (i32 t = 0; t < NT; t++) if (cnt[t] > 1 && tmask[t]) { if (n < cap) out[n] = t; n++; } return n; }
i64 qt_missing(void) { return g_missing + g_illegal; }   /* missing targets + illegal (wall-crossing) winners */
i64 qt_edges(void) { return g_edges; }
i64 qt_agree(void) { return g_agree; }
/* set the target pair per fibre (NF entries, -1 = none) and recount the agreement */
i64 qt_set_target(const i32 *pairs) {
    g_agree = 0;
    for (i32 f = 0; f < NF; f++) { tgt[f] = pairs ? pairs[f] : -1; g_agree += (winner[f] == tgt[f]); }
    return g_agree;
}
u64 qt_hash(void) { return g_hash; }
int qt_pair_a(i64 p) { return pa[p]; }
int qt_pair_b(i64 p) { return pb[p]; }
i64 qt_pair_index(int a, int b) { return pidx[(size_t)a * N + b]; }
i32 qt_pair_fibre(i64 p) { return pair_fib[p]; }
i32 qt_fibre_start(i32 f) { return fib_start[f]; }
i32 qt_fibre_end(i32 f) { return fib_start[f + 1]; }
i32 qt_winner(i32 f) { return winner[f]; }
int qt_adjacent(int a, int b) { return (ADJ(a)[b >> 6] >> (b & 63)) & 1; }
int qt_degree(int a) { int d = 0; for (int w = 0; w < W; w++) d += __builtin_popcountll(ADJ(a)[w]); return d; }

void qt_get_heights(uint8_t *out /* N*16 little endian */) { memcpy(out, h, sizeof(i128) * N); }
void qt_set_heights(const uint8_t *in) { memcpy(h, in, sizeof(i128) * N); }
int qt_height_bits(void) {
    int best = 0;
    for (int i = 0; i < N; i++) { i128 x = h[i] < 0 ? -h[i] : h[i]; int b = 0; while (x) { x >>= 1; b++; } if (b > best) best = b; }
    return best;
}
/* copy winners for external use */
void qt_get_winners(i32 *out) { memcpy(out, winner, sizeof(i32) * NF); }
void qt_get_counts(uint8_t *out) { memcpy(out, cnt, (size_t)NT); }   /* standard monomials per cubic fibre (statistics, 2026-11-22) */
void qt_pairs_ab(const i32 *pairs, i64 n, i32 *a, i32 *b) { for (i64 i = 0; i < n; i++) { a[i] = pa[pairs[i]]; b[i] = pb[pairs[i]]; } }
int qt_count_of_key(i64 k) { i32 t = hfind(k); return t < 0 ? -1 : cnt[t]; }
i64 qt_target_key(i32 t) { return tkeys[t]; }

/* --------------------------------------------------- state construction */
static inline i128 pairsum(i64 p) { return h[pa[p]] + h[pb[p]]; }

/* compute winners from heights into `out`; return 0 ok, 1 tie, 2 square lost */
static int compute_winners(i32 *out) {
    int status = 0;
    for (i32 f = 0; f < NF; f++) {
        i32 s = fib_start[f], e = fib_start[f + 1];
        i64 best = s; i128 bv = pairsum(s); int tie = 0;
        for (i32 p = s + 1; p < e; p++) {
            i128 v = pairsum(p);
            if (v < bv) { bv = v; best = p; tie = 0; }
            else if (v == bv) tie = 1;
        }
        out[f] = (i32)best;
        if (tie) status |= 1;
    }
    for (int v = 0; v < N; v++) if (out[fib_square[v]] != sq_pair[v]) status |= 2;
    return status;
}

static inline void cnt_inc(i64 k) {
    i32 t = hfind(k);
    if (t < 0) { fprintf(stderr, "qtn: unknown cubic key %lld\n", (long long)k); abort(); }
    uint8_t c = cnt[t]++;
    if (c == 0) { g_missing--; g_mmissing -= tmask[t]; } else { g_excess++; g_pen += pen[t]; g_mexcess += tmask[t]; }
    g_carriers++;
}
static inline void cnt_dec(i64 k) {
    i32 t = hfind(k);
    if (t < 0 || cnt[t] == 0) { fprintf(stderr, "qtn: cubic underflow %lld\n", (long long)k); abort(); }
    uint8_t c = --cnt[t];
    if (c == 0) { g_missing++; g_mmissing += tmask[t]; } else { g_excess--; g_pen -= pen[t]; g_mexcess -= tmask[t]; }
    g_carriers--;
}

static inline void adj_set(int a, int b) { ADJ(a)[b >> 6] |= 1ull << (b & 63); ADJ(b)[a >> 6] |= 1ull << (a & 63); }
static inline void adj_clr(int a, int b) { ADJ(a)[b >> 6] &= ~(1ull << (b & 63)); ADJ(b)[a >> 6] &= ~(1ull << (a & 63)); }

/* remove edge (a,b): its triangles and repeated carriers */
static inline void edge_remove(int a, int b) {
    i64 kab = key1[a] + key1[b];
    const u64 *A = ADJ(a), *B = ADJ(b);
    for (int w = 0; w < W; w++) {
        u64 m = A[w] & B[w];
        while (m) { int x = (w << 6) + __builtin_ctzll(m); m &= m - 1; cnt_dec(kab + key1[x]); }
    }
    cnt_dec(kab + key1[a]); cnt_dec(kab + key1[b]);
    adj_clr(a, b); g_edges--;
}
static inline void edge_add(int a, int b) {
    i64 kab = key1[a] + key1[b];
    const u64 *A = ADJ(a), *B = ADJ(b);
    for (int w = 0; w < W; w++) {
        u64 m = A[w] & B[w];
        while (m) { int x = (w << 6) + __builtin_ctzll(m); m &= m - 1; cnt_inc(kab + key1[x]); }
    }
    cnt_inc(kab + key1[a]); cnt_inc(kab + key1[b]);
    adj_set(a, b); g_edges++;
}
/* flip fibre f from its current winner to pair q (exact incremental) */
static inline void flip(i32 f, i32 q) {
    i32 p = winner[f];
    if (pa[p] != pb[p]) edge_remove(pa[p], pb[p]);
    if (pa[q] != pb[q]) edge_add(pa[q], pb[q]);
    winner[f] = q;
    g_hash ^= zob(p) ^ zob(q);
    g_agree += (q == tgt[f]) - (p == tgt[f]);
    g_illegal += illegal[q] - illegal[p];
}

/* build everything from heights: returns status bits (0 ok) */
int qt_load(void) {
    int st = compute_winners(winner);
    if (st) return st;
    refresh_all();
    memset(adj, 0, sizeof(u64) * (size_t)N * W); memset(cnt, 0, NT);
    g_missing = NT; g_excess = 0; g_carriers = 0; g_edges = 0; g_hash = 0; g_pen = 0; g_mexcess = 0;
    g_mmissing = 0; for (i32 t = 0; t < NT; t++) g_mmissing += tmask[t];
    for (int v = 0; v < N; v++) cnt_inc(3 * key1[v]);
    g_agree = 0; g_illegal = 0;
    for (i32 f = 0; f < NF; f++) {
        i32 p = winner[f]; g_hash ^= zob(p); g_agree += (p == tgt[f]); g_illegal += illegal[p];
        if (pa[p] != pb[p]) { adj_set(pa[p], pb[p]); g_edges++; }
    }
    /* triangles: for each edge a<b, common neighbours x > b; repeated carriers */
    for (int a = 0; a < N; a++) for (int w = 0; w < W; w++) {
        u64 m = ADJ(a)[w];
        while (m) {
            int b = (w << 6) + __builtin_ctzll(m); m &= m - 1;
            if (b <= a) continue;
            i64 kab = key1[a] + key1[b];
            cnt_inc(kab + key1[a]); cnt_inc(kab + key1[b]);
            for (int w2 = b >> 6; w2 < W; w2++) {
                u64 c = ADJ(a)[w2] & ADJ(b)[w2];
                if (w2 == (b >> 6)) c &= ~((2ull << (b & 63)) - 1);
                while (c) { int x = (w2 << 6) + __builtin_ctzll(c); c &= c - 1; cnt_inc(kab + key1[x]); }
            }
        }
    }
    return 0;
}

/* full consistency check of incremental state vs recomputation: 0 ok */
int qt_check(void) {
    i32 *w2 = malloc(sizeof(i32) * NF);
    int st = compute_winners(w2);
    int bad = st ? 100 : 0;
    if (!bad) for (i32 f = 0; f < NF; f++) if (w2[f] != winner[f]) { bad = 1; break; }
    free(w2);
    if (bad) return bad;
    i64 ex = g_excess, mi = g_missing, ed = g_edges, ca = g_carriers; u64 hh = g_hash;
    uint8_t *save = malloc(NT); memcpy(save, cnt, NT);
    qt_load();
    int diff = (ex != g_excess) || (mi != g_missing) || (ed != g_edges) || (ca != g_carriers) || (hh != g_hash) || memcmp(save, cnt, NT) != 0;
    free(save);
    return diff ? 2 : 0;
}

/* ------------------------------------------------------------ ray scans */
/* per-fibre cache: the T smallest pair sums (pair ids, ascending). top[f][0] == winner[f]. */
#define T 6
static i32 *top = NULL;          /* NF*T */
static inline void refresh_fibre(i32 f) {
    i32 s = fib_start[f], e = fib_start[f + 1];
    i32 *tp = top + (size_t)f * T; i128 tv[T]; int n = 0;
    for (i32 p = s; p < e; p++) {
        i128 v = pairsum(p);
        if (n == T && v >= tv[T - 1]) continue;
        int j = (n < T) ? n : T - 1;
        while (j > 0 && (tv[j - 1] > v || (tv[j - 1] == v && tp[j - 1] > p))) { tv[j] = tv[j - 1]; tp[j] = tp[j - 1]; j--; }
        tv[j] = v; tp[j] = p; if (n < T) n++;
    }
    for (int j = n; j < T; j++) tp[j] = -1;
}
static void refresh_all(void) { if (!top) top = malloc(sizeof(i32) * (size_t)NF * T); for (i32 f = 0; f < NF; f++) refresh_fibre(f); }
static void refresh_vertex(int v) {
    const i32 *row = pidx + (size_t)v * N;
    for (int w = 0; w < N; w++) refresh_fibre(pair_fib[row[w]]);
}
int qt_check_cache(void) {   /* 0 ok */
    if (!top) return 3;
    for (i32 f = 0; f < NF; f++) {
        i32 save[T]; memcpy(save, top + (size_t)f * T, sizeof(save));
        refresh_fibre(f);
        if (memcmp(save, top + (size_t)f * T, sizeof(save))) return 1;
        if (top[(size_t)f * T] != winner[f]) return 2;
    }
    return 0;
}

/* events: time num/den (den>0); key = num*12/den when every den | 12 (sparse +-1 directions) */
typedef struct { i128 num; i64 den; i32 fib; i32 newp; i32 tie; } ev_t;
static ev_t *evs = NULL; static i64 ev_cap = 0, ev_n = 0;
static i32 *mark = NULL; static i32 mark_gen = 0;
static i32 *touched = NULL;
static i32 *mov_cnt = NULL; static i32 *mov_pair = NULL; /* NF, NF*8 */
static int g_generic = 0; static int g_force_generic = 0;
void qt_force_generic(int x) { g_force_generic = x; }

static inline int tcmp(const ev_t *x, const ev_t *y) {
    if (x->den == y->den) return x->num < y->num ? -1 : x->num > y->num;
    i128 l = x->num * y->den, r = y->num * x->den;
    return l < r ? -1 : l > r;
}
static void ev_push(i128 num, i64 den, i32 f, i32 q, int tie) {
    if (ev_n == ev_cap) { ev_cap = ev_cap ? ev_cap * 2 : 65536; evs = realloc(evs, sizeof(ev_t) * ev_cap); }
    evs[ev_n].num = num; evs[ev_n].den = den; evs[ev_n].fib = f; evs[ev_n].newp = q; evs[ev_n].tie = tie; ev_n++;
}

/* lower envelope walk on a small set of lines (slope, intercept, pair, tie) for t>0; emits events */
static void envelope(i32 f, int nl, const i64 *sl, const i128 *ic, const i32 *pp, const int *tie) {
    i32 wp = winner[f];
    i64 ws = dvec[pa[wp]] + dvec[pb[wp]];
    i128 wb = pairsum(wp);
    i128 tnum = 0; i64 tden = 1;
    for (;;) {
        int bestj = -1; i128 bn = 0; i64 bd = 1;
        for (int j = 0; j < nl; j++) {
            if (sl[j] >= ws) continue;
            i128 num = ic[j] - wb; i64 den = ws - sl[j];
            if (num * tden <= tnum * den) continue;
            if (bestj < 0) { bestj = j; bn = num; bd = den; }
            else { i128 l = num * bd, r = bn * den; if (l < r || (l == r && sl[j] < sl[bestj])) { bestj = j; bn = num; bd = den; } }
        }
        if (bestj < 0) return;
        ev_push(bn, bd, f, pp[bestj], tie[bestj]);
        if (tie[bestj]) return;
        tnum = bn; tden = bd; wb = ic[bestj]; ws = sl[bestj];
    }
}
/* dedupe lines by slope keeping minimal intercept; then envelope */
static void lines_dedupe_envelope(i32 f, int n, const i64 *sl0, const i128 *ic0, const i32 *pp0) {
    enum { MAXL = 512 };
    i64 sl[MAXL]; i128 ic[MAXL]; i32 pp[MAXL]; int tie[MAXL]; int nl = 0;
    for (int i = 0; i < n; i++) {
        int j; for (j = 0; j < nl; j++) if (sl[j] == sl0[i]) break;
        if (j == nl) { sl[j] = sl0[i]; ic[j] = ic0[i]; pp[j] = pp0[i]; tie[j] = 0; nl++; }
        else if (ic0[i] < ic[j]) { ic[j] = ic0[i]; pp[j] = pp0[i]; tie[j] = 0; }
        else if (ic0[i] == ic[j]) { tie[j] = 1; if (pp0[i] < pp[j]) pp[j] = pp0[i]; }
    }
    if (nl >= 2) envelope(f, nl, sl, ic, pp, tie);
}
/* generic: all pairs of the fibre */
static void fibre_events_generic(i32 f) {
    i32 s = fib_start[f], e = fib_start[f + 1]; int n = e - s;
    if (n > 512) { fprintf(stderr, "fibre too large\n"); abort(); }
    i64 sl[512]; i128 ic[512]; i32 pp[512];
    for (int i = 0; i < n; i++) { i32 p = s + i; sl[i] = dvec[pa[p]] + dvec[pb[p]]; ic[i] = pairsum(p); pp[i] = p; }
    lines_dedupe_envelope(f, n, sl, ic, pp);
}
/* fast: moving pairs (<= 4) + best static from cache */
static void fibre_events_fast(i32 f) {
    int m = mov_cnt[f]; const i32 *mp = mov_pair + (size_t)f * 8;
    i64 sl[8]; i128 ic[8]; i32 pp[8]; int n = 0;
    for (int i = 0; i < m; i++) { i32 p = mp[i]; sl[n] = dvec[pa[p]] + dvec[pb[p]]; ic[n] = pairsum(p); pp[n] = p; n++; }
    /* best static: first cached entry not moving; tie if the next non-moving has equal sum */
    const i32 *tp = top + (size_t)f * T;
    int found = 0;
    for (int j = 0; j < T; j++) {
        i32 p = tp[j]; if (p < 0) break;
        int moving = 0; for (int i = 0; i < m; i++) if (mp[i] == p) { moving = 1; break; }
        if (moving) continue;
        /* static candidate */
        sl[n] = 0; ic[n] = pairsum(p); pp[n] = p; n++; found = 1;
        /* look for tie among following non-moving entries */
        for (int j2 = j + 1; j2 < T; j2++) {
            i32 p2 = tp[j2]; if (p2 < 0) break;
            int mv = 0; for (int i = 0; i < m; i++) if (mp[i] == p2) { mv = 1; break; }
            if (mv) continue;
            if (pairsum(p2) == ic[n - 1]) { sl[n] = 0; ic[n] = ic[n - 1]; pp[n] = p2; n++; }
            break;
        }
        break;
    }
    if (!found) { fibre_events_generic(f); return; }   /* cache too shallow: fall back */
    lines_dedupe_envelope(f, n, sl, ic, pp);
}

static i64 build_events(const i32 *verts, const i64 *coefs, int k) {
    ev_n = 0;
    if (!mark) { mark = calloc(NF, sizeof(i32)); touched = malloc(sizeof(i32) * NF); mov_cnt = calloc(NF, sizeof(i32)); mov_pair = malloc(sizeof(i32) * (size_t)NF * 8); }
    if (!top) refresh_all();
    mark_gen++;
    int generic = 0;
    for (int i = 0; i < k; i++) { dvec[verts[i]] = coefs[i]; if (coefs[i] != 1 && coefs[i] != -1) generic = 1; }
    if (k > 4 || g_force_generic) generic = 1;
    g_generic = generic;
    i32 nt = 0;
    for (int i = 0; i < k; i++) {
        int v = verts[i];
        const i32 *row = pidx + (size_t)v * N;
        for (int w = 0; w < N; w++) {
            i32 p = row[w]; i32 f = pair_fib[p];
            if (mark[f] != mark_gen) { mark[f] = mark_gen; touched[nt++] = f; mov_cnt[f] = 0; }
            if (!generic) {
                int c = mov_cnt[f]; i32 *mp = mov_pair + (size_t)f * 8; int dup = 0;
                for (int j = 0; j < c; j++) if (mp[j] == p) { dup = 1; break; }
                if (!dup) { mp[c] = p; mov_cnt[f] = c + 1; }
            }
        }
    }
    if (generic) for (i32 i = 0; i < nt; i++) fibre_events_generic(touched[i]);
    else for (i32 i = 0; i < nt; i++) fibre_events_fast(touched[i]);
    for (int i = 0; i < k; i++) dvec[verts[i]] = 0;
    return ev_n;
}

/* ---- ordering: binary min-heap of event indices by time ---- */
static i32 *heap = NULL; static i64 heap_n = 0, heap_cap = 0;
static inline int ev_less(i32 a, i32 b) { int c = tcmp(&evs[a], &evs[b]); if (c) return c < 0; return evs[a].fib < evs[b].fib; }
static void heap_build(void) {
    if (heap_cap < ev_n) { heap_cap = ev_n + 1024; heap = realloc(heap, sizeof(i32) * heap_cap); }
    heap_n = ev_n; for (i64 i = 0; i < ev_n; i++) heap[i] = (i32)i;
    for (i64 i = heap_n / 2 - 1; i >= 0; i--) { /* sift down */
        i64 j = i; for (;;) { i64 l = 2 * j + 1, r = l + 1, m = j;
            if (l < heap_n && ev_less(heap[l], heap[m])) m = l;
            if (r < heap_n && ev_less(heap[r], heap[m])) m = r;
            if (m == j) break;
            { i32 t = heap[j]; heap[j] = heap[m]; heap[m] = t; j = m; } }
    }
}
static inline i32 heap_pop(void) {
    i32 top0 = heap[0]; heap[0] = heap[--heap_n];
    i64 j = 0; for (;;) { i64 l = 2 * j + 1, r = l + 1, m = j;
        if (l < heap_n && ev_less(heap[l], heap[m])) m = l;
        if (r < heap_n && ev_less(heap[r], heap[m])) m = r;
        if (m == j) break;
        { i32 t = heap[j]; heap[j] = heap[m]; heap[m] = t; j = m; } }
    return top0;
}
/* pop next batch (equal times) into batch[]; returns size (0 if none) */
static i32 batch_buf[8192];
static int next_batch(void) {
    if (heap_n == 0) return 0;
    int n = 0; batch_buf[n++] = heap_pop();
    while (heap_n && tcmp(&evs[heap[0]], &evs[batch_buf[0]]) == 0 && n < 8192) batch_buf[n++] = heap_pop();
    return n;
}
static int batch_ok(int n) {
    for (int t = 0; t < n; t++) {
        const ev_t *e = &evs[batch_buf[t]];
        if (e->tie) return 0;
        i32 f = e->fib; i32 q = e->newp;
        if (pa[winner[f]] == pb[winner[f]]) return 0;  /* square would lose */
        if (pa[q] == pb[q]) return 0;
    }
    return 1;
}

static i32 *undo_f = NULL, *undo_p = NULL; static i64 undo_n = 0, undo_cap = 0;
static void undo_push(i32 f, i32 p) {
    if (undo_n == undo_cap) { undo_cap = undo_cap ? undo_cap * 2 : 65536; undo_f = realloc(undo_f, sizeof(i32) * undo_cap); undo_p = realloc(undo_p, sizeof(i32) * undo_cap); }
    undo_f[undo_n] = f; undo_p[undo_n] = p; undo_n++;
}

/* Scan a direction: visit up to max_walls chambers, record excess/missing/hash, undo everything.
 * stop: 0 events exhausted, 1 tie/square stop, 2 wall limit. */
i64 qt_scan(const i32 *verts, const i64 *coefs, int k, int max_walls, i64 *ex, i64 *mi, u64 *hs, int *stop, i64 *pe, i64 *mex, i64 *mmi, i64 *ag) {
    build_events(verts, coefs, k); heap_build();
    undo_n = 0; i64 nch = 0; *stop = 0;
    while (nch < max_walls) {
        int n = next_batch(); if (!n) break;
        if (!batch_ok(n)) { *stop = 1; break; }
        for (int t = 0; t < n; t++) { i32 f = evs[batch_buf[t]].fib; undo_push(f, winner[f]); flip(f, evs[batch_buf[t]].newp); }
        ex[nch] = g_excess; mi[nch] = g_missing + g_illegal; hs[nch] = g_hash; if (pe) pe[nch] = g_pen; if (mex) { mex[nch] = g_mexcess; mmi[nch] = g_mmissing; } if (ag) ag[nch] = g_agree; nch++;
    }
    if (nch == max_walls && heap_n) *stop = 2;
    for (i64 t = undo_n - 1; t >= 0; t--) flip(undo_f[t], undo_p[t]);
    undo_n = 0;
    return nch;
}

/* Commit the first `rank` batches and land at an integer time strictly inside the chamber.
 * Heights may be doubled up to max_doublings times.  0 ok; <0 error (state unchanged). */
int qt_commit(const i32 *verts, const i64 *coefs, int k, int rank, int max_doublings) {
    if (rank < 1) return -1;
    build_events(verts, coefs, k); heap_build();
    /* collect batches into a flat list */
    static i32 *flat = NULL; static i64 flat_cap = 0; i64 nflat = 0;
    if (flat_cap < ev_n + 1) { flat_cap = ev_n + 1024; flat = realloc(flat, sizeof(i32) * flat_cap); }
    ev_t lo = {0, 1, 0, 0, 0}; int have_lo = 0;
    for (int b = 0; b < rank; b++) {
        int n = next_batch(); if (!n) return -3;
        if (!batch_ok(n)) return -2;
        for (int t = 0; t < n; t++) flat[nflat++] = batch_buf[t];
        lo = evs[batch_buf[0]]; have_lo = 1;
    }
    (void)have_lo;
    int have_hi = heap_n > 0; ev_t hi = have_hi ? evs[heap[0]] : lo;
    i128 scale = 1, tau = 0; int ok = 0;
    for (int d = 0; d <= max_doublings; d++) {
        i128 ln = lo.num * scale; i64 ld = lo.den;
        i128 fl = ln >= 0 ? ln / ld : -((-ln + ld - 1) / ld);   /* floor(lo) */
        i128 cand = fl + 1;
        if (!have_hi) { tau = cand + (fl > 0 ? fl : 0); ok = 1; break; }
        i128 hn = hi.num * scale; i64 hd = hi.den;
        i128 mn = ln * hd + hn * ld; i128 md = (i128)2 * ld * hd;
        i128 mid = mn >= 0 ? mn / md : -((-mn + md - 1) / md);
        i128 t = mid;
        if (t * ld <= ln) t = cand;
        if (t * hd < hn) { tau = t; ok = 1; break; }
        if (cand * hd < hn) { tau = cand; ok = 1; break; }
        scale *= 2;
    }
    if (!ok) return -4;
    for (i64 i = 0; i < nflat; i++) flip(evs[flat[i]].fib, evs[flat[i]].newp);
    if (scale != 1) for (int v = 0; v < N; v++) h[v] *= scale;
    for (int q = 0; q < k; q++) h[verts[q]] += tau * coefs[q];
    for (int q = 0; q < k; q++) refresh_vertex(verts[q]);
    return 0;
}

/* scale all heights by 2^bits (order preserving) */
void qt_scale_up(int bits) { for (int v = 0; v < N; v++) h[v] <<= bits; }

/* --------------------------------------------- centring / compaction */
/* allowed open interval (L,U) for h[v] with everything else fixed */
static void interval_for(int v, i128 *L, i128 *U) {
    i128 lo = -((i128)1 << 120), up = ((i128)1 << 120);
    const i32 *row = pidx + (size_t)v * N;
    for (int w = 0; w < N; w++) {
        i32 p = row[w]; i32 f = pair_fib[p]; i32 wn = winner[f];
        i32 s = fib_start[f], e = fib_start[f + 1];
        if (w == v) {
            /* 2 h_v < b_q for all q != p  =>  h_v < ceil(b_q/2) i.e. h_v <= floor((b_q-1)/2) */
            for (i32 q = s; q < e; q++) if (q != p) {
                i128 bq = pairsum(q);
                /* h_v < bq/2 : upper exclusive bound U: h_v < U with U = ceil(bq/2) */
                i128 c = bq >= 0 ? (bq + 1) / 2 : -((-bq) / 2);
                if (c < up) up = c;
            }
        } else if (wn == p) {
            i128 hw = h[w];
            for (i32 q = s; q < e; q++) if (q != p) { i128 c = pairsum(q) - hw; if (c < up) up = c; }
        } else {
            /* h_v + h_w > b_win  => h_v > b_win - h_w */
            i128 c = pairsum(wn) - h[w]; if (c > lo) lo = c;
        }
    }
    *L = lo; *U = up;
}

/* one centring sweep in random order; returns min gap width encountered (U-L) as double log2.
 * mode 0: midpoint.  mode 1: uniform random point of the open interval.  mode 2: random point in the
 * middle half of the interval. */
double qt_centre_mode(u64 seed, int mode) {
    int *order = malloc(sizeof(int) * N); for (int i = 0; i < N; i++) order[i] = i;
    u64 s = seed ? seed : 1;
    for (int i = N - 1; i > 0; i--) { int j = (int)(splitmix(&s) % (u64)(i + 1)); int t = order[i]; order[i] = order[j]; order[j] = t; }
    i128 minw = ((i128)1 << 120);
    for (int idx = 0; idx < N; idx++) {
        int v = order[idx]; i128 L, U; interval_for(v, &L, &U);
        i128 wdt = U - L; if (wdt < minw) minw = wdt;
        i128 mid;
        i128 width = U - L;   /* >= 2 */
        if (mode == 0 || width <= 3) mid = L + width / 2;
        else {
            /* random in (L,U): use 62 random bits scaled */
            u64 r = splitmix(&s) >> 2;   /* 62 bits */
            i128 span = width - 1;        /* number of integers strictly inside */
            i128 off;
            if (mode == 2) { i128 q = span / 4; i128 inner = span - 2 * q; if (inner < 1) inner = 1; off = q + (i128)(( (unsigned __int128)inner * r) >> 62); }
            else off = (i128)(((unsigned __int128)span * r) >> 62);
            mid = L + 1 + off;
        }
        if (mid <= L) mid = L + 1;
        if (mid >= U) mid = U - 1;
        if (mid > L && mid < U) h[v] = mid;
    }
    refresh_all();
    double r = 0; i128 x = minw; while (x > 0) { x >>= 1; r += 1; }
    return r;
}

double qt_centre(u64 seed) { return qt_centre_mode(seed, 0); }

/* try to halve heights exactly (rounding); keep only if winners unchanged. returns 1 if done */
int qt_try_halve(void) {
    i128 *save = malloc(sizeof(i128) * N); memcpy(save, h, sizeof(i128) * N);
    for (int v = 0; v < N; v++) h[v] = h[v] >= 0 ? (h[v] + 1) / 2 : -((-h[v]) / 2);
    i32 *w2 = malloc(sizeof(i32) * NF);
    int st = compute_winners(w2);
    int same = !st;
    if (same) for (i32 f = 0; f < NF; f++) if (w2[f] != winner[f]) { same = 0; break; }
    free(w2);
    if (!same) memcpy(h, save, sizeof(i128) * N); else refresh_all();
    free(save);
    return same;
}
/* subtract min height (affine invariance) */
void qt_normalize(void) {
    i128 m = h[0]; for (int v = 1; v < N; v++) if (h[v] < m) m = h[v];
    for (int v = 0; v < N; v++) h[v] -= m;
}
/* min gap over all fibres (as bits) */
int qt_min_gap_bits(i64 *count_le_4) {
    i128 mg = ((i128)1 << 120); i64 c4 = 0;
    for (i32 f = 0; f < NF; f++) {
        i32 s = fib_start[f], e = fib_start[f + 1]; i32 wn = winner[f]; i128 bw = pairsum(wn);
        i128 best = ((i128)1 << 120);
        for (i32 p = s; p < e; p++) if (p != wn) { i128 g = pairsum(p) - bw; if (g < best) best = g; }
        if (best < mg) mg = best;
        if (best <= 4) c4++;
    }
    if (count_le_4) *count_le_4 = c4;
    int b = 0; while (mg > 0) { mg >>= 1; b++; }
    return b;
}

/* ------------------------------------------------------------- defects */
/* list defective targets: for each target with cnt>=2, enumerate carriers.
 * out format: for each defect: [cnt, then cnt carriers as (a,b,c) sorted a<=b<=c]
 * returns number of defects; out capacity must be enough (ints). */
typedef struct { i32 t, a, b, c; } carrier_t;
static int carrier_cmp(const void *x, const void *y) {
    const carrier_t *p = x, *q = y;
    if (p->t != q->t) return p->t < q->t ? -1 : 1;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    if (p->b != q->b) return p->b < q->b ? -1 : 1;
    return p->c < q->c ? -1 : (p->c > q->c);
}
/* Carriers of every duplicated target, grouped per target: out = [cnt, a,b,c (x cnt), cnt, ...] (a <= b <= c).
 * One pass over the cubes, the edges and the triangles of the winner graph (hash lookup of the target key),
 * then a sort by target: O(#triangles), independent of the number of defects (the previous per-defect search
 * over all vertices took seconds at thousands of defects). */
i64 qt_defects(i32 *out, i64 cap) {
    static carrier_t *cs = NULL; static i64 cs_cap = 0; i64 cn = 0;
    #define CPUSH(T, A, B, C) do { if (cn == cs_cap) { cs_cap = cs_cap ? cs_cap * 2 : 65536; cs = realloc(cs, sizeof(carrier_t) * cs_cap); } cs[cn].t = (T); cs[cn].a = (A); cs[cn].b = (B); cs[cn].c = (C); cn++; } while (0)
    for (int a = 0; a < N; a++) {
        i32 t = hfind(3 * key1[a]); if (t >= 0 && cnt[t] >= 2) CPUSH(t, a, a, a);
        for (int w = a >> 6; w < W; w++) {
            u64 m = ADJ(a)[w]; if (w == (a >> 6)) m &= ~((2ull << (a & 63)) - 1);
            while (m) {
                int b = (w << 6) + __builtin_ctzll(m); m &= m - 1;
                t = hfind(2 * key1[a] + key1[b]); if (t >= 0 && cnt[t] >= 2) CPUSH(t, a, a, b);
                t = hfind(key1[a] + 2 * key1[b]); if (t >= 0 && cnt[t] >= 2) CPUSH(t, a, b, b);
                for (int w2 = b >> 6; w2 < W; w2++) {
                    u64 m2 = ADJ(a)[w2] & ADJ(b)[w2]; if (w2 == (b >> 6)) m2 &= ~((2ull << (b & 63)) - 1);
                    while (m2) {
                        int c = (w2 << 6) + __builtin_ctzll(m2); m2 &= m2 - 1;
                        t = hfind(key1[a] + key1[b] + key1[c]); if (t >= 0 && cnt[t] >= 2) CPUSH(t, a, b, c);
                    }
                }
            }
        }
    }
    #undef CPUSH
    qsort(cs, cn, sizeof(carrier_t), carrier_cmp);
    i64 n = 0, pos = 0;
    for (i64 i = 0; i < cn;) {
        i64 j = i; while (j < cn && cs[j].t == cs[i].t) j++;
        i32 t = cs[i].t;
        if (j - i != cnt[t]) { fprintf(stderr, "defect enumeration mismatch %lld vs %d\n", (long long)(j - i), cnt[t]); return -2; }
        if (pos + 1 + 3 * (j - i) > cap) return -1;
        out[pos++] = (i32)(j - i);
        for (i64 q = i; q < j; q++) { out[pos++] = cs[q].a; out[pos++] = cs[q].b; out[pos++] = cs[q].c; }
        n++; i = j;
    }
    return n;
}


/* formal flip delta: flip fibre f to pair q, measure, undo. */
void qt_formal_delta(i32 f, i32 q, i64 *dex, i64 *dmi) {
    i32 p = winner[f]; i64 e0 = g_excess, m0 = g_missing + g_illegal;
    flip(f, q); *dex = g_excess - e0; *dmi = g_missing + g_illegal - m0; flip(f, p);
}
/* scan all formal single flips; out: for flips with dex<0 && dmi<=maxdmi: (f, q, dex, dmi) ; returns count */
i64 qt_formal_scan(i64 *out, i64 cap, i64 maxdmi, i64 *hist_dex /* size 64: index dex+32 */) {
    i64 n = 0;
    for (i32 f = 0; f < NF; f++) {
        i32 s = fib_start[f], e = fib_start[f + 1]; i32 p = winner[f];
        if (pa[p] == pb[p]) continue;   /* squares must stay */
        for (i32 q = s; q < e; q++) if (q != p && pa[q] != pb[q]) {
            i64 e0 = g_excess, m0 = g_missing + g_illegal;
            flip(f, q); i64 dex = g_excess - e0, dmi = g_missing + g_illegal - m0; flip(f, p);
            if (hist_dex) { i64 ix = dex + 32; if (ix < 0) ix = 0; if (ix > 63) ix = 63; if (dmi == 0) hist_dex[ix]++; }
            if (dex < 0 && dmi <= maxdmi && n * 4 + 4 <= cap) { out[n * 4] = f; out[n * 4 + 1] = q; out[n * 4 + 2] = dex; out[n * 4 + 3] = dmi; n++; }
        }
    }
    return n;
}


/* evaluate all pairs of formal flips from a list (f_i,q_i); report pairs with joint dex<0, dmi==0.
 * flips: 2*M ints. out: (i, j, dex, dmi) rows.  returns count (may exceed cap: only cap rows written). */
i64 qt_formal_pairs(const i32 *flips, i32 M, i64 *out, i64 cap, i64 max_dex) {
    i64 n = 0;
    for (i32 i = 0; i < M; i++) {
        i32 fi = flips[2 * i], qi = flips[2 * i + 1]; i32 pi = winner[fi];
        if (pa[pi] == pb[pi] || pa[qi] == pb[qi]) continue;
        i64 e0 = g_excess, m0 = g_missing + g_illegal;
        flip(fi, qi);
        for (i32 j = i + 1; j < M; j++) {
            i32 fj = flips[2 * j], qj = flips[2 * j + 1];
            if (fj == fi) continue;
            i32 pj = winner[fj];
            if (pa[pj] == pb[pj] || pa[qj] == pb[qj]) continue;
            flip(fj, qj);
            i64 dex = g_excess - e0, dmi = g_missing + g_illegal - m0;
            flip(fj, pj);
            if (dex <= max_dex && dmi == 0) { if (n < cap) { out[4 * n] = i; out[4 * n + 1] = j; out[4 * n + 2] = dex; out[4 * n + 3] = dmi; } n++; }
        }
        flip(fi, pi);
    }
    return n;
}
/* formal scan variant restricted to fibres touching marked vertices; returns flips with dex<=max_dex, dmi==0 as (f,q,dex) */
i64 qt_formal_scan_marked(const uint8_t *vmark, i64 max_dex, i64 *out, i64 cap) {
    i64 n = 0;
    for (i32 f = 0; f < NF; f++) {
        i32 s = fib_start[f], e = fib_start[f + 1]; i32 p = winner[f];
        if (pa[p] == pb[p]) continue;
        int touch = vmark[pa[p]] || vmark[pb[p]];
        for (i32 q = s; q < e; q++) if (q != p && pa[q] != pb[q]) {
            if (!touch && !vmark[pa[q]] && !vmark[pb[q]]) continue;
            i64 e0 = g_excess, m0 = g_missing + g_illegal;
            flip(f, q); i64 dex = g_excess - e0, dmi = g_missing + g_illegal - m0; flip(f, p);
            if (dex <= max_dex && dmi == 0) { if (n < cap) { out[3 * n] = f; out[3 * n + 1] = q; out[3 * n + 2] = dex; } n++; }
        }
    }
    return n;
}


/* ---- formal (graph-only) operations for block search: heights are NOT updated ---- */
/* flip fibre f to pair q; returns the previous winner (flip back to undo) */
i32 qt_flip(i32 f, i32 q) { i32 p = winner[f]; if (p != q) flip(f, q); return p; }
/* all alternatives of fibres whose current winner touches a marked vertex, with cost dex + lam*dmi <= maxcost;
   out rows (f, q, dex, dmi); returns count (only cap rows written) */
i64 qt_formal_scan_cost(const uint8_t *vmark, double lam, double maxcost, i64 *out, i64 cap) {
    i64 n = 0;
    for (i32 f = 0; f < NF; f++) {
        i32 s = fib_start[f], e = fib_start[f + 1]; i32 p = winner[f];
        if (pa[p] == pb[p]) continue;
        if (!vmark[pa[p]] && !vmark[pb[p]]) continue;
        for (i32 q = s; q < e; q++) if (q != p && pa[q] != pb[q]) {
            i64 e0 = g_excess, m0 = g_missing + g_illegal;
            flip(f, q); i64 dex = g_excess - e0, dmi = g_missing + g_illegal - m0; flip(f, p);
            if (dex + lam * dmi <= maxcost) { if (n < cap) { out[4 * n] = f; out[4 * n + 1] = q; out[4 * n + 2] = dex; out[4 * n + 3] = dmi; } n++; }
        }
    }
    return n;
}
/* list missing targets (cnt == 0) that involve... too expensive to attribute; just count */

/* count of common neighbours of a,b */
int qt_common(int a, int b, i32 *out, int cap) {
    int n = 0;
    for (int w = 0; w < W; w++) { u64 m = ADJ(a)[w] & ADJ(b)[w]; while (m) { int x = (w << 6) + __builtin_ctzll(m); m &= m - 1; if (n < cap) out[n] = x; n++; } }
    return n;
}
