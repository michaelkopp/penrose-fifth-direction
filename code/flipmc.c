/* Metropolis flip dynamics on rhombus tilings with edge vectors e_k = exp(2 pi i k/5).
 *
 * State: vertices = lattice points K in Z^5 (the lift), each with a 10-bit edge mask
 * (direction d = 2k for +u_k, 2k+1 for -u_k).  A flip moves a vertex of degree 3,
 * with edges d1,d2,d3, to K + u_{d1} + u_{d2} + u_{d3}; the three rhombi of the hexagon
 * are replaced by the other three.
 * Energy: number of counted vertices whose 1-map (masks of the vertex and of its
 * neighbours) is not in the Penrose 1-atlas (Fernique-Lutfalla).
 * Proposal: uniform over a fixed list of slots; flip allowed if the hexagon centre lies in
 * the active rectangle [0,LX]x[0,LY]; inverse temperature depends on the x-coordinate of
 * the hexagon centre and on time.  Forward and reverse flips have the same proposal
 * probability and the same beta, so detailed balance holds at fixed beta.
 *
 * usage: flipmc init.txt atlas.txt beta.txt LX LY n_heat n_cool n_hold seed snap_every prefix
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

static double EX[5], EY[5];
static int N;
static int (*K)[5];
static int *mask;
static double *px, *py;
static unsigned char *bad, *counted;
static uint64_t *vkey;
static int64_t DKEY[10];
static double DX[10], DY[10];
static double LX, LY;
/* periodic mode: K ~ K + a T1 + b T2, rectangular cell [OX,OX+LX) x [OY,OY+LY) in tile space */
static int periodic = 0, T1[5], T2[5];
static double OX = 0, OY = 0;
/* offset of the active rectangle in non-periodic mode (environment FLIP_X0, FLIP_Y0) */
static double X0 = 0, Y0 = 0;
/* index vortex (environment): FLIP_MODB = 1 identifies lattice points modulo (1,1,1,1,1), whose projections
   onto the plane and the internal plane vanish; FLIP_DISC = R makes the active region the disc |x| < R instead of
   the rectangle; FLIP_CORE = r freezes the disc |x| < r around the core */
static int modb = 0;
static double DISC = 0, CORE = 0;
/* starting inverse temperature of the heat and cooling phases (environment FLIP_BETA0, default 0) */
static double BETA0 = 0;
static void canon(int *k) {
    if (modb) {
        int s = k[0] + k[1] + k[2] + k[3] + k[4];
        int m = (s >= 0) ? s / 5 : -((-s + 4) / 5);
        for (int i = 0; i < 5; i++) k[i] -= m;
        return;
    }
    if (!periodic) return;
    double x = 0, y = 0;
    for (int i = 0; i < 5; i++) { x += k[i] * EX[i]; y += k[i] * EY[i]; }
    int a = (int)floor((x - OX) / LX), b = (int)floor((y - OY) / LY);
    if (a || b) for (int i = 0; i < 5; i++) k[i] -= a * T1[i] + b * T2[i];
}

/* ---------------- hash map key -> slot (linear probing, backward-shift delete) */
static int HS;
static uint64_t *hk;
static int *hv;
static uint64_t enc(const int *k) {
    uint64_t c = 0;
    for (int i = 0; i < 5; i++) c |= (uint64_t)(k[i] + 512) << (10 * i);
    return c;
}
static inline uint64_t hsh(uint64_t x) {
    x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33;
    return x;
}
static void hput(uint64_t key, int val) {
    uint64_t i = hsh(key) & (HS - 1);
    while (hv[i] >= 0) { if (hk[i] == key) { hv[i] = val; return; } i = (i + 1) & (HS - 1); }
    hk[i] = key; hv[i] = val;
}
static int hget(uint64_t key) {
    uint64_t i = hsh(key) & (HS - 1);
    while (hv[i] >= 0) { if (hk[i] == key) return hv[i]; i = (i + 1) & (HS - 1); }
    return -1;
}
static void hdel(uint64_t key) {
    uint64_t i = hsh(key) & (HS - 1);
    while (hv[i] >= 0 && hk[i] != key) i = (i + 1) & (HS - 1);
    if (hv[i] < 0) { fprintf(stderr, "hdel: missing key\n"); exit(1); }
    uint64_t j = i;
    for (;;) {
        hv[i] = -1;
        for (;;) {
            j = (j + 1) & (HS - 1);
            if (hv[j] < 0) return;
            uint64_t h = hsh(hk[j]) & (HS - 1);
            /* move j to i if h is cyclically outside (i, j] */
            if (i <= j ? (h <= i || h > j) : (h <= i && h > j)) break;
        }
        hk[i] = hk[j]; hv[i] = hv[j]; i = j;
    }
}
static inline int nbr(int s, int d) {
    if (!periodic && !modb) return hget(vkey[s] + DKEY[d]);
    int k2[5];
    memcpy(k2, K[s], sizeof k2);
    k2[d >> 1] += (d & 1) ? -1 : 1;
    canon(k2);
    return hget(enc(k2));
}

/* ---------------- atlas */
static int NA;
static uint64_t *alo, *ahi;
static int cmpcode(uint64_t lo1, uint64_t hi1, uint64_t lo2, uint64_t hi2) {
    if (hi1 != hi2) return hi1 < hi2 ? -1 : 1;
    if (lo1 != lo2) return lo1 < lo2 ? -1 : 1;
    return 0;
}
static int in_atlas(uint64_t lo, uint64_t hi) {
    int a = 0, b = NA - 1;
    while (a <= b) {
        int m = (a + b) / 2, c = cmpcode(lo, hi, alo[m], ahi[m]);
        if (c == 0) return 1;
        if (c < 0) b = m - 1; else a = m + 1;
    }
    return 0;
}
/* vertex-star (0-atlas) energy: environment FLIP_ZERO = file with the allowed edge masks */
static int zero_mode = 0;
static unsigned char zero_ok[1024];
static int is_bad(int s) {
    int m = mask[s];
    if (zero_mode) return !zero_ok[m & 1023];
    uint64_t lo = (uint64_t)m, hi = 0;
    int f = 1;
    for (int d = 0; d < 10; d++) if (m >> d & 1) {
        int t = nbr(s, d);
        uint64_t mt = t >= 0 ? (uint64_t)mask[t] : 1023ULL;  /* missing neighbour: never in atlas */
        if (t < 0) return 1;
        if (f < 6) lo |= mt << (10 * f); else hi |= mt << (10 * (f - 6));
        f++;
    }
    return !in_atlas(lo, hi);
}

/* ---------------- rng */
static uint64_t rs;
static inline uint64_t rnd64(void) {
    uint64_t z = (rs += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static inline double rnd01(void) { return (rnd64() >> 11) * (1.0 / 9007199254740992.0); }

/* ---------------- beta profile */
static int NB;
static double *bprof;
static double beta_final(double x) {
    double t = (x - OX) / LX * (NB - 1);
    if (t <= 0) return bprof[0];
    if (t >= NB - 1) return bprof[NB - 1];
    int i = (int)t; double f = t - i;
    return bprof[i] * (1 - f) + bprof[i + 1] * f;
}

static void set_slot(int s, const int *k0) {
    int k[5];
    memcpy(k, k0, sizeof k);
    canon(k);
    memcpy(K[s], k, sizeof(int) * 5);
    vkey[s] = enc(k);
    double x = 0, y = 0;
    for (int i = 0; i < 5; i++) { x += k[i] * EX[i]; y += k[i] * EY[i]; }
    px[s] = x; py[s] = y;
}

static void write_state(const char *fn) {
    FILE *f = fopen(fn, "w");
    fprintf(f, "%d\n", N);
    for (int s = 0; s < N; s++)
        fprintf(f, "%d %d %d %d %d %d %d %d\n", K[s][0], K[s][1], K[s][2], K[s][3], K[s][4], mask[s], bad[s], counted[s]);
    fclose(f);
}

/* apply the flip of slot s (degree 3, directions dd[3]); w[3] = v+d_a, ww[3] = v+d_b+d_c (index a = missing) */
static void do_flip(int s, const int *dd, const int *w, const int *ww) {
    int k2[5];
    memcpy(k2, K[s], sizeof k2);
    for (int a = 0; a < 3; a++) { int d = dd[a]; k2[d >> 1] += (d & 1) ? -1 : 1; }
    hdel(vkey[s]);
    set_slot(s, k2);
    hput(vkey[s], s);
    mask[s] = (1 << (dd[0] ^ 1)) | (1 << (dd[1] ^ 1)) | (1 << (dd[2] ^ 1));
    for (int a = 0; a < 3; a++) {
        mask[w[a]] &= ~(1 << (dd[a] ^ 1));
        mask[ww[a]] |= 1 << dd[a];
    }
}
static void undo_flip(int s, const int *dd, const int *w, const int *ww) {
    int k2[5];
    memcpy(k2, K[s], sizeof k2);
    for (int a = 0; a < 3; a++) { int d = dd[a]; k2[d >> 1] -= (d & 1) ? -1 : 1; }
    hdel(vkey[s]);
    set_slot(s, k2);
    hput(vkey[s], s);
    mask[s] = (1 << dd[0]) | (1 << dd[1]) | (1 << dd[2]);
    for (int a = 0; a < 3; a++) {
        mask[w[a]] |= 1 << (dd[a] ^ 1);
        mask[ww[a]] &= ~(1 << dd[a]);
    }
}

int main(int argc, char **argv) {
    if (argc < 12 || 0) { fprintf(stderr, "usage: flipmc init atlas beta LX LY n_heat n_cool n_hold seed snap_every prefix\n"); return 1; }
    for (int k = 0; k < 5; k++) { EX[k] = cos(2 * M_PI * k / 5); EY[k] = sin(2 * M_PI * k / 5); }
    for (int d = 0; d < 10; d++) {
        int k = d >> 1, sg = (d & 1) ? -1 : 1;
        DKEY[d] = (int64_t)sg * ((int64_t)1 << (10 * k));
        DX[d] = sg * EX[k]; DY[d] = sg * EY[k];
    }
    LX = atof(argv[4]); LY = atof(argv[5]);
    long n_heat = atol(argv[6]), n_cool = atol(argv[7]), n_hold = atol(argv[8]);
    rs = strtoull(argv[9], 0, 10) * 0x2545F4914F6CDD1DULL + 12345;
    long snap_every = atol(argv[10]);
    if (getenv("FLIP_X0")) X0 = atof(getenv("FLIP_X0"));
    if (getenv("FLIP_Y0")) Y0 = atof(getenv("FLIP_Y0"));
    if (getenv("FLIP_BETA0")) BETA0 = atof(getenv("FLIP_BETA0"));
    if (getenv("FLIP_MODB")) modb = atoi(getenv("FLIP_MODB"));
    if (getenv("FLIP_DISC")) DISC = atof(getenv("FLIP_DISC"));
    if (getenv("FLIP_CORE")) CORE = atof(getenv("FLIP_CORE"));
    if (getenv("FLIP_ZERO")) {
        FILE *zf = fopen(getenv("FLIP_ZERO"), "r");
        int nz, mz;
        if (!zf || fscanf(zf, "%d", &nz) != 1) { fprintf(stderr, "cannot read FLIP_ZERO file\n"); return 1; }
        for (int i = 0; i < nz; i++) if (fscanf(zf, "%d", &mz) == 1) zero_ok[mz & 1023] = 1;
        fclose(zf);
        zero_mode = 1;
        fprintf(stderr, "vertex-star energy: %d allowed stars\n", nz);
    }
    const char *prefix = argv[11];
    if (argc > 12) {
        FILE *pf = fopen(argv[12], "r");
        for (int i = 0; i < 5; i++) if (fscanf(pf, "%d", &T1[i]) != 1) return 1;
        for (int i = 0; i < 5; i++) if (fscanf(pf, "%d", &T2[i]) != 1) return 1;
        if (fscanf(pf, "%lf %lf %lf %lf", &LX, &LY, &OX, &OY) != 4) return 1;
        fclose(pf);
        periodic = 1;
        fprintf(stderr, "periodic cell %.4f x %.4f\n", LX, LY);
    }

    FILE *f = fopen(argv[1], "r");
    if (fscanf(f, "%d", &N) != 1) return 1;
    K = malloc(sizeof(int[5]) * N); mask = malloc(sizeof(int) * N);
    px = malloc(sizeof(double) * N); py = malloc(sizeof(double) * N);
    bad = calloc(N, 1); counted = calloc(N, 1); vkey = malloc(sizeof(uint64_t) * N);
    HS = 1; while (HS < 4 * N) HS <<= 1;
    hk = malloc(sizeof(uint64_t) * HS); hv = malloc(sizeof(int) * HS);
    for (int i = 0; i < HS; i++) hv[i] = -1;
    for (int s = 0; s < N; s++) {
        int k[5], m;
        if (fscanf(f, "%d %d %d %d %d %d", &k[0], &k[1], &k[2], &k[3], &k[4], &m) != 6) return 1;
        set_slot(s, k); mask[s] = m; hput(vkey[s], s);
    }
    fclose(f);
    f = fopen(argv[2], "r");
    if (fscanf(f, "%d", &NA) != 1) return 1;
    alo = malloc(sizeof(uint64_t) * NA); ahi = malloc(sizeof(uint64_t) * NA);
    for (int i = 0; i < NA; i++) if (fscanf(f, "%lu %lu", &alo[i], &ahi[i]) != 2) return 1;
    fclose(f);
    f = fopen(argv[3], "r");
    if (fscanf(f, "%d", &NB) != 1) return 1;
    bprof = malloc(sizeof(double) * NB);
    for (int i = 0; i < NB; i++) if (fscanf(f, "%lf", &bprof[i]) != 1) return 1;
    fclose(f);

    /* candidate slots and counted vertices */
    int *cand = malloc(sizeof(int) * N), M = 0;
    long E = 0;
    for (int s = 0; s < N; s++) {
        if (periodic) { cand[M++] = s; counted[s] = 1; continue; }
        double qx = px[s] - X0, qy = py[s] - Y0;
        if (DISC > 0) {
            double r = hypot(px[s], py[s]);
            if (r < DISC + 2 && r > CORE - 2) cand[M++] = s;
            if (r < DISC + 2.5 && r > CORE - 2.5) counted[s] = 1;
            continue;
        }
        if (qx > -2 && qx < LX + 2 && qy > -2 && qy < LY + 2) cand[M++] = s;
        if (qx > -2.5 && qx < LX + 2.5 && qy > -2.5 && qy < LY + 2.5) counted[s] = 1;
    }
    for (int s = 0; s < N; s++) if (counted[s]) { bad[s] = is_bad(s); E += bad[s]; }
    fprintf(stderr, "N=%d candidates=%d atlas=%d E0=%ld\n", N, M, NA, E);

    char fn[512];
    snprintf(fn, sizeof fn, "%s_trace.txt", prefix);
    FILE *tr = fopen(fn, "w");
    long total = n_heat + n_cool + n_hold;
    int aff[128]; unsigned char nb_new[128];
    for (long sw = 0; sw < total; sw++) {
        double tfac = sw < n_heat ? 0.0 : (sw < n_heat + n_cool ? (double)(sw - n_heat + 1) / n_cool : 1.0);
        long acc = 0, prop = 0;
        for (int it = 0; it < M; it++) {
            int s = cand[rnd64() % (uint64_t)M];
            int m = mask[s];
            if (__builtin_popcount(m) != 3) continue;
            int dd[3], q = 0;
            for (int d = 0; d < 10; d++) if (m >> d & 1) dd[q++] = d;
            double cx = px[s] + 0.5 * (DX[dd[0]] + DX[dd[1]] + DX[dd[2]]);
            double cy = py[s] + 0.5 * (DY[dd[0]] + DY[dd[1]] + DY[dd[2]]);
            if (periodic) { cx = fmod(cx - OX, LX); if (cx < 0) cx += LX; cx += OX; }
            else if (DISC > 0) { double r = hypot(cx, cy); if (r > DISC || r < CORE) continue; }
            else if (cx - X0 < 0 || cx - X0 > LX || cy - Y0 < 0 || cy - Y0 > LY) continue;
            prop++;
            int w[3], ww[3];
            for (int a = 0; a < 3; a++) w[a] = nbr(s, dd[a]);
            for (int a = 0; a < 3; a++) ww[a] = nbr(w[(a + 1) % 3], dd[(a + 2) % 3]);
            if (w[0] < 0 || w[1] < 0 || w[2] < 0 || ww[0] < 0 || ww[1] < 0 || ww[2] < 0) continue;
            /* affected vertices: s, w, ww and all their neighbours */
            int na = 0;
            int core[7] = {s, w[0], w[1], w[2], ww[0], ww[1], ww[2]};
            for (int c = 0; c < 7; c++) {
                int u = core[c];
                int found = 0;
                for (int j = 0; j < na; j++) if (aff[j] == u) { found = 1; break; }
                if (!found) aff[na++] = u;
                int mu = mask[u];
                for (int d = 0; d < 10; d++) if (mu >> d & 1) {
                    int t = nbr(u, d);
                    if (t < 0) continue;
                    found = 0;
                    for (int j = 0; j < na; j++) if (aff[j] == t) { found = 1; break; }
                    if (!found) aff[na++] = t;
                }
            }
            do_flip(s, dd, w, ww);
            int dE = 0;
            for (int j = 0; j < na; j++) {
                int u = aff[j];
                if (!counted[u]) { nb_new[j] = 0; continue; }
                nb_new[j] = is_bad(u);
                dE += nb_new[j] - bad[u];
            }
            double beta = BETA0 + (beta_final(cx - X0) - BETA0) * tfac;
            if (dE <= 0 || rnd01() < exp(-beta * dE)) {
                for (int j = 0; j < na; j++) if (counted[aff[j]]) bad[aff[j]] = nb_new[j];
                E += dE; acc++;
            } else {
                undo_flip(s, dd, w, ww);
            }
        }
        fprintf(tr, "%ld %ld %ld %ld\n", sw, E, prop, acc);
        if (snap_every > 0 && (sw + 1) % snap_every == 0) {
            snprintf(fn, sizeof fn, "%s_snap_%06ld.txt", prefix, sw + 1);
            write_state(fn);
        }
    }
    fclose(tr);
    /* consistency check of the energy bookkeeping */
    long E2 = 0;
    for (int s = 0; s < N; s++) if (counted[s]) { int b = is_bad(s); E2 += b; if (b != bad[s]) fprintf(stderr, "flag mismatch at %d\n", s); }
    fprintf(stderr, "final E=%ld recomputed=%ld\n", E, E2);
    snprintf(fn, sizeof fn, "%s_final.txt", prefix);
    write_state(fn);
    return 0;
}
