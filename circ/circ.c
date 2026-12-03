/* circ.c — N círculos iguales del mayor radio posible dentro de un recipiente.
 *
 * Recipientes (convenciones de Packomania):
 *   rect A   rectángulo [0,1] x [0,A]
 *   tri      triángulo rectángulo isósceles de catetos 1: x>=0, y>=0, x+y<=1
 *   quad     cuarto de círculo de radio 1: x>=0, y>=0, x^2+y^2<=1
 *   poly K   polígono regular de K lados con circunradio 1, centrado en el origen
 *
 * Óptimo local: para un radio objetivo T se minimiza con L-BFGS la penalización
 *   E = sum_pares (4T^2 - d^2)_+^2 + sum_bordes (4T (T - s))_+^2
 * (s = distancia del centro al borde) y se acepta sólo si el radio REAL
 * r = min(mitad de la menor distancia entre centros, menor distancia al borde)
 * mejora; T sube o baja con paso que se dobla o se parte a la mitad.
 * Búsqueda global: saltos entre cuencas con aceptación tipo Metropolis.
 *
 * Uso: ./circ tipo param N segundos semilla [inicial|-] [récord_r]
 *      (param se ignora para tri y quad; pon 0)
 * Escribe best_<tipo><param>_n<N>_seed<semilla>.txt cada vez que mejora.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 1100
#define MAXV (2 * MAXN)
#define M_LB 8
#define MAXH 32

static int n, nv;
static unsigned long long rng;
static inline unsigned long long xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static inline double urand(void) { return (xr() >> 11) * (1.0 / 9007199254740992.0); }
static double nrand(void) { double u = urand() + 1e-300, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }
static double now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

/* recipiente: semiplanos nx*x + ny*y + b >= 0 (normal unitaria) y, opcional, |c| <= CR */
static int nh; static double HX[MAXH], HY[MAXH], HB[MAXH];
static int has_circ; static double CR;
static double BX0, BX1, BY0, BY1, AREA;

static void add_h(double nx, double ny, double b) { double l = hypot(nx, ny); HX[nh] = nx / l; HY[nh] = ny / l; HB[nh] = b / l; nh++; }

static int setup(const char *t, double p) {
    nh = 0; has_circ = 0;
    if (!strcmp(t, "rect")) {
        add_h(1, 0, 0); add_h(-1, 0, 1); add_h(0, 1, 0); add_h(0, -1, p);
        BX0 = 0; BX1 = 1; BY0 = 0; BY1 = p; AREA = p;
    } else if (!strcmp(t, "tri")) {
        add_h(1, 0, 0); add_h(0, 1, 0); add_h(-1, -1, 1);
        BX0 = 0; BX1 = 1; BY0 = 0; BY1 = 1; AREA = 0.5;
    } else if (!strcmp(t, "quad")) {
        add_h(1, 0, 0); add_h(0, 1, 0); has_circ = 1; CR = 1;
        BX0 = 0; BX1 = 1; BY0 = 0; BY1 = 1; AREA = M_PI / 4;
    } else if (!strcmp(t, "poly")) {
        int K = (int)p; double ap = cos(M_PI / K);
        for (int k = 0; k < K; k++) { double th = 2 * M_PI * (k + 0.5) / K + M_PI / 2; add_h(-cos(th), -sin(th), ap); }
        BX0 = BY0 = -1; BX1 = BY1 = 1; AREA = 0.5 * K * sin(2 * M_PI / K);
    } else return 0;
    return 1;
}

static inline double bdist(double x, double y) {
    double m = 1e300;
    for (int h = 0; h < nh; h++) { double s = HX[h] * x + HY[h] * y + HB[h]; if (s < m) m = s; }
    if (has_circ) { double s = CR - sqrt(x * x + y * y); if (s < m) m = s; }
    return m;
}
static int inside(double x, double y) { return bdist(x, y) > 0; }

/* ---------- rejilla de celdas para los pares ---------- */
static int head[1 << 16], nxt[MAXN], GW, GH; static double GS;
static void build_grid(const double *X, double cs) {
    GS = cs; GW = (int)((BX1 - BX0) / cs) + 1; GH = (int)((BY1 - BY0) / cs) + 1;
    while ((long)GW * GH > (1 << 16)) { GS *= 1.5; GW = (int)((BX1 - BX0) / GS) + 1; GH = (int)((BY1 - BY0) / GS) + 1; }
    for (int c = 0; c < GW * GH; c++) head[c] = -1;
    for (int i = 0; i < n; i++) {
        int gx = (int)((X[2*i] - BX0) / GS), gy = (int)((X[2*i+1] - BY0) / GS);
        if (gx < 0) gx = 0; if (gx >= GW) gx = GW - 1; if (gy < 0) gy = 0; if (gy >= GH) gy = GH - 1;
        int c = gy * GW + gx; nxt[i] = head[c]; head[c] = i;
    }
}

/* radio real (exacto en doble precisión) */
static double real_r(const double *X) {
    double md2 = 1e300, mb = 1e300;
    for (int i = 0; i < n; i++) { double b = bdist(X[2*i], X[2*i+1]); if (b < mb) mb = b; }
    for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
        double a = X[2*i] - X[2*j], c = X[2*i+1] - X[2*j+1], d = a*a + c*c; if (d < md2) md2 = d; }
    double r = 0.5 * sqrt(md2); return r < mb ? r : mb;
}
/* versión rápida con rejilla (la menor distancia suele ser < 2.5 r) */
static double real_r_fast(const double *X, double rguess) {
    double mb = 1e300;
    for (int i = 0; i < n; i++) { double b = bdist(X[2*i], X[2*i+1]); if (b < mb) mb = b; }
    double cs = 2.6 * (rguess > 0 ? rguess : 0.05);
    build_grid(X, cs);
    double md2 = 1e300;
    for (int gy = 0; gy < GH; gy++) for (int gx = 0; gx < GW; gx++)
        for (int i = head[gy * GW + gx]; i >= 0; i = nxt[i])
            for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
                int hx = gx + dx, hy = gy + dy; if (hx < 0 || hy < 0 || hx >= GW || hy >= GH) continue;
                for (int j = head[hy * GW + hx]; j >= 0; j = nxt[j]) if (j > i) {
                    double a = X[2*i] - X[2*j], c = X[2*i+1] - X[2*j+1], d = a*a + c*c; if (d < md2) md2 = d; }
            }
    if (md2 > GS * GS) return real_r(X);          /* la menor distancia no cayó en celdas vecinas */
    double r = 0.5 * sqrt(md2); return r < mb ? r : mb;
}

static double T_TGT;
static double energy(const double *X, double *G) {
    double E = 0, T = T_TGT, D = 4 * T * T, w = 4 * T;
    memset(G, 0, sizeof(double) * nv);
    for (int i = 0; i < n; i++) {
        double x = X[2*i], y = X[2*i+1];
        for (int h = 0; h < nh; h++) {
            double s = HX[h] * x + HY[h] * y + HB[h];
            if (s < T) { double v = w * (T - s); E += v * v; double f = -2 * v * w; G[2*i] += f * HX[h]; G[2*i+1] += f * HY[h]; }
        }
        if (has_circ) {
            double rr = sqrt(x * x + y * y) + 1e-300, s = CR - rr;
            if (s < T) { double v = w * (T - s); E += v * v; double f = 2 * v * w; G[2*i] += f * x / rr; G[2*i+1] += f * y / rr; }
        }
    }
    build_grid(X, 2 * T);
    for (int gy = 0; gy < GH; gy++) for (int gx = 0; gx < GW; gx++)
        for (int i = head[gy * GW + gx]; i >= 0; i = nxt[i])
            for (int dy = -1; dy <= 1; dy++) for (int dx = -1; dx <= 1; dx++) {
                int hx = gx + dx, hy = gy + dy; if (hx < 0 || hy < 0 || hx >= GW || hy >= GH) continue;
                for (int j = head[hy * GW + hx]; j >= 0; j = nxt[j]) if (j > i) {
                    double a = X[2*i] - X[2*j], c = X[2*i+1] - X[2*j+1], d = a*a + c*c;
                    if (d < D) { double v = D - d; E += v * v; double f = -4 * v;
                        G[2*i] += f * a; G[2*i+1] += f * c; G[2*j] -= f * a; G[2*j+1] -= f * c; }
                }
            }
    return E;
}

static double lbfgs(double *X, int maxit) {
    static double G[MAXV], Gn[MAXV], Dd[MAXV], Xn[MAXV], S[M_LB][MAXV], Y[M_LB][MAXV], rho[M_LB], al[M_LB];
    int k = 0, hd = 0; double E = energy(X, G);
    for (int it = 0; it < maxit && E > 1e-34; it++) {
        memcpy(Dd, G, sizeof(double) * nv);
        int m = k < M_LB ? k : M_LB;
        for (int q = 0; q < m; q++) { int id = (hd - 1 - q + M_LB) % M_LB; double s = 0;
            for (int v = 0; v < nv; v++) s += S[id][v] * Dd[v]; al[id] = rho[id] * s;
            for (int v = 0; v < nv; v++) Dd[v] -= al[id] * Y[id][v]; }
        double gam;
        if (m > 0) { int id = (hd - 1 + M_LB) % M_LB; double sy = 0, yy = 0;
            for (int v = 0; v < nv; v++) { sy += S[id][v] * Y[id][v]; yy += Y[id][v] * Y[id][v]; } gam = sy / yy; }
        else { double gn = 0; for (int v = 0; v < nv; v++) gn += G[v] * G[v]; gam = 1e-3 * T_TGT / (sqrt(gn) + 1e-300); }
        for (int v = 0; v < nv; v++) Dd[v] *= gam;
        for (int q = m - 1; q >= 0; q--) { int id = (hd - 1 - q + M_LB) % M_LB; double s = 0;
            for (int v = 0; v < nv; v++) s += Y[id][v] * Dd[v]; double be = rho[id] * s;
            for (int v = 0; v < nv; v++) Dd[v] += S[id][v] * (al[id] - be); }
        double gd = 0; for (int v = 0; v < nv; v++) gd += G[v] * Dd[v];
        if (gd <= 0) { k = 0; hd = 0; gd = 0; double gn = 0; for (int v = 0; v < nv; v++) gn += G[v] * G[v];
            double sc = 1e-3 * T_TGT / (sqrt(gn) + 1e-300);
            for (int v = 0; v < nv; v++) { Dd[v] = G[v] * sc; gd += G[v] * Dd[v]; } }
        double step = 1, En = 0; int ok = 0;
        for (int ls = 0; ls < 40; ls++) {
            for (int v = 0; v < nv; v++) Xn[v] = X[v] - step * Dd[v];
            En = energy(Xn, Gn);
            if (En <= E - 1e-4 * step * gd) { ok = 1; break; }
            step *= 0.5;
        }
        if (!ok) break;
        double sy = 0;
        for (int v = 0; v < nv; v++) { S[hd][v] = Xn[v] - X[v]; Y[hd][v] = Gn[v] - G[v]; sy += S[hd][v] * Y[hd][v]; }
        if (sy > 1e-300) { rho[hd] = 1 / sy; hd = (hd + 1) % M_LB; k++; }
        memcpy(X, Xn, sizeof(double) * nv); memcpy(G, Gn, sizeof(double) * nv);
        if (E - En < 1e-18 * E && it > 50) { E = En; break; }
        E = En;
    }
    return E;
}

static double local_opt(double *X) {
    static double Yc[MAXV];
    double r = real_r_fast(X, 0), step = 0.05 * (r > 1e-9 ? r : 1e-3);
    if (r < 1e-9) r = 0;
    for (int it = 0; it < 500 && step > 1e-15 * (r > 0 ? r : 1); it++) {
        memcpy(Yc, X, sizeof(double) * nv);
        T_TGT = r + step; lbfgs(Yc, 4000);
        double r2 = real_r_fast(Yc, T_TGT);
        if (r2 > r) { memcpy(X, Yc, sizeof(double) * nv); r = r2; step *= 2; } else step *= 0.5;
    }
    return r;
}

static void rand_point(double *x, double *y, double margin) {
    do { *x = BX0 + (BX1 - BX0) * urand(); *y = BY0 + (BY1 - BY0) * urand(); } while (bdist(*x, *y) < margin);
}
static void random_config(double *X) {
    double rest = sqrt(0.80 * AREA / (n * M_PI));
    for (int i = 0; i < n; i++) rand_point(&X[2*i], &X[2*i+1], 0.5 * rest);
    T_TGT = rest; lbfgs(X, 3000);
    for (int i = 0; i < n; i++) if (!inside(X[2*i], X[2*i+1])) rand_point(&X[2*i], &X[2*i+1], 0.5 * rest);
}
/* coloca el círculo i en el mejor de m puntos al azar (el más alejado de todo) */
static void reinsert(double *X, int i, int m) {
    double bx = 0, by = 0, bs = -1;
    for (int t = 0; t < m; t++) {
        double x, y; rand_point(&x, &y, 0); double s = 2 * bdist(x, y);
        for (int j = 0; j < n; j++) if (j != i) { double a = x - X[2*j], c = y - X[2*j+1], d = sqrt(a*a + c*c); if (d < s) s = d; }
        if (s > bs) { bs = s; bx = x; by = y; }
    }
    X[2*i] = bx; X[2*i+1] = by;
}

static const char *TIPO; static double PARAM;
static void save(const char *fn, const double *X, double r) {
    FILE *f = fopen(fn, "w");
    fprintf(f, "# tipo=%s param=%g n=%d r=%.17g\n", TIPO, PARAM, n, r);
    for (int i = 0; i < n; i++) fprintf(f, "%.17g %.17g\n", X[2*i], X[2*i+1]);
    fclose(f);
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "uso: %s tipo param N segundos semilla [inicial|-] [récord_r]\n", argv[0]); return 1; }
    TIPO = argv[1]; PARAM = atof(argv[2]);
    if (!setup(TIPO, PARAM)) { fprintf(stderr, "tipo desconocido\n"); return 1; }
    n = atoi(argv[3]); nv = 2 * n; if (n > MAXN) return 1;
    double secs = atof(argv[4]); unsigned long long seed = strtoull(argv[5], NULL, 10);
    rng = seed * 0x9E3779B97F4A7C15ULL + 0x1234567ULL; if (!rng) rng = 1; for (int i = 0; i < 20; i++) xr();
    const char *init = argc > 6 && strcmp(argv[6], "-") ? argv[6] : NULL;
    double rec = argc > 7 ? atof(argv[7]) : 0;
    static double cur[MAXV], best[MAXV], trial[MAXV];
    char fn[256]; snprintf(fn, sizeof fn, "best_%s%g_n%d_seed%llu.txt", TIPO, PARAM, n, seed);
    if (init) {
        FILE *f = fopen(init, "r"); char line[512]; int i = 0;
        while (i < n && fgets(line, sizeof line, f)) { if (line[0] == '#') continue;
            if (sscanf(line, "%lf %lf", &cur[2*i], &cur[2*i+1]) == 2) i++; }
        fclose(f); if (i != n) { fprintf(stderr, "inicial: leí %d puntos\n", i); return 1; }
    } else random_config(cur);
    double rc = local_opt(cur), rb = rc; memcpy(best, cur, sizeof(double) * nv); save(fn, best, rb);
    printf("inicio r=%.15f%s\n", rb, rec > 0 && rb > rec ? "  > récord" : ""); fflush(stdout);
    double t0 = now(); long long hops = 0, since = 0;
    while (now() - t0 < secs) {
        memcpy(trial, cur, sizeof(double) * nv);
        double u = urand(), r = rc;
        if (u < 0.40) { double a = r * (0.02 + 0.3 * urand()); for (int v = 0; v < nv; v++) trial[v] += a * nrand();
            for (int i = 0; i < n; i++) if (!inside(trial[2*i], trial[2*i+1])) { trial[2*i] = cur[2*i]; trial[2*i+1] = cur[2*i+1]; } }
        else if (u < 0.80) { int c = 1 + (int)(3 * urand()); for (int q = 0; q < c; q++) reinsert(trial, (int)(n * urand()), 40); }
        else if (u < 0.95) { int i = (int)(n * urand()); double x, y;
            do { x = trial[2*i] + r * nrand(); y = trial[2*i+1] + r * nrand(); } while (!inside(x, y)); trial[2*i] = x; trial[2*i+1] = y; }
        else random_config(trial);
        double rt = local_opt(trial); hops++; since++;
        if (rt > rc || urand() < exp((rt - rc) / (1e-3 * rb))) { memcpy(cur, trial, sizeof(double) * nv); rc = rt; }
        if (rt > rb * (1 + 1e-13)) {
            rb = rt; memcpy(best, trial, sizeof(double) * nv); save(fn, best, rb); since = 0;
            printf("%.0fs salto %lld: r=%.15f%s\n", now() - t0, hops, rb, rec > 0 && rb > rec ? "  > récord" : ""); fflush(stdout);
        }
        if (since > 0 && since % 1000 == 0) { memcpy(cur, best, sizeof(double) * nv); rc = rb; }
    }
    printf("FIN %s %g n=%d semilla=%llu mejor r=%.15f (saltos %lld)\n", TIPO, PARAM, n, seed, rb, hops);
    return 0;
}
