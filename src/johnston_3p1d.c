#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

#define PI 3.14159265358979323846

static uint64_t rng_state = 161803398874989484ULL;
static inline double rand_u(void) {
    uint64_t x = rng_state; x ^= x >> 12; x ^= x << 25; x ^= x >> 27; rng_state = x;
    return (double)((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}

typedef struct { double t, x, y, z; } ev4;

static int cmp_t(const void *a, const void *b) {
    double ta = ((const ev4 *)a)->t, tb = ((const ev4 *)b)->t;
    return (ta < tb) ? -1 : (ta > tb ? 1 : 0);
}

/*
 * ITEM 2: PURELY COMBINATORIAL 3+1D JOHNSTON PROPAGATOR (PRL 103, 180401 (2009))
 *
 * Uses LITERALLY ZERO METRIC DISTANCES OR COORDINATES inside the propagator!
 * ONLY the binary 0/1 direct-link matrix L_{ij} of a random 3+1D Lorentz-invariant Poisson causal set!
 *
 *   K_R^(4) = a * L * (I - a * b * L)^{-1},    a = sqrt(rho) / (2*pi*sqrt(6)),   b = -m^2 / rho
 *
 * Exact continuum 3+1D Klein-Gordon wave prediction for tau > 0:
 *   G_R^(4)(tau) = -(m / (4*pi*tau)) * J_1(m * tau)
 *   - Starts at -m^2 / (8*pi) as tau -> 0+
 *   - Crosses exact ZERO at m*tau = 3.8317!
 *   - Reverses sign to POSITIVE peak near m*tau = 5.136!
 */

int main(void) {
    double T = 3.0;                         /* 4D causal diamond height from (0,0,0,0) to (T,0,0,0) */
    double V4 = (PI / 24.0) * pow(T, 4.0);  /* Exact 4D diamond volume = 10.6029 */
    int N_INT = 5500;                       /* Random 3+1D Poisson events inside diamond */
    double rho = N_INT / V4;                /* ~518.7 -> l = rho^{-1/4} = 0.2095 */
    double m = 2.0;                         /* m*l = 0.419 < 1 (sub-Nyquist!), m*T = 6.0 (past 1st zero 3.83!) */
    double a = sqrt(rho) / (2.0 * PI * sqrt(6.0));
    double b = -(m * m) / rho;
    double ab = a * b;

    /* Probe target points along center axis (tau, 0, 0, 0) plus boosted off-axis probes to verify Lorentz invariance! */
    int N_PROBE = 9;
    double probe_t[9] = {0.70, 1.00, 1.30, 1.60, 1.916, 2.20, 2.55, 2.85, 2.30};
    double probe_x[9] = {0.00, 0.00, 0.00, 0.00, 0.000, 0.00, 0.00, 0.00, 1.30}; /* Last probe is Lorentz-boosted (v=0.57c, tau=1.897)! */
    double K_sum[9] = {0}, K_sq[9] = {0};

    int M_TRIALS = 18;
    int N_tot = 1 + N_INT + N_PROBE;
    int W = (N_tot + 63) / 64;

    ev4 *ev = (ev4 *)malloc(N_tot * sizeof(ev4));
    uint64_t *Cbit = (uint64_t *)malloc((size_t)N_tot * W * sizeof(uint64_t));
    uint64_t *Pbit = (uint64_t *)malloc((size_t)N_tot * W * sizeof(uint64_t));
    double *K = (double *)malloc(N_tot * sizeof(double));
    int *probe_idx = (int *)malloc(N_PROBE * sizeof(int));

    long long total_links = 0;

    for (int tr = 0; tr < M_TRIALS; tr++) {
        /* 1. Uniform 3+1D Poisson sprinkling strictly inside 4D causal diamond J^+(0,0,0,0) \cap J^-(T,0,0,0)! */
        ev[0] = (ev4){0.0, 0.0, 0.0, 0.0};
        int cnt = 1;
        while (cnt <= N_INT) {
            double t = rand_u() * T;
            double rmax = (t < 0.5*T) ? t : (T - t);
            /* Rejection-sample uniformly in 4D diamond: box weight proportional to (rmax / (T/2))^3 */
            double x = (2.0*rand_u() - 1.0) * (0.5 * T);
            double y = (2.0*rand_u() - 1.0) * (0.5 * T);
            double z = (2.0*rand_u() - 1.0) * (0.5 * T);
            double r2 = x*x + y*y + z*z;
            if (r2 < rmax * rmax) {
                ev[cnt++] = (ev4){t, x, y, z};
            }
        }
        /* Insert the 9 probe events so they sit inside the causal set as target nodes */
        /* Note: to avoid perturbing the sprinkling, keep probes at end and only propagate TO probes, never THROUGH probes! */
        qsort(&ev[1], N_INT, sizeof(ev4), cmp_t);
        for (int p = 0; p < N_PROBE; p++) {
            ev[1 + N_INT + p] = (ev4){probe_t[p], probe_x[p], 0.0, 0.0};
            probe_idx[p] = 1 + N_INT + p;
        }

        /* 2. Build binary causal matrix C_{ij} in {0, 1} for interior nodes (0..N_INT) */
        memset(Cbit, 0, (size_t)N_tot * W * sizeof(uint64_t));
        memset(Pbit, 0, (size_t)N_tot * W * sizeof(uint64_t));

        for (int i = 0; i <= N_INT; i++) {
            double ti = ev[i].t, xi = ev[i].x, yi = ev[i].y, zi = ev[i].z;
            uint64_t *ci = &Cbit[(size_t)i * W];
            for (int j = i + 1; j <= N_INT; j++) {
                double dt = ev[j].t - ti;
                double dx = ev[j].x - xi, dy = ev[j].y - yi, dz = ev[j].z - zi;
                if (dt*dt > dx*dx + dy*dy + dz*dz) {
                    ci[j >> 6] |= (1ULL << (j & 63));
                    Pbit[(size_t)j * W + (i >> 6)] |= (1ULL << (i & 63));
                }
            }
            /* Also causal relations to probe targets (probes never act as intermediaries) */
            for (int p = 0; p < N_PROBE; p++) {
                int j = probe_idx[p];
                double dt = ev[j].t - ti;
                if (dt <= 0.0) continue;
                double dx = ev[j].x - xi, dy = ev[j].y - yi, dz = ev[j].z - zi;
                if (dt*dt > dx*dx + dy*dy + dz*dz) {
                    ci[j >> 6] |= (1ULL << (j & 63));
                    Pbit[(size_t)j * W + (i >> 6)] |= (1ULL << (i & 63));
                }
            }
        }

        /* 3. Solve PURELY COMBINATORIAL Johnston DAG recurrence K[j] = a * L[0,j] + (a*b) * sum_{i ->_link j} K[i]
         *    using ONLY the binary 0/1 direct-link matrix L_{ij} (ZERO distances, ZERO coordinates!) */
        memset(K, 0, N_tot * sizeof(double));
        /* First, interior nodes j = 1..N_INT in topological order */
        for (int j = 1; j <= N_INT; j++) {
            uint64_t *pj = &Pbit[(size_t)j * W];
            /* Check if 0 -> j is a direct link (i.e. no interior k with 0 < k < j, which means pj has ONLY bit 0!) */
            int has_other = 0;
            for (int w = 0; w < W; w++) {
                uint64_t mask = pj[w];
                if (w == 0) mask &= ~1ULL;
                if (mask) { has_other = 1; break; }
            }
            double val = has_other ? 0.0 : a;
            if (!has_other) total_links++;

            /* Sum over all interior i < j that are DIRECT LINKS i -> j: (C[i] & P[j]) == 0! */
            if (has_other) {
                int wmax = (j >> 6);
                for (int wi = 0; wi <= wmax; wi++) {
                    uint64_t bits = pj[wi];
                    if (wi == 0) bits &= ~1ULL;
                    while (bits) {
                        int bit = __builtin_ctzll(bits);
                        bits &= bits - 1;
                        int i = (wi << 6) + bit;
                        /* Check if i -> j is a direct link: (Cbit[i] & Pbit[j]) == 0 */
                        uint64_t *ci = &Cbit[(size_t)i * W];
                        int is_link = 1;
                        for (int w = wi; w <= wmax; w++) {
                            if (ci[w] & pj[w]) { is_link = 0; break; }
                        }
                        if (is_link) {
                            val += ab * K[i];
                            total_links++;
                        }
                    }
                }
            }
            K[j] = val;
        }

        /* Now evaluate K at the 9 probe targets (strictly via direct links from interior nodes 0..N_INT!) */
        for (int p = 0; p < N_PROBE; p++) {
            int j = probe_idx[p];
            uint64_t *pj = &Pbit[(size_t)j * W];
            int wmax = (N_INT >> 6);
            int has_other = 0;
            for (int w = 0; w <= wmax; w++) {
                uint64_t mask = pj[w];
                if (w == 0) mask &= ~1ULL;
                if (mask) { has_other = 1; break; }
            }
            double val = has_other ? 0.0 : a;
            for (int wi = 0; wi <= wmax; wi++) {
                uint64_t bits = pj[wi];
                if (wi == 0) bits &= ~1ULL;
                while (bits) {
                    int bit = __builtin_ctzll(bits);
                    bits &= bits - 1;
                    int i = (wi << 6) + bit;
                    uint64_t *ci = &Cbit[(size_t)i * W];
                    int is_link = 1;
                    for (int w = wi; w <= wmax; w++) {
                        if (ci[w] & pj[w]) { is_link = 0; break; }
                    }
                    if (is_link) val += ab * K[i];
                }
            }
            K_sum[p] += val;
            K_sq[p]  += val * val;
        }
    }

    printf("=== ITEM 2: 3+1D PURELY COMBINATORIAL JOHNSTON PROPAGATOR (ZERO DISTANCES, ONLY 0/1 LINKS!) ===\n");
    printf("N_4D = %d events in 4D diamond (rho = %.1f, l = %.4f, m = %.1f, m*l = %.3f), %d sprinklings, avg links = %lld\n\n",
           N_INT, rho, pow(rho, -0.25), m, m*pow(rho, -0.25), M_TRIALS, total_links / M_TRIALS);
    printf("  %18s | %6s | %6s | %11s | %11s | %8s\n", "Probe (t, x)", "tau", "m*tau", "<K_3+1D>", "Exact G_R", "+/- SE");
    printf("  -------------------+--------+--------+-------------+-------------+---------\n");
    for (int p = 0; p < N_PROBE; p++) {
        double tau = sqrt(probe_t[p]*probe_t[p] - probe_x[p]*probe_x[p]);
        double exact = -(m / (4.0 * PI * tau)) * j1(m * tau);
        double mean = K_sum[p] / M_TRIALS;
        double var = (K_sq[p] / M_TRIALS - mean*mean) * M_TRIALS / (M_TRIALS - 1);
        double se = sqrt(fmax(0.0, var / M_TRIALS));
        char tag[32];
        if (p == 8) snprintf(tag, sizeof(tag), "(%.2f, %.2f) BOOST", probe_t[p], probe_x[p]);
        else        snprintf(tag, sizeof(tag), "(%.2f, 0.00)", probe_t[p]);
        printf("  %18s | %6.3f | %6.3f | %+11.5f | %+11.5f | %8.5f\n", tag, tau, m*tau, mean, exact, se);
    }

    free(ev); free(Cbit); free(Pbit); free(K); free(probe_idx);
    return 0;
}
