#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>

/*
 * FRONTIER #1 — STEP 1B: VALENTINI QUANTUM EQUILIBRIUM RELAXATION (H-THEOREM)
 * FOR RELATIVISTIC SPIN-1/2 DIRAC FERMIONS!
 *
 * Question: Do we HAVE to postulate that particles start distributed as Born's |psi|^2 = J^0?
 * Test:
 *   Put a 2+1D relativistic Dirac spinor inside a periodic cavity [0, 2*pi]^2:
 *     psi(t, x, y) = sum_{n=1}^M c_n * u_+(kx_n, ky_n) * exp(-i*(E_n*t - kx_n*x - ky_n*y))
 *   (Exact analytical solution of (i gamma^mu partial_mu - m) psi = 0 => partial_mu J^mu == 0!)
 *
 *   Start N_p = 10,000 particles with a DELIBERATELY WRONG (NON-BORN!) initial distribution:
 *     ALL particles packed uniformly inside the bottom-left quadrant [0, pi] x [0, pi]
 *     (ZERO particles in the other 75% of the cavity, ignoring |psi(0)|^2 completely!).
 *
 *   Evolve particles strictly by the local relativistic Bohm-Dirac velocity v = J / J^0 (|v| <= c!)
 *   and track coarse-grained Valentini H-function (KL divergence on 8x8 cells):
 *     H(t) = sum_cell P_part(c) * ln( P_part(c) / P_Born(c) ) >= 0   (H == 0 iff EXACT Born |psi|^2!)
 *   and Pearson correlation r(P_part, P_Born).
 *
 *   We run 3 tests:
 *     1) Chaotic relativistic superposition (M = 16 modes): Does H(t) collapse toward 0 -> Born |psi|^2?
 *     2) Honest control — Simple integrable state (M = 2 modes): Does relaxation stall (proving chaos is needed)?
 *     3) Wrong guiding law control (v = 0.5 * J / (J^0)^1.2, breaks continuity): Does H(t) refuse to hit Born?
 */

static uint64_t rng_s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t next_u64(void) {
    const uint64_t res = rotl(rng_s[1] * 5, 7) * 9;
    const uint64_t t = rng_s[1] << 17;
    rng_s[2] ^= rng_s[0]; rng_s[3] ^= rng_s[1]; rng_s[1] ^= rng_s[2]; rng_s[0] ^= rng_s[3];
    rng_s[2] ^= t; rng_s[3] = rotl(rng_s[3], 45);
    return res;
}
static inline double rand_u01(void) { return ((next_u64() >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static void seed_rng(uint64_t seed) {
    for (int i = 0; i < 4; i++) {
        seed += 0x9e3779b97f4a7c15ULL;
        uint64_t z = seed;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        rng_s[i] = z ^ (z >> 31);
    }
}

typedef struct { double kx, ky, E, u1, u2r, u2i, ph0; } Mode;

static void init_modes(Mode *modes, int M, double m) {
    /* Distinct integer wavevectors (nx, ny) in [-2, 2]^2 (periodic on [0, 2*pi]^2!) */
    int klist[16][2] = {
        {1,0}, {0,1}, {-1,0}, {0,-1}, {1,1}, {-1,1}, {1,-1}, {-1,-1},
        {2,0}, {0,2}, {-2,0}, {0,-2}, {2,1}, {-1,2}, {-2,-1}, {1,-2}
    };
    for (int i = 0; i < M; i++) {
        double kx = (double)klist[i][0], ky = (double)klist[i][1];
        double E = sqrt(m*m + kx*kx + ky*ky);
        double norm = 1.0 / sqrt(2.0 * E * (E + m));
        modes[i].kx = kx; modes[i].ky = ky; modes[i].E = E;
        modes[i].u1  = (E + m) * norm;
        modes[i].u2r =  ky * norm;
        modes[i].u2i = -kx * norm;
        modes[i].ph0 = 2.0 * M_PI * rand_u01();
    }
}

static inline void eval_J(const Mode *modes, int M, double t, double x, double y,
                          double *J0, double *Jx, double *Jy) {
    double p1r = 0.0, p1i = 0.0, p2r = 0.0, p2i = 0.0;
    for (int i = 0; i < M; i++) {
        double ph = modes[i].kx * x + modes[i].ky * y - modes[i].E * t + modes[i].ph0;
        double c = cos(ph), s = sin(ph);
        p1r += modes[i].u1 * c;
        p1i += modes[i].u1 * s;
        p2r += modes[i].u2r * c - modes[i].u2i * s;
        p2i += modes[i].u2r * s + modes[i].u2i * c;
    }
    *J0 = p1r*p1r + p1i*p1i + p2r*p2r + p2i*p2i;
    *Jx = -2.0 * (p1r * p2i - p1i * p2r);
    *Jy = +2.0 * (p1r * p2r + p1i * p2i);
}

static inline double wrap2pi(double v) {
    double r = fmod(v, 2.0 * M_PI);
    return (r < 0.0) ? r + 2.0 * M_PI : r;
}

static void run_relaxation_test(const char *title, int M, int wrong_law, uint64_t seed) {
    seed_rng(seed);
    const double m = 0.8;
    const int N_PART = 8000;
    const int G = 8; /* 8x8 = 64 coarse-grained cells */
    const double cell_w = (2.0 * M_PI) / G;
    const double T_max = 48.0;
    const double dt = 0.04;
    const int N_STEPS = (int)(T_max / dt);

    Mode modes[16];
    init_modes(modes, M, m);

    double *px = malloc(N_PART * sizeof(double));
    double *py = malloc(N_PART * sizeof(double));
    /* Deliberately WRONG non-Born initial distribution: packed into bottom-left 25% quadrant [0, pi]^2! */
    for (int p = 0; p < N_PART; p++) {
        px[p] = rand_u01() * M_PI;
        py[p] = rand_u01() * M_PI;
    }

    printf("\n--- %s (M=%d modes, N=%d particles) ---\n", title, M, N_PART);
    printf("   time t | Valentini H(t) [0 = exact Born] | Corr r(rho, |psi|^2) | Max |v|/c\n");
    printf("  --------+---------------------------------+----------------------+----------\n");

    double max_v = 0.0;
    for (int step = 0; step <= N_STEPS; step++) {
        double t = step * dt;
        if (step % 150 == 0) {
            /* Compute coarse-grained particle density P_part and exact Born density P_Born on 8x8 grid */
            double p_part[64] = {0}, p_born[64] = {0};
            for (int p = 0; p < N_PART; p++) {
                int ix = (int)(px[p] / cell_w); if (ix >= G) ix = G - 1;
                int iy = (int)(py[p] / cell_w); if (iy >= G) iy = G - 1;
                p_part[ix * G + iy] += 1.0 / N_PART;
            }
            /* Integrate exact J^0 inside each cell using 4x4 subgrid quadrature */
            double sum_b = 0.0;
            for (int ix = 0; ix < G; ix++) {
                for (int iy = 0; iy < G; iy++) {
                    double acc = 0.0;
                    for (int sx = 0; sx < 4; sx++)
                    for (int sy = 0; sy < 4; sy++) {
                        double x = (ix + (sx + 0.5) / 4.0) * cell_w;
                        double y = (iy + (sy + 0.5) / 4.0) * cell_w;
                        double j0, jx, jy;
                        eval_J(modes, M, t, x, y, &j0, &jx, &jy);
                        acc += j0;
                    }
                    p_born[ix * G + iy] = acc;
                    sum_b += acc;
                }
            }
            double H_val = 0.0, mP = 1.0 / 64.0, mB = 1.0 / 64.0;
            double cov = 0.0, vP = 0.0, vB = 0.0;
            for (int c = 0; c < 64; c++) {
                p_born[c] /= sum_b;
                if (p_part[c] > 1e-12 && p_born[c] > 1e-12)
                    H_val += p_part[c] * log(p_part[c] / p_born[c]);
                double dP = p_part[c] - mP, dB = p_born[c] - mB;
                cov += dP * dB; vP += dP * dP; vB += dB * dB;
            }
            double r_corr = (vP > 0 && vB > 0) ? cov / sqrt(vP * vB) : 0.0;
            printf("   %6.2f |             %7.4f             |        %+7.4f       |   %.4fc\n",
                   t, H_val, r_corr, max_v);
        }
        if (step == N_STEPS) break;

        /* Advance particles by RK2 midpoint relativistic Dirac guiding law */
        for (int p = 0; p < N_PART; p++) {
            double x = px[p], y = py[p];
            double j0, jx, jy;
            eval_J(modes, M, t, x, y, &j0, &jx, &jy);
            double denom1 = wrong_law ? pow(j0 + 1e-9, 1.35) : (j0 + 1e-12);
            double vx1 = jx / denom1, vy1 = jy / denom1;
            if (!wrong_law) {
                double vm = hypot(vx1, vy1);
                if (vm > max_v) max_v = vm;
            }
            double xm = wrap2pi(x + 0.5 * dt * vx1);
            double ym = wrap2pi(y + 0.5 * dt * vy1);
            eval_J(modes, M, t + 0.5 * dt, xm, ym, &j0, &jx, &jy);
            double denom2 = wrong_law ? pow(j0 + 1e-9, 1.35) : (j0 + 1e-12);
            double vx2 = jx / denom2, vy2 = jy / denom2;
            /* Clamp wrong_law speed so particles don't blow up to infinity */
            if (wrong_law) {
                double vm = hypot(vx2, vy2);
                if (vm > 2.0) { vx2 *= 2.0 / vm; vy2 *= 2.0 / vm; }
                if (vm > max_v) max_v = fmin(vm, 2.0);
            }
            px[p] = wrap2pi(x + dt * vx2);
            py[p] = wrap2pi(y + dt * vy2);
        }
    }

    free(px); free(py);
}

int main(void) {
    printf("=========================================================================================\n");
    printf("FRONTIER #1B: VALENTINI QUANTUM EQUILIBRIUM RELAXATION (RELATIVISTIC DIRAC H-THEOREM)\n");
    printf("All particles start in WRONG non-Born quadrant [0, pi]^2 (0%% in other 75%% of cavity!)\n");
    printf("=========================================================================================\n");

    run_relaxation_test("TEST 1: Chaotic Relativistic Dirac Superposition (Exact Bohm-Dirac Law)", 16, 0, 20261216ULL);
    run_relaxation_test("TEST 2: Honest Control — Simple Integrable State (Only 2 Modes)",          2, 0, 20261216ULL);
    run_relaxation_test("TEST 3: Falsification Control — Wrong Non-Conserving Velocity Law",    16, 1, 20261216ULL);
    return 0;
}
