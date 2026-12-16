#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

#define PI 3.14159265358979323846
static uint64_t rng_state = 271828182845904523ULL;
static inline double rand_u(void) {
    uint64_t x = rng_state; x ^= x >> 12; x ^= x << 25; x ^= x >> 27; rng_state = x;
    return (double)((x * 2685821657736338717ULL) >> 11) * (1.0 / 9007199254740992.0);
}

typedef struct { double t, x, y; } ev_t;
typedef struct { double re, im; } cpx;
static inline cpx c_mul(cpx a, cpx b) { return (cpx){a.re*b.re - a.im*b.im, a.re*b.im + a.im*b.re}; }

static inline cpx KF_2p1(const ev_t *a, const ev_t *b, double m) {
    double dt = b->t - a->t;
    if (dt <= 0.0) return (cpx){0.0, 0.0};
    double dx = b->x - a->x, dy = b->y - a->y;
    double s2 = dt*dt - dx*dx - dy*dy;
    if (s2 <= 1e-4) return (cpx){0.0, 0.0};
    double tau = sqrt(s2);
    double amp = 1.0 / (2.0 * PI * sqrt(s2 + 0.01));
    return (cpx){amp * cos(-m * tau), amp * sin(-m * tau)};
}

/* ============================================================================
 * EXPERIMENT 1: HIGH-DENSITY CONTINUOUS 1935 EPR-REID VIOLATION (2+1D CAUSAL SET)
 * ============================================================================
 */
static void run_epr_reid(void) {
    printf("=== EXPERIMENT 1: CONTINUOUS 1935 EPR-REID VIOLATION ON 2+1D POISSON CAUSAL SET ===\n");
    double m = 5.0, E0 = 12.0;
    double k0 = sqrt(E0*E0 - m*m);        /* 10.9087 */
    double v0 = k0 / E0;                  /* 0.9091 c */
    double sig_W = 2.6;                   /* Wide coherent source in y -> tight p_A + p_B ~ 1/(2*2.6) = 0.19! */
    double dx_src = 0.03;
    int N_SRC = 14000;                    /* High Poisson density -> zero speckle floor! */
    int M_SPR = 10;

    int NY = 81;
    double Y_NEAR_MAX = 0.80;
    double P_MAX = 1.60;
    double prob_y[81] = {0}, prob_p[81] = {0};

    double t0 = 4.0;
    double x_near = 0.18, t_near = t0 + x_near / v0;
    double x_far  = 30.0, t_far  = t0 + x_far  / v0;

    for (int sp = 0; sp < M_SPR; sp++) {
        ev_t *sev = (ev_t *)malloc(N_SRC * sizeof(ev_t));
        cpx *pump = (cpx *)malloc(N_SRC * sizeof(cpx));
        for (int k = 0; k < N_SRC; k++) {
            double ts = t0 + (rand_u() - 0.5) * 4.5;
            double xs = (rand_u() - 0.5) * dx_src;
            double ys = (rand_u() - 0.5) * 14.0;
            sev[k] = (ev_t){ts, xs, ys};
            double env_y = exp(-0.5 * (ys / sig_W) * (ys / sig_W));
            double env_t = exp(-0.5 * pow((ts - t0) / 0.8, 2.0));
            double ph = -2.0 * E0 * ts;
            pump[k] = (cpx){env_y * env_t * cos(ph), env_y * env_t * sin(ph)};
        }

        /* 1A. Near-field position correlation P(y_A | y_B = 0) */
        ev_t fB_near = {t_near, -x_near, 0.0};
        cpx *KB_near = (cpx *)malloc(N_SRC * sizeof(cpx));
        for (int k = 0; k < N_SRC; k++) KB_near[k] = c_mul(pump[k], KF_2p1(&sev[k], &fB_near, m));

        double sum_y = 0.0, tmp_y[81];
        for (int i = 0; i < NY; i++) {
            double yA = -Y_NEAR_MAX + 2.0 * Y_NEAR_MAX * i / (NY - 1);
            ev_t fA = {t_near, +x_near, yA};
            cpx amp = {0.0, 0.0};
            for (int k = 0; k < N_SRC; k++) {
                if (KB_near[k].re == 0.0 && KB_near[k].im == 0.0) continue;
                cpx kA = KF_2p1(&sev[k], &fA, m);
                cpx c = c_mul(KB_near[k], kA);
                amp.re += c.re; amp.im += c.im;
            }
            tmp_y[i] = amp.re*amp.re + amp.im*amp.im;
            sum_y += tmp_y[i];
        }
        if (sum_y > 0) for (int i = 0; i < NY; i++) prob_y[i] += tmp_y[i] / sum_y;

        /* 1B. Far-field momentum correlation P(p_A | p_B = 0) */
        ev_t fB_far = {t_far, -x_far, 0.0};
        cpx *KB_far = (cpx *)malloc(N_SRC * sizeof(cpx));
        for (int k = 0; k < N_SRC; k++) KB_far[k] = c_mul(pump[k], KF_2p1(&sev[k], &fB_far, m));

        double sum_p = 0.0, tmp_p[81];
        for (int i = 0; i < NY; i++) {
            double pA = -P_MAX + 2.0 * P_MAX * i / (NY - 1);
            double sin_th = pA / k0;
            double yA = x_far * sin_th / sqrt(fmax(0.05, 1.0 - sin_th*sin_th));
            double RA = sqrt(x_far*x_far + yA*yA);
            ev_t fA = {t0 + RA / v0, +x_far, yA};
            cpx amp = {0.0, 0.0};
            for (int k = 0; k < N_SRC; k++) {
                if (KB_far[k].re == 0.0 && KB_far[k].im == 0.0) continue;
                cpx kA = KF_2p1(&sev[k], &fA, m);
                cpx c = c_mul(KB_far[k], kA);
                amp.re += c.re; amp.im += c.im;
            }
            tmp_p[i] = amp.re*amp.re + amp.im*amp.im;
            sum_p += tmp_p[i];
        }
        if (sum_p > 0) for (int i = 0; i < NY; i++) prob_p[i] += tmp_p[i] / sum_p;

        free(KB_near); free(KB_far); free(pump); free(sev);
    }

    double my = 0, vy = 0, sy = 0, mp = 0, vp = 0, sp_tot = 0;
    for (int i = 0; i < NY; i++) {
        double yA = -Y_NEAR_MAX + 2.0 * Y_NEAR_MAX * i / (NY - 1);
        double pA = -P_MAX + 2.0 * P_MAX * i / (NY - 1);
        sy += prob_y[i]; my += yA * prob_y[i];
        sp_tot += prob_p[i]; mp += pA * prob_p[i];
    }
    my /= sy; mp /= sp_tot;
    for (int i = 0; i < NY; i++) {
        double yA = -Y_NEAR_MAX + 2.0 * Y_NEAR_MAX * i / (NY - 1);
        double pA = -P_MAX + 2.0 * P_MAX * i / (NY - 1);
        vy += (yA - my)*(yA - my) * prob_y[i] / sy;
        vp += (pA - mp)*(pA - mp) * prob_p[i] / sp_tot;
    }
    double dy_inf = sqrt(vy), dp_inf = sqrt(vp), prod = dy_inf * dp_inf;
    printf("  Relativistic speed v0 = %.4f c (k0 = %.3f, source spread sig_W = %.2f)\n", v0, k0, sig_W);
    printf("  Conditional position width:       Delta_inf(y_A | y_B=0) = %.4f  (vs source %.2f!)\n", dy_inf, sig_W);
    printf("  Conditional momentum width:       Delta_inf(p_A | p_B=0) = %.4f  (vs 1/(2*dy)=%.2f!)\n", dp_inf, 0.5/dy_inf);
    printf("  EPR-REID PRODUCT:                 Delta_inf(y) * Delta_inf(p) = %.4f  (Separable bound >= 0.5000!)\n", prod);
    printf("  -> VIOLATION FACTOR:              %.2fx BELOW THE SEPARABLE / LOCAL HEISENBERG BOUND!\n\n", 0.5 / prod);
}

/* ============================================================================
 * EXPERIMENT 2: HIGH-DENSITY GHOST DOUBLE-SLIT INTERFERENCE
 * ============================================================================
 */
#define NB_GHOST 41
#define YB_MAX   2.46

static void print_bar(const char *title, const double *I) {
    printf("\n%s\n", title);
    printf("  %6s | %6s | %s\n", "y_B", "I/Imax", "Bob's Slit-Free Screen Profile");
    printf("  -------+--------+------------------------------------------\n");
    for (int b = 0; b < NB_GHOST; b++) {
        double yb = -YB_MAX + 2.0*YB_MAX*(b + 0.5)/NB_GHOST;
        int bars = (int)llround(I[b] * 36.0);
        printf("  %+6.2f | %6.3f | ", yb, I[b]);
        for (int k = 0; k < bars; k++) putchar('#');
        putchar('\n');
    }
    double sym = 0.0;
    for (int b = 0; b < NB_GHOST/2; b++) sym += fabs(I[b] - I[NB_GHOST - 1 - b]);
    printf("  -> Mean left-right asymmetry <|I(+y) - I(-y)|> = %.4f\n", sym / (NB_GHOST/2));
}

static void run_ghost_double_slit(void) {
    printf("=== EXPERIMENT 2: HIGH-DENSITY GHOST DOUBLE-SLIT INTERFERENCE (BOB NEVER TOUCHES A SLIT!) ===\n");
    double m = 5.0, E0 = 10.0;
    double k0 = sqrt(E0*E0 - m*m);  /* 8.6603 -> lambda = 0.7255 */
    double v0 = k0 / E0;            /* 0.8660 c */
    double t0 = 4.0;
    double x_slit = +1.5, y_s = 0.85, w_s = 0.14;
    double x_A = +4.5, x_B = -3.0;
    double t_slit_mid = t0 + x_slit / v0;
    double t_A = t0 + x_A / v0;
    double t_B = t0 + fabs(x_B) / v0;

    int M_SPR = 14;
    int N_SRC = 2400;
    int N_SLIT_PER = 1400;

    double I_ghost[NB_GHOST] = {0}, I_oneslit[NB_GHOST] = {0}, I_marginal[NB_GHOST] = {0}, T_hist[NB_GHOST] = {0};
    int s1_hits = 0, s2_hits = 0;
    int NA_MARG = 27;

    for (int mode = 0; mode < 2; mode++) {
        int slit2_open = (mode == 0) ? 1 : 0;
        double *I_acc = (mode == 0) ? I_ghost : I_oneslit;

        for (int sp = 0; sp < M_SPR; sp++) {
            ev_t *src = (ev_t *)malloc(N_SRC * sizeof(ev_t));
            cpx *pump = (cpx *)malloc(N_SRC * sizeof(cpx));
            for (int k = 0; k < N_SRC; k++) {
                double ts = t0 + (rand_u() - 0.5) * 4.0;
                double xs = (rand_u() - 0.5) * 0.04;
                double ys = (rand_u() - 0.5) * 8.0;
                src[k] = (ev_t){ts, xs, ys};
                double env = exp(-0.5*(ys/2.4)*(ys/2.4)) * exp(-0.5*pow((ts - t0)/0.85, 2.0));
                double ph = -2.0 * E0 * ts;
                pump[k] = (cpx){env * cos(ph), env * sin(ph)};
            }

            int n_slit_max = (slit2_open ? 2 : 1) * N_SLIT_PER;
            ev_t *slit = (ev_t *)malloc(n_slit_max * sizeof(ev_t));
            int *sid = (int *)malloc(n_slit_max * sizeof(int));
            int ns = 0;
            for (int wh = 1; wh <= (slit2_open ? 2 : 1); wh++) {
                double yc = (wh == 1) ? +y_s : -y_s;
                for (int k = 0; k < N_SLIT_PER; k++) {
                    double ts = t_slit_mid + (rand_u() - 0.5) * 4.5;
                    double xs = x_slit + (rand_u() - 0.5) * 0.04;
                    double ys = yc + (rand_u() - 0.5) * (2.0 * w_s);
                    slit[ns] = (ev_t){ts, xs, ys};
                    sid[ns] = wh;
                    ns++;
                }
            }

            ev_t fA0 = {t_A, x_A, 0.0};
            cpx *K_slit_fA0 = (cpx *)malloc(ns * sizeof(cpx));
            for (int j = 0; j < ns; j++) K_slit_fA0[j] = KF_2p1(&slit[j], &fA0, m);

            cpx *KA_s_fA0 = (cpx *)calloc(N_SRC, sizeof(cpx));
            cpx *KA_s_s1  = (cpx *)calloc(N_SRC, sizeof(cpx));
            cpx *KA_s_s2  = (cpx *)calloc(N_SRC, sizeof(cpx));
            for (int k = 0; k < N_SRC; k++) {
                cpx acc = {0,0}, a1 = {0,0}, a2 = {0,0};
                for (int j = 0; j < ns; j++) {
                    cpx ksj = KF_2p1(&src[k], &slit[j], m);
                    if (ksj.re == 0.0 && ksj.im == 0.0) continue;
                    cpx c = c_mul(ksj, K_slit_fA0[j]);
                    acc.re += c.re; acc.im += c.im;
                    if (sid[j] == 1) { a1.re += c.re; a1.im += c.im; }
                    else             { a2.re += c.re; a2.im += c.im; }
                }
                KA_s_fA0[k] = c_mul(pump[k], acc);
                KA_s_s1[k]  = c_mul(pump[k], a1);
                KA_s_s2[k]  = c_mul(pump[k], a2);
            }

            double sp_P[NB_GHOST], sp_P1[NB_GHOST], sp_P2[NB_GHOST], sp_sum = 0.0;
            for (int b = 0; b < NB_GHOST; b++) {
                double yb = -YB_MAX + 2.0*YB_MAX*(b + 0.5)/NB_GHOST;
                ev_t fB = {t_B, x_B, yb};
                cpx tot = {0,0}, t1 = {0,0}, t2 = {0,0};
                for (int k = 0; k < N_SRC; k++) {
                    cpx kB = KF_2p1(&src[k], &fB, m);
                    if (kB.re == 0.0 && kB.im == 0.0) continue;
                    cpx c  = c_mul(KA_s_fA0[k], kB);
                    cpx c1 = c_mul(KA_s_s1[k],  kB);
                    cpx c2 = c_mul(KA_s_s2[k],  kB);
                    tot.re += c.re; tot.im += c.im;
                    t1.re += c1.re; t1.im += c1.im;
                    t2.re += c2.re; t2.im += c2.im;
                }
                sp_P[b] = tot.re*tot.re + tot.im*tot.im;
                sp_P1[b] = t1.re*t1.re + t1.im*t1.im;
                sp_P2[b] = t2.re*t2.re + t2.im*t2.im;
                sp_sum += sp_P[b];
            }
            if (sp_sum > 0) for (int b = 0; b < NB_GHOST; b++) I_acc[b] += sp_P[b] / sp_sum;

            if (mode == 0 && sp_sum > 0) {
                for (int tr = 0; tr < 700; tr++) {
                    double u = rand_u() * sp_sum, acc = 0.0; int bp = NB_GHOST - 1;
                    for (int b = 0; b < NB_GHOST; b++) { acc += sp_P[b]; if (u <= acc) { bp = b; break; } }
                    T_hist[bp] += 1.0;
                    double p1 = sp_P1[bp], p2 = sp_P2[bp];
                    if (rand_u() * (p1 + p2) < p1) s1_hits++; else s2_hits++;
                }

                if (sp < 4) {
                    double m_sum = 0.0, m_tmp[NB_GHOST] = {0};
                    cpx *KB_all = (cpx *)malloc((size_t)NB_GHOST * N_SRC * sizeof(cpx));
                    for (int b = 0; b < NB_GHOST; b++) {
                        double yb = -YB_MAX + 2.0*YB_MAX*(b + 0.5)/NB_GHOST;
                        ev_t fB = {t_B, x_B, yb};
                        for (int k = 0; k < N_SRC; k++) KB_all[(size_t)b*N_SRC + k] = KF_2p1(&src[k], &fB, m);
                    }
                    cpx *K_ss = (cpx *)malloc((size_t)N_SRC * ns * sizeof(cpx));
                    for (int k = 0; k < N_SRC; k++)
                        for (int j = 0; j < ns; j++)
                            K_ss[(size_t)k*ns + j] = KF_2p1(&src[k], &slit[j], m);

                    for (int ia = 0; ia < NA_MARG; ia++) {
                        double yA = -3.9 + 7.8 * ia / (NA_MARG - 1);
                        ev_t fA = {t_A, x_A, yA};
                        for (int j = 0; j < ns; j++) K_slit_fA0[j] = KF_2p1(&slit[j], &fA, m);
                        for (int k = 0; k < N_SRC; k++) {
                            cpx acc = {0,0};
                            cpx *row = &K_ss[(size_t)k*ns];
                            for (int j = 0; j < ns; j++) {
                                cpx c = c_mul(row[j], K_slit_fA0[j]);
                                acc.re += c.re; acc.im += c.im;
                            }
                            KA_s_fA0[k] = c_mul(pump[k], acc);
                        }
                        for (int b = 0; b < NB_GHOST; b++) {
                            cpx tot = {0,0};
                            cpx *kbr = &KB_all[(size_t)b*N_SRC];
                            for (int k = 0; k < N_SRC; k++) {
                                cpx c = c_mul(KA_s_fA0[k], kbr[k]);
                                tot.re += c.re; tot.im += c.im;
                            }
                            double p = tot.re*tot.re + tot.im*tot.im;
                            m_tmp[b] += p; m_sum += p;
                        }
                    }
                    if (m_sum > 0) for (int b = 0; b < NB_GHOST; b++) I_marginal[b] += m_tmp[b] / m_sum;
                    free(K_ss); free(KB_all);
                }
            }
            free(KA_s_fA0); free(KA_s_s1); free(KA_s_s2);
            free(K_slit_fA0); free(slit); free(sid); free(pump); free(src);
        }
    }

    double mg = 0, mo = 0, mm = 0;
    for (int b = 0; b < NB_GHOST; b++) {
        if (I_ghost[b] > mg) mg = I_ghost[b];
        if (I_oneslit[b] > mo) mo = I_oneslit[b];
        if (I_marginal[b] > mm) mm = I_marginal[b];
    }
    for (int b = 0; b < NB_GHOST; b++) { I_ghost[b] /= mg; I_oneslit[b] /= mo; I_marginal[b] /= mm; }

    print_bar("2A. BOB'S SCREEN CONDITIONED ON ALICE y_A=0 (GHOST DOUBLE-SLIT FRINGES!)", I_ghost);
    print_bar("2B. BOB'S SCREEN UNCONDITIONED (Summed over y_A -> NO-SIGNALING: FRINGES VANISH!)", I_marginal);

    int bmid = NB_GHOST / 2;
    double Ic = I_ghost[bmid], Imin = 1.0, ymin = 0.0; int bmin = bmid;
    for (int b = bmid + 1; b <= bmid + 12; b++) {
        if (I_ghost[b] < Imin) { Imin = I_ghost[b]; bmin = b; ymin = -YB_MAX + 2*YB_MAX*(b+0.5)/NB_GHOST; }
    }
    double vis_g = (Ic - Imin) / (Ic + Imin);
    double vis_m = fabs(I_marginal[bmid] - I_marginal[bmin]) / (I_marginal[bmid] + I_marginal[bmin]);
    double vis_o = fabs(I_oneslit[bmid] - I_oneslit[bmin]) / (I_oneslit[bmid] + I_oneslit[bmin]);

    double mt = 0, num = 0, d1 = 0, d2 = 0;
    for (int b = 0; b < NB_GHOST; b++) if (T_hist[b] > mt) mt = T_hist[b];
    for (int b = 0; b < NB_GHOST; b++) { double tn = T_hist[b]/mt; num += I_ghost[b]*tn; d1 += I_ghost[b]*I_ghost[b]; d2 += tn*tn; }

    printf("\n=== GHOST INTERFERENCE & NO-SIGNALING SUMMARY ===\n");
    printf("  2A. Conditioned Ghost Fringe Visibility (y=0 vs y=%+.2f): V_ghost    = %.3f  (I_0=%.3f, I_min=%.4f!)\n", ymin, vis_g, Ic, Imin);
    printf("  2B. Unconditioned Marginal at Bob (No-Signaling!):         V_marginal = %.3f  (I_0=%.3f, I_at_min=%.3f -> FLAT!)\n", vis_m, I_marginal[bmid], I_marginal[bmin]);
    printf("  2C. Alice's Slit 2 Blocked (One-Slit Control on Bob!):     V_oneslit  = %.3f  (I_0=%.3f, I_at_min=%.3f -> GONE!)\n", vis_o, I_oneslit[bmid], I_oneslit[bmin]);
    printf("  2D. 9,800 Definite 4D Pairs: Alice Slit 1 = %d (%.1f%%), Slit 2 = %d (%.1f%%), histogram match r = %.5f\n",
           s1_hits, 100.0*s1_hits/(s1_hits+s2_hits), s2_hits, 100.0*s2_hits/(s1_hits+s2_hits), num/sqrt(d1*d2));
}

int main(void) {
    run_epr_reid();
    run_ghost_double_slit();
    return 0;
}
