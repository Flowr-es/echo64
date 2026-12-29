/* SPDX-License-Identifier: GPL-2.0-only */
/* Private to each translation unit. Include after common.h and fft.c.
 * The including translation unit supplies the channel count and may
 * override the number of linear partitions. */
#define FL_AEC_N      512
#define FL_AEC_K      (FL_AEC_N / 2 + 1) /* 257 */
#ifndef FL_AEC_PLIN
#define FL_AEC_PLIN   25                 /* 25 * 10 ms = 250 ms linear room echo tail */
#endif
#define FL_AEC_PNL    1                  /* 10 ms nonlinear direct speaker path */
#define FL_AEC_PTOT   (FL_AEC_PLIN + 2 * FL_AEC_PNL)

/* ---- Stage 1: Kalman PBFDAF + Volume-Invariant Physical Hammerstein NL-AEC ---- */
typedef struct {
    RealFFTPlan fft;
    real_t ref_win[FL_AEC_N];
    real_t even_win[FL_AEC_N];
    real_t odd_win[FL_AEC_N];
    double even_mean_ema;
    double odd_proj_num;
    double odd_proj_den;

    /* Ring-indexed reference spectra + cached power (avoids 57 KB/hop shift & 32 KB stack). */
    c64 X_lin[FL_AEC_PLIN][FL_AEC_K];
    c64 X_ev[FL_AEC_PNL][FL_AEC_K];
    c64 X_od[FL_AEC_PNL][FL_AEC_K];
    real_t X_lin_abs2[FL_AEC_PLIN][FL_AEC_K];
    real_t X_ev_abs2[FL_AEC_PNL][FL_AEC_K];
    real_t X_od_abs2[FL_AEC_PNL][FL_AEC_K];
    int lin_head;
    int nl_head;

    c64 H_shad[FL_AEC_MICS][FL_AEC_PTOT][FL_AEC_K];
    c64 H_main[FL_AEC_MICS][FL_AEC_PTOT][FL_AEC_K];
    real_t P_cov[FL_AEC_MICS][FL_AEC_PTOT][FL_AEC_K];
    real_t psi_s[FL_AEC_MICS][FL_AEC_K];

    double e_main_pwr[FL_AEC_MICS];
    double e_shad_pwr[FL_AEC_MICS];
    double y_pwr[FL_AEC_MICS];
    bool use_shad;
    bool p_seeded;
    bool nl_tanh; /* true on churro (soft-clipping tanh(2r)), false on cannoli (2r^3) */
    int seed_cnt;
    double seed_y;
    double seed_x;
    int64_t blk_cnt;
    int silent_blks;
} FLAEC;

static void fl_aec_clear_ref(FLAEC *a) {
    memset(a->ref_win, 0, sizeof(a->ref_win));
    memset(a->even_win, 0, sizeof(a->even_win));
    memset(a->odd_win, 0, sizeof(a->odd_win));
    memset(a->X_lin, 0, sizeof(a->X_lin));
    memset(a->X_ev, 0, sizeof(a->X_ev));
    memset(a->X_od, 0, sizeof(a->X_od));
    memset(a->X_lin_abs2, 0, sizeof(a->X_lin_abs2));
    memset(a->X_ev_abs2, 0, sizeof(a->X_ev_abs2));
    memset(a->X_od_abs2, 0, sizeof(a->X_od_abs2));
    a->lin_head = 0;
    a->nl_head = 0;
}

static void fl_aec_reset(FLAEC *a) {
    fl_aec_clear_ref(a);
    a->even_mean_ema = 0.0;
    a->odd_proj_num = 0.0;
    a->odd_proj_den = 1e-6;
    memset(a->H_shad, 0, sizeof(a->H_shad));
    memset(a->H_main, 0, sizeof(a->H_main));

    for (int m = 0; m < FL_AEC_MICS; m++) {
        for (int p = 0; p < FL_AEC_PLIN; p++) {
            /* A ~390 ms RT60 prior favors the direct path during startup;
             * auto-seeded from measured acoustic coupling on first loud echo. */
            real_t v = (real_t)(0.05 * pow(0.70, (double)p));
            for (int k = 0; k < FL_AEC_K; k++)
                a->P_cov[m][p][k] = v;
        }
        for (int p = 0; p < FL_AEC_PNL; p++) {
            real_t v = (real_t)(0.008 * pow(0.60, (double)p));
            for (int k = 0; k < FL_AEC_K; k++) {
                a->P_cov[m][FL_AEC_PLIN + p][k] = v;
                a->P_cov[m][FL_AEC_PLIN + FL_AEC_PNL + p][k] = v;
            }
        }
        for (int k = 0; k < FL_AEC_K; k++)
            a->psi_s[m][k] = 1e-10f;
        a->e_main_pwr[m] = 1e-10;
        a->e_shad_pwr[m] = 1e-10;
        a->y_pwr[m] = 1e-10;
    }
    a->use_shad = false;
    a->p_seeded = false;
    a->seed_cnt = 0;
    a->seed_y = 0.0;
    a->seed_x = 0.0;
    a->blk_cnt = 0;
    a->silent_blks = FL_AEC_PLIN + 4;
}

static void fl_aec_init(FLAEC *a, bool nl_tanh) {
    memset(a, 0, sizeof(*a));
    a->nl_tanh = nl_tanh;
    rfft_init(&a->fft, FL_AEC_N);
    fl_aec_reset(a);
}

static void fl_aec_step(FLAEC *a, const double *mics, const double *ref, bool freeze_adapt,
                        double *err_out, double *echo_out) {
    double ref_s2 = 0.0;
    for (int i = 0; i < FL_HOP; i++)
        ref_s2 += ref[i] * ref[i];
    double ref_rms = sqrt(ref_s2 / (double)FL_HOP);

    if (ref_rms < 1e-6) {
        if (a->silent_blks <= FL_AEC_PLIN + 4)
            a->silent_blks++;
        if (a->silent_blks > FL_AEC_PLIN + 3) {
            memcpy(err_out, mics, (size_t)(FL_HOP * FL_AEC_MICS) * sizeof(double));
            memset(echo_out, 0, (size_t)(FL_HOP * FL_AEC_MICS) * sizeof(double));
            return;
        }
    } else {
        if (a->silent_blks > FL_AEC_PLIN + 3)
            fl_aec_clear_ref(a);
        a->silent_blks = 0;
    }

    double even_blk[FL_HOP], odd_blk[FL_HOP];
    double m_ev = 0.0, m_or = 0.0, m_r2 = 0.0;
    for (int i = 0; i < FL_HOP; i++) {
        double r = clamp_d(ref[i], -1.0, 1.0);
        double re = r * r;
        double ro = a->nl_tanh ? tanh(2.0 * r) : (2.0 * r * re);
        m_ev += re;
        m_or += ro * r;
        m_r2 += re;
        even_blk[i] = re;
        odd_blk[i] = ro;
    }
    m_ev /= (double)FL_HOP;
    m_or /= (double)FL_HOP;
    m_r2 /= (double)FL_HOP;
    if (m_r2 > 1e-9) {
        a->even_mean_ema = 0.96 * a->even_mean_ema + 0.04 * m_ev;
        a->odd_proj_num = 0.98 * a->odd_proj_num + 0.02 * m_or;
        a->odd_proj_den = 0.98 * a->odd_proj_den + 0.02 * m_r2;
    }
    double beta = a->odd_proj_num / (a->odd_proj_den + 1e-7);

    const int keep = FL_AEC_N - FL_HOP;
    memmove(a->ref_win, a->ref_win + FL_HOP, (size_t)keep * sizeof(real_t));
    memmove(a->even_win, a->even_win + FL_HOP, (size_t)keep * sizeof(real_t));
    memmove(a->odd_win, a->odd_win + FL_HOP, (size_t)keep * sizeof(real_t));
    for (int i = 0; i < FL_HOP; i++) {
        a->ref_win[keep + i] = (real_t)ref[i];
        a->even_win[keep + i] = (real_t)(3.0 * (even_blk[i] - a->even_mean_ema));
        a->odd_win[keep + i] = (real_t)(3.0 * (odd_blk[i] - beta * ref[i]));
    }

    a->lin_head = (a->lin_head == 0) ? (FL_AEC_PLIN - 1) : (a->lin_head - 1);
    a->nl_head = (a->nl_head == 0) ? (FL_AEC_PNL - 1) : (a->nl_head - 1);
    rfft_forward(&a->fft, a->ref_win, a->X_lin[a->lin_head]);
    rfft_forward(&a->fft, a->even_win, a->X_ev[a->nl_head]);
    rfft_forward(&a->fft, a->odd_win, a->X_od[a->nl_head]);
    for (int k = 0; k < FL_AEC_K; k++) {
        a->X_lin_abs2[a->lin_head][k] = c64_abs2(a->X_lin[a->lin_head][k]);
        a->X_ev_abs2[a->nl_head][k] = c64_abs2(a->X_ev[a->nl_head][k]);
        a->X_od_abs2[a->nl_head][k] = c64_abs2(a->X_od[a->nl_head][k]);
    }

    const c64 *Xp_tbl[FL_AEC_PTOT];
    const real_t *Xa_tbl[FL_AEC_PTOT];
    for (int p = 0; p < FL_AEC_PLIN; p++) {
        int idx = a->lin_head + p;
        if (idx >= FL_AEC_PLIN)
            idx -= FL_AEC_PLIN;
        Xp_tbl[p] = a->X_lin[idx];
        Xa_tbl[p] = a->X_lin_abs2[idx];
    }
    for (int p = 0; p < FL_AEC_PNL; p++) {
        int idx = a->nl_head + p;
        if (idx >= FL_AEC_PNL)
            idx -= FL_AEC_PNL;
        Xp_tbl[FL_AEC_PLIN + p] = a->X_ev[idx];
        Xa_tbl[FL_AEC_PLIN + p] = a->X_ev_abs2[idx];
        Xp_tbl[FL_AEC_PLIN + FL_AEC_PNL + p] = a->X_od[idx];
        Xa_tbl[FL_AEC_PLIN + FL_AEC_PNL + p] = a->X_od_abs2[idx];
    }

    if (!freeze_adapt) {
        a->blk_cnt++;
        /* Seed P_cov from the measured mic-to-ref acoustic coupling over the first 50 ms of
         * loud playback (>= -30 dBFS) so convergence matches both 0 dB and +20 dB mic scales. */
        if (!a->p_seeded && m_r2 > 1e-3) {
            double y_tot = 0.0;
            for (int i = 0; i < FL_HOP * FL_AEC_MICS; i++)
                y_tot += mics[i] * mics[i];
            a->seed_y += y_tot / (double)(FL_HOP * FL_AEC_MICS);
            a->seed_x += m_r2;
            a->seed_cnt++;
            if (a->seed_cnt >= 5) {
                double g2 = clamp_d(a->seed_y / (a->seed_x + 1e-12), 5e-4, 0.15);
                double p0_lin = clamp_d(8.0 * g2, 0.006, 0.50);
                double p0_nl = p0_lin * 0.16;
                for (int m = 0; m < FL_AEC_MICS; m++) {
                    for (int p = 0; p < FL_AEC_PLIN; p++) {
                        real_t v = (real_t)(p0_lin * pow(0.70, (double)p));
                        for (int k = 0; k < FL_AEC_K; k++)
                            a->P_cov[m][p][k] = v;
                    }
                    for (int p = 0; p < FL_AEC_PNL; p++) {
                        real_t v = (real_t)(p0_nl * pow(0.60, (double)p));
                        for (int k = 0; k < FL_AEC_K; k++) {
                            a->P_cov[m][FL_AEC_PLIN + p][k] = v;
                            a->P_cov[m][FL_AEC_PLIN + FL_AEC_PNL + p][k] = v;
                        }
                    }
                }
                a->p_seeded = true;
            }
        }
    }
    const real_t A = 0.99998f, A2 = A * A, omA2 = 1.0f - A2, q_min = 1e-11f;
    const real_t alpha_s = 0.72f, omas = 1.0f - alpha_s;

    double e_sh[FL_AEC_MICS][FL_HOP], e_mn[FL_AEC_MICS][FL_HOP];
    double d_sh[FL_AEC_MICS][FL_HOP], d_mn[FL_AEC_MICS][FL_HOP];
    double tot_em = 0.0, tot_es = 0.0;

    for (int m = 0; m < FL_AEC_MICS; m++) {
        c64 D_s[FL_AEC_K], D_m[FL_AEC_K];
        memset(D_s, 0, sizeof(D_s));
        memset(D_m, 0, sizeof(D_m));
        for (int p = 0; p < FL_AEC_PTOT; p++) {
            const c64 *Hs = a->H_shad[m][p], *Hm = a->H_main[m][p], *Xp = Xp_tbl[p];
            int k = 0;
#if FL_NEON_F32
            for (; k + 4 <= FL_AEC_K; k += 4) {
                float32x4x2_t x = vld2q_f32(&Xp[k].r);
                float32x4x2_t hs = vld2q_f32(&Hs[k].r), hm = vld2q_f32(&Hm[k].r);
                float32x4x2_t ds = vld2q_f32(&D_s[k].r), dm = vld2q_f32(&D_m[k].r);
                ds.val[0] =
                    vmlsq_f32(vmlaq_f32(ds.val[0], hs.val[0], x.val[0]), hs.val[1], x.val[1]);
                ds.val[1] =
                    vmlaq_f32(vmlaq_f32(ds.val[1], hs.val[0], x.val[1]), hs.val[1], x.val[0]);
                dm.val[0] =
                    vmlsq_f32(vmlaq_f32(dm.val[0], hm.val[0], x.val[0]), hm.val[1], x.val[1]);
                dm.val[1] =
                    vmlaq_f32(vmlaq_f32(dm.val[1], hm.val[0], x.val[1]), hm.val[1], x.val[0]);
                vst2q_f32(&D_s[k].r, ds);
                vst2q_f32(&D_m[k].r, dm);
            }
#endif
            for (; k < FL_AEC_K; k++) {
                real_t xr = Xp[k].r, xi = Xp[k].i;
                D_s[k].r += Hs[k].r * xr - Hs[k].i * xi;
                D_s[k].i += Hs[k].r * xi + Hs[k].i * xr;
                D_m[k].r += Hm[k].r * xr - Hm[k].i * xi;
                D_m[k].i += Hm[k].r * xi + Hm[k].i * xr;
            }
        }
        real_t ds_td[FL_AEC_N], dm_td[FL_AEC_N];
        rfft_inverse(&a->fft, D_s, ds_td);
        rfft_inverse(&a->fft, D_m, dm_td);

        real_t e_pad[FL_AEC_N];
        memset(e_pad, 0, (size_t)keep * sizeof(real_t));
        double es_b = 0.0, em_b = 0.0, y_b = 0.0;
        for (int i = 0; i < FL_HOP; i++) {
            double ym = mics[i * FL_AEC_MICS + m];
            d_sh[m][i] = (double)ds_td[keep + i];
            d_mn[m][i] = (double)dm_td[keep + i];
            e_sh[m][i] = ym - d_sh[m][i];
            e_mn[m][i] = ym - d_mn[m][i];
            e_pad[keep + i] = (real_t)e_sh[m][i];
            es_b += e_sh[m][i] * e_sh[m][i];
            em_b += e_mn[m][i] * e_mn[m][i];
            y_b += ym * ym;
        }
        es_b /= (double)FL_HOP;
        em_b /= (double)FL_HOP;
        y_b /= (double)FL_HOP;
        tot_es += es_b;
        tot_em += em_b;

        if (freeze_adapt)
            continue;

        c64 E_s[FL_AEC_K];
        rfft_forward(&a->fft, e_pad, E_s);

        real_t P_pred[FL_AEC_PTOT][FL_AEC_K];
        real_t uncert[FL_AEC_K];
        memset(uncert, 0, sizeof(uncert));
        for (int p = 0; p < FL_AEC_PTOT; p++) {
            const c64 *Hp = a->H_shad[m][p];
            const real_t *Pc = a->P_cov[m][p], *Xa = Xa_tbl[p];
            for (int k = 0; k < FL_AEC_K; k++) {
                real_t pp = A2 * Pc[k] + omA2 * c64_abs2(Hp[k]) + q_min;
                P_pred[p][k] = pp;
                uncert[k] += pp * Xa[k];
            }
        }
        real_t inv_S[FL_AEC_K];
        for (int k = 0; k < FL_AEC_K; k++) {
            real_t e2 = c64_abs2(E_s[k]);
            a->psi_s[m][k] =
                (a->blk_cnt == 1) ? (0.5f * e2 + 1e-12f) : (alpha_s * a->psi_s[m][k] + omas * e2);
            real_t pe = a->psi_s[m][k] > 1e-14f ? a->psi_s[m][k] : 1e-14f;
            inv_S[k] = 1.0f / (uncert[k] + 2.0f * pe + 1e-14f);
        }

        for (int p = 0; p < FL_AEC_PTOT; p++) {
            c64 *Hp = a->H_shad[m][p];
            real_t *Pc = a->P_cov[m][p];
            const c64 *Xp = Xp_tbl[p];
            const real_t *Pp = P_pred[p], *Xa = Xa_tbl[p];
            bool do_con = (p < 3) || (((a->blk_cnt + p) & 3) == 0);
            c64 H_new[FL_AEC_K];
            c64 *Hd = do_con ? H_new : Hp;
            for (int k = 0; k < FL_AEC_K; k++) {
                real_t mu = Pp[k] * inv_S[k];
                Hd[k].r = Hp[k].r * A + (Xp[k].r * E_s[k].r + Xp[k].i * E_s[k].i) * mu;
                Hd[k].i = Hp[k].i * A + (Xp[k].r * E_s[k].i - Xp[k].i * E_s[k].r) * mu;
                real_t sh = 1.0f - 0.20f * mu * Xa[k];
                if (sh < 0.1f)
                    sh = 0.1f;
                if (sh > 1.0f)
                    sh = 1.0f;
                real_t pn = sh * Pp[k];
                Pc[k] = pn < 1e-9f ? 1e-9f : (pn > 1.0f ? 1.0f : pn);
            }
            if (do_con) {
                real_t h_td[FL_AEC_N];
                rfft_inverse(&a->fft, H_new, h_td);
                memset(h_td + FL_HOP, 0, (size_t)keep * sizeof(real_t));
                rfft_forward(&a->fft, h_td, Hp);
            }
        }
        a->e_main_pwr[m] = 0.90 * a->e_main_pwr[m] + 0.10 * em_b;
        a->e_shad_pwr[m] = 0.90 * a->e_shad_pwr[m] + 0.10 * es_b;
        a->y_pwr[m] = 0.90 * a->y_pwr[m] + 0.10 * y_b;
    }

    if (!freeze_adapt) {
        double sm_em = 0.0, sm_es = 0.0, sm_y = 0.0;
        for (int m = 0; m < FL_AEC_MICS; m++) {
            sm_em += a->e_main_pwr[m];
            sm_es += a->e_shad_pwr[m];
            sm_y += a->y_pwr[m];
        }
        if (sm_es < 0.98 * sm_em && sm_es < 0.85 * sm_y) {
            for (int m = 0; m < FL_AEC_MICS; m++) {
                memcpy(a->H_main[m], a->H_shad[m], sizeof(a->H_main[m]));
                a->e_main_pwr[m] = a->e_shad_pwr[m];
            }
        } else if (sm_es > 2.5 * sm_em && sm_em < 0.5 * sm_y) {
            for (int m = 0; m < FL_AEC_MICS; m++) {
                memcpy(a->H_shad[m], a->H_main[m], sizeof(a->H_shad[m]));
                a->e_shad_pwr[m] = a->e_main_pwr[m];
                for (int p = 0; p < FL_AEC_PTOT; p++)
                    for (int k = 0; k < FL_AEC_K; k++)
                        if (a->P_cov[m][p][k] > 1e-3f)
                            a->P_cov[m][p][k] = 1e-3f;
            }
        }
    }
    if (tot_es < 0.90 * tot_em)
        a->use_shad = true;
    else if (tot_em <= 0.98 * tot_es)
        a->use_shad = false;

    for (int i = 0; i < FL_HOP; i++) {
        for (int m = 0; m < FL_AEC_MICS; m++) {
            err_out[i * FL_AEC_MICS + m] = a->use_shad ? e_sh[m][i] : e_mn[m][i];
            echo_out[i * FL_AEC_MICS + m] = a->use_shad ? d_sh[m][i] : d_mn[m][i];
        }
    }
}
