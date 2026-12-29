/* SPDX-License-Identifier: GPL-2.0-only */
/* Four-microphone front end for 16 kHz Show 8 (1st gen) capture hosts. */
#include "echo_mic_crown.h"
#include "flushlock/common.h"
#include "flushlock/fft.c"

#define FL_HOP 160
#define FL_AEC_MICS CROWN_CHANNELS
/* Optional profile for a hot mic signal relative to the render tap.
 * Change the Kalman filter's working scale only, never the PCM gain. */
#ifdef CROWN_HIGH_COUPLING
#define FL_AEC_PLIN 18  /* 180 ms at 10 ms per partition */
#define CROWN_MIC_SCALE (32768.0 * 8)
#else
#define CROWN_MIC_SCALE 32768.0
#endif
#include "flushlock/aec.c"

enum { N = CROWN_FRAMES, M = CROWN_CHANNELS, SPAN = 10, EDGE = SPAN + 1, FADE = 64 };
_Static_assert(N == 2 * FL_HOP, "two filter hops per block");

typedef struct {
    float delay[M], candidate[M], history[M][EDGE];
    unsigned votes, missed;
    bool locked;
} beam_t;

struct echo_mic_crown {
    FLAEC aec;
    beam_t beam;
    bool has_ref, muted;
    double mic[N * M], ref[N], clean[N * M], echo[N * M];
    float x[M][N];
};

void echo_mic_crown_reset(echo_mic_crown_t *s) {
    memset(s, 0, sizeof(*s));
    fl_aec_init(&s->aec, false);
}

echo_mic_crown_t *echo_mic_crown_create(void) {
    echo_mic_crown_t *s = malloc(sizeof(*s));
    if (s)
        echo_mic_crown_reset(s);
    return s;
}

void echo_mic_crown_destroy(echo_mic_crown_t *s) {
    free(s);
}

/* Correlate a two-sample difference over a common window for every lag.
 * Use a parabolic peak fit to avoid rounding delays to whole samples. */
static bool pair_lag(const float *a, const float *b, float scale, float *lag, float *quality) {
    float corr[2 * EDGE + 1];
    int best = 0;
    for (int j = 0; j <= 2 * EDGE; j++) {
        float sum = 0;
        for (int k = EDGE; k < N - EDGE; k++)
            sum += a[k] * b[k + j - EDGE];
        corr[j] = sum;
        if (sum > corr[best])
            best = j;
    }
    if (best == 0 || best == 2 * EDGE)
        return false;
    float l = corr[best - 1], top = corr[best], r = corr[best + 1];
    float curve = 2 * top - l - r;
    if (top <= 0 || curve <= 0.025f * top)
        return false;
    *quality = fminf(1, top * scale);
    *lag = best - EDGE + 0.5f * (r - l) / curve;
    return *quality >= 0.24f;
}

/* Least squares on the complete four-node graph. Reject inconsistent peaks
 * instead of following a single reflection or a failed capsule. */
static bool locate(echo_mic_crown_t *s, float *d) {
    float norm[M], lag[M][M], confidence = 0;
    for (int m = 0; m < M; m++) {
        float power = 0;
        for (int i = 2; i < N; i++) {
            float v = (float)(s->clean[M*i+m] - s->clean[M*(i-2)+m]);
            s->x[m][i] = v;
            if (i >= EDGE && i < N - EDGE)
                power += v * v;
        }
        if (power < N * 4)
            return false;
        norm[m] = 1 / sqrtf(power);
    }
    for (int i = 0; i < M; i++) {
        for (int j = i + 1; j < M; j++) {
            float q;
            if (!pair_lag(s->x[i], s->x[j], norm[i] * norm[j], &lag[i][j], &q))
                return false;
            confidence += q;
            d[i] -= lag[i][j] / M;
            d[j] += lag[i][j] / M;
        }
    }
    if (confidence < 2.4f)
        return false;
    float latest = d[0];
    for (int i = 0; i < M; i++) {
        latest = fmaxf(latest, d[i]);
        for (int j = i + 1; j < M; j++)
            if (fabsf(d[j] - d[i] - lag[i][j]) > 0.60f)
                return false;
    }
    for (int i = 0; i < M; i++) {
        d[i] = latest - d[i];
        if (d[i] > SPAN)
            return false;
    }
    return true;
}

static bool close_to(const float *a, const float *b) {
    for (int i = 0; i < M; i++)
        if (fabsf(a[i] - b[i]) > 0.75f)
            return false;
    return true;
}

static void track(echo_mic_crown_t *s) {
    beam_t *b = &s->beam;
    float d[M] = {0};
    bool ok = locate(s, d);
    if (ok && b->locked && close_to(d, b->delay)) {
        b->votes = b->missed = 0;
        for (int i = 0; i < M; i++)
            b->delay[i] += 0.15f * (d[i] - b->delay[i]);
        return;
    }
    if (!ok) {
        b->votes = 0;
    } else {
        if (!b->votes || !close_to(d, b->candidate)) {
            memcpy(b->candidate, d, sizeof(d));
            b->votes = 1;
        } else {
            b->votes++;
            for (int i = 0; i < M; i++)
                b->candidate[i] += (d[i] - b->candidate[i]) / b->votes;
        }
        if (b->votes >= (b->locked ? 3u : 2u)) {
            memcpy(b->delay, b->candidate, sizeof(d));
            b->locked = true;
            b->votes = b->missed = 0;
            return;
        }
    }
    if (b->locked && ++b->missed >= 12) {
        b->locked = false;
        memset(b->delay, 0, sizeof(d));
    }
}

static float sample(const echo_mic_crown_t *s, int m, int i) {
    return i < 0 ? s->beam.history[m][EDGE+i] : (float)s->clean[M*i+m];
}

static float mix(const echo_mic_crown_t *s, const float *d, int i) {
    float acc = 0;
    for (int m = 0; m < M; m++) {
        int j = i - (int)d[m];
        float f = d[m] - (int)d[m];
        acc += sample(s, m, j) * (1 - f) + sample(s, m, j - 1) * f;
    }
    return acc / M;
}

int echo_mic_crown_process(echo_mic_crown_t *s, const int16_t *mics,
                           const int16_t *ref, unsigned flags, int16_t *mono) {
    if (!mono)
        return -1;
    memset(mono, 0, N * sizeof(*mono));
    if (!s)
        return -1;
    if (flags & CROWN_MUTED) {
        if (!s->muted)
            echo_mic_crown_reset(s);
        s->muted = true;
        return 0;
    }
    if (!mics) {
        echo_mic_crown_reset(s);
        return -1;
    }
    if (s->has_ref != (ref != NULL))
        echo_mic_crown_reset(s);
    s->has_ref = ref != NULL;
    s->muted = false;
    unsigned alive = 0;
    for (int i = 0; i < N * M; i++) {
        s->mic[i] = mics[i] / CROWN_MIC_SCALE;
        if (mics[i])
            alive |= 1u << (i % M);
    }
    if (!alive) {
        echo_mic_crown_reset(s);
        return 0;
    }
    bool playing = (flags & CROWN_PLAYING) != 0;
    if (ref) {
        for (int i = 0; i < N; i++)
            s->ref[i] = ref[i] / 32768.0;
        for (int i = 0; i < N; i += FL_HOP) {
            fl_aec_step(&s->aec, s->mic + i*M, s->ref + i, (flags & CROWN_FREEZE) != 0,
                        s->clean + i*M, s->echo + i*M);
            playing |= s->aec.silent_blks <= FL_AEC_PLIN + 3;
        }
    } else {
        memcpy(s->clean, s->mic, sizeof(s->mic));
    }
    /* Restore PCM units before applying the correlation floor. */
    for (int i = 0; i < N * M; i++)
        s->clean[i] *= CROWN_MIC_SCALE;

    beam_t *b = &s->beam;
    bool steer = (flags & CROWN_STEER) && !playing && alive == (1u << M) - 1;
    if (!steer)
        memset(b, 0, sizeof(*b));
    float prev[M];
    memcpy(prev, b->delay, sizeof(prev));
    if (steer)
        track(s);
    for (int i = 0; i < N; i++) {
        float v = mix(s, b->delay, i);
        if (i < FADE && steer) {
            float old = mix(s, prev, i);
            v = old + (v - old) * (i + 1) / FADE;
        }
        mono[i] = (int16_t)roundf(fmaxf(-32768, fminf(32767, v)));
    }
    if (steer)
        for (int m = 0; m < M; m++)
            for (int i = 0; i < EDGE; i++)
                b->history[m][i] = (float)s->clean[M*(N-EDGE+i)+m];
    return b->locked;
}
