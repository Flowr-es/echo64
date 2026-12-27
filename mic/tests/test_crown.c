/* SPDX-License-Identifier: GPL-2.0-only */
#include "../echo_mic_crown.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

enum { N = CROWN_FRAMES, M = CROWN_CHANNELS };
static int16_t input[N * M], ref[N], mono[N];
static uint32_t seed = 87;
static int noise(void) {
    seed = seed * 1664525u + 1013904223u;
    return (int)(seed >> 17) - 16384;
}

static double sq(double x) { return x * x; }

static void check_beam(echo_mic_crown_t *s) {
    static const int lag[M] = {4, 0, 6, 2};
    int16_t signal[N * 60 + 6];
    double before = 0, after = 0;
    for (unsigned i = 0; i < sizeof(signal) / sizeof(*signal); i++)
        signal[i] = noise();
    clock_t start = clock();
    for (int k = 0; k < 60; k++) {
        for (int i = 0; i < N; i++)
            for (int m = 0; m < M; m++)
                input[M*i+m] = signal[k*N+i+6-lag[m]] + noise()/32;
        int locked = echo_mic_crown_process(s, input, ref, CROWN_STEER, mono);
        assert(locked == (k > 0));
        if (k < 2)
            continue;
        for (int i = 0; i < N; i++) {
            double avg = 0;
            for (int m = 0; m < M; m++)
                avg += input[M*i+m] / 4.0;
            before += sq(avg - signal[k*N+i]);
            after += sq(mono[i] - signal[k*N+i]);
        }
    }
    printf("beam: %.1f dB waveform error reduction, %.3f ms/block\n",
           10 * log10(before/after), 1000.0 * (clock()-start) / CLOCKS_PER_SEC / 60);
    assert(after * 100 < before);
    assert(echo_mic_crown_process(s, input, ref, CROWN_STEER | CROWN_PLAYING, mono) == 0);
    assert(echo_mic_crown_process(s, input, ref, CROWN_STEER, mono) == 0);
    assert(echo_mic_crown_process(s, NULL, NULL, CROWN_MUTED, mono) == 0);
    for (int i = 0; i < N; i++)
        assert(mono[i] == 0);
    for (int i = 0; i < N*M; i++)
        input[i] = (i/M % 2) ? INT16_MAX : INT16_MIN;
    assert(echo_mic_crown_process(s, input, NULL, 0, mono) == 0);
    for (int i = 0; i < N; i++)
        assert(mono[i] == input[M*i]);
    assert(echo_mic_crown_process(s, NULL, NULL, 0, mono) == -1);
    for (int i = 0; i < N; i++)
        assert(mono[i] == 0);
    for (int k = 0; k < 80; k++) {
        for (int i = 0; i < N*M; i++)
            input[i] = noise();
        assert(!echo_mic_crown_process(s, input, NULL, CROWN_STEER, mono));
    }
}

static void check_echo(echo_mic_crown_t *s, int divisor) {
    int16_t history[4096] = {0}, near[N];
    double echo = 0, residual = 0, speech = 0, error = 0;
    echo_mic_crown_reset(s);
    clock_t start = clock();
    for (int k = 0; k < 320; k++) {
        for (int i = 0; i < N; i++) {
            int n = k*N+i;
            ref[i] = noise()/divisor;
            history[n % 4096] = ref[i];
            near[i] = k >= 250 ? (int16_t)(3400 * sin(0.083*n) + 850 * sin(0.247*n)) : 0;
            for (int m = 0; m < M; m++) {
                int dry = history[(4096+n-38-m)%4096]/3
                        + history[(4096+n-365-m)%4096]/6
                        - history[(4096+n-1531-m)%4096]/12;
                input[M*i+m] = dry + near[i];
            }
        }
        unsigned flags = CROWN_STEER | (k >= 250 ? CROWN_FREEZE : 0);
        assert(!echo_mic_crown_process(s, input, ref, flags, mono));
        for (int i = 0; i < N; i++) {
            if (k >= 250) {
                speech += sq(near[i]);
                error += sq(near[i] - mono[i]);
            } else if (k >= 190) {
                double avg = 0;
                for (int m = 0; m < M; m++)
                    avg += input[M*i+m] / 4.0;
                echo += sq(avg);
                residual += sq(mono[i]);
            }
        }
    }
    printf("AEC (1/%d): %.1f dB ERLE, %.1f dB double-talk SNR, %.3f ms/block\n",
           divisor, 10 * log10(echo/residual), 10 * log10(speech/error),
           1000.0 * (clock()-start) / CLOCKS_PER_SEC / 320);
    assert(echo > residual * 10);
    assert(speech > error * 10);
    memset(input, 0, sizeof(input));
    assert(!echo_mic_crown_process(s, input, ref, 0, mono));
    for (int i = 0; i < N; i++)
        assert(!mono[i]);
}

int main(void) {
    echo_mic_crown_t *s = echo_mic_crown_create();
    assert(s);
    check_beam(s);
    check_echo(s, 1);
    check_echo(s, 128);
    echo_mic_crown_destroy(s);
    return 0;
}
