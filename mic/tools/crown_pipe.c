/* SPDX-License-Identifier: GPL-2.0-only */
/* Optional stdio adapter. No ALSA, network, model or access to device state. */
#include "../echo_mic_crown.h"
#include <stdio.h>
#include <string.h>

enum { N = CROWN_FRAMES, M = CROWN_CHANNELS };

static int run(echo_mic_crown_t *s, unsigned flags) {
    uint8_t bytes[2*N*(M+1)];
    int16_t mics[N*M], ref[N], mono[N];
    for (;;) {
        size_t n = fread(bytes, 1, sizeof(bytes), stdin);
        if (ferror(stdin))
            return 2;
        if (n == 0)
            return 0;
        if (n != sizeof(bytes)) {
            fprintf(stderr, "partial 20 ms input block (%zu bytes)\n", n);
            return 2;
        }
        for (int i = 0; i < N; i++) {
            for (int j = 0; j <= M; j++) {
                int k = 2 * (i*(M+1) + j);
                int16_t v = (int16_t)(bytes[k] | ((uint16_t)bytes[k+1] << 8));
                if (j == M)
                    ref[i] = v;
                else
                    mics[i*M+j] = v;
            }
        }
        if (echo_mic_crown_process(s, mics, ref, flags, mono) < 0)
            return 3;
        for (int i = 0; i < N; i++) {
            bytes[2*i] = (uint8_t)mono[i];
            bytes[2*i+1] = (uint8_t)((uint16_t)mono[i] >> 8);
        }
        if (fwrite(bytes, 1, 2*N, stdout) != 2*N || fflush(stdout))
            return 4;
    }
}

int main(int argc, char **argv) {
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--steer"))) {
        fprintf(stderr, "usage: %s [--steer] < mics-and-ref.s16le > mono.s16le\n", argv[0]);
        return 1;
    }
    echo_mic_crown_t *s = echo_mic_crown_create();
    if (!s)
        return 3;
    int rc = run(s, argc == 2 ? CROWN_STEER : 0);
    echo_mic_crown_destroy(s);
    return rc;
}
