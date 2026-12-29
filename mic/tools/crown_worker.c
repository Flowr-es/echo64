/* SPDX-License-Identifier: GPL-2.0-only */
/* Optional high-coupling AEC worker for a separate capture process. No device I/O.
 * One control byte, then 320 interleaved S16_LE tuples (mic0..3, render).
 * Reply with one status byte and 320 S16_LE samples. */
#include "../echo_mic_crown.h"
#include <stdio.h>
#include <string.h>

#if __BYTE_ORDER__ != __ORDER_LITTLE_ENDIAN__
#error "The worker PCM pipe requires a little-endian build"
#endif
enum { N = CROWN_FRAMES, M = CROWN_CHANNELS, HOLD = 1, FAINT = 16 * 16 };
enum { FILTERED, BYPASS, RELEARN };
_Static_assert(N == 320 && M == 4, "unexpected crown geometry");

static int run(echo_mic_crown_t *aec) {
    int16_t block[N * (M+1)], mics[N*M], ref[N], mean[N], mono[N];
    unsigned bad = 0;
    if (fwrite("AEC4", 1, 4, stdout) != 4 || fflush(stdout))
        return 1;
    for (;;) {
        int ctrl = getchar();
        if (ctrl == EOF)
            return ferror(stdin) ? 2 : 0;
        if ((ctrl & ~HOLD) || fread(block, 1, sizeof(block), stdin) != sizeof(block))
            return 2;
        for (int i = 0; i < N; i++) {
            int sum = 0;
            for (int m = 0; m < M; m++) {
                mics[i*M+m] = block[i*(M+1)+m];
                sum += mics[i*M+m];
            }
            mean[i] = (int16_t)(sum / M);
            ref[i] = block[i*(M+1)+M];
        }
        unsigned flags = (ctrl & HOLD) ? CROWN_FREEZE : 0;
        if (echo_mic_crown_process(aec, mics, ref, flags, mono) != 0)
            return 3;

        /* An old echo estimate can add energy after a timing jump. Pass the
         * fixed mix for that block. Require persistent growth before losing
         * the room estimate. Allow for quantization near digital silence.
         * Below -66 dBFS growth says nothing about the room: in a quiet pause
         * after a loud word the last steps of a good estimate are enough. */
        int64_t in = 0, out = 0;
        for (int i = 0; i < N; i++) {
            in += (int64_t)mean[i] * mean[i];
            out += (int64_t)mono[i] * mono[i];
        }
        int status = FILTERED;
        if (4 * out > 5 * in + 4 * N) {
            memcpy(mono, mean, sizeof(mono));
            status = BYPASS;
            if ((ctrl & HOLD) || out < FAINT * N) {
                bad = 0;
            } else if (++bad >= 3) {
                echo_mic_crown_reset(aec);
                status = RELEARN;
                bad = 0;
            }
        } else {
            bad = 0;
        }
        if (putchar(status) == EOF || fwrite(mono, 1, sizeof(mono), stdout) != sizeof(mono) ||
            fflush(stdout))
            return 4;
    }
}

int main(void) {
    echo_mic_crown_t *aec = echo_mic_crown_create();
    if (!aec)
        return 1;
    int rc = run(aec);
    echo_mic_crown_destroy(aec);
    return rc;
}
