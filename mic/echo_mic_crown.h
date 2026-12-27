/* SPDX-License-Identifier: GPL-2.0-only */
#ifndef ECHO_MIC_CROWN_H
#define ECHO_MIC_CROWN_H

#include <stdint.h>

enum { CROWN_FRAMES = 320, CROWN_CHANNELS = 4 };
enum {
    CROWN_STEER = 1u,       /* request delay alignment when playback is quiet */
    CROWN_PLAYING = 2u,      /* speaker active, including when reference is unavailable */
    CROWN_FREEZE = 4u,       /* keep filtering, suspend learning during double talk */
    CROWN_MUTED = 8u         /* output zeros and forget all audio history */
};

typedef struct echo_mic_crown echo_mic_crown_t;

/* One instance per stream. Create before capture, reset on any discontinuity. */
echo_mic_crown_t *echo_mic_crown_create(void);
void echo_mic_crown_reset(echo_mic_crown_t *s);
void echo_mic_crown_destroy(echo_mic_crown_t *s);

/* Exactly 20 ms of interleaved S16 at 16 kHz. ref is a time-aligned mono
 * speaker reference (silent during idle), or NULL if unavailable. Separate
 * buffers. Returns 1 for a locked beam, 0 for a fixed mix, -1 for bad input.
 * A missing reference cannot suppress echo. */
int echo_mic_crown_process(echo_mic_crown_t *s, const int16_t *mics,
                           const int16_t *ref, unsigned flags, int16_t *mono);

#endif
