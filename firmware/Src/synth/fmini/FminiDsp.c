/*
 * Copyright 2026 Xavier Hosxe
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 */

/*
 * Single translation unit for the vendored Felucca-Engines ANALOG engine.
 *
 * The upstream sources are plain C99 and static: they must be included, not
 * linked, with a host that provides NVOICE / NPART, the parameter indices,
 * `track_t` and a voice_t per voice. This file is that host, plus the small
 * ADSR and the vmod fill the engine expects. It is compiled as C (upstream
 * uses C99 designated initializers in an order C++ rejects).
 *
 * The generated table header (fe_tables.h) is produced at build time by
 * tools/gen_engine_tables.py with --fs 47916 (preenFM3's rate).
 */

#include "FminiDsp.h"

#include <math.h>
#include <string.h>

#define FMINI_TRACKS 6
#define NVOICE       FMINI_MAX_VOICES
#define NPART        1

#include "fe_tables.h"
#include "felucca_engine.h"

/* Indices the engine reads. Order is ours; eng_analog.c only uses the names. */
enum { P_ATK = 0, P_REL, P_FTYPE, P_E0, P_E1, P_E2, P_E3, P_E4, P_E5, P_E6, P_E7, P_COUNT };

struct track {
    int16_t p[P_COUNT];
    voice_t v[NVOICE];

    /* Envelope coefficients, recomputed on every parameter change. */
    int32_t atkInc;  /* Q24 per block */
    int32_t decCoef; /* Q16, one-pole towards the sustain level */
    int32_t relCoef; /* Q16, one-pole towards zero */
    int32_t sus;     /* Q24 */
    int16_t fenv;    /* filter envelope amount, -64..63 */
    int16_t shape;   /* 0..127 (64 = center) */
    int16_t glide;   /* 0..127 */
    int16_t lfoRate; /* 0..127 */
    int16_t lfoDepth;/* 0..127 */
    int16_t lfoDest; /* 0..4 */
    int16_t velCut;  /* 0..127 */
    uint32_t vage;   /* voice age seed for the engine's noise */
    int32_t lastPitch16;

    /* Real-time modulation & LFO state (block-rate) */
    float modWheel;
    float pitchBend;
    float ccCut;
    float ccShape;
    float ccLfoRate;
    float ccGlide;
    float lfoPhase;
    float pwmPhase;
    float lfoVal;
    float pwmVal;

    /* Per-voice Analog Slop & Warmth (0 B DTCMRAM, lives in .ram_d1) */
    uint32_t rngState;
    float voiceDriftPhase[NVOICE];
    float voiceBrown[NVOICE];
    float voiceCutSlop[NVOICE];
    float voiceWarmLp[NVOICE];
    float voiceWarmDc[NVOICE];
};

typedef struct track track_t;

#include "dsp.c"
#include "eng_analog.c"

static struct track tracks[FMINI_TRACKS] __attribute__((section(".ram_d1")));

/* 0..127 -> seconds, geometric between `lo` and `hi`. */
static float paramSeconds(int value, float lo, float hi) {
    if (value < 0) {
        value = 0;
    } else if (value > 127) {
        value = 127;
    }
    return lo * powf(hi / lo, (float)value * (1.0f / 127.0f));
}

struct track* fminiTrack(int timbre) {
    if (timbre < 0 || timbre >= FMINI_TRACKS) {
        return &tracks[0];
    }
    return &tracks[timbre];
}

void fminiSetParams(struct track* track, const int16_t params[FMINI_P_COUNT]) {
    track->p[P_E0] = params[FMINI_P_WAVE];
    track->p[P_E1] = params[FMINI_P_DTN];
    track->p[P_E2] = params[FMINI_P_MIX];
    track->p[P_E3] = params[FMINI_P_NOIS];
    track->p[P_E4] = params[FMINI_P_CUT];
    track->p[P_E5] = params[FMINI_P_RES];
    track->p[P_E6] = params[FMINI_P_DRV];
    track->p[P_E7] = params[FMINI_P_KTR];
    track->p[P_FTYPE] = params[FMINI_P_FTYPE];
    track->fenv = params[FMINI_P_FENV];
    track->shape    = params[FMINI_P_SHAPE];
    track->glide    = params[FMINI_P_GLIDE];
    track->lfoRate  = params[FMINI_P_LFO_RATE];
    track->lfoDepth = params[FMINI_P_LFO_DEPTH];
    track->lfoDest  = params[FMINI_P_LFO_DEST];
    track->velCut   = params[FMINI_P_VEL_CUT];

    const float blocksPerSecond = (float)FS / (float)CTL;

    float atk = paramSeconds(params[FMINI_P_ATK], 0.001f, 4.0f);
    float dec = paramSeconds(params[FMINI_P_DEC], 0.005f, 8.0f);
    float rel = paramSeconds(params[FMINI_P_REL], 0.005f, 8.0f);

    int32_t atkInc = (int32_t)((float)(1 << 24) / (atk * blocksPerSecond));
    track->atkInc = atkInc < 1 ? 1 : atkInc;

    int32_t decCoef = (int32_t)(65536.0f / (dec * blocksPerSecond));
    track->decCoef = decCoef < 1 ? 1 : (decCoef > 65535 ? 65535 : decCoef);

    int32_t relCoef = (int32_t)(65536.0f / (rel * blocksPerSecond));
    track->relCoef = relCoef < 1 ? 1 : (relCoef > 65535 ? 65535 : relCoef);

    int16_t sus = params[FMINI_P_SUS];
    if (sus < 0) {
        sus = 0;
    } else if (sus > 127) {
        sus = 127;
    }
    track->sus = (int32_t)(((int64_t)sus << 24) / 127);
}

static int32_t envTick(struct track* track, voice_t* v) {
    switch (v->stage) {
    case 1:
        v->env += track->atkInc;
        if (v->env >= (1 << 24)) {
            v->env = 1 << 24;
            v->stage = 2;
        }
        break;
    case 2:
        v->env += mulq16(track->sus - v->env, (uint32_t)track->decCoef);
        break;
    case 3:
        v->env -= mulq16(v->env, (uint32_t)track->relCoef);
        if (v->env < (1 << 12)) {
            v->env = 0;
            v->stage = 0;
            v->active = 0;
        }
        break;
    default:
        v->env = 0;
        break;
    }
    int32_t q = v->env >> 9; /* 0..32768 */
    if (v->stage == 1) {
        /* Smooth pseudo-exponential attack curve (q * (2 - q) in Q15) */
        q = (q * (65536 - q)) >> 15;
    }
    return q;
}

void fminiNoteOnPitch16(struct track* track, int voice, int note, int velocity, int pitch16) {
    if (voice < 0 || voice >= NVOICE) {
        return;
    }
    voice_t* v = &track->v[voice];

    int sounding = v->active && v->stage != 0;
    uint32_t ph0 = v->ph[0], ph1 = v->ph[1], ph2 = v->ph[2];
    int32_t s[8];
    memcpy(s, v->s, sizeof(s));

    if (note < 0) {
        note = 0;
    } else if (note > 127) {
        note = 127;
    }
    if (pitch16 < 0) {
        pitch16 = 0;
    } else if (pitch16 > 2047) {
        pitch16 = 2047;
    }
    if (velocity < 1) {
        velocity = 1;
    } else if (velocity > 127) {
        velocity = 127;
    }

    v->note = (uint8_t)note;
    v->vel = (uint8_t)velocity;
    v->gate = 1;
    v->active = 1;
    v->stage = 1;
    v->age = ++track->vage;
    v->pitch16 = pitch16;
    float effGlide = (float)track->glide * (1.0f / 127.0f);
    if (track->ccGlide > effGlide) effGlide = track->ccGlide;
    if (effGlide > 0.01f && track->lastPitch16 > 0) {
        if (!sounding) {
            v->pitch_cur = track->lastPitch16;
        }
    } else {
        v->pitch_cur = pitch16;
    }
    track->lastPitch16 = pitch16;
    v->fine = 0;
    if (!sounding) {
        v->env = v->env_out = 0;
    }

    ENG_ANALOG.note_on(track, v);

    if (sounding) {
        /* A retrigger keeps the phases and the engine's `keep` state slots. */
        v->ph[0] = ph0;
        v->ph[1] = ph1;
        v->ph[2] = ph2;
        for (int k = 0; k < 8; k++) {
            if (k != 2 && k != 3 && ((ENG_ANALOG.keep >> k) & 1u)) {
                v->s[k] = s[k];
            }
        }
    } else {
        /* Free-running VCO phase offset per note (avoids rigid 90° phase lock) */
        uint32_t h1 = v->age * 2654435761u;
        uint32_t h2 = (v->age + 17u) * 2246822519u;
        v->ph[0] += h1;
        v->ph[1] = v->ph[0] + h2;
        track->voiceDriftPhase[voice] = (float)(h1 & 0xFFFFu) * (1.0f / 65536.0f);
        track->voiceBrown[voice] = ((float)((h1 >> 16) & 0xFFu) * (1.0f / 127.5f) - 1.0f) * 0.25f;
        track->voiceCutSlop[voice] = ((float)((h2 >> 16) & 0xFFu) * (1.0f / 127.5f) - 1.0f) * 900.0f;
        track->voiceWarmLp[voice] = 0.0f;
        track->voiceWarmDc[voice] = 0.0f;
    }
}

void fminiNoteOn(struct track* track, int voice, int note, int velocity) {
    fminiNoteOnPitch16(track, voice, note, velocity, note * 16);
}

void fminiNoteOff(struct track* track, int voice) {
    if (voice < 0 || voice >= NVOICE) {
        return;
    }
    voice_t* v = &track->v[voice];
    v->gate = 0;
    if (v->active && v->stage != 0) {
        v->stage = 3;
    }
}

void fminiKillVoice(struct track* track, int voice) {
    if (voice < 0 || voice >= NVOICE) {
        return;
    }
    voice_t* v = &track->v[voice];
    v->active = 0;
    v->gate = 0;
    v->stage = 0;
    v->env = 0;
    v->env_out = 0;
    memset(v->ph, 0, sizeof(v->ph));
    memset(v->s, 0, sizeof(v->s));
}

void fminiSetTrackMod(struct track* track, float modWheel, float pitchBend,
                      float ccCut, float ccShape, float ccLfoRate, float ccGlide) {
    track->modWheel  = modWheel;
    track->pitchBend = pitchBend;
    track->ccCut     = ccCut;
    track->ccShape   = ccShape;
    track->ccLfoRate = ccLfoRate;
    track->ccGlide   = ccGlide;
}

void fminiTickTrackLfo(struct track* track) {
    const float blocksPerSec = (float)FS / (float)CTL;
    float rateNorm = (float)track->lfoRate * (1.0f / 127.0f);
    float rateHz = 0.20f * powf(90.0f, rateNorm) * powf(2.0f, track->ccLfoRate * 1.5f);
    if (rateHz < 0.15f) rateHz = 0.15f;
    if (rateHz > 20.0f) rateHz = 20.0f;

    track->lfoPhase += rateHz / blocksPerSec;
    if (track->lfoPhase >= 1.0f) track->lfoPhase -= 1.0f;
    track->lfoVal = sinf(track->lfoPhase * 6.2831853f);

    track->pwmPhase += 0.55f / blocksPerSec;
    if (track->pwmPhase >= 1.0f) track->pwmPhase -= 1.0f;
    track->pwmVal = sinf(track->pwmPhase * 6.2831853f);
}

int fminiRenderVoice(struct track* track, int voice, int32_t* out, int n) {
    int i;
    if (voice < 0 || voice >= NVOICE || n <= 0) {
        for (i = 0; i < n; i++) {
            out[i] = 0;
        }
        return 0;
    }
    voice_t* v = &track->v[voice];
    if (!v->active) {
        for (i = 0; i < n; i++) {
            out[i] = 0;
        }
        return 0;
    }
    if (n > CTL) {
        n = CTL;
    }

    int32_t env = envTick(track, v);

    /* Glide / Portamento on pitch_cur -> pitch16 */
    float effGlide = (float)track->glide * (1.0f / 127.0f);
    if (track->ccGlide > effGlide) effGlide = track->ccGlide;
    if (v->pitch_cur != v->pitch16) {
        if (effGlide <= 0.01f) {
            v->pitch_cur = v->pitch16;
        } else {
            int32_t diff = v->pitch16 - v->pitch_cur;
            int32_t shift = 2 + (int32_t)(effGlide * 5.0f); /* 2..7 */
            int32_t step = diff >> shift;
            if (step == 0) step = (diff > 0) ? 1 : -1;
            v->pitch_cur += step;
        }
    }

    float lfoAmt = (float)track->lfoDepth * (1.0f / 127.0f);
    int lfoDest = (int)track->lfoDest;
    float lfoPitchCents = (lfoDest == 1 || lfoDest == 4) ? (track->lfoVal * lfoAmt * 65.0f) : 0.0f;
    float lfoPwmMod     = (lfoDest == 2 || lfoDest == 4) ? (track->lfoVal * lfoAmt * (float)(52 << 8)) : 0.0f;
    float lfoCutMod     = (lfoDest == 3 || lfoDest == 4) ? (track->lfoVal * lfoAmt * 8500.0f) : 0.0f;

    /* Living per-voice Analog Slop (0.14..0.38 Hz drift + ultra-slow leaky brown-noise pitch wander) */
    const float blocksPerSec = (float)FS / (float)CTL;
    float driftRate = 0.14f + (float)(voice & 7) * 0.032f;
    float dp = track->voiceDriftPhase[voice] + driftRate / blocksPerSec;
    if (dp >= 1.0f) dp -= 1.0f;
    track->voiceDriftPhase[voice] = dp;
    /* Cheap smooth triangle-like drift in [-1..+1] (no sinf per voice) */
    float tri = (dp < 0.5f) ? (4.0f * dp - 1.0f) : (3.0f - 4.0f * dp);
    float slop = tri * (1.5f - 0.5f * tri * tri); /* soft S-curve */

    /* Slow leaky brown noise (non-periodic random walk, ~1.3 s correlation time) */
    uint32_t rx = track->rngState;
    if (rx == 0u) rx = 0x5F3759DFu + (uint32_t)(voice * 2654435761u);
    rx ^= rx << 13;
    rx ^= rx >> 17;
    rx ^= rx << 5;
    track->rngState = rx;
    float wn = (float)(int32_t)rx * (1.0f / 2147483648.0f);
    float br = track->voiceBrown[voice] * 0.9995f + wn * 0.018f;
    if (br > 1.0f) br = 1.0f;
    else if (br < -1.0f) br = -1.0f;
    track->voiceBrown[voice] = br;

    /* Fine pitch: PitchBend (±200 ct) + LFO + ModWheel + slow drift + brown-noise micro-wander */
    int32_t baseDrift = (int32_t)((v->age * 2654435761u) >> 29) - 4; /* -4..+3 cents */
    float fineCentsF = track->pitchBend * 200.0f
                     + lfoPitchCents
                     + track->lfoVal * track->modWheel * 38.0f
                     + (float)baseDrift * 0.55f
                     + slop * 3.0f
                     + br * 5.0f;
    int32_t fineCents = (int32_t)lroundf(fineCentsF);
    int32_t p16Mod = clamp(v->pitch_cur + (int32_t)lroundf(fineCentsF * (16.0f / 100.0f)), 0, 2047);

    vmod_t m;
    memset(&m, 0, sizeof(m));
    m.envq15 = env;
    m.amp1 = mulq15(env, v->vel * 258);
    m.amp0 = v->env_out;
    v->env_out = m.amp1;
    m.pitch16 = p16Mod;
    m.inc = cents_inc(v->pitch_cur, fineCents, 0);
    m.fine = (int16_t)fineCents;

    /* Filter cutoff: Env + Velocity + LFO + UserCC1 + ModWheel + per-voice Analog Slop */
    int32_t velCut = ((int32_t)v->vel - 64) * (int32_t)track->velCut;
    int32_t slopCut = (int32_t)(track->voiceCutSlop[voice] + slop * 340.0f + br * 300.0f);
    int32_t modCut = (int32_t)(lfoCutMod + track->ccCut * 9000.0f + track->modWheel * 3200.0f) + slopCut;
    m.cutoff = ((env * (int32_t)track->fenv) >> 7) + velCut + modCut;

    /* PWM / Sync Shape: base Shape + LFO PWM + per-voice drift + UserCC2 + ModWheel */
    int32_t baseShape = clamp((int32_t)track->shape, 0, 127) << 8;
    int32_t shapeMod = baseShape
                     + (int32_t)lfoPwmMod
                     + (int32_t)(track->pwmVal * (float)(14 << 8))
                     + (int32_t)(slop * (float)(6 << 8))
                     + (int32_t)(track->ccShape * (float)(44 << 8))
                     + (int32_t)(track->lfoVal * track->modWheel * (float)(22 << 8));
    m.shape = clamp(shapeMod, 6 << 8, 122 << 8);

    for (i = 0; i < n; i++) {
        out[i] = 0;
    }
    ENG_ANALOG.render(track, v, out, n, &m);

    /* Subtle asymmetric transistor warmth + DC block + ~11.5 kHz vintage rolloff */
    float lp = track->voiceWarmLp[voice];
    float dc = track->voiceWarmDc[voice];
    const float kInvS = 1.0f / 131072.0f;
    const float kToS  = 131072.0f;
    for (i = 0; i < n; i++) {
        float x = (float)out[i] * kInvS;
        float aw = x + 0.055f * (x * x);
        aw /= (1.0f + 0.14f * fabsf(aw));
        dc += 0.004f * (aw - dc);
        aw -= dc;
        lp += 0.72f * (aw - lp);
        out[i] = (int32_t)(lp * kToS);
    }
    track->voiceWarmLp[voice] = lp;
    track->voiceWarmDc[voice] = dc;
    return v->active;
}
