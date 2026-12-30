/*
 * Copyright 2026 Xavier Hosxe
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 */

#ifndef FMINI_DSP_H_
#define FMINI_DSP_H_

#include <stdint.h>

/*
 * Thin wrapper around the vendored Felucca-Engines ANALOG engine (MIT).
 *
 * The Felucca sources are plain C99 meant to be included as one translation
 * unit with their host, so all of them are static. Only FminiDsp.c includes
 * them; everything else uses this opaque interface.
 *
 * Voice indices are 0..FMINI_MAX_VOICES-1, one voice per preenFM3 voice slot.
 */

#ifdef __cplusplus
extern "C" {
#endif

struct track;

#define FMINI_MAX_VOICES 20

enum FminiParamIndex {
    FMINI_P_WAVE = 0,
    FMINI_P_DTN,
    FMINI_P_MIX,
    FMINI_P_NOIS,
    FMINI_P_CUT,
    FMINI_P_RES,
    FMINI_P_DRV,
    FMINI_P_KTR,
    FMINI_P_FTYPE, // 0 LP, 1 BP, 2 HP
    FMINI_P_FENV,  // filter envelope amount, -64..63
    FMINI_P_ATK,
    FMINI_P_DEC,
    FMINI_P_SUS,
    FMINI_P_REL,
    FMINI_P_SHAPE,     // 0..127: PWM width / SYNC slave pitch (64 = center)
    FMINI_P_GLIDE,     // 0..127: portamento / glide
    FMINI_P_LFO_RATE,  // 0..127: LFO rate (0.2 .. 18 Hz)
    FMINI_P_LFO_DEPTH, // 0..127: LFO depth
    FMINI_P_LFO_DEST,  // 0..4: Off, Pitch, PWM, Cutoff, All
    FMINI_P_VEL_CUT,   // 0..127: velocity -> filter cutoff
    FMINI_P_COUNT
};

// One per timbre, statically allocated.
struct track* fminiTrack(int timbre);

// Push the parameter block and recompute the envelope coefficients.
void fminiSetParams(struct track* track, const int16_t params[FMINI_P_COUNT]);

// Start or retrigger a voice.
void fminiNoteOn(struct track* track, int voice, int note, int velocity);

// Start or retrigger a voice with explicit pitch in 1/16th semitones (0..2047).
void fminiNoteOnPitch16(struct track* track, int voice, int note, int velocity, int pitch16);

// Update real-time modulation sources and advance track-rate LFO once per block.
void fminiSetTrackMod(struct track* track, float modWheel, float pitchBend,
                      float ccCut, float ccShape, float ccLfoRate, float ccGlide);
void fminiTickTrackLfo(struct track* track);

// Enter the release stage.
void fminiNoteOff(struct track* track, int voice);

// Silence a voice immediately.
void fminiKillVoice(struct track* track, int voice);

// Render one block for one voice into `out` (overwrites, does not add).
// Returns non-zero while the voice is still sounding.
int fminiRenderVoice(struct track* track, int voice, int32_t* out, int n);

#ifdef __cplusplus
}
#endif

#endif
