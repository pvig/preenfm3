/*
 * EfmTimbre.h — 8-piece Liquid FM Drumkit (Machinedrum EFM / Autechre-inspired)
 * for preenfm3-Evo.
 */
#ifndef SYNTH_EFM_EFMTIMBRE_H_
#define SYNTH_EFM_EFMTIMBRE_H_

#include <stdint.h>

static constexpr int EFM_NUM_VOICES  = 8;
static constexpr int EFM_NUM_PRESETS = 4;

enum EfmVoiceIndex {
    EFM_VOICE_BD = 0, // Kick (GM 35, 36)
    EFM_VOICE_SD = 1, // Snare (GM 38, 40)
    EFM_VOICE_RS = 2, // Rim / Clap (GM 37, 39)
    EFM_VOICE_LT = 3, // Low Tom (GM 41, 43, 45)
    EFM_VOICE_HT = 4, // High Tom / Zap (GM 47, 48, 50)
    EFM_VOICE_CH = 5, // Closed Hat (GM 42, 44) - chokes OH
    EFM_VOICE_OH = 6, // Open Hat (GM 46)
    EFM_VOICE_CY = 7  // Cymbal / FM Gong (GM 49, 51, 52, 55, 57)
};

enum EfmPlayMode {
    EFM_MODE_POLY   = 0, // 8 independent voices + cross-voice pitch/ratio/FM glide
    EFM_MODE_TIGHT  = 1, // 3-voice polyphony with soft voice stealing + glide
    EFM_MODE_LIQUID = 2  // 1-voice mono-legato continuous topology & FM morph
};

enum EfmVoiceAlgo {
    EFM_ALGO_SINFM  = 0, // Classic Sine -> Sine FM (3-op on CH/OH/CY)
    EFM_ALGO_HOLLOW = 1, // Odd-harmonic Square/Hollow modulator -> Sine (woody/tube)
    EFM_ALGO_RING   = 2, // Carrier x Modulator Ring-Mod + FM (inharmonic bells/clangs)
    EFM_ALGO_FOLDFM = 3  // West-Coast wavefolded FM (Buchla bongos / squelch)
};

enum EfmLfoDest {
    EFM_LFO_PITCH  = 0,
    EFM_LFO_RATIO  = 1,
    EFM_LFO_FM     = 2,
    EFM_LFO_CUTOFF = 3,
    EFM_LFO_ALL    = 4
};

enum EfmLfoShape {
    EFM_SHAPE_SIN   = 0,
    EFM_SHAPE_TRI   = 1,
    EFM_SHAPE_DRIFT = 2, // Smooth Brownian / liquid drift
    EFM_SHAPE_SAW   = 3,
    EFM_SHAPE_SH    = 4
};

// Per-voice parameter offsets (0..13)
enum EfmVoiceParam {
    EFM_VP_PITCH     = 0,
    EFM_VP_RATIO     = 1,  // Exponential 0.25..14.0 with harmonic magnetic detents
    EFM_VP_FM_AMT    = 2,
    EFM_VP_DECAY     = 3,
    EFM_VP_FM_DECAY  = 4,  // Independent FM index decay (0% floor)
    EFM_VP_ALGO      = 5,  // 0=SinFM, 1=Hollow, 2=Ring, 3=FoldFM
    EFM_VP_SWEEP     = 6,  // Bipolar: 64 = 0, >64 down, <64 up
    EFM_VP_SWEEP_TM  = 7,
    EFM_VP_GLIDE     = 8,  // Per-voice glide boost
    EFM_VP_COLOR     = 9,  // Feedback / Parallel White<->Metal Noise mix
    EFM_VP_BURST     = 10, // Retrig / Micro-burst (0=Off, 1..63=Bounce, 64..127=Audio buzz)
    EFM_VP_TONE      = 11, // Bipolar per-voice Body/Noise spectral tilt (<64 warm LP, >64 crisp HP)
    EFM_VP_PAN       = 12, // Stereo pan (<64 L, 64 C, >64 R)
    EFM_VP_LEVEL     = 13,
    EFM_VP_COUNT     = 14
};

// Global kit parameter IDs (base = 8 * 14 = 112)
static constexpr int EFM_GLOBAL_BASE = EFM_NUM_VOICES * EFM_VP_COUNT;

enum EfmGlobalParam {
    EFM_GP_KIT_GLIDE   = EFM_GLOBAL_BASE + 0,
    EFM_GP_PLAY_MODE   = EFM_GLOBAL_BASE + 1, // 0=Poly, 1=Tight, 2=Liquid
    EFM_GP_FOLD        = EFM_GLOBAL_BASE + 2, // Trigonometric wavefolder
    EFM_GP_DECIM       = EFM_GLOBAL_BASE + 3, // Dedicated SR reducer + bitcrush
    EFM_GP_CUTOFF      = EFM_GLOBAL_BASE + 4, // Bipolar SVF: <64 LP, 64 Neutral, >64 HP
    EFM_GP_RESO        = EFM_GLOBAL_BASE + 5, // SVF Resonance (0..127)
    EFM_GP_BD_PROT     = EFM_GLOBAL_BASE + 6, // Kick Anchor: protects BD sub from HP/Decim & wild pitch/ratio mods
    EFM_GP_LFO1_RATE   = EFM_GLOBAL_BASE + 7,
    EFM_GP_LFO1_DEPTH  = EFM_GLOBAL_BASE + 8,
    EFM_GP_LFO1_DEST   = EFM_GLOBAL_BASE + 9,
    EFM_GP_LFO1_SHAPE  = EFM_GLOBAL_BASE + 10,
    EFM_GP_DRIFT_AMT   = EFM_GLOBAL_BASE + 11, // LFO2 organic liquid chaos
    EFM_GP_SLEW        = EFM_GLOBAL_BASE + 12, // CC & mod smoothing time
    EFM_GP_KIT_LEVEL   = EFM_GLOBAL_BASE + 13,
    EFM_GP_PRESET_ID   = EFM_GLOBAL_BASE + 14,
    EFM_GP_NOISE_MORPH = EFM_GLOBAL_BASE + 15, // 0=White .. 127=Metallic XOR cluster
    EFM_GP_METAL_TUNE  = EFM_GLOBAL_BASE + 16, // 0..127 metallic cluster pitch (64 = neutral)
    EFM_PARAM_COUNT    = EFM_GLOBAL_BASE + 17
};

static constexpr int efmVoiceParamId(int voice, int vp) {
    return voice * EFM_VP_COUNT + vp;
}

struct EfmVoiceParams {
    uint8_t pitch;
    uint8_t ratio;
    uint8_t fmAmt;
    uint8_t decay;
    uint8_t fmDecay;
    uint8_t algo;
    uint8_t sweep;
    uint8_t sweepTime;
    uint8_t glide;
    uint8_t color;
    uint8_t burst;
    uint8_t tone;
    uint8_t pan;
    uint8_t level;
}; // 14 bytes

struct EfmParams {
    EfmVoiceParams voice[EFM_NUM_VOICES]; // 112 bytes
    uint8_t kitGlide;
    uint8_t playMode;
    uint8_t fold;
    uint8_t decim;
    uint8_t cutoff;
    uint8_t reso;
    uint8_t bdProt;
    uint8_t lfo1Rate;
    uint8_t lfo1Depth;
    uint8_t lfo1Dest;
    uint8_t lfo1Shape;
    uint8_t driftAmt;
    uint8_t slew;
    uint8_t kitLevel;
    uint8_t presetId;
    uint8_t noiseMorph;
    uint8_t metalTune;
    uint8_t reserved[7];
}; // 136 bytes total (8-byte aligned)

void    efmInit();
void    efmReset(int timbre);
void    efmLoadPreset(int timbre, uint8_t presetId);
void    efmNoteOn(int timbre, uint8_t note, uint8_t velocity);
void    efmNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz);
void    efmSetModSource(int timbre, int source, float value);

// Renders 32 stereo interleaved frames (64 floats) into outStereo.
// Returns number of active voices (0..8).
uint8_t efmRenderBlock(int timbre, float *outStereo, float volumeGain);

uint8_t efmGetParam(int timbre, int paramId);
void    efmSetParam(int timbre, int paramId, uint8_t value);
void    efmCopyParamsOut(int timbre, void *dst);
void    efmCopyParamsIn(int timbre, const void *src);

float       efmParamToRatio(uint8_t v);
bool        efmIsHarmonicRatio(uint8_t v);
const char* efmGetVoiceName(int voice);
const char* efmGetPresetName(int presetId);
uint8_t     efmGetVoiceDefaultNote(int voice);

#endif /* SYNTH_EFM_EFMTIMBRE_H_ */
