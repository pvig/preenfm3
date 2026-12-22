/*
 * EfmTimbre.h — 8-piece Liquid FM Drumkit (Machinedrum EFM / Autechre-inspired)
 * for preenfm3-Evo.
 *
 * Features:
 *   - 8 GM-mapped FM drum voices (BD, SD, RS, LT, HT, CH, OH, CY)
 *   - Cross-voice exponential pitch glide ("Liquid Slide") & Mono-Legato Morph mode
 *   - Bipolar pitch sweep envelope (downward punch or upward liquid rise)
 *   - Continuous FM ratio (0.25..12.0), feedback/noise/3-op metallic cross-FM
 *   - 2 internal fluid LFOs (including smooth Brownian drift & audio-rate)
 *   - Sample-smoothed ModWheel, PitchBend, and UserCC1..4 modulation
 *   - 0 bytes DTCMRAM (all state in .ram_d2)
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
    EFM_MODE_POLY   = 0, // 8 independent voices + cross-voice glide
    EFM_MODE_TIGHT  = 1, // 3-voice polyphony with soft voice stealing + glide
    EFM_MODE_LIQUID = 2  // 1-voice mono-legato liquid morph between all drums
};

enum EfmLfoDest {
    EFM_LFO_PITCH = 0,
    EFM_LFO_RATIO = 1,
    EFM_LFO_FM    = 2,
    EFM_LFO_DECAY = 3,
    EFM_LFO_ALL   = 4
};

enum EfmLfoShape {
    EFM_SHAPE_SIN   = 0,
    EFM_SHAPE_TRI   = 1,
    EFM_SHAPE_DRIFT = 2, // Smooth Brownian / liquid drift
    EFM_SHAPE_SAW   = 3,
    EFM_SHAPE_SH    = 4
};

// Per-voice parameter offsets (0..9)
enum EfmVoiceParam {
    EFM_VP_PITCH     = 0,
    EFM_VP_RATIO     = 1,
    EFM_VP_FM_AMT    = 2,
    EFM_VP_DECAY     = 3,
    EFM_VP_SWEEP     = 4, // Bipolar: 64 = 0, >64 down, <64 up
    EFM_VP_SWEEP_TM  = 5,
    EFM_VP_GLIDE     = 6, // Per-voice glide boost
    EFM_VP_COLOR     = 7, // Feedback / Noise / 3-op Metal
    EFM_VP_LEVEL     = 8,
    EFM_VP_PAN       = 9,
    EFM_VP_COUNT     = 10
};

// Global kit parameter IDs (base = EFM_GLOBAL_BASE = 80)
static constexpr int EFM_GLOBAL_BASE = EFM_NUM_VOICES * EFM_VP_COUNT;

enum EfmGlobalParam {
    EFM_GP_KIT_GLIDE  = EFM_GLOBAL_BASE + 0,
    EFM_GP_PLAY_MODE  = EFM_GLOBAL_BASE + 1, // 0=Poly, 1=Tight, 2=Liquid
    EFM_GP_FOLD       = EFM_GLOBAL_BASE + 2, // Wavefolder + subtle crush
    EFM_GP_TONE       = EFM_GLOBAL_BASE + 3, // Tilt/SVF filter (64 = neutral)
    EFM_GP_LFO1_RATE  = EFM_GLOBAL_BASE + 4,
    EFM_GP_LFO1_DEPTH = EFM_GLOBAL_BASE + 5,
    EFM_GP_LFO1_DEST  = EFM_GLOBAL_BASE + 6,
    EFM_GP_LFO1_SHAPE = EFM_GLOBAL_BASE + 7,
    EFM_GP_DRIFT_AMT  = EFM_GLOBAL_BASE + 8, // LFO2 organic liquid chaos
    EFM_GP_SLEW       = EFM_GLOBAL_BASE + 9, // CC & mod smoothing time
    EFM_GP_KIT_LEVEL  = EFM_GLOBAL_BASE + 10,
    EFM_GP_PRESET_ID  = EFM_GLOBAL_BASE + 11,
    EFM_GP_NOISE_MORPH = EFM_GLOBAL_BASE + 12, // 0=White .. 64=Hybrid .. 127=Metallic XOR
    EFM_GP_METAL_TUNE  = EFM_GLOBAL_BASE + 13, // 0..127 metallic cluster pitch (64 = neutral)
    EFM_PARAM_COUNT   = EFM_GLOBAL_BASE + 14
};

static inline int efmVoiceParamId(int voice, int vp) {
    return voice * EFM_VP_COUNT + vp;
}

struct EfmVoiceParams {
    uint8_t pitch;
    uint8_t ratio;
    uint8_t fmAmt;
    uint8_t decay;
    uint8_t sweep;
    uint8_t sweepTime;
    uint8_t glide;
    uint8_t color;
    uint8_t level;
    uint8_t pan;
};

struct EfmParams {
    EfmVoiceParams voice[EFM_NUM_VOICES]; // 80 bytes
    uint8_t kitGlide;
    uint8_t playMode;
    uint8_t fold;
    uint8_t tone;
    uint8_t lfo1Rate;
    uint8_t lfo1Depth;
    uint8_t lfo1Dest;
    uint8_t lfo1Shape;
    uint8_t driftAmt;
    uint8_t slew;
    uint8_t kitLevel;
    uint8_t presetId;
    uint8_t noiseMorph; // 0 = pure white noise, 64 = hybrid, 127 = metallic XOR cluster
    uint8_t metalTune;  // 0..127 metallic cluster tuning (64 = 1.0x)
    uint8_t reserved[2];
}; // 96 bytes total

void    efmInit();
void    efmReset(int timbre);
void    efmLoadPreset(int timbre, uint8_t presetId);
void    efmNoteOn(int timbre, uint8_t note, uint8_t velocity);
void    efmSetModSource(int timbre, int source, float value);

// Renders 32 stereo interleaved frames (64 floats) into outStereo.
// Returns number of active voices (0..8).
uint8_t efmRenderBlock(int timbre, float *outStereo, float volumeGain);

uint8_t efmGetParam(int timbre, int paramId);
void    efmSetParam(int timbre, int paramId, uint8_t value);
void    efmCopyParamsOut(int timbre, void *dst);
void    efmCopyParamsIn(int timbre, const void *src);

const char* efmGetVoiceName(int voice);
const char* efmGetPresetName(int presetId);
uint8_t     efmGetVoiceDefaultNote(int voice);

#endif /* SYNTH_EFM_EFMTIMBRE_H_ */
