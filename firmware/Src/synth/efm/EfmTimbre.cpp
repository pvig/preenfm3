/*
 * EfmTimbre.cpp — 8-piece Liquid FM Drumkit (Machinedrum EFM / Autechre-inspired)
 * for preenfm3-Evo.
 */
#include "EfmTimbre.h"
#include "Common.h"
#include <math.h>
#include <string.h>

static constexpr float kSr         = 47916.0f;
static constexpr float kSynthSr    = 23958.0f; // 24 kHz internal synthesis (2x upsampled to 48 kHz)
static constexpr float kInvSynthSr = 1.0f / kSynthSr;
static constexpr int   kBlockSize  = 32;
static constexpr int   kHalfBlock  = 16;       // 16 frames @ 24 kHz -> 32 frames @ 48 kHz
static constexpr float kBlockRate  = kSr / (float) kBlockSize; // ~1497.375 Hz
static constexpr int   kMaxEfmKits = 2;

extern float sinTable[]; // 2048-entry sine LUT in zero-wait-state DTCMRAM

static const char* const kVoiceNames[EFM_NUM_VOICES] = {
    "BD", "SD", "RS", "LT", "HT", "CH", "OH", "CY"
};

static const char* const kPresetNames[EFM_NUM_PRESETS] = {
    "Liquid", "Morph1", "Metal", "Glitch"
};

static const uint8_t kDefaultVoiceNotes[EFM_NUM_VOICES] = {
    36, 38, 37, 43, 48, 42, 46, 49
};

// Base carrier frequencies (Hz) when voice pitch == 64
static const float kBaseFreqHz[EFM_NUM_VOICES] = {
    55.0f,   // BD
    185.0f,  // SD
    620.0f,  // RS
    110.0f,  // LT
    245.0f,  // HT
    1480.0f, // CH
    1320.0f, // OH
    890.0f   // CY
};

// Zero-branch DTCMRAM sine lookup for phase in [0, 1) (handles negative FM offsets via 2's complement)
static inline float fastSin01(float p) {
    return sinTable[((int)(p * 2048.0f)) & 0x7FF];
}

// Fast 2^x on [-6, +6] using IEEE-754 exponent + cubic minimax (<0.015% error)
static inline float fastExp2(float x) {
    if (x < -6.0f) x = -6.0f;
    if (x > 6.0f)  x = 6.0f;
    float xi = floorf(x);
    float f = x - xi;
    float p = 1.0f + f * (0.6931472f + f * (0.2402265f + f * 0.0666263f));
    union { float fl; uint32_t u; } v;
    v.u = (uint32_t)((int32_t)xi + 127) << 23;
    return p * v.fl;
}

// Zero-divide cubic soft clipper on [-1.5, 1.5] -> [-1, 1]
static inline float softClip(float x) {
    if (x < -1.5f) return -1.0f;
    if (x > 1.5f)  return 1.0f;
    return x * (1.0f - 0.14814815f * x * x);
}

static inline float clampf(float x, float lo, float hi) {
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

// Per-voice DSP state
struct EfmVoiceState {
    uint8_t  active;
    uint8_t  voiceType;     // 0..7 (in Liquid mode, slot 0 morphs between voiceTypes!)
    uint32_t triggerOrder;  // For Tight mode oldest-voice stealing

    // Oscillators (phase in [0, 1))
    float carPhase;
    float modPhase;
    float op3Phase;
    float lastCarOut;       // Self-feedback memory

    // Liquid glided parameters (exponentially slewed toward targets)
    float curPitchHz;
    float targetPitchHz;
    float curRatio;
    float targetRatio;
    float curFmAmt;
    float targetFmAmt;
    float curColor;
    float targetColor;
    float curPan;
    float targetPan;
    float curLevel;
    float targetLevel;
    float glideCoeff;       // Per-sample exponential slew coeff

    // Envelopes
    float ampEnv;
    float ampDecayMul;
    float attackEnv;        // Anti-click micro-attack (0 -> 1 in ~0.8 ms)
    float attackInc;
    float fmEnv;
    float fmDecayMul;
    float sweepEnv;
    float sweepDecayMul;
    float sweepSemis;       // Bipolar semitones (+down, -up)
    float chokeFade;        // 1.0 = normal, <1.0 = fading out (CH->OH or Tight steal)
    float chokeMul;

    // Velocity & RS micro-burst
    float velocity;
    float hitDriftPitch;    // Per-hit LFO2/organic pitch offset (semitones)
    float hitDriftRatio;    // Per-hit LFO2/organic ratio offset
    float noiseLp;          // 1-pole filter state for SD/RS noise
    float noiseHp;
    float burstPhase;       // Micro-retrig burst for RS/clap
};

struct EfmKitSlot {
    int8_t   ownerTimbre;
    uint32_t rng;
    uint32_t triggerSeq;

    // Shared liquid pitch memory across all voices in this kit
    float    lastKitPitchHz;

    // LFO1 (Sin / Tri / Drift / Saw / S&H, up to audio-rate 40 Hz)
    float    lfo1Phase;
    float    lfo1Val;
    float    lfo1ShTarget;
    float    lfo1DriftTarget;
    float    lfo1DriftState;

    // LFO2 (slow organic Brownian liquid drift)
    float    lfo2Phase;
    float    lfo2Val;
    float    lfo2Target;

    // Raw & smoothed MIDI/Sequencer modulation sources
    float    rawModWheel;
    float    rawPitchBend;
    float    rawCcPitch;     // CC1 / UserCC1
    float    rawCcGlide;     // CC2 / UserCC2
    float    rawCcFm;        // CC3 / UserCC3
    float    rawCcRatioDec;  // CC4 / UserCC4

    float    smModWheel;
    float    smPitchBend;
    float    smCcPitch;
    float    smCcGlide;
    float    smCcFm;
    float    smCcRatioDec;

    // Global tone filter, decimator, 4-osc metallic cluster & 2x upsampler state
    float    toneLpL, toneLpR;
    float    holdL, holdR;
    float    prevOutL, prevOutR;
    float    decimPhase;
    uint32_t metalPh[4];

    EfmVoiceState voices[EFM_NUM_VOICES];
};

static EfmKitSlot efmPool[kMaxEfmKits]             __attribute__((section(".ram_d2b_cached")));
static EfmParams  efmParams[NUMBER_OF_TIMBRES]     __attribute__((section(".ram_d2b_cached")));
static int8_t     efmSlotForTimbre[NUMBER_OF_TIMBRES];
static bool       efmInitialized = false;

static inline float nextRandBipolar(uint32_t &s) {
    s = s * 1664525u + 1013904223u;
    return (float)((int32_t)s >> 8) * (1.0f / 8388608.0f);
}

static inline float paramToRatio(uint8_t v) {
    // Continuous 0.25 .. 12.00 exponential
    return 0.25f * fastExp2((float)v * (5.58496f / 127.0f));
}

static inline float paramToDecayMs(uint8_t v) {
    // 15 ms .. 2500 ms exponential
    return 15.0f * fastExp2((float)v * (7.3808f / 127.0f));
}

static inline float paramToSweepTimeMs(uint8_t v) {
    // 5 ms .. 420 ms exponential
    return 5.0f * fastExp2((float)v * (6.3923f / 127.0f));
}

static inline float paramToGlideMs(float norm01) {
    if (norm01 <= 0.005f) return 0.0f;
    // 1.5 ms .. 360 ms quadratic-exponential feel
    float q = norm01 * norm01;
    return 1.5f + q * 358.5f;
}

static inline float msToDecayMul(float ms, float rateHz) {
    if (ms < 1.0f) ms = 1.0f;
    // -60 dB (0.001) in ms => 2^(-9.965784 / (ms * rateHz / 1000)) — zero expf()
    return fastExp2(-9.965784f / (ms * (rateHz * 0.001f)));
}

static inline float msToSlewCoeff(float ms, float rateHz) {
    if (ms <= 0.2f) return 1.0f;
    float tc = ms * 0.001f * rateHz;
    return 2.5f / (2.5f + tc);
}

static void fillFactoryPreset(EfmParams &p, uint8_t presetId) {
    memset(&p, 0, sizeof(EfmParams));
    if (presetId >= EFM_NUM_PRESETS) presetId = 0;
    p.presetId = presetId;

    // Helper lambda for voice init
    auto setV = [&](int idx, uint8_t pitch, uint8_t ratio, uint8_t fm, uint8_t dec,
                    uint8_t swp, uint8_t swpTm, uint8_t gl, uint8_t col, uint8_t lvl, uint8_t pan) {
        EfmVoiceParams &v = p.voice[idx];
        v.pitch = pitch; v.ratio = ratio; v.fmAmt = fm; v.decay = dec;
        v.sweep = swp; v.sweepTime = swpTm; v.glide = gl; v.color = col;
        v.level = lvl; v.pan = pan;
    };

    switch (presetId) {
    case 0: // "Liquid" — Autechre fluid poly kit
        setV(EFM_VOICE_BD, 60, 45, 58, 68, 98, 42, 42, 34, 118, 64);
        setV(EFM_VOICE_SD, 66, 63, 74, 52, 82, 32, 56, 76, 108, 60);
        setV(EFM_VOICE_RS, 70, 77, 82, 36, 42, 28, 72, 68, 100, 78); // upward liquid rim!
        setV(EFM_VOICE_LT, 62, 54, 66, 66, 86, 56, 88, 40, 112, 46); // rubbery gliding tom
        setV(EFM_VOICE_HT, 68, 61, 72, 56, 34, 48, 92, 44, 108, 82); // upward liquid zap/tom
        setV(EFM_VOICE_CH, 66, 86, 88, 22, 64, 18, 30, 84,  92, 52);
        setV(EFM_VOICE_OH, 64, 88, 92, 64, 58, 44, 42, 90,  94, 74);
        setV(EFM_VOICE_CY, 60, 95, 98, 86, 48, 66, 64, 96,  90, 64);
        p.kitGlide  = 58;
        p.playMode  = EFM_MODE_POLY;
        p.fold      = 24;
        p.tone      = 64;
        p.lfo1Rate  = 34;
        p.lfo1Depth = 42;
        p.lfo1Dest  = EFM_LFO_RATIO;
        p.lfo1Shape = EFM_SHAPE_DRIFT;
        p.driftAmt  = 40;
        p.slew       = 48;
        p.kitLevel   = 108;
        p.noiseMorph = 54;
        p.metalTune  = 64;
        break;

    case 1: // "Morph1" — Pure Mono-Legato Liquid Organism
        setV(EFM_VOICE_BD, 56, 44, 68, 78, 96, 54, 84, 48, 120, 64);
        setV(EFM_VOICE_SD, 64, 58, 82, 64, 86, 44, 92, 64, 112, 58);
        setV(EFM_VOICE_RS, 74, 72, 86, 48, 30, 38, 96, 58, 106, 72);
        setV(EFM_VOICE_LT, 58, 49, 76, 80, 90, 64, 104, 52, 114, 48);
        setV(EFM_VOICE_HT, 72, 64, 84, 70, 26, 58, 108, 56, 110, 80);
        setV(EFM_VOICE_CH, 76, 82, 92, 34, 50, 26, 78, 76,  96, 56);
        setV(EFM_VOICE_OH, 72, 86, 96, 72, 42, 54, 86, 84,  98, 72);
        setV(EFM_VOICE_CY, 66, 92, 102, 92, 36, 74, 96, 92, 96, 64);
        p.kitGlide  = 82;
        p.playMode  = EFM_MODE_LIQUID;
        p.fold      = 38;
        p.tone      = 60;
        p.lfo1Rate  = 28;
        p.lfo1Depth = 56;
        p.lfo1Dest  = EFM_LFO_ALL;
        p.lfo1Shape = EFM_SHAPE_SIN;
        p.driftAmt  = 54;
        p.slew       = 62;
        p.kitLevel   = 110;
        p.noiseMorph = 72;
        p.metalTune  = 58;
        break;

    case 2: // "Metal" — Crisp Machinedrum EFM Metallic
        setV(EFM_VOICE_BD, 62, 46, 52, 62, 104, 34, 16, 28, 120, 64);
        setV(EFM_VOICE_SD, 68, 71, 84, 48, 78, 24, 24, 86, 112, 64);
        setV(EFM_VOICE_RS, 74, 85, 92, 32, 68, 18, 28, 78, 106, 76);
        setV(EFM_VOICE_LT, 64, 62, 74, 56, 82, 40, 36, 46, 108, 44);
        setV(EFM_VOICE_HT, 70, 69, 80, 48, 76, 34, 38, 52, 106, 84);
        setV(EFM_VOICE_CH, 70, 94, 98, 18, 64, 14, 10, 96,  98, 50);
        setV(EFM_VOICE_OH, 68, 96, 102, 58, 64, 30, 16, 102, 98, 78);
        setV(EFM_VOICE_CY, 64, 104, 108, 84, 60, 50, 22, 108, 94, 64);
        p.kitGlide  = 20;
        p.playMode  = EFM_MODE_POLY;
        p.fold      = 18;
        p.tone      = 76;
        p.lfo1Rate  = 46;
        p.lfo1Depth = 26;
        p.lfo1Dest  = EFM_LFO_FM;
        p.lfo1Shape = EFM_SHAPE_TRI;
        p.driftAmt  = 22;
        p.slew       = 28;
        p.kitLevel   = 108;
        p.noiseMorph = 108;
        p.metalTune  = 80;
        break;

    case 3: // "Glitch" — Tight 3-voice Audio-Rate FM Glitch
        setV(EFM_VOICE_BD, 58, 52, 78, 56, 108, 46, 68, 58, 118, 64);
        setV(EFM_VOICE_SD, 66, 74, 94, 44, 32, 36, 76, 82, 110, 54);
        setV(EFM_VOICE_RS, 78, 88, 104, 28, 22, 24, 86, 88, 108, 82);
        setV(EFM_VOICE_LT, 60, 59, 86, 62, 100, 52, 92, 62, 112, 40);
        setV(EFM_VOICE_HT, 74, 79, 96, 46, 20, 42, 96, 68, 110, 88);
        setV(EFM_VOICE_CH, 72, 96, 106, 20, 40, 16, 58, 94, 100, 48);
        setV(EFM_VOICE_OH, 68, 100, 110, 54, 88, 38, 68, 98, 100, 80);
        setV(EFM_VOICE_CY, 62, 108, 116, 78, 28, 60, 82, 104, 96, 64);
        p.kitGlide  = 66;
        p.playMode  = EFM_MODE_TIGHT;
        p.fold      = 68;
        p.tone      = 68;
        p.lfo1Rate  = 98; // audio-rate FM wobble!
        p.lfo1Depth = 64;
        p.lfo1Dest  = EFM_LFO_ALL;
        p.lfo1Shape = EFM_SHAPE_SH;
        p.driftAmt  = 66;
        p.slew       = 36;
        p.kitLevel   = 106;
        p.noiseMorph = 94;
        p.metalTune  = 74;
        break;
    }
}

static void clearKitSlot(EfmKitSlot &k, int8_t owner) {
    memset(&k, 0, sizeof(EfmKitSlot));
    k.ownerTimbre = owner;
    k.rng = 0x5A3C91E7u ^ ((uint32_t)(owner + 1) * 0x9E3779B9u);
    k.lastKitPitchHz = 110.0f;
}

static int acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return -1;
    if (!efmInitialized) efmInit();
    int s = efmSlotForTimbre[timbre];
    if (s >= 0 && s < kMaxEfmKits && efmPool[s].ownerTimbre == timbre) {
        return s;
    }
    int pick = -1;
    for (int i = 0; i < kMaxEfmKits; ++i) {
        if (efmPool[i].ownerTimbre < 0) {
            pick = i;
            break;
        }
    }
    if (pick < 0) {
        pick = timbre % kMaxEfmKits;
        int8_t prevOwner = efmPool[pick].ownerTimbre;
        if (prevOwner >= 0 && prevOwner < NUMBER_OF_TIMBRES) {
            efmSlotForTimbre[prevOwner] = -1;
        }
    }
    clearKitSlot(efmPool[pick], (int8_t)timbre);
    efmSlotForTimbre[timbre] = (int8_t)pick;
    return pick;
}

void efmInit() {
    efmInitialized = true;
    for (int i = 0; i < kMaxEfmKits; ++i) {
        clearKitSlot(efmPool[i], -1);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        efmSlotForTimbre[t] = -1;
        fillFactoryPreset(efmParams[t], 0);
    }
}

void efmReset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!efmInitialized) efmInit();
    int s = efmSlotForTimbre[timbre];
    if (s >= 0 && s < kMaxEfmKits && efmPool[s].ownerTimbre == timbre) {
        clearKitSlot(efmPool[s], (int8_t)timbre);
    }
}

void efmLoadPreset(int timbre, uint8_t presetId) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!efmInitialized) efmInit();
    fillFactoryPreset(efmParams[timbre], presetId);
}

static int mapNoteToVoice(uint8_t note) {
    switch (note) {
    case 35: case 36: return EFM_VOICE_BD;
    case 38: case 40: return EFM_VOICE_SD;
    case 37: case 39: return EFM_VOICE_RS;
    case 41: case 43: case 45: return EFM_VOICE_LT;
    case 47: case 48: case 50: return EFM_VOICE_HT;
    case 42: case 44: return EFM_VOICE_CH;
    case 46: return EFM_VOICE_OH;
    case 49: case 51: case 52: case 53: case 55: case 57: case 59: return EFM_VOICE_CY;
    default:
        // Map arbitrary MIDI notes across the 8 drums cleanly
        return (int)(note % EFM_NUM_VOICES);
    }
}

void efmNoteOn(int timbre, uint8_t note, uint8_t velocity) {
    if (velocity == 0) return;
    int s = acquireSlot(timbre);
    if (s < 0) return;

    EfmKitSlot &k = efmPool[s];
    const EfmParams &p = efmParams[timbre];
    int vType = mapNoteToVoice(note);
    const EfmVoiceParams &vp = p.voice[vType];

    float velNorm = (float)velocity * (1.0f / 127.0f);
    float velGain = 0.25f + 0.75f * velNorm * velNorm;

    // Slight note-based pitch variation for multi-note GM groups (e.g. LT 41/43/45, HT 47/48/50)
    float noteOffsetSemis = 0.0f;
    if (vType == EFM_VOICE_LT) noteOffsetSemis = (float)((int)note - 43) * 1.5f;
    else if (vType == EFM_VOICE_HT) noteOffsetSemis = (float)((int)note - 48) * 1.5f;
    else if (vType == EFM_VOICE_CY && note > 49) noteOffsetSemis = (float)((int)note - 49) * 0.8f;

    // Base target pitch from voice pitch param (64 = 0 st, +-24 st)
    float pitchSemis = ((float)vp.pitch - 64.0f) * (24.0f / 63.0f) + noteOffsetSemis;
    float targetHz = kBaseFreqHz[vType] * fastExp2(pitchSemis * (1.0f / 12.0f));

    // Combined liquid glide time (kitGlide + per-voice glide + CC2 + ModWheel)
    float glideNorm = clampf(
        ((float)p.kitGlide * (1.0f / 127.0f)) * 0.70f +
        ((float)vp.glide   * (1.0f / 127.0f)) * 0.45f +
        k.smCcGlide * 0.65f +
        k.smModWheel * 0.50f,
        0.0f, 1.0f);
    float glideMs = paramToGlideMs(glideNorm);
    // Slew coeff at 1.5 kHz block rate
    float glideCoeff = msToSlewCoeff(glideMs, kBlockRate);

    // Bipolar sweep (-42 .. +42 semitones), scaled slightly by velocity
    float sweepSemis = ((float)vp.sweep - 64.0f) * (42.0f / 63.0f) * (0.65f + 0.45f * velNorm);
    float sweepMs = paramToSweepTimeMs(vp.sweepTime);
    float decayMs = paramToDecayMs(vp.decay) * (0.75f + 0.40f * velNorm);

    // Per-hit organic liquid drift (from LFO2 + micro random)
    float driftNorm = (float)p.driftAmt * (1.0f / 127.0f);
    float hitDriftPitch = (k.lfo2Val * 3.0f + nextRandBipolar(k.rng) * 1.2f) * driftNorm;
    float hitDriftRatio = (k.lfo2Val * 0.45f + nextRandBipolar(k.rng) * 0.25f) * driftNorm;

    // Determine target voice slot based on playMode
    int slotIdx = vType;
    bool liquidMorph = (p.playMode == EFM_MODE_LIQUID);
    if (liquidMorph) {
        slotIdx = 0;
        // Silence any stray other slots if mode was just switched
        for (int i = 1; i < EFM_NUM_VOICES; ++i) {
            if (k.voices[i].active) {
                k.voices[i].chokeMul = msToDecayMul(5.0f, kSynthSr);
                if (k.voices[i].chokeFade >= 1.0f) k.voices[i].chokeFade = 0.999f;
            }
        }
    } else {
        // CH chokes OH smoothly (4 ms)
        if (vType == EFM_VOICE_CH && k.voices[EFM_VOICE_OH].active) {
            k.voices[EFM_VOICE_OH].chokeMul = msToDecayMul(4.0f, kSynthSr);
            if (k.voices[EFM_VOICE_OH].chokeFade >= 1.0f) {
                k.voices[EFM_VOICE_OH].chokeFade = 0.999f;
            }
        }
        // Tight mode: limit to 3 simultaneous voices (soft-steal oldest)
        if (p.playMode == EFM_MODE_TIGHT) {
            int activeCount = 0;
            int oldestIdx = -1;
            uint32_t oldestOrder = 0xFFFFFFFFu;
            for (int i = 0; i < EFM_NUM_VOICES; ++i) {
                if (i != slotIdx && k.voices[i].active && k.voices[i].chokeFade >= 1.0f) {
                    ++activeCount;
                    if (k.voices[i].triggerOrder < oldestOrder) {
                        oldestOrder = k.voices[i].triggerOrder;
                        oldestIdx = i;
                    }
                }
            }
            if (activeCount >= 3 && oldestIdx >= 0) {
                k.voices[oldestIdx].chokeMul = msToDecayMul(6.0f, kSynthSr);
                k.voices[oldestIdx].chokeFade = 0.999f;
            }
        }
    }

    EfmVoiceState &v = k.voices[slotIdx];
    bool wasActiveLiquid = (liquidMorph && v.active != 0);

    v.active = 1;
    v.voiceType = (uint8_t)vType;
    v.triggerOrder = ++k.triggerSeq;

    v.targetPitchHz = targetHz;
    v.targetRatio   = paramToRatio(vp.ratio);
    float fmNorm    = (float)vp.fmAmt * (1.0f / 127.0f);
    v.targetFmAmt   = fmNorm * fmNorm * 10.5f * (0.55f + 0.60f * velNorm);
    v.targetColor   = (float)vp.color * (1.0f / 127.0f);
    v.targetPan     = ((float)vp.pan - 64.0f) * (1.0f / 63.0f);
    v.targetLevel   = (float)vp.level * (1.0f / 127.0f);
    v.glideCoeff    = glideCoeff;

    if (wasActiveLiquid) {
        // True Mono-Legato Liquid Morph: keep oscillator phases & current pitch/ratio/timbre
        // and glide seamlessly into the new drum!
        if (glideMs <= 0.5f) {
            v.curPitchHz = targetHz;
            v.curRatio   = v.targetRatio;
            v.curFmAmt   = v.targetFmAmt;
            v.curColor   = v.targetColor;
            v.curPan     = v.targetPan;
            v.curLevel   = v.targetLevel;
        }
        // Smoothly re-excite amplitude without zeroing (zero click!)
        v.attackEnv = (v.ampEnv > 0.15f) ? 1.0f : 0.2f;
        v.attackInc = 1.0f / (0.0012f * kSynthSr);
        v.ampEnv    = (v.ampEnv > 0.85f) ? v.ampEnv : 1.0f;
    } else {
        // Poly / Tight / fresh Liquid start
        if (glideMs > 0.5f && k.lastKitPitchHz > 18.0f) {
            v.curPitchHz = k.lastKitPitchHz;
        } else {
            v.curPitchHz = targetHz;
        }
        v.curRatio   = v.targetRatio;
        v.curFmAmt   = v.targetFmAmt;
        v.curColor   = v.targetColor;
        v.curPan     = v.targetPan;
        v.curLevel   = v.targetLevel;

        v.carPhase   = 0.0f;
        v.modPhase   = 0.0f;
        v.op3Phase   = 0.0f;
        v.lastCarOut = 0.0f;
        v.attackEnv  = 0.0f;
        v.attackInc  = 1.0f / (0.0006f * kSynthSr); // crisp 0.6 ms anti-click attack
        v.ampEnv     = 1.0f;
    }

    v.ampDecayMul   = msToDecayMul(decayMs, kSynthSr);
    v.fmEnv         = 1.0f;
    v.fmDecayMul    = msToDecayMul(decayMs * 0.55f + 8.0f, kSynthSr);
    v.sweepEnv      = 1.0f;
    v.sweepDecayMul = msToDecayMul(sweepMs, kBlockRate);
    v.sweepSemis    = sweepSemis;
    v.chokeFade     = 1.0f;
    v.chokeMul      = 1.0f;
    v.velocity      = velGain;
    v.hitDriftPitch = hitDriftPitch;
    v.hitDriftRatio = hitDriftRatio;
    v.burstPhase    = 0.0f;

    // Update shared kit pitch memory immediately if glide == 0 (otherwise updated during render)
    if (glideMs <= 0.5f) {
        k.lastKitPitchHz = targetHz;
    }
}

void efmSetModSource(int timbre, int source, float value) {
    int s = acquireSlot(timbre);
    if (s < 0) return;
    EfmKitSlot &k = efmPool[s];

    switch (source) {
    case MATRIX_SOURCE_MODWHEEL:
        k.rawModWheel = clampf(value, 0.0f, 1.0f);
        break;
    case MATRIX_SOURCE_PITCHBEND:
        k.rawPitchBend = clampf(value, -1.0f, 1.0f);
        break;
    case MATRIX_SOURCE_CC1:
    case MATRIX_SOURCE_USER_CC1:
        k.rawCcPitch = clampf(value, -1.0f, 1.0f);
        break;
    case MATRIX_SOURCE_CC2:
    case MATRIX_SOURCE_USER_CC2:
        k.rawCcGlide = clampf(value, 0.0f, 1.0f);
        break;
    case MATRIX_SOURCE_CC3:
    case MATRIX_SOURCE_USER_CC3:
        k.rawCcFm = clampf(value, -1.0f, 1.0f);
        break;
    case MATRIX_SOURCE_CC4:
    case MATRIX_SOURCE_USER_CC4:
        k.rawCcRatioDec = clampf(value, -1.0f, 1.0f);
        break;
    default:
        break;
    }
}

__attribute__((section(".itcm_text")))
uint8_t efmRenderBlock(int timbre, float *outStereo, float volumeGain) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }
    if (!efmInitialized) efmInit();
    int s = efmSlotForTimbre[timbre];
    if (s < 0 || s >= kMaxEfmKits || efmPool[s].ownerTimbre != timbre) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }

    EfmKitSlot &k = efmPool[s];
    const EfmParams &p = efmParams[timbre];

    // 1. Control-rate modulation smoothing (1.5 kHz) — fast rational 1-pole (no expf)
    float slewMs = 2.0f + ((float)p.slew * (1.0f / 127.0f)) * 178.0f;
    float smC = 2.5f / (2.5f + slewMs * (kBlockRate * 0.001f));
    k.smModWheel   += (k.rawModWheel   - k.smModWheel)   * smC;
    k.smPitchBend  += (k.rawPitchBend  - k.smPitchBend)  * smC;
    k.smCcPitch    += (k.rawCcPitch    - k.smCcPitch)    * smC;
    k.smCcGlide    += (k.rawCcGlide    - k.smCcGlide)    * smC;
    k.smCcFm       += (k.rawCcFm       - k.smCcFm)       * smC;
    k.smCcRatioDec += (k.rawCcRatioDec - k.smCcRatioDec) * smC;

    // 2. Advance LFO1 (0.05 Hz .. 40 Hz exponential)
    float lfo1Hz = 0.05f * fastExp2((float)p.lfo1Rate * (9.64385f / 127.0f));
    float lfo1Inc = lfo1Hz * (1.0f / kBlockRate);
    k.lfo1Phase += lfo1Inc;
    bool lfo1Wrapped = false;
    if (k.lfo1Phase >= 1.0f) {
        k.lfo1Phase -= 1.0f;
        if (k.lfo1Phase >= 1.0f) k.lfo1Phase = 0.0f;
        lfo1Wrapped = true;
    }
    switch (p.lfo1Shape) {
    case EFM_SHAPE_SIN:
        k.lfo1Val = fastSin01(k.lfo1Phase);
        break;
    case EFM_SHAPE_TRI:
        k.lfo1Val = 1.0f - 4.0f * fabsf(k.lfo1Phase - 0.5f);
        break;
    case EFM_SHAPE_DRIFT:
        if (lfo1Wrapped) k.lfo1DriftTarget = nextRandBipolar(k.rng);
        k.lfo1DriftState += (k.lfo1DriftTarget - k.lfo1DriftState) * clampf(lfo1Inc * 4.0f, 0.002f, 0.5f);
        k.lfo1Val = k.lfo1DriftState;
        break;
    case EFM_SHAPE_SAW:
        k.lfo1Val = k.lfo1Phase * 2.0f - 1.0f;
        break;
    case EFM_SHAPE_SH:
    default:
        if (lfo1Wrapped) k.lfo1ShTarget = nextRandBipolar(k.rng);
        k.lfo1Val += (k.lfo1ShTarget - k.lfo1Val) * 0.35f;
        break;
    }

    // 3. Advance LFO2 (slow organic Brownian drift ~0.35 Hz)
    k.lfo2Phase += 0.35f * (1.0f / kBlockRate);
    if (k.lfo2Phase >= 1.0f) {
        k.lfo2Phase -= 1.0f;
        k.lfo2Target = nextRandBipolar(k.rng);
    }
    k.lfo2Val += (k.lfo2Target - k.lfo2Val) * 0.004f;

    // Quick idle check before allocating/clearing accumulators
    uint8_t activeMask = 0;
    for (int i = 0; i < EFM_NUM_VOICES; ++i) {
        if (k.voices[i].active) activeMask |= (uint8_t)(1u << i);
    }
    if (activeMask == 0) {
        k.prevOutL = 0.0f;
        k.prevOutR = 0.0f;
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }

    // Effective LFO1 depth (boosted by ModWheel)
    float lfoDepth = clampf((float)p.lfo1Depth * (1.0f / 127.0f) + k.smModWheel * 0.45f, 0.0f, 1.35f);
    float lfoSig = k.lfo1Val * lfoDepth;

    // Global modulation offsets
    float globPitchSemis = k.smPitchBend * 12.0f + k.smCcPitch * 12.0f;
    float globRatioMul   = fastExp2(k.smCcRatioDec * 1.2f);
    float globFmMul      = clampf(1.0f + k.smCcFm * 1.2f, 0.05f, 2.8f);
    float globDecayRate  = clampf(1.0f - k.smCcRatioDec * 0.35f, 0.45f, 1.8f);

    if (p.lfo1Dest == EFM_LFO_PITCH || p.lfo1Dest == EFM_LFO_ALL) globPitchSemis += lfoSig * 7.0f;
    if (p.lfo1Dest == EFM_LFO_RATIO || p.lfo1Dest == EFM_LFO_ALL) globRatioMul   *= fastExp2(lfoSig * 0.9f);
    if (p.lfo1Dest == EFM_LFO_FM    || p.lfo1Dest == EFM_LFO_ALL) globFmMul       = clampf(globFmMul * (1.0f + lfoSig * 0.85f), 0.05f, 3.0f);
    if (p.lfo1Dest == EFM_LFO_DECAY || p.lfo1Dest == EFM_LFO_ALL) globDecayRate   = clampf(globDecayRate * (1.0f - lfoSig * 0.35f), 0.45f, 1.8f);

    float globPitchMul = fastExp2(globPitchSemis * (1.0f / 12.0f));

    // 24 kHz half-block stereo accumulators + shared White<->Metallic noise source (16 frames)
    float accL[kHalfBlock];
    float accR[kHalfBlock];
    float noiseBuf[kHalfBlock];
    for (int n = 0; n < kHalfBlock; ++n) {
        accL[n] = 0.0f;
        accR[n] = 0.0f;
    }

    // Generate kit-shared morphed noise buffer (0 = White .. 127 = 4-osc Metallic XOR cluster)
    // Only ~8 integer ops/sample x 16 = ~128 cycles total (<0.05% CPU)!
    uint32_t rng = k.rng;
    const float nm = (float)p.noiseMorph * (1.0f / 127.0f);
    const float wGain = 1.0f - nm;
    const float mGain = nm;
    if (mGain > 0.005f) {
        const float mtMul = fastExp2(((float)p.metalTune - 64.0f) * (18.0f / 63.0f) * (1.0f / 12.0f)) * globPitchMul;
        const float hzToU32 = 4294967296.0f * kInvSynthSr;
        const uint32_t inc0 = (uint32_t)(clampf(317.0f * mtMul, 40.0f, 11000.0f) * hzToU32);
        const uint32_t inc1 = (uint32_t)(clampf(523.0f * mtMul, 40.0f, 11000.0f) * hzToU32);
        const uint32_t inc2 = (uint32_t)(clampf(863.0f * mtMul, 40.0f, 11000.0f) * hzToU32);
        const uint32_t inc3 = (uint32_t)(clampf(1399.0f * mtMul, 40.0f, 11000.0f) * hzToU32);
        uint32_t mp0 = k.metalPh[0], mp1 = k.metalPh[1], mp2 = k.metalPh[2], mp3 = k.metalPh[3];
        for (int n = 0; n < kHalfBlock; ++n) {
            mp0 += inc0; mp1 += inc1; mp2 += inc2; mp3 += inc3;
            uint32_t sumB = (mp0 >> 31) + (mp1 >> 31) + (mp2 >> 31) + (mp3 >> 31);
            float cluster = (float)((int)sumB - 2) * 0.5f;
            float xClang  = (((mp0 ^ mp1 ^ mp2 ^ mp3) >> 31) != 0u) ? 1.0f : -1.0f;
            float metal   = cluster * 0.65f + xClang * 0.35f;
            float wn      = (wGain > 0.005f) ? nextRandBipolar(rng) : 0.0f;
            noiseBuf[n]   = wn * wGain + metal * mGain;
        }
        k.metalPh[0] = mp0; k.metalPh[1] = mp1; k.metalPh[2] = mp2; k.metalPh[3] = mp3;
    } else {
        for (int n = 0; n < kHalfBlock; ++n) {
            noiseBuf[n] = nextRandBipolar(rng);
        }
    }

    uint8_t activeCount = 0;
    uint32_t latestOrder = 0;
    float latestPitchHz = k.lastKitPitchHz;

    // 4. Render active voices at 24 kHz (16 samples/block, register-only inner loop, 1.5 kHz glides)
    for (int i = 0; i < EFM_NUM_VOICES; ++i) {
        if ((activeMask & (1u << i)) == 0) continue;
        ++activeCount;

        EfmVoiceState &vs = k.voices[i];
        const float gc = vs.glideCoeff;

        // Block-rate (1.5 kHz) liquid exponential glides
        float curPitchHz = vs.curPitchHz + (vs.targetPitchHz - vs.curPitchHz) * gc;
        float curRatio   = vs.curRatio   + (vs.targetRatio   - vs.curRatio)   * gc;
        float curFmAmt   = vs.curFmAmt   + (vs.targetFmAmt   - vs.curFmAmt)   * gc;
        float curColor   = vs.curColor   + (vs.targetColor   - vs.curColor)   * gc;
        float curPan     = vs.curPan     + (vs.targetPan     - vs.curPan)     * gc;
        float curLevel   = vs.curLevel   + (vs.targetLevel   - vs.curLevel)   * gc;
        vs.curPitchHz = curPitchHz;
        vs.curRatio   = curRatio;
        vs.curFmAmt   = curFmAmt;
        vs.curColor   = curColor;
        vs.curPan     = curPan;
        vs.curLevel   = curLevel;

        // Block-rate bipolar pitch sweep
        float instHz = curPitchHz * globPitchMul * fastExp2(vs.hitDriftPitch * (1.0f / 12.0f));
        if (vs.sweepEnv > 0.0005f && fabsf(vs.sweepSemis) > 0.05f) {
            instHz *= fastExp2(vs.sweepSemis * vs.sweepEnv * (1.0f / 12.0f));
            vs.sweepEnv *= vs.sweepDecayMul;
        }
        if (instHz < 18.0f)    instHz = 18.0f;
        if (instHz > 11000.0f) instHz = 11000.0f;

        float effRatio = clampf((curRatio + vs.hitDriftRatio) * globRatioMul, 0.12f, 12.0f);
        float modHz = instHz * effRatio;
        if (modHz > 11500.0f) modHz = 11500.0f;

        const float carInc = instHz * kInvSynthSr;
        const float modInc = modHz * kInvSynthSr;
        const float fmBase = curFmAmt * globFmMul;
        const float panFrac = 0.5f + 0.45f * curPan;
        const float panR = panFrac * vs.velocity * curLevel;
        const float panL = (1.0f - panFrac) * vs.velocity * curLevel;
        const float ampDecayAdj = 1.0f - (1.0f - vs.ampDecayMul) * globDecayRate;
        const float fmDecayMul  = vs.fmDecayMul;
        const float attackInc   = vs.attackInc;
        const float chokeMul    = vs.chokeMul;
        const uint8_t vType     = vs.voiceType;

        // Load hot state into FPU registers
        float carPhase   = vs.carPhase;
        float modPhase   = vs.modPhase;
        float lastCarOut = vs.lastCarOut;
        float ampEnv     = vs.ampEnv;
        float attackEnv  = vs.attackEnv;
        float fmEnv      = vs.fmEnv;
        float chokeFade  = vs.chokeFade;
        float noiseLp    = vs.noiseLp;

        if (vType >= EFM_VOICE_CH) {
            // 3-op cross-FM metallic shimmer (CH / OH / CY)
            float op3Phase = vs.op3Phase;
            const float op3Inc = clampf(instHz * (1.41421f + curColor * 2.31f), 20.0f, 11500.0f) * kInvSynthSr;
            const float op3Amt = 0.4f + curColor * 1.8f;
            const float fbAmt  = curColor * 0.22f;
            const float dryMix = 1.0f - curColor * 0.55f;
            const float hpMix  = curColor * 0.85f;
            const float fmScale = fmBase * 0.25f;

            for (int n = 0; n < kHalfBlock; ++n) {
                carPhase += carInc; if (carPhase >= 1.0f) carPhase -= 1.0f;
                modPhase += modInc; if (modPhase >= 1.0f) modPhase -= 1.0f;
                op3Phase += op3Inc; if (op3Phase >= 1.0f) op3Phase -= 1.0f;

                float op3 = fastSin01(op3Phase);
                float mod = fastSin01(modPhase + op3 * op3Amt);
                float car = fastSin01(carPhase + mod * (fmScale * (0.25f + 0.75f * fmEnv)) + lastCarOut * fbAmt);
                lastCarOut = car;
                // Blend 3-op FM metal with morphed White<->Metallic noise source
                float src = car * (1.0f - curColor * 0.45f) + noiseBuf[n] * (curColor * 0.65f);
                float hp = src - noiseLp;
                noiseLp += hp * 0.38f;
                float sample = (src * dryMix + hp * hpMix) * (ampEnv * attackEnv * chokeFade);
                accL[n] += sample * panL;
                accR[n] += sample * panR;

                if (attackEnv < 1.0f) { attackEnv += attackInc; if (attackEnv > 1.0f) attackEnv = 1.0f; }
                ampEnv    *= ampDecayAdj;
                fmEnv     *= fmDecayMul;
                chokeFade *= chokeMul;
            }
            vs.op3Phase = op3Phase;
        } else if (vType == EFM_VOICE_SD || vType == EFM_VOICE_RS) {
            // 2-op FM body + FM-modulated noise burst (SD / RS)
            float noiseHp    = vs.noiseHp;
            float burstPhase = vs.burstPhase;
            const float dryMix  = 1.0f - curColor * 0.55f;
            const float nzMix   = curColor * 1.15f;
            const float fmScale = fmBase * 0.22f;
            const bool isRs     = (vType == EFM_VOICE_RS);

            for (int n = 0; n < kHalfBlock; ++n) {
                carPhase += carInc; if (carPhase >= 1.0f) carPhase -= 1.0f;
                modPhase += modInc; if (modPhase >= 1.0f) modPhase -= 1.0f;

                float mod  = fastSin01(modPhase);
                float body = fastSin01(carPhase + mod * (fmScale * (0.25f + 0.75f * fmEnv)));
                float nz   = noiseBuf[n];
                noiseLp += (nz - noiseLp) * 0.45f;
                noiseHp += (noiseLp - noiseHp) * 0.18f;
                float bpNz = (noiseLp - noiseHp) * (1.2f + 0.8f * mod);

                float noiseEnv = fmEnv;
                if (isRs && burstPhase < 0.022f) {
                    burstPhase += kInvSynthSr;
                    noiseEnv *= (0.45f + 0.55f * fabsf(fastSin01(burstPhase * 135.0f)));
                }
                float sample = (body * dryMix + bpNz * (nzMix * noiseEnv)) * (ampEnv * attackEnv * chokeFade);
                lastCarOut = body;
                accL[n] += sample * panL;
                accR[n] += sample * panR;

                if (attackEnv < 1.0f) { attackEnv += attackInc; if (attackEnv > 1.0f) attackEnv = 1.0f; }
                ampEnv    *= ampDecayAdj;
                fmEnv     *= fmDecayMul;
                chokeFade *= chokeMul;
            }
            vs.noiseHp    = noiseHp;
            vs.burstPhase = burstPhase;
        } else {
            // 2-op FM + carrier self-feedback (BD / LT / HT)
            const float fbMod   = curColor * 0.28f;
            const float fbCar   = curColor * 0.18f;
            const float fmScale = fmBase * 0.24f;

            for (int n = 0; n < kHalfBlock; ++n) {
                carPhase += carInc; if (carPhase >= 1.0f) carPhase -= 1.0f;
                modPhase += modInc; if (modPhase >= 1.0f) modPhase -= 1.0f;

                float mod = fastSin01(modPhase + lastCarOut * fbMod);
                float car = fastSin01(carPhase + mod * (fmScale * (0.25f + 0.75f * fmEnv)) + lastCarOut * fbCar);
                lastCarOut = car;
                float sample = car * (ampEnv * attackEnv * chokeFade);
                accL[n] += sample * panL;
                accR[n] += sample * panR;

                if (attackEnv < 1.0f) { attackEnv += attackInc; if (attackEnv > 1.0f) attackEnv = 1.0f; }
                ampEnv    *= ampDecayAdj;
                fmEnv     *= fmDecayMul;
                chokeFade *= chokeMul;
            }
        }

        // Store back only the hot registers
        vs.carPhase   = carPhase;
        vs.modPhase   = modPhase;
        vs.lastCarOut = lastCarOut;
        vs.ampEnv     = ampEnv;
        vs.attackEnv  = attackEnv;
        vs.fmEnv      = fmEnv;
        vs.chokeFade  = chokeFade;
        vs.noiseLp    = noiseLp;

        if (vs.triggerOrder >= latestOrder) {
            latestOrder = vs.triggerOrder;
            latestPitchHz = curPitchHz;
        }
        if (ampEnv < 0.0004f || chokeFade < 0.0005f) {
            vs.active = 0;
            vs.ampEnv = 0.0f;
        }
    }
    k.rng = rng;
    k.lastKitPitchHz = latestPitchHz;

    // 5. Global Sin-Wavefolder / Decimator + Tilt Tone + 2x Linear Upsample (24 kHz -> 48 kHz), ZERO divides!
    const float foldNorm   = (float)p.fold * (1.0f / 127.0f);
    const float foldDrive  = (0.25f + foldNorm * 0.85f);
    const bool  hasFold    = (foldNorm > 0.01f);
    const bool  hasDecim   = (foldNorm > 0.35f);
    const float decimStep  = hasDecim ? (1.0f / (1.0f + (foldNorm - 0.35f) * 10.0f)) : 1.0f;
    const float decimMix   = hasDecim ? clampf((foldNorm - 0.35f) * 1.1f, 0.0f, 0.7f) : 0.0f;
    const float toneNorm   = ((float)p.tone - 64.0f) * (1.0f / 63.0f);
    const bool  hasTone    = (fabsf(toneNorm) > 0.02f);
    const float lpAlpha    = 0.14f + (1.0f - fabsf(toneNorm)) * 0.22f;
    const float masterGain = ((float)p.kitLevel * (1.0f / 127.0f)) * volumeGain * 1.35f;

    float toneLpL = k.toneLpL, toneLpR = k.toneLpR;
    float holdL   = k.holdL,   holdR   = k.holdR;
    float prevL   = k.prevOutL, prevR  = k.prevOutR;
    float dPhase  = k.decimPhase;

    for (int n = 0; n < kHalfBlock; ++n) {
        float l = accL[n];
        float r = accR[n];

        if (hasFold) {
            // True trigonometric sin-wavefolder via DTCMRAM sinTable (0 divides!)
            float fl = fastSin01(l * foldDrive);
            float fr = fastSin01(r * foldDrive);
            l = l * (1.0f - foldNorm) + fl * foldNorm;
            r = r * (1.0f - foldNorm) + fr * foldNorm;

            if (hasDecim) {
                dPhase += decimStep;
                if (dPhase >= 1.0f) {
                    dPhase -= 1.0f;
                    holdL = l;
                    holdR = r;
                }
                l = l * (1.0f - decimMix) + holdL * decimMix;
                r = r * (1.0f - decimMix) + holdR * decimMix;
            }
        }

        if (hasTone) {
            toneLpL += (l - toneLpL) * lpAlpha;
            toneLpR += (r - toneLpR) * lpAlpha;
            if (toneNorm < 0.0f) {
                float w = -toneNorm;
                l = l * (1.0f - w) + toneLpL * (w * 1.25f);
                r = r * (1.0f - w) + toneLpR * (w * 1.25f);
            } else {
                l += (l - toneLpL) * (toneNorm * 0.9f);
                r += (r - toneLpR) * (toneNorm * 0.9f);
            }
        }

        float curL = softClip(l * masterGain);
        float curR = softClip(r * masterGain);

        // 2x linear upsample to 48 kHz stereo interleaved output
        int idx = n * 4;
        outStereo[idx + 0] = 0.5f * (prevL + curL);
        outStereo[idx + 1] = 0.5f * (prevR + curR);
        outStereo[idx + 2] = curL;
        outStereo[idx + 3] = curR;
        prevL = curL;
        prevR = curR;
    }

    k.toneLpL    = toneLpL;
    k.toneLpR    = toneLpR;
    k.holdL      = holdL;
    k.holdR      = holdR;
    k.prevOutL   = prevL;
    k.prevOutR   = prevR;
    k.decimPhase = dPhase;

    return activeCount;
}

uint8_t efmGetParam(int timbre, int paramId) {
    if (!efmInitialized) efmInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= EFM_PARAM_COUNT) {
        return 0;
    }
    const EfmParams &p = efmParams[timbre];
    if (paramId < EFM_GLOBAL_BASE) {
        int v = paramId / EFM_VP_COUNT;
        int vp = paramId % EFM_VP_COUNT;
        const EfmVoiceParams &vv = p.voice[v];
        switch (vp) {
        case EFM_VP_PITCH:    return vv.pitch;
        case EFM_VP_RATIO:    return vv.ratio;
        case EFM_VP_FM_AMT:   return vv.fmAmt;
        case EFM_VP_DECAY:    return vv.decay;
        case EFM_VP_SWEEP:    return vv.sweep;
        case EFM_VP_SWEEP_TM: return vv.sweepTime;
        case EFM_VP_GLIDE:    return vv.glide;
        case EFM_VP_COLOR:    return vv.color;
        case EFM_VP_LEVEL:    return vv.level;
        case EFM_VP_PAN:      return vv.pan;
        default: return 0;
        }
    }
    switch (paramId) {
    case EFM_GP_KIT_GLIDE:  return p.kitGlide;
    case EFM_GP_PLAY_MODE:  return p.playMode;
    case EFM_GP_FOLD:       return p.fold;
    case EFM_GP_TONE:       return p.tone;
    case EFM_GP_LFO1_RATE:  return p.lfo1Rate;
    case EFM_GP_LFO1_DEPTH: return p.lfo1Depth;
    case EFM_GP_LFO1_DEST:  return p.lfo1Dest;
    case EFM_GP_LFO1_SHAPE: return p.lfo1Shape;
    case EFM_GP_DRIFT_AMT:  return p.driftAmt;
    case EFM_GP_SLEW:       return p.slew;
    case EFM_GP_KIT_LEVEL:   return p.kitLevel;
    case EFM_GP_PRESET_ID:   return p.presetId;
    case EFM_GP_NOISE_MORPH: return p.noiseMorph;
    case EFM_GP_METAL_TUNE:  return p.metalTune;
    default: return 0;
    }
}

void efmSetParam(int timbre, int paramId, uint8_t value) {
    if (!efmInitialized) efmInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= EFM_PARAM_COUNT) {
        return;
    }
    EfmParams &p = efmParams[timbre];
    if (paramId < EFM_GLOBAL_BASE) {
        if (value > 127) value = 127;
        int v = paramId / EFM_VP_COUNT;
        int vp = paramId % EFM_VP_COUNT;
        EfmVoiceParams &vv = p.voice[v];
        switch (vp) {
        case EFM_VP_PITCH:    vv.pitch     = value; break;
        case EFM_VP_RATIO:    vv.ratio     = value; break;
        case EFM_VP_FM_AMT:   vv.fmAmt     = value; break;
        case EFM_VP_DECAY:    vv.decay     = value; break;
        case EFM_VP_SWEEP:    vv.sweep     = value; break;
        case EFM_VP_SWEEP_TM: vv.sweepTime = value; break;
        case EFM_VP_GLIDE:    vv.glide     = value; break;
        case EFM_VP_COLOR:    vv.color     = value; break;
        case EFM_VP_LEVEL:    vv.level     = value; break;
        case EFM_VP_PAN:      vv.pan       = value; break;
        default: break;
        }
        return;
    }
    switch (paramId) {
    case EFM_GP_KIT_GLIDE:  p.kitGlide  = (value > 127) ? 127 : value; break;
    case EFM_GP_PLAY_MODE:  p.playMode  = (value > EFM_MODE_LIQUID) ? EFM_MODE_LIQUID : value; break;
    case EFM_GP_FOLD:       p.fold      = (value > 127) ? 127 : value; break;
    case EFM_GP_TONE:       p.tone      = (value > 127) ? 127 : value; break;
    case EFM_GP_LFO1_RATE:  p.lfo1Rate  = (value > 127) ? 127 : value; break;
    case EFM_GP_LFO1_DEPTH: p.lfo1Depth = (value > 127) ? 127 : value; break;
    case EFM_GP_LFO1_DEST:  p.lfo1Dest  = (value > EFM_LFO_ALL) ? EFM_LFO_ALL : value; break;
    case EFM_GP_LFO1_SHAPE: p.lfo1Shape = (value > EFM_SHAPE_SH) ? EFM_SHAPE_SH : value; break;
    case EFM_GP_DRIFT_AMT:  p.driftAmt  = (value > 127) ? 127 : value; break;
    case EFM_GP_SLEW:       p.slew      = (value > 127) ? 127 : value; break;
    case EFM_GP_KIT_LEVEL:  p.kitLevel  = (value > 127) ? 127 : value; break;
    case EFM_GP_PRESET_ID:
        if (value >= EFM_NUM_PRESETS) value = EFM_NUM_PRESETS - 1;
        fillFactoryPreset(p, value);
        break;
    case EFM_GP_NOISE_MORPH: p.noiseMorph = (value > 127) ? 127 : value; break;
    case EFM_GP_METAL_TUNE:  p.metalTune  = (value > 127) ? 127 : value; break;
    default: break;
    }
}

void efmCopyParamsOut(int timbre, void *dst) {
    if (!efmInitialized) efmInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == 0) return;
    memcpy(dst, &efmParams[timbre], sizeof(EfmParams));
}

void efmCopyParamsIn(int timbre, const void *src) {
    if (!efmInitialized) efmInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == 0) return;
    memcpy(&efmParams[timbre], src, sizeof(EfmParams));
}

const char* efmGetVoiceName(int voice) {
    if (voice < 0 || voice >= EFM_NUM_VOICES) return "BD";
    return kVoiceNames[voice];
}

const char* efmGetPresetName(int presetId) {
    if (presetId < 0 || presetId >= EFM_NUM_PRESETS) return kPresetNames[0];
    return kPresetNames[presetId];
}

uint8_t efmGetVoiceDefaultNote(int voice) {
    if (voice < 0 || voice >= EFM_NUM_VOICES) return 36;
    return kDefaultVoiceNotes[voice];
}
