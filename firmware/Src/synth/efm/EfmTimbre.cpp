/*
 * EfmTimbre.cpp — 8-piece Liquid FM Drumkit (Machinedrum EFM / Autechre-inspired)
 * for preenfm3-Evo.
 */
#include "EfmTimbre.h"
#include "Common.h"
#include "DrumBusDrive.h"
#include <math.h>
#include <string.h>

static constexpr float kSr         = 47916.0f;
static constexpr float kSynthSr    = 23958.0f; // 24 kHz internal synthesis (2x upsampled to 48 kHz)
static constexpr float kInvSynthSr = 1.0f / kSynthSr;
static constexpr int   kBlockSize  = 32;
static constexpr int   kHalfBlock  = 16;       // 16 frames @ 24 kHz -> 32 frames @ 48 kHz
static constexpr float kBlockRate  = kSr / (float) kBlockSize; // ~1497.375 Hz
static constexpr int   kMaxEfmKits = NUMBER_OF_TIMBRES;

extern float sinTable[]; // 2048-entry sine LUT in zero-wait-state DTCMRAM

static const char* const kVoiceNames[EFM_NUM_VOICES] = {
    "BD", "SD", "RS", "LT", "HT", "CH", "OH", "CY"
};

static const char* const kPresetNames[EFM_NUM_PRESETS] = {
    "Liquid", "Morph1", "Buchla", "Glitch"
};

static const uint8_t kDefaultVoiceNotes[EFM_NUM_VOICES] = {
    36, 38, 37, 43, 48, 42, 46, 49
};

// Base carrier frequencies (Hz) when voice pitch == 64 (range +-30 semitones)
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

// 128-entry exponential Ratio LUT (0.25 .. 14.00) with magnetic harmonic plateaus
// at 0.25, 0.50, 0.75, 1.00, 1.50, 2.00, 3.00, 4.00, 5.00, 6.00, 8.00, 10.0, 12.0, 14.0
// (+22 steps ~= 1 octave of Ratio, with smooth inharmonic values between plateaus).
static const float kRatioLut[128] = {
     0.2500f,  0.2584f,  0.2671f,  0.2760f,  0.2853f,  0.2949f,  0.3048f,  0.3150f, //   0..  7
     0.3256f,  0.3365f,  0.3478f,  0.3594f,  0.3715f,  0.3840f,  0.3969f,  0.4102f, //   8.. 15
     0.4239f,  0.4382f,  0.4529f,  0.4681f,  0.4838f,  0.5000f,  0.5000f,  0.5000f, //  16.. 23
     0.5188f,  0.5383f,  0.5585f,  0.5794f,  0.6012f,  0.6238f,  0.6472f,  0.6715f, //  24.. 31
     0.6967f,  0.7229f,  0.7500f,  0.7500f,  0.7775f,  0.8059f,  0.8354f,  0.8660f, //  32.. 39
     0.8977f,  0.9306f,  0.9647f,  1.0000f,  1.0000f,  1.0000f,  1.0375f,  1.0765f, //  40.. 47
     1.1169f,  1.1589f,  1.2024f,  1.2475f,  1.2944f,  1.3430f,  1.3934f,  1.4457f, //  48.. 55
     1.5000f,  1.5000f,  1.5000f,  1.5629f,  1.6285f,  1.6968f,  1.7680f,  1.8422f, //  56.. 63
     1.9195f,  2.0000f,  2.0000f,  2.0000f,  2.0751f,  2.1530f,  2.2339f,  2.3177f, //  64.. 71
     2.4048f,  2.4951f,  2.5887f,  2.6859f,  2.7868f,  2.8914f,  3.0000f,  3.0000f, //  72.. 79
     3.0000f,  3.1259f,  3.2570f,  3.3936f,  3.5360f,  3.6844f,  3.8389f,  4.0000f, //  80.. 87
     4.0000f,  4.0000f,  4.1826f,  4.3734f,  4.5731f,  4.7818f,  5.0000f,  5.0000f, //  88.. 95
     5.0000f,  5.2332f,  5.4772f,  5.7327f,  6.0000f,  6.0000f,  6.0000f,  6.2517f, //  96..103
     6.5140f,  6.7873f,  7.0720f,  7.3687f,  7.6779f,  8.0000f,  8.0000f,  8.0000f, // 104..111
     8.3651f,  8.7469f,  9.1461f,  9.5635f, 10.0000f, 10.0000f, 10.3714f, 10.7565f, // 112..119
    11.1560f, 11.5703f, 12.0000f, 12.0000f, 12.4715f, 12.9615f, 13.4707f, 14.0000f  // 120..127
};

float efmParamToRatio(uint8_t v) {
    return kRatioLut[v & 0x7Fu];
}

bool efmIsHarmonicRatio(uint8_t v) {
    float r4 = kRatioLut[v & 0x7Fu] * 4.0f;
    return fabsf(r4 - floorf(r4 + 0.5f)) < 0.002f;
}

// Zero-branch DTCMRAM sine lookup for phase in [0, 1) (handles negative FM offsets via 2's complement)
static inline float fastSin01(float p) {
    return sinTable[((int)(p * 2048.0f)) & 0x7FF];
}

// Fast odd-harmonic hollow/square wave from phase (band-softened via cubic saturation of sine)
static inline float fastHollow01(float p) {
    float s = sinTable[((int)(p * 2048.0f)) & 0x7FF];
    float s3 = s * 2.4f;
    if (s3 > 1.5f) s3 = 1.5f;
    if (s3 < -1.5f) s3 = -1.5f;
    return s3 * (1.0f - 0.14814815f * s3 * s3);
}

// Fast 2^x on [-8, +8] using IEEE-754 exponent + cubic minimax (<0.015% error)
__attribute__((noinline))
static float fastExp2(float x) {
    if (x < -8.0f) x = -8.0f;
    if (x > 8.0f)  x = 8.0f;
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
    uint8_t  voiceType;     // 0..7
    uint8_t  algo;          // Target/current algo (0..3)
    uint8_t  prevAlgo;      // Previous algo during smooth Liquid crossfade
    uint8_t  burstCount;    // Remaining bounce retrigs
    uint8_t  burstBuzz;
    uint32_t triggerOrder;  // For Tight mode oldest-voice stealing

    // Oscillators (phase in [0, 1))
    float carPhase;
    float modPhase;
    float op3Phase;
    float lastCarOut;

    // Liquid glided parameters (including continuous topology & spectral tone!)
    float curPitchHz,   targetPitchHz;
    float curRatio,     targetRatio;
    float curFmAmt,     targetFmAmt;
    float curColor,     targetColor;
    float curOp3Amt,    targetOp3Amt;
    float curNoiseMix,  targetNoiseMix;
    float curNoiseSust, targetNoiseSust;
    float curTone,      targetTone;
    float curPan,       targetPan;
    float curLevel,     targetLevel;
    float glideCoeff;
    float algoMix;          // 0..1 crossfade from prevAlgo -> algo
    float algoInc;          // Per-sample crossfade increment

    // Envelopes
    float ampEnv;
    float ampDecayMul;
    float attackEnv;
    float attackInc;
    float fmEnv;
    float fmDecayMul;
    float sweepEnv;
    float sweepDecayMul;
    float sweepSemis;
    float chokeFade;
    float chokeMul;

    // Burst / Retrig state
    float burstPhase;
    float burstInc;

    // Per-hit & 1-pole voice filter state
    float velocity;
    float hitDriftPitch;
    float hitDriftRatio;
    float noiseLp;
    float bodyLp;

    // Per-block precomputed coefficients (computed once in control-rate prep)
    float blkCarInc;
    float blkCarIncStep;
    float blkModInc;
    float blkModIncStep;
    float blkOp3Inc;
    float blkFmScale;
    float blkFbAmt;
    float blkDryMix;
    float blkNzMix;
    float blkNzSust;
    float blkNzLpC;
    float blkNzHpMix;
    float blkBodyLpC;
    float blkBodyTilt;
    float blkPanL;
    float blkPanR;
    float blkBurstInc;
};

struct EfmBlockPlan {
    uint8_t  activeMask;
    uint8_t  activeCount;
    uint8_t  fltMode;       // 0=off, 1=LP, 2=HP
    uint8_t  hasFold;
    uint8_t  hasDecim;
    uint8_t  hasMetal;
    float    wGain;
    float    mGain;
    uint32_t metalInc[4];
    float    foldNorm;
    float    foldDrive;
    float    decimStep;
    float    bitLevels;
    float    invBitLvl;
    float    svfA1, svfA2, svfA3, svfK;
    float    bdBusBypass;   // 0..1 fraction of BD bypassing HP / heavy Decim
    float    masterGain;
};

struct EfmKitSlot {
    int8_t   ownerTimbre;
    uint32_t rng;
    uint32_t triggerSeq;
    float    lastKitPitchHz;
    float    lastKitRatio;
    float    lastKitFmAmt;

    // LFO1 & LFO2
    float    lfo1Phase, lfo1Val, lfo1ShTarget, lfo1DriftTarget, lfo1DriftState;
    float    lfo2Phase, lfo2Val, lfo2Target;

    // Raw & smoothed MIDI/Sequencer modulation sources
    float    rawModWheel, rawPitchBend, rawCcPitch, rawCcGlide, rawCcFmCut, rawCcRatioDec;
    float    smModWheel,  smPitchBend,  smCcPitch,  smCcGlide,  smCcFmCut,  smCcRatioDec;

    // Global 12 dB SVF filter, decimator, 4-osc metallic cluster & 2x upsampler state
    float    svfIc1L, svfIc2L, svfIc1R, svfIc2R;
    float    holdL, holdR;
    DrumBusDriveState busDrive;
    float    prevOutL, prevOutR;
    float    prevPreL, prevPreR;
    float    decimPhase;
    uint32_t metalPh[4];

    EfmVoiceState voices[EFM_NUM_VOICES];
};

static EfmKitSlot efmPool[kMaxEfmKits]             __attribute__((section(".ram_d2")));
static EfmParams  efmParams[NUMBER_OF_TIMBRES]     __attribute__((section(".ram_d2")));
static bool       efmInitialized = false;

static inline float nextRandBipolar(uint32_t &s) {
    s = s * 1664525u + 1013904223u;
    return (float)((int32_t)s >> 8) * (1.0f / 8388608.0f);
}

static inline float paramToDecayMs(uint8_t v) {
    return 12.0f * fastExp2((float)v * (7.70275f / 127.0f));
}

static inline float paramToFmDecayMs(uint8_t v) {
    return 2.0f * fastExp2((float)v * (10.10329f / 127.0f));
}

static inline float paramToSweepTimeMs(uint8_t v) {
    return 4.0f * fastExp2((float)v * (6.81378f / 127.0f));
}

static inline float paramToGlideMs(float norm01) {
    if (norm01 <= 0.005f) return 0.0f;
    float q = norm01 * norm01;
    return 1.5f + q * 358.5f;
}

static inline float msToDecayMul(float ms, float rateHz) {
    if (ms < 0.8f) ms = 0.8f;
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

    auto setV = [&](int idx, uint8_t pitch, uint8_t ratio, uint8_t fm, uint8_t dec,
                    uint8_t fmDec, uint8_t algo, uint8_t swp, uint8_t swpTm,
                    uint8_t gl, uint8_t col, uint8_t brst, uint8_t tone,
                    uint8_t pan, uint8_t lvl) {
        EfmVoiceParams &v = p.voice[idx];
        v.pitch = pitch; v.ratio = ratio; v.fmAmt = fm; v.decay = dec;
        v.fmDecay = fmDec; v.algo = algo; v.sweep = swp; v.sweepTime = swpTm;
        v.glide = gl; v.color = col; v.burst = brst; v.tone = tone;
        v.pan = pan; v.level = lvl;
    };

    switch (presetId) {
    case 0: // "Liquid" — Autechre fluid poly kit with anchored harmonic BD
        setV(EFM_VOICE_BD, 58, 44, 74, 70, 24, EFM_ALGO_SINFM,  102, 40, 32, 30,  0, 50, 64, 122);
        setV(EFM_VOICE_SD, 66, 63, 80, 52, 34, EFM_ALGO_HOLLOW,  82, 30, 58, 78,  0, 74, 60, 110);
        setV(EFM_VOICE_RS, 72, 77, 86, 38, 22, EFM_ALGO_RING,    38, 28, 74, 62, 38, 86, 78, 104);
        setV(EFM_VOICE_LT, 60, 57, 76, 68, 30, EFM_ALGO_FOLDFM,  88, 56, 90, 36,  0, 46, 46, 114);
        setV(EFM_VOICE_HT, 70, 66, 78, 56, 28, EFM_ALGO_FOLDFM,  32, 48, 94, 40,  0, 68, 82, 110);
        setV(EFM_VOICE_CH, 68, 88, 90, 22, 48, EFM_ALGO_RING,    64, 18, 30, 86,  0, 96, 52,  94);
        setV(EFM_VOICE_OH, 64, 91, 94, 64, 70, EFM_ALGO_RING,    56, 44, 44, 92,  0, 90, 74,  96);
        setV(EFM_VOICE_CY, 60, 99,102, 88, 92, EFM_ALGO_RING,    46, 66, 66, 98,  0, 84, 64,  92);
        p.kitGlide = 58; p.playMode = EFM_MODE_POLY; p.fold = 22; p.decim = 0;
        p.cutoff = 64; p.reso = 28; p.bdProt = 96; p.lfo1Rate = 34; p.lfo1Depth = 42;
        p.lfo1Dest = EFM_LFO_RATIO; p.lfo1Shape = EFM_SHAPE_DRIFT;
        p.driftAmt = 40; p.slew = 48; p.kitLevel = 108; p.noiseMorph = 58; p.metalTune = 64;
        break;

    case 1: // "Morph1" — Seamless Mono-Legato Liquid Organism + Resonant LP
        setV(EFM_VOICE_BD, 52, 44, 82, 80, 30, EFM_ALGO_FOLDFM,  98, 52, 86, 44,  0, 52, 64, 122);
        setV(EFM_VOICE_SD, 64, 57, 86, 64, 42, EFM_ALGO_HOLLOW,  86, 44, 94, 62,  0, 70, 58, 112);
        setV(EFM_VOICE_RS, 76, 74, 90, 50, 26, EFM_ALGO_RING,    28, 38, 98, 54, 84, 88, 72, 108);
        setV(EFM_VOICE_LT, 56, 44, 80, 82, 36, EFM_ALGO_FOLDFM,  92, 64,106, 48,  0, 44, 48, 116);
        setV(EFM_VOICE_HT, 74, 66, 88, 72, 34, EFM_ALGO_HOLLOW,  24, 58,110, 52,  0, 72, 80, 112);
        setV(EFM_VOICE_CH, 78, 84, 94, 34, 52, EFM_ALGO_RING,    50, 26, 80, 78, 96, 98, 56,  98);
        setV(EFM_VOICE_OH, 72, 90, 98, 74, 78, EFM_ALGO_RING,    42, 54, 88, 86,  0, 92, 72, 100);
        setV(EFM_VOICE_CY, 66, 98,106, 94, 98, EFM_ALGO_RING,    34, 74, 98, 94,  0, 86, 64,  98);
        p.kitGlide = 84; p.playMode = EFM_MODE_LIQUID; p.fold = 36; p.decim = 14;
        p.cutoff = 46; p.reso = 68; p.bdProt = 82; p.lfo1Rate = 28; p.lfo1Depth = 58;
        p.lfo1Dest = EFM_LFO_ALL; p.lfo1Shape = EFM_SHAPE_SIN;
        p.driftAmt = 54; p.slew = 62; p.kitLevel = 110; p.noiseMorph = 76; p.metalTune = 58;
        break;

    case 2: // "Buchla" — West-Coast Woody Hollow & Snappy Plucks (Harmonic + Inharmonic contrast)
        setV(EFM_VOICE_BD, 54, 44, 96, 66, 14, EFM_ALGO_FOLDFM, 100, 28, 22, 18,  0, 42, 64, 122);
        setV(EFM_VOICE_SD, 68, 72,102, 42, 12, EFM_ALGO_HOLLOW,  76, 20, 32, 34, 24, 76, 62, 114);
        setV(EFM_VOICE_RS, 82, 84,108, 28,  8, EFM_ALGO_HOLLOW,  64, 14, 38, 22, 44, 92, 78, 110);
        setV(EFM_VOICE_LT, 58, 66, 98, 64, 16, EFM_ALGO_FOLDFM,  82, 36, 64, 24,  0, 48, 42, 116);
        setV(EFM_VOICE_HT, 74, 79,100, 52, 14, EFM_ALGO_FOLDFM,  44, 32, 68, 26,  0, 66, 86, 114);
        setV(EFM_VOICE_CH, 78, 95, 88, 18, 10, EFM_ALGO_RING,    64, 12, 18, 56,  0,104, 50,  96);
        setV(EFM_VOICE_OH, 74,101, 92, 54, 26, EFM_ALGO_RING,    60, 28, 28, 64,  0, 96, 78,  98);
        setV(EFM_VOICE_CY, 68,108,104, 84, 76, EFM_ALGO_RING,    54, 48, 36, 82,  0, 88, 64,  94);
        p.kitGlide = 32; p.playMode = EFM_MODE_POLY; p.fold = 42; p.decim = 0;
        p.cutoff = 56; p.reso = 42; p.bdProt = 104; p.lfo1Rate = 24; p.lfo1Depth = 26;
        p.lfo1Dest = EFM_LFO_CUTOFF; p.lfo1Shape = EFM_SHAPE_DRIFT;
        p.driftAmt = 30; p.slew = 40; p.kitLevel = 112; p.noiseMorph = 92; p.metalTune = 78;
        break;

    case 3: // "Glitch" — HP-filtered Decimated IDM with Anchored Sub Kick (BdAnc = 116!)
        setV(EFM_VOICE_BD, 48, 44, 88, 62, 20, EFM_ALGO_SINFM,  112, 42, 40, 54,  0, 46, 64, 124);
        setV(EFM_VOICE_SD, 70, 76,102, 46, 38, EFM_ALGO_RING,    28, 36, 76, 88, 78, 86, 54, 112);
        setV(EFM_VOICE_RS, 86, 93,112, 34, 30, EFM_ALGO_RING,    18, 24, 86, 92,106,102, 84, 110);
        setV(EFM_VOICE_LT, 56, 61, 92, 62, 28, EFM_ALGO_HOLLOW, 104, 50, 92, 60, 68, 54, 38, 114);
        setV(EFM_VOICE_HT, 80, 84,104, 48, 36, EFM_ALGO_RING,    16, 40, 96, 68, 94, 80, 90, 112);
        setV(EFM_VOICE_CH, 76,103,110, 20, 44, EFM_ALGO_RING,    38, 16, 58,104,  0,112, 46, 100);
        setV(EFM_VOICE_OH, 70,107,114, 56, 68, EFM_ALGO_RING,    90, 38, 68,108, 86,104, 82, 100);
        setV(EFM_VOICE_CY, 62,115,120, 82, 96, EFM_ALGO_RING,    24, 60, 82,114, 72, 96, 64,  98);
        p.kitGlide = 66; p.playMode = EFM_MODE_TIGHT; p.fold = 54; p.decim = 58;
        p.cutoff = 82; p.reso = 62; p.bdProt = 116; p.lfo1Rate = 98; p.lfo1Depth = 66;
        p.lfo1Dest = EFM_LFO_ALL; p.lfo1Shape = EFM_SHAPE_SH;
        p.driftAmt = 66; p.slew = 34; p.kitLevel = 108; p.noiseMorph = 112; p.metalTune = 84;
        break;
    }
}

static void clearKitSlot(EfmKitSlot &k, int8_t owner) {
    memset(&k, 0, sizeof(EfmKitSlot));
    k.ownerTimbre = owner;
    k.rng = 0x5A3C91E7u ^ ((uint32_t)(owner + 1) * 0x9E3779B9u);
    k.lastKitPitchHz = 110.0f;
    k.lastKitRatio   = 1.0f;
    k.lastKitFmAmt   = 2.0f;
}

__attribute__((noinline))
void efmInit() {
    efmInitialized = true;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        clearKitSlot(efmPool[t], (int8_t)t);
        fillFactoryPreset(efmParams[t], 0);
    }
}

static inline int acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return -1;
    if (!efmInitialized) efmInit();
    return timbre;
}

void efmReset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!efmInitialized) efmInit();
    clearKitSlot(efmPool[timbre], (int8_t)timbre);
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
        return (int)(note % EFM_NUM_VOICES);
    }
}

void efmNoteOn(int timbre, uint8_t note, uint8_t velocity) {
    efmNoteOnFreq(timbre, note, velocity, 0.0f);
}

void efmNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz) {
    if (velocity == 0) return;
    int s = acquireSlot(timbre);
    if (s < 0) return;

    EfmKitSlot &k = efmPool[s];
    const EfmParams &p = efmParams[timbre];
    int vType = mapNoteToVoice(note);
    const EfmVoiceParams &vp = p.voice[vType];

    float velNorm = (float)velocity * (1.0f / 127.0f);
    float velGain = 0.28f + 0.72f * (0.60f * velNorm + 0.40f * velNorm * velNorm);
    float bdProtNorm = (float)p.bdProt * (1.0f / 127.0f);
    float voiceChaosScale = (vType == EFM_VOICE_BD) ? (1.0f - 0.85f * bdProtNorm) : 1.0f;

    float noteOffsetSemis = 0.0f;
    if (vType == EFM_VOICE_LT) noteOffsetSemis = (float)((int)note - 43) * 1.5f;
    else if (vType == EFM_VOICE_HT) noteOffsetSemis = (float)((int)note - 48) * 1.5f;
    else if (vType == EFM_VOICE_CY && note > 49) noteOffsetSemis = (float)((int)note - 49) * 0.8f;

    float pitchSemis = ((float)vp.pitch - 64.0f) * (30.0f / 63.0f) + noteOffsetSemis;
    float targetHz = kBaseFreqHz[vType] * fastExp2(pitchSemis * (1.0f / 12.0f));
    if (scalaFreqHz > 0.0f) {
        float equalHz = 440.0f * fastExp2(((float)note - 69.0f) * (1.0f / 12.0f));
        targetHz = clampf(targetHz * (scalaFreqHz / equalHz), 16.0f, 11000.0f);
    }

    float glideNorm = clampf(
        ((float)p.kitGlide * (1.0f / 127.0f)) * 0.70f +
        ((float)vp.glide   * (1.0f / 127.0f)) * 0.45f +
        k.smCcGlide * 0.65f +
        k.smModWheel * 0.50f,
        0.0f, 1.0f);
    float glideMs = paramToGlideMs(glideNorm);
    float glideCoeff = msToSlewCoeff(glideMs, kBlockRate);

    float sweepSemis = ((float)vp.sweep - 64.0f) * (48.0f / 63.0f) * (0.65f + 0.45f * velNorm);
    float sweepMs = paramToSweepTimeMs(vp.sweepTime);
    float decayMs = paramToDecayMs(vp.decay) * (0.75f + 0.40f * velNorm);
    float fmDecMs = paramToFmDecayMs(vp.fmDecay) * (0.80f + 0.35f * velNorm);

    float driftNorm = (float)p.driftAmt * (1.0f / 127.0f) * voiceChaosScale;
    float hitDriftPitch = (k.lfo2Val * 3.0f + nextRandBipolar(k.rng) * 1.2f) * driftNorm;
    float hitDriftRatio = (k.lfo2Val * 0.45f + nextRandBipolar(k.rng) * 0.25f) * driftNorm;

    int slotIdx = vType;
    bool liquidMorph = (p.playMode == EFM_MODE_LIQUID);
    if (liquidMorph) {
        slotIdx = 0;
        for (int i = 1; i < EFM_NUM_VOICES; ++i) {
            if (k.voices[i].active) {
                k.voices[i].chokeMul = msToDecayMul(5.0f, kSynthSr);
                if (k.voices[i].chokeFade >= 1.0f) k.voices[i].chokeFade = 0.999f;
            }
        }
    } else {
        if (vType == EFM_VOICE_CH && k.voices[EFM_VOICE_OH].active) {
            k.voices[EFM_VOICE_OH].chokeMul = msToDecayMul(4.0f, kSynthSr);
            if (k.voices[EFM_VOICE_OH].chokeFade >= 1.0f) k.voices[EFM_VOICE_OH].chokeFade = 0.999f;
        }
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
    bool wasRingingPoly  = (!liquidMorph && v.active != 0 && v.ampEnv > 0.12f);

    uint8_t newAlgo = (vp.algo > EFM_ALGO_FOLDFM) ? 0 : vp.algo;
    const bool hasOp3   = (vType >= EFM_VOICE_CH);
    const bool hasNoise = (vType == EFM_VOICE_SD || vType == EFM_VOICE_RS || hasOp3);
    float targetColor = (float)vp.color * (1.0f / 127.0f);

    v.targetPitchHz   = targetHz;
    v.targetRatio     = efmParamToRatio(vp.ratio);
    float fmNorm      = (float)vp.fmAmt * (1.0f / 127.0f);
    v.targetFmAmt     = fmNorm * fmNorm * 12.0f * (0.55f + 0.60f * velNorm);
    v.targetColor     = targetColor;
    v.targetOp3Amt    = hasOp3   ? (0.4f + targetColor * 1.8f) : 0.0f;
    v.targetNoiseMix  = hasNoise ? (targetColor * 1.25f)       : 0.0f;
    v.targetNoiseSust = hasOp3   ? 1.0f                        : 0.0f;
    v.targetTone      = ((float)vp.tone - 64.0f) * (1.0f / 63.0f);
    v.targetPan       = ((float)vp.pan  - 64.0f) * (1.0f / 63.0f);
    v.targetLevel     = (float)vp.level * (1.0f / 127.0f);
    v.glideCoeff      = glideCoeff;

    if (wasActiveLiquid) {
        // Continuous Liquid topology & Algo morph (zero discontinuity!)
        if (newAlgo != v.algo) {
            v.prevAlgo = v.algo;
            v.algo = newAlgo;
            v.algoMix = 0.0f;
            float morphMs = (glideMs > 5.0f) ? (glideMs * 0.55f) : 5.0f;
            v.algoInc = 1000.0f / (morphMs * kSynthSr);
        }
        if (glideMs <= 0.5f) {
            v.curPitchHz   = targetHz;
            v.curRatio     = v.targetRatio;
            v.curFmAmt     = v.targetFmAmt;
            v.curColor     = v.targetColor;
            v.curOp3Amt    = v.targetOp3Amt;
            v.curNoiseMix  = v.targetNoiseMix;
            v.curNoiseSust = v.targetNoiseSust;
            v.curTone      = v.targetTone;
            v.curPan       = v.targetPan;
            v.curLevel     = v.targetLevel;
        }
        v.attackEnv = (v.ampEnv > 0.15f) ? 1.0f : 0.50f;
        v.attackInc = 1.0f / (0.00012f * kSynthSr);
        v.ampEnv    = (v.ampEnv > 0.85f) ? v.ampEnv : 1.0f;
    } else {
        // Poly / Tight: cross-voice Pitch + Ratio + FM glide!
        // On BD, BdAnc scales down cross-voice slur so the kick keeps its punchy fundamental.
        float polySlur = (glideMs > 0.5f) ? voiceChaosScale : 0.0f;
        if (polySlur > 0.02f && k.lastKitPitchHz > 18.0f) {
            v.curPitchHz = targetHz        + (k.lastKitPitchHz - targetHz)        * polySlur;
            v.curRatio   = v.targetRatio   + (k.lastKitRatio   - v.targetRatio)   * polySlur;
            v.curFmAmt   = v.targetFmAmt   + (k.lastKitFmAmt   - v.targetFmAmt)   * polySlur;
        } else {
            v.curPitchHz = targetHz;
            v.curRatio   = v.targetRatio;
            v.curFmAmt   = v.targetFmAmt;
        }
        if (!wasRingingPoly) {
            v.curColor     = v.targetColor;
            v.curOp3Amt    = v.targetOp3Amt;
            v.curNoiseMix  = v.targetNoiseMix;
            v.curNoiseSust = v.targetNoiseSust;
            v.curTone      = v.targetTone;
            v.curPan       = v.targetPan;
            v.curLevel     = v.targetLevel;
            v.noiseLp      = 0.0f;
            v.bodyLp       = 0.0f;
        }
        v.algo     = newAlgo;
        v.prevAlgo = newAlgo;
        v.algoMix  = 1.0f;
        v.algoInc  = 0.0f;

        // Keep oscillator phase continuous on rapid Poly rolls (SD..CY) to avoid mid-ring clicks;
        // reset BD phase for consistent sub-kick punch.
        if (!wasRingingPoly || vType == EFM_VOICE_BD) {
            v.carPhase   = 0.0f;
            v.modPhase   = 0.0f;
            v.op3Phase   = 0.0f;
            v.lastCarOut = 0.0f;
            v.attackEnv  = 0.0f;
        } else {
            v.attackEnv  = 0.35f;
        }
        v.attackInc = 1.0f / (0.00012f * kSynthSr);
        v.ampEnv    = 1.0f;
    }

    v.active        = 1;
    v.voiceType     = (uint8_t)vType;
    v.triggerOrder  = ++k.triggerSeq;
    v.ampDecayMul   = msToDecayMul(decayMs, kSynthSr);
    v.fmEnv         = 1.0f;
    v.fmDecayMul    = msToDecayMul(fmDecMs, kSynthSr);
    v.sweepEnv      = 1.0f;
    v.sweepDecayMul = msToDecayMul(sweepMs, kBlockRate);
    v.sweepSemis    = sweepSemis;
    v.chokeFade     = 1.0f;
    v.chokeMul      = 1.0f;
    v.velocity      = velGain;
    v.hitDriftPitch = hitDriftPitch;
    v.hitDriftRatio = hitDriftRatio;

    // Burst / Retrig (boosted dynamically on non-BD voices by CC2 / UserCC2!)
    int effBurst = (int)vp.burst;
    if (vType != EFM_VOICE_BD && k.smCcGlide > 0.25f && effBurst == 0) {
        effBurst = (int)((k.smCcGlide - 0.25f) * 84.0f);
    }
    v.burstPhase = 0.0f;
    if (effBurst <= 0) {
        v.burstInc = 0.0f;
        v.burstCount = 0;
        v.burstBuzz = 0;
    } else if (effBurst < 64) {
        float tNorm = (float)effBurst * (1.0f / 63.0f);
        float periodMs = 68.0f - tNorm * 56.0f; // 68 ms .. 12 ms
        v.burstInc = 1000.0f / (periodMs * kSynthSr);
        v.burstCount = (uint8_t)(2 + (effBurst >> 4));
        v.burstBuzz = 0;
    } else {
        if (effBurst > 127) effBurst = 127;
        float zNorm = (float)(effBurst - 64) * (1.0f / 63.0f);
        float freqHz = 14.0f * fastExp2(zNorm * 3.7f); // 14 Hz .. 182 Hz granular buzz
        v.burstInc = freqHz * kInvSynthSr;
        v.burstCount = 0;
        v.burstBuzz = 1;
    }

    if (glideMs <= 0.5f) {
        k.lastKitPitchHz = targetHz;
        k.lastKitRatio   = v.targetRatio;
        k.lastKitFmAmt   = v.targetFmAmt;
    }
}

void efmSetModSource(int timbre, int source, float value) {
    int s = acquireSlot(timbre);
    if (s < 0) return;
    EfmKitSlot &k = efmPool[s];

    switch (source) {
    case MATRIX_SOURCE_MODWHEEL:  k.rawModWheel   = clampf(value, 0.0f, 1.0f);  break;
    case MATRIX_SOURCE_PITCHBEND: k.rawPitchBend  = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC1:
    case MATRIX_SOURCE_USER_CC1:  k.rawCcPitch    = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC2:
    case MATRIX_SOURCE_USER_CC2:  k.rawCcGlide    = clampf(value, 0.0f, 1.0f);  break;
    case MATRIX_SOURCE_CC3:
    case MATRIX_SOURCE_USER_CC3:  k.rawCcFmCut    = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC4:
    case MATRIX_SOURCE_USER_CC4:  k.rawCcRatioDec = clampf(value, -1.0f, 1.0f); break;
    default: break;
    }
}

// Control-rate once-per-block preparation (runs in cached Flash once every 32 samples, keeping ITCMRAM lean!)
__attribute__((noinline))
static void efmPrepareBlock(EfmKitSlot &k, const EfmParams &p, float volumeGain, EfmBlockPlan &plan) {
    // 1. Control-rate modulation smoothing (1.5 kHz)
    float slewMs = 2.0f + ((float)p.slew * (1.0f / 127.0f)) * 178.0f;
    float smC = 2.5f / (2.5f + slewMs * (kBlockRate * 0.001f));
    k.smModWheel   += (k.rawModWheel   - k.smModWheel)   * smC;
    k.smPitchBend  += (k.rawPitchBend  - k.smPitchBend)  * smC;
    k.smCcPitch    += (k.rawCcPitch    - k.smCcPitch)    * smC;
    k.smCcGlide    += (k.rawCcGlide    - k.smCcGlide)    * smC;
    k.smCcFmCut    += (k.rawCcFmCut    - k.smCcFmCut)    * smC;
    k.smCcRatioDec += (k.rawCcRatioDec - k.smCcRatioDec) * smC;

    // 2. Advance LFO1 (0.05 Hz .. 40 Hz) & LFO2 (0.35 Hz Brownian drift)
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
    case EFM_SHAPE_SIN: k.lfo1Val = fastSin01(k.lfo1Phase); break;
    case EFM_SHAPE_TRI: k.lfo1Val = 1.0f - 4.0f * fabsf(k.lfo1Phase - 0.5f); break;
    case EFM_SHAPE_DRIFT:
        if (lfo1Wrapped) k.lfo1DriftTarget = nextRandBipolar(k.rng);
        k.lfo1DriftState += (k.lfo1DriftTarget - k.lfo1DriftState) * clampf(lfo1Inc * 4.0f, 0.002f, 0.5f);
        k.lfo1Val = k.lfo1DriftState;
        break;
    case EFM_SHAPE_SAW: k.lfo1Val = k.lfo1Phase * 2.0f - 1.0f; break;
    default:
        if (lfo1Wrapped) k.lfo1ShTarget = nextRandBipolar(k.rng);
        k.lfo1Val += (k.lfo1ShTarget - k.lfo1Val) * 0.35f;
        break;
    }

    k.lfo2Phase += 0.35f * (1.0f / kBlockRate);
    if (k.lfo2Phase >= 1.0f) {
        k.lfo2Phase -= 1.0f;
        k.lfo2Target = nextRandBipolar(k.rng);
    }
    k.lfo2Val += (k.lfo2Target - k.lfo2Val) * 0.004f;

    uint8_t activeMask = 0;
    uint8_t activeCount = 0;
    for (int i = 0; i < EFM_NUM_VOICES; ++i) {
        if (k.voices[i].active) {
            activeMask |= (uint8_t)(1u << i);
            ++activeCount;
        }
    }
    plan.activeMask  = activeMask;
    plan.activeCount = activeCount;
    if (activeMask == 0) {
        return;
    }

    const float bdProtNorm = (float)p.bdProt * (1.0f / 127.0f);
    const float bdModScale = 1.0f - 0.85f * bdProtNorm;

    float lfoDepth = clampf((float)p.lfo1Depth * (1.0f / 127.0f) + k.smModWheel * 0.45f, 0.0f, 1.35f);
    float lfoSig = k.lfo1Val * lfoDepth;

    // CC1: Percussion Pitch + MetalTune | CC2: Glide + Burst | CC3: Filter Cutoff + FM | CC4: Ratio + Decim
    float modPitchSemis = k.smCcPitch * 16.0f;
    float modRatioOcts  = k.smCcRatioDec * 1.25f;
    float globFmMul     = clampf(1.0f + k.smCcFmCut * 0.85f + k.smModWheel * 0.35f, 0.10f, 2.8f);
    float globCutOffset = k.smCcFmCut * 44.0f;

    if (p.lfo1Dest == EFM_LFO_PITCH  || p.lfo1Dest == EFM_LFO_ALL) modPitchSemis += lfoSig * 7.0f;
    if (p.lfo1Dest == EFM_LFO_RATIO  || p.lfo1Dest == EFM_LFO_ALL) modRatioOcts  += lfoSig * 0.9f;
    if (p.lfo1Dest == EFM_LFO_FM     || p.lfo1Dest == EFM_LFO_ALL) globFmMul      = clampf(globFmMul * (1.0f + lfoSig * 0.85f), 0.05f, 3.0f);
    if (p.lfo1Dest == EFM_LFO_CUTOFF || p.lfo1Dest == EFM_LFO_ALL) globCutOffset += lfoSig * 32.0f;

    const float pitchMulPerc = fastExp2((k.smPitchBend * 12.0f + modPitchSemis) * (1.0f / 12.0f));
    const float pitchMulBd   = fastExp2((k.smPitchBend * 12.0f + modPitchSemis * bdModScale) * (1.0f / 12.0f));
    const float ratioMulPerc = fastExp2(modRatioOcts);
    const float ratioMulBd   = fastExp2(modRatioOcts * bdModScale);

    // 3. Morphed White <-> 4-osc Metallic XOR Cluster plan
    const float nm = (float)p.noiseMorph * (1.0f / 127.0f);
    plan.wGain = 1.0f - nm;
    plan.mGain = nm;
    plan.hasMetal = (nm > 0.005f) ? 1u : 0u;
    if (plan.hasMetal) {
        float mtShift = ((float)p.metalTune - 64.0f) * (18.0f / 63.0f) + k.smCcPitch * 9.0f;
        float mtMul = fastExp2(mtShift * (1.0f / 12.0f));
        const float hzToU32 = 4294967296.0f * kInvSynthSr;
        plan.metalInc[0] = (uint32_t)(clampf(541.0f  * mtMul, 80.0f, 11000.0f) * hzToU32);
        plan.metalInc[1] = (uint32_t)(clampf(809.0f  * mtMul, 80.0f, 11000.0f) * hzToU32);
        plan.metalInc[2] = (uint32_t)(clampf(1223.0f * mtMul, 80.0f, 11000.0f) * hzToU32);
        plan.metalInc[3] = (uint32_t)(clampf(1933.0f * mtMul, 80.0f, 11000.0f) * hzToU32);
    }

    // 4. Per-voice glide & block coefficient precomputation
    uint32_t latestOrder = 0;
    float latestPitchHz = k.lastKitPitchHz;
    float latestRatio   = k.lastKitRatio;
    float latestFmAmt   = k.lastKitFmAmt;

    for (int i = 0; i < EFM_NUM_VOICES; ++i) {
        if ((activeMask & (1u << i)) == 0) continue;
        EfmVoiceState &vs = k.voices[i];
        const float gc = vs.glideCoeff;

        vs.curPitchHz   += (vs.targetPitchHz   - vs.curPitchHz)   * gc;
        vs.curRatio     += (vs.targetRatio     - vs.curRatio)     * gc;
        vs.curFmAmt     += (vs.targetFmAmt     - vs.curFmAmt)     * gc;
        vs.curColor     += (vs.targetColor     - vs.curColor)     * gc;
        vs.curOp3Amt    += (vs.targetOp3Amt    - vs.curOp3Amt)    * gc;
        vs.curNoiseMix  += (vs.targetNoiseMix  - vs.curNoiseMix)  * gc;
        vs.curNoiseSust += (vs.targetNoiseSust - vs.curNoiseSust) * gc;
        vs.curTone      += (vs.targetTone      - vs.curTone)      * gc;
        vs.curPan       += (vs.targetPan       - vs.curPan)       * gc;
        vs.curLevel     += (vs.targetLevel     - vs.curLevel)     * gc;

        const bool isBd = (vs.voiceType == EFM_VOICE_BD);
        const float pMul = isBd ? pitchMulBd : pitchMulPerc;
        const float rMul = isBd ? ratioMulBd : ratioMulPerc;

        float baseInstHz = clampf(vs.curPitchHz * pMul * fastExp2(vs.hitDriftPitch * (1.0f / 12.0f)), 16.0f, 11000.0f);
        float startSw = 1.0f;
        float endSw   = 1.0f;
        if (vs.sweepEnv > 0.0005f && fabsf(vs.sweepSemis) > 0.05f) {
            startSw = fastExp2(vs.sweepSemis * vs.sweepEnv * (1.0f / 12.0f));
            vs.sweepEnv *= vs.sweepDecayMul;
            endSw = fastExp2(vs.sweepSemis * vs.sweepEnv * (1.0f / 12.0f));
        }
        float startHz = clampf(baseInstHz * startSw, 16.0f, 11000.0f);
        float endHz   = clampf(baseInstHz * endSw,   16.0f, 11000.0f);
        float effRatio = clampf((vs.curRatio + vs.hitDriftRatio) * rMul, 0.12f, 14.5f);
        float startModHz = clampf(startHz * effRatio, 10.0f, 11500.0f);
        float endModHz   = clampf(endHz   * effRatio, 10.0f, 11500.0f);

        constexpr float kInvHalfBlock = 1.0f / (float)kHalfBlock;
        vs.blkCarInc     = startHz * kInvSynthSr;
        vs.blkCarIncStep = (endHz - startHz) * (kInvSynthSr * kInvHalfBlock);
        vs.blkModInc     = startModHz * kInvSynthSr;
        vs.blkModIncStep = (endModHz - startModHz) * (kInvSynthSr * kInvHalfBlock);
        vs.blkOp3Inc     = (vs.curOp3Amt > 0.003f)
                         ? (clampf(startHz * (1.41421f + vs.curColor * 2.31f), 20.0f, 11500.0f) * kInvSynthSr)
                         : 0.0f;
        vs.blkFmScale = vs.curFmAmt * globFmMul * 0.25f;

        // Smooth feedback blend based on continuous noise/op3 topology state
        float pureFmWeight = clampf(1.0f - vs.curNoiseMix * 0.8f, 0.0f, 1.0f);
        float hatFbWeight  = clampf(vs.curOp3Amt * 0.45f, 0.0f, 1.0f);
        vs.blkFbAmt  = vs.curColor * (0.26f * pureFmWeight + 0.16f * hatFbWeight);
        vs.blkDryMix = 1.0f - clampf(vs.curNoiseMix * 0.44f, 0.0f, 0.55f);
        vs.blkNzMix  = vs.curNoiseMix;
        vs.blkNzSust = clampf(vs.curNoiseSust, 0.0f, 1.0f);

        // Per-voice bipolar Tone (-1..+1): shapes both Noise LP/HP color and FM body damping/bite!
        float tone = clampf(vs.curTone, -1.0f, 1.0f);
        if (tone >= 0.0f) {
            vs.blkNzLpC    = 0.26f + tone * 0.56f; // Higher HP cutoff as Tone -> +1
            vs.blkNzHpMix  = 1.0f;                 // Pure HP sizzle
            vs.blkBodyLpC  = 0.35f;
            vs.blkBodyTilt = tone * 0.38f;         // Extra transient presence
        } else {
            vs.blkNzLpC    = 0.26f + tone * 0.20f; // Warm LP down to 0.06 (~240 Hz)
            vs.blkNzHpMix  = 1.0f + tone;          // Crossfades HP -> warm dark LP noise!
            vs.blkBodyLpC  = 0.42f + tone * 0.34f; // Warm sub/wood low-pass body damping!
            vs.blkBodyTilt = tone * 0.82f;         // Negative = blend toward bodyLp
        }

        const float panNorm = 0.5f + 0.45f * vs.curPan;
        const float panGain = vs.velocity * vs.curLevel;
        vs.blkPanR = fastSin01(panNorm * 0.25f) * panGain;
        vs.blkPanL = fastSin01((1.0f - panNorm) * 0.25f) * panGain;
        vs.blkBurstInc = vs.burstInc;

        if (vs.triggerOrder >= latestOrder) {
            latestOrder   = vs.triggerOrder;
            latestPitchHz = vs.curPitchHz;
            latestRatio   = vs.curRatio;
            latestFmAmt   = vs.curFmAmt;
        }
    }
    k.lastKitPitchHz = latestPitchHz;
    k.lastKitRatio   = latestRatio;
    k.lastKitFmAmt   = latestFmAmt;

    // 5. Global Wavefolder, Decimator (with CC4 boost), Bipolar Resonant SVF & BD Sub-Anchor
    plan.foldNorm  = (float)p.fold * (1.0f / 127.0f);
    plan.foldDrive = 0.45f + plan.foldNorm * 1.45f;
    plan.hasFold   = (plan.foldNorm > 0.01f) ? 1u : 0u;

    float ccDecimBoost = (k.smCcRatioDec > 0.15f) ? ((k.smCcRatioDec - 0.15f) * 0.55f) : 0.0f;
    float decNorm  = clampf((float)p.decim * (1.0f / 127.0f) + ccDecimBoost, 0.0f, 1.0f);
    plan.hasDecim  = (decNorm > 0.01f) ? 1u : 0u;
    plan.decimStep = plan.hasDecim ? fastExp2(-decNorm * 5.0f) : 1.0f;
    plan.bitLevels = (decNorm > 0.25f) ? (64.0f * fastExp2(-(decNorm - 0.25f) * 5.2f)) : 0.0f;
    plan.invBitLvl = (plan.bitLevels > 1.5f) ? (1.0f / plan.bitLevels) : 0.0f;

    float cutParam = clampf((float)p.cutoff + globCutOffset, 0.0f, 127.0f);
    uint8_t fltMode = 0;
    float fc = 4000.0f;
    if (cutParam < 62.0f) {
        fltMode = 1; // LP
        fc = 85.0f * fastExp2((cutParam * (1.0f / 62.0f)) * 6.85f);
    } else if (cutParam > 66.0f) {
        fltMode = 2; // HP
        fc = 75.0f * fastExp2(((cutParam - 66.0f) * (1.0f / 61.0f)) * 6.45f);
    } else if (p.reso > 24) {
        fltMode = 1;
        fc = 7500.0f;
    }
    plan.fltMode = fltMode;

    if (fltMode != 0) {
        if (fc > kSynthSr * 0.43f) fc = kSynthSr * 0.43f;
        float x = 3.14159265f * fc * kInvSynthSr;
        float x2 = x * x;
        float g = x * (1.0f + x2 * (0.3333333f + x2 * 0.1333333f));
        plan.svfK  = 1.65f - ((float)p.reso * (1.0f / 127.0f)) * 1.52f;
        plan.svfA1 = 1.0f / (1.0f + g * (g + plan.svfK));
        plan.svfA2 = g * plan.svfA1;
        plan.svfA3 = g * plan.svfA2;
    } else {
        plan.svfA1 = plan.svfA2 = plan.svfA3 = 0.0f;
        plan.svfK = 1.4f;
    }

    // BD Sub-Anchor: when Kit Filter is in High-Pass (fltMode == 2) or heavy Decim/Fold is active,
    // route up to 90% of BD cleanly around the HP/Decim bus so the sub kick stays deep & solid!
    if (fltMode == 2) {
        plan.bdBusBypass = bdProtNorm * 0.92f;
    } else if (plan.hasDecim || plan.foldNorm > 0.35f) {
        plan.bdBusBypass = bdProtNorm * clampf(decNorm * 0.75f + (plan.foldNorm - 0.35f) * 0.5f, 0.0f, 0.75f);
    } else {
        plan.bdBusBypass = 0.0f;
    }

    plan.masterGain = ((float)p.kitLevel * (1.0f / 127.0f)) * volumeGain * 1.65f;
}

static inline float evalVoiceAlgo(uint8_t algo, float carPhase, float modArg,
                                  float fmIdx, float fbAmt, float lastCarOut) {
    float mod = (algo == EFM_ALGO_HOLLOW) ? fastHollow01(modArg) : fastSin01(modArg);
    if (algo == EFM_ALGO_RING) {
        float car = fastSin01(carPhase + mod * (fmIdx * 0.45f));
        return car * (0.35f + 0.65f * mod);
    }
    if (algo == EFM_ALGO_FOLDFM) {
        float rawCar = fastSin01(carPhase);
        return fastSin01(rawCar * (0.25f + fmIdx * 0.55f) + mod * (fmIdx * 0.30f));
    }
    return fastSin01(carPhase + mod * fmIdx + lastCarOut * (fbAmt * 0.65f));
}

// Hot 24 kHz audio synthesis + SVF + 2x upsampler loop in zero-wait-state ITCMRAM!
__attribute__((section(".itcm_text")))
uint8_t efmRenderBlock(int timbre, float *outStereo, float volumeGain) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || !efmInitialized) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }
    EfmKitSlot &k = efmPool[timbre];
    EfmBlockPlan plan;
    efmPrepareBlock(k, efmParams[timbre], volumeGain, plan);

    if (plan.activeMask == 0) {
        k.busDrive.reset();
        k.prevOutL = 0.0f;
        k.prevOutR = 0.0f;
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }

    float accL[kHalfBlock];
    float accR[kHalfBlock];
    float bdSubL[kHalfBlock];
    float bdSubR[kHalfBlock];
    float noiseBuf[kHalfBlock];
    for (int n = 0; n < kHalfBlock; ++n) {
        accL[n] = 0.0f;
        accR[n] = 0.0f;
        bdSubL[n] = 0.0f;
        bdSubR[n] = 0.0f;
    }

    uint32_t rng = k.rng;
    if (plan.hasMetal) {
        const float wGain = plan.wGain;
        const float mGain = plan.mGain;
        const uint32_t inc0 = plan.metalInc[0], inc1 = plan.metalInc[1];
        const uint32_t inc2 = plan.metalInc[2], inc3 = plan.metalInc[3];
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

    const float bdByp = plan.bdBusBypass;
    const float bdBus = 1.0f - bdByp;

    for (int i = 0; i < EFM_NUM_VOICES; ++i) {
        if ((plan.activeMask & (1u << i)) == 0) continue;
        EfmVoiceState &vs = k.voices[i];

        const uint8_t algo     = vs.algo;
        const uint8_t prevAlgo = vs.prevAlgo;
        const bool isBdVoice   = (vs.voiceType == EFM_VOICE_BD && bdByp > 0.005f);

        float carInc            = vs.blkCarInc;
        const float carIncStep = vs.blkCarIncStep;
        float modInc            = vs.blkModInc;
        const float modIncStep = vs.blkModIncStep;
        const float op3Inc      = vs.blkOp3Inc;
        const float op3Amt      = vs.curOp3Amt;
        const float fmScale     = vs.blkFmScale;
        const float fbAmt       = vs.blkFbAmt;
        const float dryMix      = vs.blkDryMix;
        const float nzMix       = vs.blkNzMix;
        const float nzSust      = vs.blkNzSust;
        const float nzLpC       = vs.blkNzLpC;
        const float nzHpMix     = vs.blkNzHpMix;
        const float bodyLpC     = vs.blkBodyLpC;
        const float bodyTilt    = vs.blkBodyTilt;
        const float panL        = vs.blkPanL;
        const float panR        = vs.blkPanR;
        const float ampDecayMul = vs.ampDecayMul;
        const float fmDecayMul  = vs.fmDecayMul;
        const float attackInc   = vs.attackInc;
        const float chokeMul    = vs.chokeMul;
        const float burstInc    = vs.blkBurstInc;
        const bool  burstBuzz   = (vs.burstBuzz != 0);
        const float algoInc     = vs.algoInc;

        float carPhase   = vs.carPhase;
        float modPhase   = vs.modPhase;
        float op3Phase   = vs.op3Phase;
        float lastCarOut = vs.lastCarOut;
        float ampEnv     = vs.ampEnv;
        float attackEnv  = vs.attackEnv;
        float fmEnv      = vs.fmEnv;
        float chokeFade  = vs.chokeFade;
        float noiseLp    = vs.noiseLp;
        float bodyLp     = vs.bodyLp;
        float burstPhase = vs.burstPhase;
        float algoMix    = vs.algoMix;
        uint8_t burstCnt = vs.burstCount;

        for (int n = 0; n < kHalfBlock; ++n) {
            carPhase += carInc; if (carPhase >= 1.0f) carPhase -= 1.0f;
            modPhase += modInc; if (modPhase >= 1.0f) modPhase -= 1.0f;
            carInc += carIncStep;
            modInc += modIncStep;

            float modArg = modPhase + lastCarOut * fbAmt;
            if (op3Amt > 0.003f) {
                op3Phase += op3Inc; if (op3Phase >= 1.0f) op3Phase -= 1.0f;
                modArg += fastSin01(op3Phase) * op3Amt;
            }

            float fmIdx = fmScale * fmEnv;
            float body = evalVoiceAlgo(algo, carPhase, modArg, fmIdx, fbAmt, lastCarOut);
            if (algoMix < 0.999f) {
                float bodyPrev = evalVoiceAlgo(prevAlgo, carPhase, modArg, fmIdx, fbAmt, lastCarOut);
                body = bodyPrev + (body - bodyPrev) * algoMix;
                algoMix += algoInc;
                if (algoMix >= 1.0f) algoMix = 1.0f;
            }
            lastCarOut = body;

            // Per-voice FM body spectral tilt / warm damping
            bodyLp += (body - bodyLp) * bodyLpC;
            if (bodyTilt < 0.0f) {
                body += (bodyLp - body) * (-bodyTilt);
            } else {
                body += (body - bodyLp) * bodyTilt;
            }

            float sig = body * dryMix;
            if (nzMix > 0.003f) {
                float nz = noiseBuf[n];
                noiseLp += (nz - noiseLp) * nzLpC;
                float hp = nz - noiseLp;
                float shapedNz = noiseLp + (hp - noiseLp) * nzHpMix;
                float nzEnv = fmEnv + (1.0f - fmEnv) * nzSust;
                sig += shapedNz * (nzMix * nzEnv);
            }

            float bMul = 1.0f;
            if (burstInc > 0.0f) {
                burstPhase += burstInc;
                if (burstBuzz) {
                    if (burstPhase >= 1.0f) burstPhase -= 1.0f;
                    bMul = 0.20f + 0.80f * (1.0f - burstPhase);
                } else if (burstCnt > 0 && burstPhase >= 1.0f) {
                    burstPhase -= 1.0f;
                    --burstCnt;
                    ampEnv = (ampEnv < 0.78f) ? 0.78f : ampEnv;
                    fmEnv  = (fmEnv  < 0.85f) ? 0.85f : fmEnv;
                    attackEnv = 0.25f;
                }
            }

            float sample = sig * (ampEnv * attackEnv * chokeFade * bMul);
            float outL = sample * panL;
            float outR = sample * panR;
            if (isBdVoice) {
                accL[n]   += outL * bdBus;
                accR[n]   += outR * bdBus;
                bdSubL[n] += outL * bdByp;
                bdSubR[n] += outR * bdByp;
            } else {
                accL[n] += outL;
                accR[n] += outR;
            }

            if (attackEnv < 1.0f) { attackEnv += attackInc; if (attackEnv > 1.0f) attackEnv = 1.0f; }
            ampEnv    *= ampDecayMul;
            fmEnv     *= fmDecayMul;
            chokeFade *= chokeMul;
        }

        vs.carPhase   = carPhase;
        vs.modPhase   = modPhase;
        vs.op3Phase   = op3Phase;
        vs.lastCarOut = lastCarOut;
        vs.ampEnv     = ampEnv;
        vs.attackEnv  = attackEnv;
        vs.fmEnv      = fmEnv;
        vs.chokeFade  = chokeFade;
        vs.noiseLp    = noiseLp;
        vs.bodyLp     = bodyLp;
        vs.burstPhase = burstPhase;
        vs.algoMix    = algoMix;
        vs.burstCount = burstCnt;

        if (ampEnv < 0.0004f || chokeFade < 0.0005f) {
            vs.active = 0;
            vs.ampEnv = 0.0f;
        }
    }
    k.rng = rng;

    // Bus FX (Fold + Decim + 12 dB Resonant SVF) + Protected BD Sub Anchor + 2x Upsample
    const bool  hasFold    = (plan.hasFold != 0);
    const float foldNorm   = plan.foldNorm;
    const float foldDrive  = plan.foldDrive;
    const bool  hasDecim   = (plan.hasDecim != 0);
    const float decimStep  = plan.decimStep;
    const float bitLevels  = plan.bitLevels;
    const float invBitLvl  = plan.invBitLvl;
    const uint8_t fltMode  = plan.fltMode;
    const float svfA1 = plan.svfA1, svfA2 = plan.svfA2, svfA3 = plan.svfA3, svfK = plan.svfK;
    const float masterGain = plan.masterGain;

    float ic1L = k.svfIc1L, ic2L = k.svfIc2L;
    float ic1R = k.svfIc1R, ic2R = k.svfIc2R;
    float holdL = k.holdL,  holdR = k.holdR;
    float prevL = k.prevOutL, prevR = k.prevOutR;
    float prevPreL = k.prevPreL, prevPreR = k.prevPreR;
    float dPhase = k.decimPhase;

    for (int n = 0; n < kHalfBlock; ++n) {
        float l = accL[n];
        float r = accR[n];

        if (hasFold) {
            float fl = fastSin01(l * foldDrive);
            float fr = fastSin01(r * foldDrive);
            l = l * (1.0f - foldNorm) + fl * foldNorm;
            r = r * (1.0f - foldNorm) + fr * foldNorm;
        }

        if (hasDecim) {
            dPhase += decimStep;
            if (dPhase >= 1.0f) {
                dPhase -= 1.0f;
                if (invBitLvl > 0.0f) {
                    l = floorf(l * bitLevels + 0.5f) * invBitLvl;
                    r = floorf(r * bitLevels + 0.5f) * invBitLvl;
                }
                holdL = l;
                holdR = r;
            }
            l = holdL;
            r = holdR;
        }

        if (fltMode != 0) {
            float v3L = l - ic2L;
            float v1L = svfA1 * ic1L + svfA2 * v3L;
            float v2L = ic2L + svfA2 * ic1L + svfA3 * v3L;
            ic1L = 2.0f * v1L - ic1L;
            ic2L = 2.0f * v2L - ic2L;
            l = (fltMode == 1) ? v2L : (l - svfK * v1L - v2L);

            float v3R = r - ic2R;
            float v1R = svfA1 * ic1R + svfA2 * v3R;
            float v2R = ic2R + svfA2 * ic1R + svfA3 * v3R;
            ic1R = 2.0f * v1R - ic1R;
            ic2R = 2.0f * v2R - ic2R;
            r = (fltMode == 1) ? v2R : (r - svfK * v1R - v2R);
        }

        // Re-inject protected sub-kick anchor cleanly before shared Drum Bus Drive
        l += bdSubL[n];
        r += bdSubR[n];

        // 1-tap high-frequency crispness compensation for 2x linear upsampler
        float preL = l + (l - prevPreL) * 0.22f;
        float preR = r + (r - prevPreR) * 0.22f;
        prevPreL = l;
        prevPreR = r;

        // Subtle bass-preserving analog Drum Bus glue scaled by Fold intensity
        if (plan.foldNorm > 0.01f) {
            float dAmt = 1.0f + plan.foldNorm * 2.2f;
            float loGl = 1.0f + plan.foldNorm * 0.30f;
            float invD = 1.0f / (0.72f + 0.28f * dAmt);
            k.busDrive.processStereo(preL, preR, dAmt, loGl, invD, plan.foldNorm * 0.50f, false);
        }

        float curL = softClip(preL * masterGain);
        float curR = softClip(preR * masterGain);

        int idx = n * 4;
        outStereo[idx + 0] = 0.5f * (prevL + curL);
        outStereo[idx + 1] = 0.5f * (prevR + curR);
        outStereo[idx + 2] = curL;
        outStereo[idx + 3] = curR;
        prevL = curL;
        prevR = curR;
    }

    k.svfIc1L = ic1L; k.svfIc2L = ic2L;
    k.svfIc1R = ic1R; k.svfIc2R = ic2R;
    k.holdL = holdL;  k.holdR = holdR;
    k.prevOutL = prevL; k.prevOutR = prevR;
    k.prevPreL = prevPreL; k.prevPreR = prevPreR;
    k.decimPhase = dPhase;

    return plan.activeCount;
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
        case EFM_VP_FM_DECAY: return vv.fmDecay;
        case EFM_VP_ALGO:     return vv.algo;
        case EFM_VP_SWEEP:    return vv.sweep;
        case EFM_VP_SWEEP_TM: return vv.sweepTime;
        case EFM_VP_GLIDE:    return vv.glide;
        case EFM_VP_COLOR:    return vv.color;
        case EFM_VP_BURST:    return vv.burst;
        case EFM_VP_TONE:     return vv.tone;
        case EFM_VP_PAN:      return vv.pan;
        case EFM_VP_LEVEL:    return vv.level;
        default: return 0;
        }
    }
    switch (paramId) {
    case EFM_GP_KIT_GLIDE:   return p.kitGlide;
    case EFM_GP_PLAY_MODE:   return p.playMode;
    case EFM_GP_FOLD:        return p.fold;
    case EFM_GP_DECIM:       return p.decim;
    case EFM_GP_CUTOFF:      return p.cutoff;
    case EFM_GP_RESO:        return p.reso;
    case EFM_GP_BD_PROT:     return p.bdProt;
    case EFM_GP_LFO1_RATE:   return p.lfo1Rate;
    case EFM_GP_LFO1_DEPTH:  return p.lfo1Depth;
    case EFM_GP_LFO1_DEST:   return p.lfo1Dest;
    case EFM_GP_LFO1_SHAPE:  return p.lfo1Shape;
    case EFM_GP_DRIFT_AMT:   return p.driftAmt;
    case EFM_GP_SLEW:        return p.slew;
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
        case EFM_VP_FM_DECAY: vv.fmDecay   = value; break;
        case EFM_VP_ALGO:     vv.algo      = (value > EFM_ALGO_FOLDFM) ? EFM_ALGO_FOLDFM : value; break;
        case EFM_VP_SWEEP:    vv.sweep     = value; break;
        case EFM_VP_SWEEP_TM: vv.sweepTime = value; break;
        case EFM_VP_GLIDE:    vv.glide     = value; break;
        case EFM_VP_COLOR:    vv.color     = value; break;
        case EFM_VP_BURST:    vv.burst     = value; break;
        case EFM_VP_TONE:     vv.tone      = value; break;
        case EFM_VP_PAN:      vv.pan       = value; break;
        case EFM_VP_LEVEL:    vv.level     = value; break;
        default: break;
        }
        return;
    }
    switch (paramId) {
    case EFM_GP_KIT_GLIDE:   p.kitGlide   = (value > 127) ? 127 : value; break;
    case EFM_GP_PLAY_MODE:   p.playMode   = (value > EFM_MODE_LIQUID) ? EFM_MODE_LIQUID : value; break;
    case EFM_GP_FOLD:        p.fold       = (value > 127) ? 127 : value; break;
    case EFM_GP_DECIM:       p.decim      = (value > 127) ? 127 : value; break;
    case EFM_GP_CUTOFF:      p.cutoff     = (value > 127) ? 127 : value; break;
    case EFM_GP_RESO:        p.reso       = (value > 127) ? 127 : value; break;
    case EFM_GP_BD_PROT:     p.bdProt     = (value > 127) ? 127 : value; break;
    case EFM_GP_LFO1_RATE:   p.lfo1Rate   = (value > 127) ? 127 : value; break;
    case EFM_GP_LFO1_DEPTH:  p.lfo1Depth  = (value > 127) ? 127 : value; break;
    case EFM_GP_LFO1_DEST:   p.lfo1Dest   = (value > EFM_LFO_ALL) ? EFM_LFO_ALL : value; break;
    case EFM_GP_LFO1_SHAPE:  p.lfo1Shape  = (value > EFM_SHAPE_SH) ? EFM_SHAPE_SH : value; break;
    case EFM_GP_DRIFT_AMT:   p.driftAmt   = (value > 127) ? 127 : value; break;
    case EFM_GP_SLEW:        p.slew       = (value > 127) ? 127 : value; break;
    case EFM_GP_KIT_LEVEL:   p.kitLevel   = (value > 127) ? 127 : value; break;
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
