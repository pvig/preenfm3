/*
 * SyrinxTimbre.cpp — Bioacoustic & Dual-Formant Creature Laboratory (SYR)
 * for preenfm3-Evo (STM32H7).
 *
 * Internal sample rate: kSynthSr = 23958.0f (2x upsampling to 47916 Hz).
 * Living pitch range: 50 Hz .. 8500 Hz (formants clamped in [60, 8800] Hz).
 * Architecture:
 *   - Bicameral Syrinx (Syrinx L tonal + Syrinx R autonomous FM / r^3 clicks / breath)
 *   - Per-voice parallel DualFormantSvf (4 vowel stations morphed by UserCC4 Throat)
 *   - 4 biomechanical SpeciesEnv profiles (BALLISTIC, SPINDLE, RAMP, PLOSIVE)
 *     with sub-glottal pitch (+0.03*env) and throat (+0.15*env) coupling
 *   - Per-voice free-running DriftingFadedLfo + global physical velocity gesture
 * Memory: syrinxPool[2] & syrinxParams[NUMBER_OF_TIMBRES] in .ram_d2b_cached
 * (0 bytes DTCMRAM, zero malloc/new, zero I/O).
 */
#include "SyrinxTimbre.h"
#include "Common.h"
#include <math.h>
#include <string.h>

static constexpr float kSr            = 47916.0f;
static constexpr float kSynthSr       = 23958.0f;
static constexpr float kInvSynthSr    = 1.0f / kSynthSr;
static constexpr int   kBlockSize     = 32;
static constexpr int   kHalfBlock     = 16;
static constexpr float kMaxWhistleHz  = 8500.0f;
static constexpr float kMaxFreqHz     = 9500.0f;
static constexpr float kMinFreqHz     = 50.0f;
static constexpr float kMinFormantHz  = 60.0f;
static constexpr float kMaxFormantHz  = 8800.0f;
static constexpr int   kMaxSyrinxKits = 2;

extern float sinTable[]; // 2048-entry sine LUT in DTCMRAM

static inline float fastSin01(float p) {
    return sinTable[((int)(p * 2048.0f)) & 0x7FF];
}

__attribute__((noinline))
static float fastExp2(float x) {
    if (!(x >= -8.0f)) x = -8.0f; // NaN-safe
    if (x > 8.0f)  x = 8.0f;
    float xi = floorf(x);
    float f = x - xi;
    float p = 1.0f + f * (0.6931472f + f * (0.2402265f + f * 0.0666263f));
    union { float fl; uint32_t u; } v;
    v.u = (uint32_t)((int32_t)xi + 127) << 23;
    return p * v.fl;
}

static inline float fastTan(float x) {
    float x2 = x * x;
    return x * (1.0f + x2 * (0.3333333f + x2 * (0.1333333f + x2 * (0.0539683f + x2 * 0.0218695f))));
}

static inline float softClip(float x) {
    if (x < -1.5f) return -1.0f;
    if (x > 1.5f)  return 1.0f;
    return x * (1.0f - 0.14814815f * x * x);
}

static inline float clampf(float x, float lo, float hi) {
    if (!(x >= lo)) return lo; // NaN-safe
    return (x > hi) ? hi : x;
}

static inline float nextRandBipolar(uint32_t &s) {
    s = s * 1664525u + 1013904223u;
    return (float)((int32_t)s >> 8) * (1.0f / 8388608.0f);
}

static inline float nextRand01(uint32_t &s) {
    s = s * 1664525u + 1013904223u;
    return (float)(s >> 8) * (1.0f / 16777216.0f);
}

// 4 biomechanical amplitude signatures over normalized phase t in [0..1]
static inline float evalSpeciesEnv(uint8_t envType, float t) {
    switch (envType & 3u) {
    case SYRINX_ENV_BALLISTIC: {
        // Crisp attack, fast concave cubic decay (insects, clicks, sonars, plucks)
        float att = (t < 0.03f) ? (t * 33.3333f) : 1.0f;
        float om  = 1.0f - t;
        return att * om * om * om;
    }
    case SYRINX_ENV_SPINDLE: {
        // Symmetric fusiform bell (whistles, owl, whale, short pads)
        float s = fastSin01(t * 0.5f);
        return s * s;
    }
    case SYRINX_ENV_RAMP: {
        // Progressive crescendo then clean cut (frogs, alarm cries)
        if (t < 0.88f) {
            float u = t * (1.0f / 0.88f);
            return u * (0.25f + 0.75f * u);
        }
        return (1.0f - t) * (1.0f / 0.12f);
    }
    default: { // SYRINX_ENV_PLOSIVE
        // Double glottal peak + vocal body (corvids, talking creatures, snaps)
        if (t < 0.11f) {
            return fastSin01(t * (0.5f / 0.11f));
        }
        if (t < 0.24f) {
            return 0.35f + 0.65f * fastSin01((t - 0.11f) * (0.5f / 0.13f));
        }
        float u = (1.0f - t) * (1.0f / 0.76f);
        return 0.78f * u * u;
    }
    }
}

static const char* const kArchNames[SYRINX_NUM_VOICES] = {
    "GRW", "WHL", "VOX", "CRW", "MRL", "GUL", "INS", "STR"
};

static const uint8_t kArchDefaultNotes[SYRINX_NUM_VOICES] = {
    36, 37, 38, 39, 40, 41, 42, 43
};

struct SyrinxArchTemplate {
    float   baseHz;
    float   maxHz;
    float   sylMs;
    float   cavQDef;     // Default CavQ (0..127)
    float   trillHz;
    float   fmRatio;
    float   fmDepth;
    float   breath;
    float   rough;
    uint8_t throatDef;   // Default Throat vowel position (0..127)
    uint8_t envType;     // SyrinxEnvType (0..3)
    uint8_t contourMode; // 0=desc, 1=bell/arch, 2=melodic, 3=wide gliss, 4=starling S&H
    uint8_t bicameral;
};

static const SyrinxArchTemplate kArchTemplates[SYRINX_NUM_VOICES] = {
    // 0: GRW — Frog / Sub Growl / Leviathan (50–240 Hz): ENV_RAMP, Deep Throat
    {   88.0f,  240.0f, 195.0f, 82.0f, 16.0f, 1.50f, 0.58f, 0.32f, 0.64f,  14, SYRINX_ENV_RAMP,      1, 0 },
    // 1: WHL — Whale / Cetacean (140–650 Hz): ENV_SPINDLE, Cavernous
    {  240.0f,  650.0f, 360.0f, 74.0f,  4.8f, 1.14f, 0.14f, 0.48f, 0.18f,  42, SYRINX_ENV_SPINDLE,   3, 0 },
    // 2: VOX — Vocal / Talking Creature (320–1.4 kHz): ENV_PLOSIVE, Nasal
    {  520.0f, 1400.0f, 155.0f, 92.0f,  7.5f, 1.28f, 0.34f, 0.24f, 0.54f,  84, SYRINX_ENV_PLOSIVE,   2, 0 },
    // 3: CRW — Crow / Beast Squawk (600–2.0 kHz): ENV_PLOSIVE, Nasal/Cavern
    {  980.0f, 2000.0f, 165.0f, 86.0f, 72.0f, 2.27f, 0.88f, 0.65f, 0.86f,  72, SYRINX_ENV_PLOSIVE,   3, 1 },
    // 4: MRL — Blackbird / Flute (1.2–3.6 kHz): ENV_SPINDLE, pure crystalline whistle
    { 1950.0f, 3600.0f, 115.0f, 48.0f,  7.5f, 1.41f, 0.08f, 0.04f, 0.04f,  92, SYRINX_ENV_SPINDLE,   2, 0 },
    // 5: GUL — Gull / Siren (1.4–4.2 kHz): ENV_RAMP, High Cry downward glissando
    { 2650.0f, 4200.0f, 215.0f, 70.0f, 12.0f, 1.85f, 0.42f, 0.18f, 0.36f, 110, SYRINX_ENV_RAMP,      3, 0 },
    // 6: INS — Insect / Bat Sonar (3.2–8.5 kHz): ENV_BALLISTIC, r^3 clicks & chirp
    { 4900.0f, 8500.0f,  54.0f, 90.0f, 58.0f, 1.93f, 0.28f, 0.08f, 0.48f, 120, SYRINX_ENV_BALLISTIC, 0, 1 },
    // 7: STR — Starling Bicameral (500 Hz–8.5 kHz): full L whistle + R clicks/rasp/breath
    { 2400.0f, 8500.0f,  72.0f, 96.0f, 48.0f, 2.13f, 0.56f, 0.24f, 0.90f,  96, SYRINX_ENV_BALLISTIC, 4, 1 }
};

struct SyrinxVoiceState {
    uint8_t active;
    uint8_t arch;
    uint8_t envType;        // SyrinxEnvType (0..3)
    uint8_t rMode;          // 0=FM/AM ring-mod, 1=r^3 exp click train, 2=filtered breath + async whistle

    uint8_t noteAndHarm;    // bits 0..6 = lastNote, bit 7 = harmonicMode
    int8_t  panJit;         // -127..+127 stereo scatter
    int8_t  lfoRateJit;     // DriftingFadedLfo per-cycle rate variation
    int8_t  lfoAmpJit;      // DriftingFadedLfo per-cycle amplitude variation

    float env;
    float vel;
    float baseFreqHz;
    float segProg;          // Normalized phase t in [0..1]

    float segInc;           // 1 / segDurSamples
    float phL;
    float phModL;
    float phR;

    float lfoPhase;         // Free-running (NOT reset on noteOn!)
    float lfoFade;          // Short fade-in (reset to 0.0f on noteOn to protect attack)
    float smThroat;         // Per-voice smoothed Throat morph [0..1]
    float prevWn;

    float fStartL;
    float fEndL;            // Octave glide log2(f1 / f0)
    float fCurL;
    float fTgtR;

    float fCurR;
    float clickPh;
    float clickRate;

    // Per-voice breath BP SVF + click resonator SVF
    float bpS1, bpS2;
    float rS1,  rS2;

    // Per-voice parallel DualFormantSvf (Chamberlin BP1 + BP2)
    float f1s1, f1s2;
    float f2s1, f2s2;
}; // 116 bytes

struct SyrinxKitSlot {
    int8_t   ownerTimbre;
    uint8_t  strStep;       // Cycles STR bicameral excitation modes & envelopes
    uint8_t  modWheelSeen;  // 1 once external ModWheel CC is received
    uint8_t  pad;
    uint32_t rng;

    // Raw & smoothed MIDI / SeqGen modulation sources
    float rawCcContour, rawCcTrill, rawCcRough, rawCcPhrase, rawModWheel;
    float smCcContour,  smCcTrill,  smCcRough,  smCcPhrase,  smModWheel;
    float prevOutL, prevOutR;

    SyrinxVoiceState voices[SYRINX_NUM_VOICES];
}; // ~960 bytes in .ram_d2b_cached

static SyrinxKitSlot syrinxPool[kMaxSyrinxKits]         __attribute__((section(".ram_d2b_cached")));
static SyrinxParams  syrinxParams[NUMBER_OF_TIMBRES]   __attribute__((section(".ram_d2b_cached")));
static int8_t        syrinxSlotForTimbre[NUMBER_OF_TIMBRES];
static bool          syrinxInitialized = false;

static void fillFactoryPreset(SyrinxParams &p, uint8_t presetId) {
    memset(&p, 0, sizeof(SyrinxParams));
    if (presetId >= SYRINX_NUM_PRESETS) presetId = 0;
    p.presetId = presetId;

    for (int i = 0; i < SYRINX_NUM_VOICES; ++i) {
        const SyrinxArchTemplate &t = kArchTemplates[i];
        SyrinxVoiceParams &v = p.voice[i];
        v.tune    = 64;
        v.contour = (t.contourMode == 0 || t.contourMode == 3) ? 26 : ((t.contourMode == 1) ? 64 : 80);
        v.trill   = (uint8_t) clampf(t.trillHz * (127.0f / 85.0f), 0.0f, 127.0f);
        v.rough   = (uint8_t) clampf(t.rough * 127.0f, 0.0f, 127.0f);
        v.phrase  = t.throatDef;
        v.gap     = (uint8_t) clampf(t.cavQDef, 0.0f, 127.0f);
        v.breath  = (uint8_t) clampf(t.breath * 127.0f, 0.0f, 127.0f);
        v.fmRatio = (uint8_t) clampf((t.fmRatio - 1.1f) * (127.0f / 1.3f), 0.0f, 127.0f);
        v.fmDepth = (uint8_t) clampf(t.fmDepth * 127.0f, 0.0f, 127.0f);
        v.decay   = (uint8_t) clampf(t.sylMs * (127.0f / 380.0f), 12.0f, 127.0f);
        v.pan     = (uint8_t) (42 + ((i * 19) % 44));
        v.level   = 114;
    }

    p.pitch        = (presetId == 1) ? 44 : 64; // Preset 1 = deep batrachian/cetacean scale
    p.width        = 82;
    p.slew         = 36;
    p.harmonicMode = (presetId == 2) ? 1 : 0;
    p.archSelect   = (presetId == 3) ? SYRINX_ARCH_STR : SYRINX_ARCH_VOX;
    p.drive        = (presetId == 3) ? 30 : 14;
    p.kitLevel     = 114;
}

static void clearKitSlot(SyrinxKitSlot &k, int8_t owner) {
    memset(&k, 0, sizeof(SyrinxKitSlot));
    k.ownerTimbre = owner;
    k.rng = 0x51A7F3C9u ^ ((uint32_t)(owner + 1) * 0x9E3779B9u);
    // Neutral ModWheel center until moved, so Scale spans 50 Hz .. 8500 Hz bidirectionally
    k.rawModWheel = 0.5f;
    k.smModWheel  = 0.5f;
    k.rawCcPhrase = 0.5f;
    k.smCcPhrase  = 0.5f;
    for (int i = 0; i < SYRINX_NUM_VOICES; ++i) {
        k.voices[i].lfoPhase = nextRand01(k.rng);
        k.voices[i].smThroat = 0.5f;
    }
}

__attribute__((noinline))
void syrinxInit() {
    syrinxInitialized = true;
    for (int i = 0; i < kMaxSyrinxKits; ++i) {
        clearKitSlot(syrinxPool[i], -1);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        syrinxSlotForTimbre[t] = -1;
        fillFactoryPreset(syrinxParams[t], 0);
    }
}

static int acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return -1;
    if (!syrinxInitialized) syrinxInit();
    int s = syrinxSlotForTimbre[timbre];
    if (s >= 0 && s < kMaxSyrinxKits && syrinxPool[s].ownerTimbre == timbre) {
        return s;
    }
    int pick = -1;
    for (int i = 0; i < kMaxSyrinxKits; ++i) {
        if (syrinxPool[i].ownerTimbre < 0) {
            pick = i;
            break;
        }
    }
    if (pick < 0) {
        pick = timbre % kMaxSyrinxKits;
        int8_t prev = syrinxPool[pick].ownerTimbre;
        if (prev >= 0 && prev < NUMBER_OF_TIMBRES) {
            syrinxSlotForTimbre[prev] = -1;
        }
    }
    clearKitSlot(syrinxPool[pick], (int8_t)timbre);
    syrinxSlotForTimbre[timbre] = (int8_t)pick;
    return pick;
}

void syrinxReset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!syrinxInitialized) syrinxInit();
    int s = syrinxSlotForTimbre[timbre];
    if (s >= 0 && s < kMaxSyrinxKits && syrinxPool[s].ownerTimbre == timbre) {
        clearKitSlot(syrinxPool[s], (int8_t)timbre);
    }
}

void syrinxLoadPreset(int timbre, uint8_t presetId) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!syrinxInitialized) syrinxInit();
    fillFactoryPreset(syrinxParams[timbre], presetId);
}

static void startArticulation(SyrinxKitSlot &k, const SyrinxParams &p, SyrinxVoiceState &vs) {
    const int a = vs.arch & 7;
    const SyrinxArchTemplate &t = kArchTemplates[a];
    const SyrinxVoiceParams &vp = p.voice[a];

    // UserCC1 (Gesture): Pitch Contour (-1.0 falling .. 0.0 flat .. +1.0 rising)
    float contourBias = ((float)vp.contour - 64.0f) * (1.0f / 63.0f) + k.smCcContour;
    contourBias = clampf(contourBias, -1.6f, 1.6f);

    // ModWheel (Scale) + Global Scale + Voice Tune span full 50 Hz .. 8500 Hz living range
    float scaleOct = ((float)p.pitch - 64.0f) * (3.7f / 63.0f)
                   + (k.smModWheel - 0.5f) * 7.4f
                   + ((float)vp.tune - 64.0f) * (2.0f / 63.0f);
    float velNorm = clampf((vs.vel - 0.25f) * (1.0f / 0.75f), 0.0f, 1.0f);
    // Physical velocity gesture lifts sub-glottal pitch slightly on hard accents
    float root = clampf(vs.baseFreqHz * fastExp2(scaleOct + velNorm * 0.08f), kMinFreqHz, kMaxWhistleHz);

    float f0 = root;
    float f1 = root;
    float durMul = 0.82f + 0.34f * nextRand01(k.rng);
    vs.envType = t.envType;

    if (a == SYRINX_ARCH_GRW) {
        // Batrachian / Sub-growl: guttural swell with slight upward/arch croak
        f0 = root * (0.94f - 0.10f * contourBias);
        f1 = root * (1.05f + 0.18f * contourBias);
        vs.rMode = 0;
        vs.fTgtR = clampf(root * 1.48f, kMinFreqHz, kMaxWhistleHz);
        vs.clickRate = (14.0f + nextRand01(k.rng) * 24.0f) * kInvSynthSr;
    } else if (a == SYRINX_ARCH_WHL) {
        // Cetacean: wide mournful underwater glide
        f0 = root * (1.12f + 0.18f * contourBias);
        f1 = root * (0.68f + 0.38f * contourBias);
        durMul = 1.25f;
        vs.rMode = 2;
        vs.fTgtR = clampf(root * 1.006f, kMinFreqHz, kMaxWhistleHz);
        vs.clickRate = (8.0f + nextRand01(k.rng) * 18.0f) * kInvSynthSr;
    } else if (a == SYRINX_ARCH_GUL) {
        // Gull / Siren: wide downward shriek
        f0 = root * (1.18f + 0.12f * nextRandBipolar(k.rng));
        f1 = root * (0.56f + 0.24f * contourBias);
        vs.rMode = 0;
        vs.fTgtR = clampf(root * 1.33f, kMinFreqHz, kMaxWhistleHz);
        vs.clickRate = (28.0f + nextRand01(k.rng) * 55.0f) * kInvSynthSr;
    } else if (a == SYRINX_ARCH_CRW) {
        // Corvid / Beast: harsh plosive croak + r^3 or ring-mod parasite
        f0 = root * (1.08f + 0.12f * nextRandBipolar(k.rng));
        f1 = root * (0.74f + 0.22f * contourBias);
        vs.rMode = (nextRand01(k.rng) < 0.35f) ? 1u : 0u;
        vs.fTgtR = clampf(root * (1.25f + 0.55f * nextRand01(k.rng)), kMinFreqHz, kMaxWhistleHz);
        vs.clickRate = (45.0f + nextRand01(k.rng) * 95.0f) * kInvSynthSr;
    } else if (a == SYRINX_ARCH_INS) {
        // Insect Stridulation (Cricket / Cicada / Locust): stable carrier + fast resonant click bursts
        f0 = root * (1.0f + 0.14f * contourBias);
        f1 = root * (1.0f - 0.14f * contourBias);
        durMul = 1.35f;
        vs.rMode = 1u;
        float ratioNorm = (float)vp.fmRatio * (1.0f / 127.0f);
        float trillNorm = (float)vp.trill   * (1.0f / 127.0f);
        vs.fTgtR = clampf(root * (0.72f + 0.68f * ratioNorm), 1100.0f, kMaxWhistleHz);
        vs.fCurR = vs.fTgtR;
        vs.clickRate = (160.0f + 520.0f * (0.25f * nextRand01(k.rng) + 0.75f * trillNorm)) * kInvSynthSr;
    } else if (a == SYRINX_ARCH_STR) {
        // Starling Bicameral: heterogeneous S&H register leaps + rotating R parasite & SpeciesEnv
        k.strStep = (uint8_t) ((k.strStep + 1u + (uint8_t)(nextRand01(k.rng) < 0.40f ? 1u : 0u)) & 3u);
        float octJump = nextRandBipolar(k.rng) * 1.50f;
        float start = clampf(root * fastExp2(octJump), kMinFreqHz, kMaxWhistleHz);
        float glide = nextRandBipolar(k.rng) * 0.60f + contourBias * 0.45f;
        f0 = start;
        f1 = clampf(start * fastExp2(glide), kMinFreqHz, kMaxWhistleHz);
        durMul = 0.50f + 0.70f * nextRand01(k.rng);

        // Rotate parasite mode: 0=FM/AM rasp, 1=r^3 click train, 2=filtered breath + async whistle
        vs.rMode = (uint8_t) ((k.strStep == 1u) ? 1u : ((k.strStep == 2u) ? 2u : 0u));
        vs.envType = (vs.rMode == 1u) ? SYRINX_ENV_BALLISTIC
                   : ((vs.rMode == 0u) ? SYRINX_ENV_PLOSIVE : SYRINX_ENV_SPINDLE);
        vs.fTgtR = clampf(380.0f + nextRand01(k.rng) * 7900.0f, kMinFreqHz, kMaxWhistleHz);
        if (vs.rMode == 1u) {
            vs.fCurR = vs.fTgtR;
            vs.clickRate = (28.0f + nextRand01(k.rng) * 140.0f) * kInvSynthSr;
        } else {
            vs.clickRate = (34.0f + nextRand01(k.rng) * 115.0f) * kInvSynthSr;
        }
    } else {
        // VOX / MRL: melodic vocal & flute articulations
        float step = nextRandBipolar(k.rng) * (a == SYRINX_ARCH_MRL ? 0.35f : 0.25f);
        float start = clampf(root * fastExp2(step), kMinFreqHz, kMaxWhistleHz);
        float glide = contourBias * 0.42f + nextRandBipolar(k.rng) * 0.16f;
        f0 = start;
        f1 = clampf(start * fastExp2(glide), kMinFreqHz, kMaxWhistleHz);
        vs.rMode = (a == SYRINX_ARCH_VOX) ? 0u : 2u;
        vs.fTgtR = clampf(start * 1.498f, kMinFreqHz, kMaxWhistleHz);
        vs.clickRate = (24.0f + nextRand01(k.rng) * 60.0f) * kInvSynthSr;
    }

    // Apply per-voice patch overrides (0 = Auto from archetype)
    if (p.envOverride[a] >= 1u && p.envOverride[a] <= 4u) {
        vs.envType = (uint8_t)(p.envOverride[a] - 1u);
    }
    if (p.rModeOverride[a] >= 1u && p.rModeOverride[a] <= 3u) {
        vs.rMode = (uint8_t)(p.rModeOverride[a] - 1u);
        if (vs.rMode == 1u) {
            float trillNorm = (float)vp.trill * (1.0f / 127.0f);
            vs.clickRate = (110.0f + 520.0f * (0.25f * nextRand01(k.rng) + 0.75f * trillNorm)) * kInvSynthSr;
        }
    }

    vs.fStartL = clampf(f0, kMinFreqHz, kMaxWhistleHz);
    float fEndClamped = clampf(f1, kMinFreqHz, kMaxWhistleHz);
    vs.fEndL = log2f(fEndClamped / vs.fStartL);
    if (vs.fCurL < 10.0f) {
        vs.fCurL = vs.fStartL;
        vs.fCurR = (t.bicameral != 0) ? vs.fTgtR : vs.fStartL * 1.004f;
    }

    // Atomic one-shot articulation duration (20 ms .. 1600 ms for long whales/howls/pads)
    float baseMs = 20.0f * fastExp2(((float)vp.decay * (1.0f / 127.0f)) * 6.32f);
    float segMs  = clampf(baseMs * durMul * (0.74f + 0.36f * velNorm), 18.0f, 1800.0f);
    vs.segInc    = 1.0f / (segMs * 0.001f * kSynthSr);
    vs.segProg   = 0.0f;

    // DriftingFadedLfo: DO NOT reset lfoPhase; reset only lfoFade to protect attack!
    vs.lfoFade = 0.0f;

    float panScatter = nextRandBipolar(k.rng) * ((float)p.width * (0.45f / 127.0f));
    vs.panJit = (int8_t) clampf(panScatter * 127.0f, -120.0f, 120.0f);
}

static void triggerVoice(int timbre, uint8_t note, uint8_t velocity, float overrideFreqHz) {
    if (velocity == 0) return;
    int s = acquireSlot(timbre);
    if (s < 0) return;

    SyrinxKitSlot &k = syrinxPool[s];
    const SyrinxParams &p = syrinxParams[timbre];

    int vIdx;
    uint8_t arch;
    float rootHz;
    if (p.harmonicMode && overrideFreqHz > 20.0f) {
        vIdx = (int)(note & 7);
        arch = p.archSelect & 7;
        rootHz = clampf(overrideFreqHz, kMinFreqHz, kMaxWhistleHz);
    } else {
        // Kit mode: C2..G2 (36..43, and every octave) map 1:1 to archetypes 0..7
        vIdx = ((int)note - 36) & 7;
        arch = (uint8_t)vIdx;
        rootHz = kArchTemplates[arch].baseHz;
    }

    SyrinxVoiceState &vs = k.voices[vIdx];
    bool wasActive = (vs.active != 0 && vs.env > 0.01f
                      && isfinite(vs.fCurL) && isfinite(vs.env)
                      && isfinite(vs.f1s1) && isfinite(vs.f2s1));

    vs.active      = 1;
    vs.arch        = arch;
    vs.noteAndHarm = (uint8_t)((note & 0x7Fu) | (p.harmonicMode ? 0x80u : 0x00u));
    vs.vel         = 0.25f + 0.75f * ((float)velocity * (1.0f / 127.0f));
    vs.baseFreqHz  = rootHz;

    if (!wasActive) {
        vs.fCurL   = 0.0f;
        vs.clickPh = 0.0f;
        vs.env     = 0.0f;
        vs.bpS1 = vs.bpS2 = 0.0f;
        vs.rS1  = vs.rS2  = 0.0f;
        vs.f1s1 = vs.f1s2 = 0.0f;
        vs.f2s1 = vs.f2s2 = 0.0f;
        vs.smThroat = clampf((float)p.voice[arch].phrase * (1.0f / 127.0f), 0.0f, 1.0f);
    }

    startArticulation(k, p, vs);
}

void syrinxNoteOn(int timbre, uint8_t note, uint8_t velocity) {
    triggerVoice(timbre, note, velocity, 0.0f);
}

void syrinxNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float freqHz) {
    triggerVoice(timbre, note, velocity, freqHz);
}

void syrinxNoteOff(int timbre, uint8_t note) {
    (void)timbre;
    (void)note;
    // Atomic one-shot articulations complete naturally via SpeciesEnv
}

void syrinxSetModSource(int timbre, int source, float value) {
    int s = acquireSlot(timbre);
    if (s < 0) return;
    SyrinxKitSlot &k = syrinxPool[s];
    switch (source) {
    case MATRIX_SOURCE_CC1:
    case MATRIX_SOURCE_USER_CC1: k.rawCcContour = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC2:
    case MATRIX_SOURCE_USER_CC2: k.rawCcTrill   = clampf(value,  0.0f, 1.0f); break;
    case MATRIX_SOURCE_CC3:
    case MATRIX_SOURCE_USER_CC3: k.rawCcRough   = clampf(value,  0.0f, 1.0f); break;
    case MATRIX_SOURCE_CC4:
    case MATRIX_SOURCE_USER_CC4: k.rawCcPhrase  = clampf(value,  0.0f, 1.0f); break;
    case MATRIX_SOURCE_MODWHEEL:
        k.rawModWheel  = clampf(value, 0.0f, 1.0f);
        k.modWheelSeen = 1u;
        break;
    default: break;
    }
}

uint8_t syrinxRenderBlock(int timbre, float *outStereo, float volumeGain) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || !syrinxInitialized) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }
    int s = syrinxSlotForTimbre[timbre];
    if (s < 0 || s >= kMaxSyrinxKits || syrinxPool[s].ownerTimbre != timbre) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }

    SyrinxKitSlot &k = syrinxPool[s];
    const SyrinxParams &p = syrinxParams[timbre];

    if (!isfinite(k.smCcContour)) k.smCcContour = 0.0f;
    if (!isfinite(k.smCcTrill))   k.smCcTrill   = 0.0f;
    if (!isfinite(k.smCcRough))   k.smCcRough   = 0.0f;
    if (!isfinite(k.smCcPhrase))  k.smCcPhrase  = 0.5f;
    if (!isfinite(k.smModWheel))  k.smModWheel  = 0.5f;

    // Smooth MIDI / SeqGen controls once per block
    k.smCcContour += (k.rawCcContour - k.smCcContour) * 0.14f; // UserCC1: Gesture
    k.smCcTrill   += (k.rawCcTrill   - k.smCcTrill)   * 0.14f; // UserCC2: Pulse
    k.smCcRough   += (k.rawCcRough   - k.smCcRough)   * 0.14f; // UserCC3: Feral
    k.smCcPhrase  += (k.rawCcPhrase  - k.smCcPhrase)  * 0.12f; // UserCC4: Throat
    k.smModWheel  += (k.rawModWheel  - k.smModWheel)  * 0.10f; // ModWheel: Scale

    uint8_t activeCount = 0;
    for (int i = 0; i < SYRINX_NUM_VOICES; ++i) {
        if (k.voices[i].active) ++activeCount;
    }
    if (activeCount == 0) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }

    float accL[kHalfBlock];
    float accR[kHalfBlock];
    for (int n = 0; n < kHalfBlock; ++n) {
        accL[n] = 0.0f;
        accR[n] = 0.0f;
    }

    // 4 Synton-Syrinx DualFormantSvf vowel stations (F1, F2, Q1, Q2)
    static const float kFormantF1[4] = { 280.0f,  420.0f,  750.0f, 1150.0f };
    static const float kFormantF2[4] = { 780.0f, 1650.0f, 2450.0f, 4200.0f };
    static const float kFormantQ1[4] = {   3.5f,    4.5f,    6.0f,    5.5f };
    static const float kFormantQ2[4] = {   4.0f,    5.0f,    6.5f,    7.0f };

    const float slewCoeff  = 0.015f + (1.0f - (float)p.slew * (1.0f / 127.0f)) * 0.25f;
    const float drv        = (float)p.drive * (1.0f / 127.0f);
    const float drvGain    = 1.0f + drv * 2.2f;
    const float masterG    = ((float)p.kitLevel * (1.0f / 127.0f)) * volumeGain * 0.85f;
    const float widthNorm  = (float)p.width * (1.0f / 127.0f);
    const float scaleTrack = fastExp2((((float)p.pitch - 64.0f) * (1.0f / 63.0f) + (k.smModWheel - 0.5f)) * 0.45f);
    uint32_t rng = k.rng;

    for (int i = 0; i < SYRINX_NUM_VOICES; ++i) {
        SyrinxVoiceState &vs = k.voices[i];
        if (!vs.active) continue;

        const uint8_t a = vs.arch & 7;
        const SyrinxVoiceParams &vp = p.voice[a];

        // Velocity as global physical gesture:
        // Low vel -> tonal Syrinx L, closed cavity; High vel -> boosts Feral, opens Throat, crisper attack
        const float velNorm  = clampf((vs.vel - 0.25f) * (1.0f / 0.75f), 0.0f, 1.0f);
        const float baseFeral = clampf((float)vp.rough * (1.0f / 127.0f) + k.smCcRough * 0.80f, 0.0f, 1.0f);
        const float effFeral = clampf(baseFeral * (0.48f + 0.52f * velNorm) + velNorm * 0.26f * baseFeral, 0.0f, 1.0f);
        const bool  splitR   = (kArchTemplates[a].bicameral != 0) || (effFeral > 0.28f);

        // UserCC2 (Pulse): 4 Hz .. 85 Hz base modulation rate
        const float pulseNorm = clampf((float)vp.trill * (1.0f / 127.0f) * 0.70f + k.smCcTrill * 0.55f, 0.0f, 1.0f);
        const float pulseHz   = 4.0f + pulseNorm * 81.0f;
        const float baseLfoInc = (vp.trill > 2 || k.smCcTrill > 0.03f) ? (pulseHz * kInvSynthSr) : 0.0f;

        const float fmRatio   = 1.1f + ((float)vp.fmRatio * (1.0f / 127.0f)) * 1.3f;
        const float fmDepth   = ((float)vp.fmDepth * (1.0f / 127.0f)) * (0.30f + effFeral * 1.50f) * (0.45f + 0.85f * velNorm);
        const float breathAmt = ((float)vp.breath * (1.0f / 127.0f)) * (0.35f + effFeral * 0.95f);
        const float envSnap   = 0.14f + 0.24f * velNorm;

        // Bandpass SVF tracking Syrinx L carrier for breath excitation
        const float bpFc = clampf(vs.fCurL, kMinFreqHz, kMaxFreqHz);
        const float bpG  = fastTan(3.14159265f * bpFc * kInvSynthSr);
        const float bpR  = 0.16f + (1.0f - effFeral) * 0.12f;
        const float bpRG = bpR + bpG;
        const float bpH  = 1.0f / (1.0f + bpRG * bpG);

        // Short resonant SVF for Syrinx R r^3 click trains (tighter carapace Q for INS)
        const bool  isInsect = (vs.arch == SYRINX_ARCH_INS);
        const float rFc = clampf(vs.fCurR, 240.0f, kMaxFreqHz);
        const float rG  = fastTan(3.14159265f * rFc * kInvSynthSr);
        const float rR  = isInsect ? 0.09f : 0.24f;
        const float rRG = rR + rG;
        const float rH  = 1.0f / (1.0f + rRG * rG);

        // Per-voice DualFormantSvf coefficients computed ONCE per block (kHalfBlock = 16):
        // Coupled to UserCC4 (Throat) + voice offset + sub-glottal env (+0.15*env) + velocity gesture
        float voiceThroatBase = ((float)vp.phrase - 64.0f) * (0.65f / 63.0f) + k.smCcPhrase;
        float targetThroat = clampf(voiceThroatBase + vs.env * 0.15f + (velNorm - 0.5f) * 0.24f, 0.0f, 1.0f);
        vs.smThroat += (targetThroat - vs.smThroat) * 0.22f;

        float fPos  = vs.smThroat * 3.0f;
        int   fIdx  = (int)fPos;
        if (fIdx > 2) fIdx = 2;
        float fFrac = fPos - (float)fIdx;

        float f1Hz = (kFormantF1[fIdx] + (kFormantF1[fIdx + 1] - kFormantF1[fIdx]) * fFrac) * scaleTrack;
        float f2Hz = (kFormantF2[fIdx] + (kFormantF2[fIdx + 1] - kFormantF2[fIdx]) * fFrac) * scaleTrack;
        f1Hz = clampf(f1Hz, kMinFormantHz, kMaxFormantHz);
        f2Hz = clampf(f2Hz, kMinFormantHz, kMaxFormantHz);

        float qScale = 0.72f + ((float)vp.gap * (1.0f / 127.0f)) * 0.68f;
        float q1 = (kFormantQ1[fIdx] + (kFormantQ1[fIdx + 1] - kFormantQ1[fIdx]) * fFrac) * qScale;
        float q2 = (kFormantQ2[fIdx] + (kFormantQ2[fIdx + 1] - kFormantQ2[fIdx]) * fFrac) * qScale;

        const float f1G  = fastTan(3.14159265f * f1Hz * kInvSynthSr);
        const float f1R  = 1.0f / clampf(q1, 1.5f, 14.0f);
        const float f1RG = f1R + f1G;
        const float f1H  = 1.0f / (1.0f + f1RG * f1G);
        const float f1Norm = f1R * 2.35f;

        const float f2G  = fastTan(3.14159265f * f2Hz * kInvSynthSr);
        const float f2R  = 1.0f / clampf(q2, 1.5f, 14.0f);
        const float f2RG = f2R + f2G;
        const float f2H  = 1.0f / (1.0f + f2RG * f2G);
        const float f2Norm = f2R * 2.35f;

        // Preserve pure whistle clarity at Feral=0; open resonant vowel cavity as Feral & velocity rise
        const float formantMix = clampf(0.10f + effFeral * 0.72f + velNorm * 0.12f, 0.10f, 0.90f);
        const float fenixDrive = 1.0f + effFeral * 1.85f;
        const float fenixFold  = effFeral * 0.45f;

        const float panNorm = ((float)vp.pan - 64.0f) * (1.0f / 63.0f);
        const float lvlGain = ((float)vp.level * (1.0f / 127.0f)) * vs.vel;
        const float pOff    = (float)vs.panJit * (1.0f / 256.0f);
        const float panL    = (0.5f - 0.35f * panNorm) * lvlGain * (1.0f - pOff);
        const float panR    = (0.5f + 0.35f * panNorm) * lvlGain * (1.0f + pOff);
        const float sep     = widthNorm * 0.38f;

        float phL = vs.phL, phM = vs.phModL, phR = vs.phR;
        float lfoPh = vs.lfoPhase, lfoFd = vs.lfoFade;
        int8_t lfoRJ = vs.lfoRateJit, lfoAJ = vs.lfoAmpJit;
        float fCurL = vs.fCurL, fCurR = vs.fCurR;
        float cPh = vs.clickPh, cRate = vs.clickRate;
        float s1 = vs.bpS1, s2 = vs.bpS2, prevWn = vs.prevWn;
        float rs1 = vs.rS1, rs2 = vs.rS2;
        float f1s1 = vs.f1s1, f1s2 = vs.f1s2, f2s1 = vs.f2s1, f2s2 = vs.f2s2;
        float segP = vs.segProg;
        float env  = vs.env;
        const uint8_t envType = vs.envType;

        for (int n = 0; n < kHalfBlock; ++n) {
            segP += vs.segInc;
            if (segP >= 1.0f) {
                vs.active = 0;
                env = 0.0f;
                break;
            }

            // C. Biomechanical SpeciesEnv signature (BALLISTIC / SPINDLE / RAMP / PLOSIVE)
            float tgtEnv = evalSpeciesEnv(envType, segP);
            env += (tgtEnv - env) * envSnap;

            // D. DriftingFadedLfo: free-running phase + attack-protecting fade-in + per-cycle chaos
            lfoFd += (1.0f - lfoFd) * 0.0055f;
            float tSin = 0.0f;
            if (baseLfoInc > 0.0f) {
                float curInc = baseLfoInc * (1.0f + (float)lfoRJ * (1.0f / 256.0f));
                lfoPh += curInc;
                if (lfoPh >= 1.0f) {
                    lfoPh -= 1.0f;
                    lfoRJ = (int8_t)(nextRandBipolar(rng) * (18.0f + effFeral * 82.0f));
                    lfoAJ = (int8_t)(nextRandBipolar(rng) * (16.0f + effFeral * 76.0f));
                }
                float curAmp = lfoFd * (1.0f + (float)lfoAJ * (1.0f / 256.0f));
                tSin = fastSin01(lfoPh) * curAmp;
            }
            float amMod = 1.0f - (effFeral * 0.55f + 0.14f) * (0.5f - 0.5f * tSin) * (baseLfoInc > 0.0f ? 1.0f : 0.0f);
            if (isInsect && baseLfoInc > 0.0f) {
                // Deep 100% syllable gating for realistic cricket/cicada/locust chirps
                float gate = clampf(0.5f + 0.72f * tSin, 0.0f, 1.0f);
                amMod = 0.03f + 0.97f * (gate * gate);
            }
            float fmVib = fastExp2(tSin * (isInsect ? (0.008f + effFeral * 0.03f) : (0.038f + effFeral * 0.13f)));

            float wn = nextRandBipolar(rng);
            float drift = (wn - prevWn) * 0.0020f * (0.35f + effFeral);
            prevWn = wn;

            // Exponential pitch contour + sub-glottal pressure pitch lift (+ env * 0.03f)
            float glideOct = vs.fEndL * segP;
            float subGlottal = 1.0f + env * 0.03f;
            float fTargetL = clampf(vs.fStartL * fastExp2(glideOct) * subGlottal * fmVib * (1.0f + drift),
                                    kMinFreqHz, kMaxWhistleHz);
            fCurL += (fTargetL - fCurL) * slewCoeff;

            // A1. Syrinx L: tonal whistle/FM + envelope-dosed filtered breath
            float incL = fCurL * kInvSynthSr;
            phL += incL; if (phL >= 1.0f) phL -= 1.0f;
            phM += incL * fmRatio; if (phM >= 1.0f) phM -= 1.0f;
            float bpNz = 0.0f;
            if (breathAmt > 0.005f || effFeral > 0.05f) {
                float hp = (wn - bpRG * s1 - s2) * bpH;
                float bp = bpG * hp + s1; s1 = bpG * hp + bp;
                float lp = bpG * bp + s2; s2 = bpG * bp + lp;
                bpNz = bp * (breathAmt + 0.04f) * (0.65f + 0.35f * tSin);
            }
            float modL = fastSin01(phM) * (fmDepth * 0.42f) + bpNz * 0.04f;
            float sigL = softClip(fastSin01(phL + modL) * 1.16f);
            float outL = (sigL + bpNz * 0.85f) * env * amMod;
            if (isInsect) {
                // Fade out continuous sine carrier at high Feral so dry stridulation clicks dominate
                outL *= (1.0f - effFeral * 0.82f);
            }

            // A2. Syrinx R: detuned twin at low Feral, autonomous parasite at higher Feral
            float outR = outL;
            if (splitR && effFeral > 0.08f) {
                if (vs.rMode == 1u) {
                    // Stochastic Poisson impulses with refractory period (aperiodic organic bursts)
                    float stepR = cRate * (0.85f + 0.45f * velNorm);
                    cPh += stepR;
                    float clk = 0.0f;
                    if (cPh >= 0.35f) {
                        float prob = stepR * (0.65f + 1.35f * (0.5f + 0.5f * tSin)) * (0.75f + 0.75f * env) * 1.45f;
                        if (nextRand01(rng) < prob || cPh >= 2.2f) {
                            cPh = 0.0f;
                            float r = nextRand01(rng);
                            float expAmp = 0.22f + 2.45f * (r * r * r);
                            clk = ((nextRand01(rng) > 0.25f) ? expAmp : -expAmp);
                        }
                    }
                    float rhp = (clk - rRG * rs1 - rs2) * rH;
                    float rbp = rG * rhp + rs1; rs1 = rG * rhp + rbp;
                    float rlp = rG * rbp + rs2; rs2 = rG * rbp + rlp;
                    outR = (rbp * 0.82f + clk * 0.24f) * env * effFeral;
                    if (isInsect) {
                        outR *= amMod * 1.45f;
                    }
                } else if (vs.rMode == 0u) {
                    // Fast FM / Ring-Mod rasp
                    cPh += cRate; if (cPh >= 1.0f) cPh -= 1.0f;
                    fCurR += (vs.fTgtR - fCurR) * slewCoeff;
                    phR += clampf(fCurR, kMinFreqHz, kMaxWhistleHz) * kInvSynthSr;
                    if (phR >= 1.0f) phR -= 1.0f;
                    float ring = fastSin01(cPh);
                    outR = (fastSin01(phR + ring * 0.65f) * ring + wn * 0.16f) * env * effFeral;
                } else {
                    // Envelope-dosed filtered breath + async whistle
                    fCurR += (vs.fTgtR - fCurR) * slewCoeff;
                    phR += clampf(fCurR, kMinFreqHz, kMaxWhistleHz) * kInvSynthSr;
                    if (phR >= 1.0f) phR -= 1.0f;
                    outR = (fastSin01(phR) * 0.65f + (bpNz + wn * breathAmt * 0.35f)) * env * (0.35f + 0.65f * effFeral);
                }
            } else {
                phR += clampf(fCurL * (1.003f + effFeral * 0.015f), kMinFreqHz, kMaxWhistleHz) * kInvSynthSr;
                if (phR >= 1.0f) phR -= 1.0f;
                outR = (fastSin01(phR + modL * 0.85f) + bpNz * 0.85f) * env * amMod;
            }

            // B. Per-voice parallel DualFormantSvf (Chamberlin BP1 + BP2)
            float rawL = outL * (0.5f + sep) + outR * (0.5f - sep);
            float rawR = outR * (0.5f + sep) + outL * (0.5f - sep);
            float vIn  = 0.5f * (rawL + rawR);
            float side = 0.5f * (rawL - rawR);
            if (effFeral > 0.03f) {
                // Fenix-inspired pre-formant drive & subtle wavefolder driven by Feral
                float drv = softClip(vIn * fenixDrive);
                float fld = fastSin01(vIn * (0.35f + fenixFold));
                vIn = drv + (fld - drv) * fenixFold;
            }

            float hp1 = (vIn - f1RG * f1s1 - f1s2) * f1H;
            float bp1 = f1G * hp1 + f1s1; f1s1 = f1G * hp1 + bp1;
            float lp1 = f1G * bp1 + f1s2; f1s2 = f1G * bp1 + lp1;

            float hp2 = (vIn - f2RG * f2s1 - f2s2) * f2H;
            float bp2 = f2G * hp2 + f2s1; f2s1 = f2G * hp2 + bp2;
            float lp2 = f2G * bp2 + f2s2; f2s2 = f2G * bp2 + lp2;

            float band1 = bp1 * f1Norm;
            float band2 = bp2 * f2Norm;
            float formantOut = softClip((band1 * 0.75f) + (band2 * 0.55f));

            float dryMix = 1.0f - formantMix;
            float finL = rawL * dryMix + (formantOut + side * 0.40f) * formantMix;
            float finR = rawR * dryMix + (formantOut - side * 0.40f) * formantMix;

            accL[n] += finL * panL;
            accR[n] += finR * panR;
        }

        vs.phL = phL; vs.phModL = phM; vs.phR = phR;
        vs.lfoPhase = lfoPh; vs.lfoFade = lfoFd;
        vs.lfoRateJit = lfoRJ; vs.lfoAmpJit = lfoAJ;
        vs.fCurL = fCurL; vs.fCurR = fCurR;
        vs.clickPh = cPh; vs.clickRate = cRate;
        vs.bpS1 = s1; vs.bpS2 = s2; vs.prevWn = prevWn;
        vs.rS1 = rs1; vs.rS2 = rs2;
        vs.f1s1 = f1s1; vs.f1s2 = f1s2; vs.f2s1 = f2s1; vs.f2s2 = f2s2;
        vs.segProg = segP;
        vs.env = env;
    }

    k.rng = rng;

    // 2x linear upsampling to 47916 Hz (16 -> 32 stereo interleaved frames)
    float prevL = isfinite(k.prevOutL) ? k.prevOutL : 0.0f;
    float prevR = isfinite(k.prevOutR) ? k.prevOutR : 0.0f;
    for (int n = 0; n < kHalfBlock; ++n) {
        float l = isfinite(accL[n]) ? accL[n] : 0.0f;
        float r = isfinite(accR[n]) ? accR[n] : 0.0f;

        if (drv > 0.01f) {
            l = l * (1.0f - drv) + softClip(l * drvGain) * drv;
            r = r * (1.0f - drv) + softClip(r * drvGain) * drv;
        }
        float curL = softClip(l * masterG);
        float curR = softClip(r * masterG);
        int idx = n * 4;
        outStereo[idx + 0] = 0.5f * (prevL + curL);
        outStereo[idx + 1] = 0.5f * (prevR + curR);
        outStereo[idx + 2] = curL;
        outStereo[idx + 3] = curR;
        prevL = curL;
        prevR = curR;
    }
    k.prevOutL = prevL;
    k.prevOutR = prevR;

    return activeCount;
}

uint8_t syrinxGetParam(int timbre, int paramId) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return 0;
    if (!syrinxInitialized) syrinxInit();
    const SyrinxParams &p = syrinxParams[timbre];
    if (paramId >= 0 && paramId < SYRINX_GLOBAL_BASE) {
        int v = paramId / SYRINX_VP_COUNT;
        int o = paramId % SYRINX_VP_COUNT;
        const uint8_t *raw = reinterpret_cast<const uint8_t*>(&p.voice[v]);
        return raw[o];
    }
    switch (paramId) {
    case SYRINX_GP_PITCH:     return p.pitch;
    case SYRINX_GP_WIDTH:     return p.width;
    case SYRINX_GP_SLEW:      return p.slew;
    case SYRINX_GP_HARMONIC:  return p.harmonicMode;
    case SYRINX_GP_ARCH_SEL:  return p.archSelect;
    case SYRINX_GP_DRIVE:     return p.drive;
    case SYRINX_GP_KIT_LEVEL: return p.kitLevel;
    case SYRINX_GP_PRESET_ID: return p.presetId;
    default: return 0;
    }
}

void syrinxSetParam(int timbre, int paramId, uint8_t value) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!syrinxInitialized) syrinxInit();
    SyrinxParams &p = syrinxParams[timbre];
    if (value > 127) value = 127;
    if (paramId >= 0 && paramId < SYRINX_GLOBAL_BASE) {
        int v = paramId / SYRINX_VP_COUNT;
        int o = paramId % SYRINX_VP_COUNT;
        uint8_t *raw = reinterpret_cast<uint8_t*>(&p.voice[v]);
        raw[o] = value;
        return;
    }
    switch (paramId) {
    case SYRINX_GP_PITCH:     p.pitch = value; break;
    case SYRINX_GP_WIDTH:     p.width = value; break;
    case SYRINX_GP_SLEW:      p.slew = value; break;
    case SYRINX_GP_HARMONIC:  p.harmonicMode = value ? 1 : 0; break;
    case SYRINX_GP_ARCH_SEL:  p.archSelect = value & 7; break;
    case SYRINX_GP_DRIVE:     p.drive = value; break;
    case SYRINX_GP_KIT_LEVEL: p.kitLevel = value; break;
    case SYRINX_GP_PRESET_ID: syrinxLoadPreset(timbre, value % SYRINX_NUM_PRESETS); break;
    default: break;
    }
}

void syrinxCopyParamsOut(int timbre, void *dst) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == nullptr) return;
    if (!syrinxInitialized) syrinxInit();
    memcpy(dst, &syrinxParams[timbre], sizeof(SyrinxParams));
}

void syrinxCopyParamsIn(int timbre, const void *src) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == nullptr) return;
    if (!syrinxInitialized) syrinxInit();
    memcpy(&syrinxParams[timbre], src, sizeof(SyrinxParams));
}

const char* syrinxGetArchetypeName(int arch) {
    return kArchNames[arch & 7];
}

uint8_t syrinxGetArchetypeDefaultNote(int arch) {
    return kArchDefaultNotes[arch & 7];
}
