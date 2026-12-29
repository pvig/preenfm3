/*
 * SyrinxTimbre.cpp — Bioacoustic Birdsong & Starling (Sturnus vulgaris) Engine
 * for preenfm3-Evo (STM32H7).
 *
 * Internal sample rate: kSynthSr = 23958.0f (2x upsampling to 47916 Hz).
 * Strict anti-aliasing clamp: all whistle & bandpass frequencies <= 9500 Hz.
 * Memory: syrinxPool[kMaxSyrinxKits] & syrinxParams[NUMBER_OF_TIMBRES] placed
 * in .ram_d2b_cached (0 bytes DTCMRAM, zero malloc/new, zero I/O).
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
static constexpr float kMaxFreqHz     = 9500.0f;
static constexpr float kMinFreqHz     = 50.0f;   // Full living spectrum: 50 Hz .. 8.5 kHz
static constexpr int   kMaxSyrinxKits = 2;

extern float sinTable[]; // 2048-entry sine LUT in DTCMRAM

static inline float fastSin01(float p) {
    return sinTable[((int)(p * 2048.0f)) & 0x7FF];
}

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
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

static inline float nextRandBipolar(uint32_t &s) {
    s = s * 1664525u + 1013904223u;
    return (float)((int32_t)s >> 8) * (1.0f / 8388608.0f);
}

static inline float nextRand01(uint32_t &s) {
    s = s * 1664525u + 1013904223u;
    return (float)(s >> 8) * (1.0f / 16777216.0f);
}

static const char* const kArchNames[SYRINX_NUM_VOICES] = {
    "GRW", "WHL", "VOX", "CRW", "MRL", "GUL", "INS", "STR"
};

static const uint8_t kArchDefaultNotes[SYRINX_NUM_VOICES] = {
    36, 38, 40, 42, 44, 46, 48, 50
};

struct SyrinxArchTemplate {
    float baseHz;
    float maxHz;
    float sylMs;
    float gapMs;
    float trillHz;
    float fmRatio;
    float fmDepth;
    float breath;
    float rough;
    uint8_t minSyl;
    uint8_t maxSyl;
    uint8_t contourMode; // 0=desc, 1=bell, 2=melodic, 3=wide gliss, 4=starling S&H
    uint8_t bicameral;
};

static const SyrinxArchTemplate kArchTemplates[SYRINX_NUM_VOICES] = {
    // 0: GRW — Frog / Sub Growl / Leviathan (50–240 Hz): pulsing vocal sac, deep throat
    {   88.0f,  240.0f, 185.0f,  85.0f, 16.0f, 1.50f, 0.58f, 0.32f, 0.62f, 1, 1, 1, 0 },
    // 1: WHL — Whale / Cetacean (140–650 Hz): long breathy underwater glissando
    {  240.0f,  650.0f, 360.0f, 120.0f,  4.8f, 1.14f, 0.14f, 0.48f, 0.18f, 1, 1, 3, 0 },
    // 2: VOX — Vocal / Ape / Talking Creature (320–1.4 kHz): articulated nasal/cavity vowel
    {  520.0f, 1400.0f, 150.0f,  55.0f,  7.5f, 1.28f, 0.32f, 0.24f, 0.52f, 1, 1, 2, 0 },
    // 3: CRW — Crow / Beast Squawk (600–2.0 kHz): harsh 72 Hz AM/FM rasp + gritty breath
    {  980.0f, 2000.0f, 165.0f,  55.0f, 72.0f, 2.27f, 0.88f, 0.65f, 0.86f, 1, 1, 3, 0 },
    // 4: MRL — Blackbird / Flute (1.2–3.6 kHz): pure crystalline melodic whistle
    { 1950.0f, 3600.0f, 115.0f,  42.0f,  7.5f, 1.41f, 0.08f, 0.05f, 0.05f, 1, 1, 2, 0 },
    // 5: GUL — Gull / Siren (1.4–4.2 kHz): wide downward glissando + moderate FM bite
    { 2650.0f, 4200.0f, 210.0f,  65.0f, 12.0f, 1.85f, 0.42f, 0.18f, 0.35f, 1, 1, 3, 0 },
    // 6: INS — Insect / Bat Sonar (3.2–8.2 kHz): hyper-fast trill / sharp chirp
    { 4900.0f, 8200.0f,  52.0f,  24.0f, 58.0f, 1.93f, 0.28f, 0.06f, 0.44f, 1, 1, 0, 0 },
    // 7: STR — Starling Bicameral (520 Hz–8.5 kHz): L whistle + R clicks/rasp/async
    { 2400.0f, 8500.0f,  68.0f,  22.0f, 48.0f, 2.13f, 0.55f, 0.22f, 0.90f, 1, 1, 4, 1 }
};

struct SyrinxVoiceState {
    uint8_t active;
    uint8_t arch;
    uint8_t inGap;
    uint8_t rMode;        // 0=FM/AM rasp, 1=click train, 2=async whistle (STR)

    uint8_t sylIdx;
    uint8_t sylTotal;
    uint8_t lastNote;
    uint8_t harmonic;

    float env;
    float vel;
    float baseFreqHz;     // Root pitch (from archetype or harmonized MIDI note)
    float segProg;        // 0..1 within current syllable or gap

    float segInc;         // 1 / (segDurSamples)
    float phL;
    float phModL;
    float phR;

    float phTrill;
    float fStartL;
    float fEndL;
    float fCurL;

    float fTgtR;
    float fCurR;
    float clickPh;
    float clickRate;

    float bpS1;
    float bpS2;
    float rS1;      // Short resonant SVF state for STR click trains
    float rS2;
    float distLp;   // Distance air-absorption LPF tied to velocity
    float prevWn;
    float panOff;
}; // 116 bytes

struct SyrinxKitSlot {
    int8_t   ownerTimbre;
    uint8_t  couToggle;   // Alternates COU's minor-3rd pair across consecutive hits
    uint8_t  strStep;     // Cycles STR gesture types (whistle / resonant click / rasp)
    uint8_t  pad;
    uint32_t rng;

    // Raw & smoothed MIDI / SeqGen modulation sources
    float rawCcContour, rawCcTrill, rawCcRough, rawCcPhrase, rawModWheel;
    float smCcContour,  smCcTrill,  smCcRough,  smCcPhrase,  smModWheel;
    float prevOutL, prevOutR;

    // DualFormantSvf living throat cavity (shared F1/F2 bandpass SVFs, zipper-free g ramp)
    float f1s1, f1s2, f2s1, f2s2;
    float prevF1G, prevF2G;

    SyrinxVoiceState voices[SYRINX_NUM_VOICES];
}; // ~984 bytes (fits cleanly in .ram_d2b_cached)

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
        v.contour = (t.contourMode == 0 || t.contourMode == 3) ? 28 : ((t.contourMode == 1) ? 64 : 78);
        v.trill   = (uint8_t) clampf(t.trillHz * (127.0f / 85.0f), 0.0f, 127.0f);
        v.rough   = (uint8_t) clampf(t.rough * 127.0f, 0.0f, 127.0f);
        v.phrase  = (uint8_t) clampf((float)(t.maxSyl - 1) * (127.0f / 7.0f), 0.0f, 127.0f);
        v.gap     = (uint8_t) clampf(t.gapMs * (127.0f / 160.0f), 0.0f, 127.0f);
        v.breath  = (uint8_t) clampf(t.breath * 127.0f, 0.0f, 127.0f);
        v.fmRatio = (uint8_t) clampf((t.fmRatio - 1.1f) * (127.0f / 1.3f), 0.0f, 127.0f);
        v.fmDepth = (uint8_t) clampf(t.fmDepth * 127.0f, 0.0f, 127.0f);
        v.decay   = (uint8_t) clampf(t.sylMs * (127.0f / 420.0f), 12.0f, 127.0f);
        v.pan     = (uint8_t) (42 + ((i * 19) % 44));
        v.level   = 112;
    }

    p.pitch        = 64;
    p.width        = 76;
    p.slew         = 38;
    p.harmonicMode = (presetId == 2) ? 1 : 0; // Preset 2 = Harmonized melodic mode
    p.archSelect   = (presetId == 3) ? SYRINX_ARCH_STR : SYRINX_ARCH_MRL;
    p.drive        = (presetId == 3) ? 28 : 12;
    p.kitLevel     = 112;
}

static void clearKitSlot(SyrinxKitSlot &k, int8_t owner) {
    memset(&k, 0, sizeof(SyrinxKitSlot));
    k.ownerTimbre = owner;
    k.rng = 0x51A7F3C9u ^ ((uint32_t)(owner + 1) * 0x9E3779B9u);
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

static void startSyllable(SyrinxKitSlot &k, const SyrinxParams &p, SyrinxVoiceState &vs) {
    const int a = vs.arch & 7;
    const SyrinxArchTemplate &t = kArchTemplates[a];
    const SyrinxVoiceParams &vp = p.voice[a];

    // Pitch contour combines archetype param + smoothed UserCC1
    float contourBias = ((float)vp.contour - 64.0f) * (1.0f / 63.0f) + k.smCcContour;
    contourBias = clampf(contourBias, -1.5f, 1.5f);

    float pitchMul = fastExp2((((float)vp.tune - 64.0f) * (24.0f / 63.0f)
                             + ((float)p.pitch - 64.0f) * (24.0f / 63.0f)
                             + (k.smModWheel * 12.0f)) * (1.0f / 12.0f));
    // Air-pressure pitch lift: louder calls naturally bend slightly sharp (+0..+1.1 semitones)
    float velNorm = clampf((vs.vel - 0.25f) * (1.0f / 0.75f), 0.0f, 1.0f);
    float velPitch = fastExp2(velNorm * (1.1f / 12.0f));
    float root = vs.baseFreqHz * pitchMul * velPitch;

    float f0 = root;
    float f1 = root;

    float strDurMul = 1.0f;
    if (a == SYRINX_ARCH_COU) {
        // Coucou: 1 pure fluty syllable per trigger; alternates minor 3rd across consecutive hits
        float noteHz = (k.couToggle == 0) ? root : (root * 0.830f);
        k.couToggle ^= 1u;
        f0 = noteHz * (1.0f + 0.03f * contourBias);
        f1 = noteHz * (0.988f + 0.02f * contourBias);
    } else if (a == SYRINX_ARCH_HIB) {
        // Hibou: gentle arch / slight fall
        f0 = root * (1.0f + 0.06f * contourBias);
        f1 = root * (0.94f + 0.08f * contourBias);
    } else if (a == SYRINX_ARCH_MOU) {
        // Mouette: wide downward glissando shriek
        f0 = root * (1.16f + 0.14f * nextRandBipolar(k.rng));
        f1 = root * (0.58f + 0.16f * contourBias);
    } else if (a == SYRINX_ARCH_CRN) {
        // Corneille: guttural downward croak
        f0 = root * (1.06f + 0.14f * nextRandBipolar(k.rng));
        f1 = root * (0.76f + 0.12f * contourBias);
    } else if (a == SYRINX_ARCH_STR) {
        // Étourneau: 1 compact heterogeneous gesture per trigger (sequencer builds the phrase!)
        k.strStep = (uint8_t) ((k.strStep + 1u + (uint8_t)(nextRand01(k.rng) < 0.35f ? 1u : 0u)) & 3u);
        float octJump = nextRandBipolar(k.rng) * 1.45f;
        float start = root * fastExp2(octJump);
        float glide = nextRandBipolar(k.rng) * 0.55f + contourBias * 0.28f;
        f0 = clampf(start, 520.0f, 8200.0f);
        f1 = clampf(start * fastExp2(glide), 520.0f, 8200.0f);
        strDurMul = 0.55f + 0.65f * nextRand01(k.rng);

        // Rotate gesture: 0=FM/AM rasp, 1=resonant click snap, 2=pure async whistle
        vs.rMode = (uint8_t) ((k.strStep == 1u) ? 1u : ((k.strStep == 2u) ? 2u : 0u));
        vs.fTgtR = clampf(520.0f + nextRand01(k.rng) * 7400.0f, 520.0f, 8200.0f);
        if (vs.rMode == 1) {
            vs.fCurR = vs.fTgtR;
            vs.clickRate = (24.0f + nextRand01(k.rng) * 110.0f) * kInvSynthSr;
        } else {
            vs.clickRate = (32.0f + nextRand01(k.rng) * 105.0f) * kInvSynthSr;
        }
    } else {
        // Merle / Mésange / Rossignol: single musical call/chirp
        float step = nextRandBipolar(k.rng) * (a == SYRINX_ARCH_MRL ? 0.45f : 0.62f);
        float start = root * fastExp2(step);
        float glide = contourBias * 0.28f + nextRandBipolar(k.rng) * 0.24f;
        f0 = clampf(start, kMinFreqHz, t.maxHz * pitchMul);
        f1 = clampf(start * fastExp2(glide), kMinFreqHz, t.maxHz * pitchMul);
    }

    vs.fStartL = clampf(f0, kMinFreqHz, kMaxFreqHz);
    float fEndClamped = clampf(f1, kMinFreqHz, kMaxFreqHz);
    // Store pitch glide in octaves (reuses fEndL, 0 extra RAM) for true logarithmic vocal contours
    vs.fEndL   = log2f(fEndClamped / vs.fStartL);
    if (vs.sylIdx == 0 && vs.fCurL < 10.0f) {
        vs.fCurL = vs.fStartL;
        vs.fCurR = (a == SYRINX_ARCH_STR) ? vs.fTgtR : vs.fStartL * 1.004f;
    }

    // Compact, musical one-shot syllable duration (~28 .. 380 ms) so hits lock to the sequencer!
    float baseMs = 28.0f + ((float)vp.decay * (1.0f / 127.0f)) * 280.0f;
    float durMul = 0.80f + 0.35f * nextRand01(k.rng);
    if (a == SYRINX_ARCH_RSG) {
        durMul = (nextRand01(k.rng) < 0.45f) ? 1.25f : 0.52f;
    } else if (a == SYRINX_ARCH_STR) {
        durMul = strDurMul;
    } else if (a == SYRINX_ARCH_HIB) {
        durMul = 1.20f;
    }
    // Velocity shapes syllable length: soft calls are shorter/fragile, loud calls fuller
    float segMs = clampf(baseMs * durMul * (0.72f + 0.38f * velNorm), 22.0f, 440.0f);
    vs.segInc   = 1.0f / (segMs * 0.001f * kSynthSr);
    vs.segProg  = 0.0f;
    vs.inGap    = 0;
    vs.panOff   = nextRandBipolar(k.rng) * ((float)p.width * (0.45f / 127.0f));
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
    if (p.harmonicMode && overrideFreqHz > 40.0f) {
        // Harmonized mode: round-robin voice allocation using played pitch
        vIdx = (int)(note & 7);
        arch = p.archSelect & 7;
        rootHz = clampf(overrideFreqHz, kMinFreqHz, kMaxFreqHz);
    } else {
        // Kit mode: 1 note = 1 archetype
        vIdx = (int)(note % SYRINX_NUM_VOICES);
        arch = (uint8_t)vIdx;
        rootHz = kArchTemplates[arch].baseHz;
    }

    SyrinxVoiceState &vs = k.voices[vIdx];
    const SyrinxArchTemplate &t = kArchTemplates[arch];
    const SyrinxVoiceParams &vp = p.voice[arch];

    bool wasActive = (vs.active != 0 && vs.env > 0.01f);
    vs.active     = 1;
    vs.arch       = arch;
    vs.harmonic   = p.harmonicMode ? 1 : 0;
    vs.lastNote   = note & 0x7Fu;
    vs.vel        = 0.25f + 0.75f * ((float)velocity * (1.0f / 127.0f));
    vs.baseFreqHz = rootHz;
    vs.sylIdx     = 0;

    // 1 noteOn = 1 musical syllable (multi-syllable phrasing is owned by the sequencer!)
    vs.sylTotal = 1u;

    // Anti-click: preserve env/fCurL/phase when retriggering an already-sounding bird
    if (!wasActive) {
        vs.fCurL   = 0.0f;
        vs.clickPh = 0.0f;
        vs.env     = 0.0f;
        vs.rS1     = 0.0f;
        vs.rS2     = 0.0f;
        vs.distLp  = 0.0f;
        vs.phTrill = nextRand01(k.rng);
    }

    startSyllable(k, p, vs);
}

void syrinxNoteOn(int timbre, uint8_t note, uint8_t velocity) {
    triggerVoice(timbre, note, velocity, 0.0f);
}

void syrinxNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float freqHz) {
    triggerVoice(timbre, note, velocity, freqHz);
}

void syrinxNoteOff(int timbre, uint8_t note) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || !syrinxInitialized) return;
    int s = syrinxSlotForTimbre[timbre];
    if (s < 0 || s >= kMaxSyrinxKits || syrinxPool[s].ownerTimbre != timbre) return;
    SyrinxKitSlot &k = syrinxPool[s];
    uint8_t n7 = note & 0x7Fu;
    for (int i = 0; i < SYRINX_NUM_VOICES; ++i) {
        if (k.voices[i].active && k.voices[i].lastNote == n7 && k.voices[i].harmonic) {
            // Stop after current syllable in harmonized mode
            k.voices[i].sylIdx = k.voices[i].sylTotal;
        }
    }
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
    case MATRIX_SOURCE_MODWHEEL: k.rawModWheel  = clampf(value,  0.0f, 1.0f); break;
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

    // Smooth MIDI / SeqGen controls once per block (gentle slew for zipper-free Throat morphing)
    k.smCcContour += (k.rawCcContour - k.smCcContour) * 0.12f;
    k.smCcTrill   += (k.rawCcTrill   - k.smCcTrill)   * 0.12f;
    k.smCcRough   += (k.rawCcRough   - k.smCcRough)   * 0.12f;
    k.smCcPhrase  += (k.rawCcPhrase  - k.smCcPhrase)  * 0.10f; // UserCC4: Throat (Formant Morph)
    k.smModWheel  += (k.rawModWheel  - k.smModWheel)  * 0.10f; // ModWheel: Scale (Species Pitch + keytrack)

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

    const float slewCoeff = 0.015f + (1.0f - (float)p.slew * (1.0f / 127.0f)) * 0.25f;
    const float drv       = (float)p.drive * (1.0f / 127.0f);
    const float drvGain   = 1.0f + drv * 2.2f;
    const float masterG   = ((float)p.kitLevel * (1.0f / 127.0f)) * volumeGain * 0.85f;
    const float widthNorm = (float)p.width * (1.0f / 127.0f);
    uint32_t rng = k.rng;
    float maxFeral = 0.0f;
    float throatOffsetSum = 0.0f;
    float cavityQSum = 0.0f;

    for (int i = 0; i < SYRINX_NUM_VOICES; ++i) {
        SyrinxVoiceState &vs = k.voices[i];
        if (!vs.active) continue;

        const uint8_t a = vs.arch & 7;
        const SyrinxVoiceParams &vp = p.voice[a];
        const bool bicameral = (kArchTemplates[a].bicameral != 0);

        // Velocity (air pressure) drives FM bite, breathiness, trill intensity & attack snap
        const float velNorm = clampf((vs.vel - 0.25f) * (1.0f / 0.75f), 0.0f, 1.0f);
        const float rough = clampf((float)vp.rough * (1.0f / 127.0f) + k.smCcRough * 0.75f, 0.0f, 1.0f);
        if (rough > maxFeral) maxFeral = rough;
        throatOffsetSum += ((float)vp.phrase - 64.0f) * (1.0f / 127.0f);
        cavityQSum      += (float)vp.gap * (1.0f / 127.0f);
        const float trillHz = clampf(4.0f + ((float)vp.trill * (1.0f / 127.0f) * 0.7f + k.smCcTrill * 0.5f) * 81.0f, 4.0f, 85.0f);
        const float trillInc = (vp.trill > 2 || k.smCcTrill > 0.04f) ? (trillHz * kInvSynthSr) : 0.0f;
        const float fmRatio = 1.1f + ((float)vp.fmRatio * (1.0f / 127.0f)) * 1.3f;
        const float fmDepth = ((float)vp.fmDepth * (1.0f / 127.0f)) * (0.35f + rough * 1.45f) * (0.40f + 0.90f * velNorm);
        const float breathAmt = ((float)vp.breath * (1.0f / 127.0f)) * (0.4f + rough * 0.9f) * (1.25f - 0.55f * velNorm);
        const float envSnap = 0.14f + 0.20f * velNorm;
        const float velTrill = 0.55f + 0.65f * velNorm;

        // Bandpass SVF tracking Syrinx L carrier (clamped <= 9500 Hz)
        const float bpFc = clampf(vs.fCurL, kMinFreqHz, kMaxFreqHz);
        const float bpG = fastTan(3.14159265f * bpFc * kInvSynthSr);
        const float bpR = 0.16f + (1.0f - rough) * 0.12f; // Q ~ 3.5..6
        const float bpRG = bpR + bpG;
        const float bpH = 1.0f / (1.0f + bpRG * bpG);

        // Resonant SVF for STR click trains (Q ~ 4.2, turns digital impulses into beak snaps)
        const float rFc = clampf(vs.fCurR, 500.0f, kMaxFreqHz);
        const float rG  = fastTan(3.14159265f * rFc * kInvSynthSr);
        const float rRG = 0.24f + rG;
        const float rH  = 1.0f / (1.0f + rRG * rG);

        // Distance air-absorption LPF: quiet/distant calls sound softer & darker
        const float distC = clampf(0.18f + vs.vel * 0.80f, 0.18f, 0.98f);

        const float panNorm = ((float)vp.pan - 64.0f) * (1.0f / 63.0f);
        const float lvlGain = ((float)vp.level * (1.0f / 127.0f)) * vs.vel;
        const float panL = (0.5f - 0.35f * panNorm) * lvlGain;
        const float panR = (0.5f + 0.35f * panNorm) * lvlGain;
        const float sep = widthNorm * 0.38f;

        float phL = vs.phL, phM = vs.phModL, phR = vs.phR, phT = vs.phTrill;
        float fCurL = vs.fCurL, fCurR = vs.fCurR;
        float cPh = vs.clickPh, cRate = vs.clickRate;
        float s1 = vs.bpS1, s2 = vs.bpS2, prevWn = vs.prevWn;
        float rs1 = vs.rS1, rs2 = vs.rS2, dLp = vs.distLp;
        float segP = vs.segProg;
        float env = vs.env;

        for (int n = 0; n < kHalfBlock; ++n) {
            // Advance micro-phrase segment / gap
            segP += vs.segInc;
            if (segP >= 1.0f) {
                segP -= 1.0f;
                if (!vs.inGap) {
                    vs.sylIdx++;
                    if (vs.sylIdx >= vs.sylTotal) {
                        vs.active = 0;
                        break;
                    }
                    // Enter inter-syllable gap
                    float gapMs = (12.0f + ((float)vp.gap * (1.0f / 127.0f)) * 155.0f) * (0.65f + 0.7f * nextRand01(rng));
                    gapMs *= (0.6f + k.smCcPhrase * 0.9f);
                    vs.segInc = 1.0f / (clampf(gapMs, 8.0f, 380.0f) * 0.001f * kSynthSr);
                    vs.inGap  = 1;
                } else {
                    startSyllable(k, p, vs);
                    segP = 0.0f;
                }
            }

            if (vs.inGap) {
                env *= 0.985f;
                continue;
            }

            // Smooth rounded vocal arch envelope (attack snap driven by velocity)
            float tgtEnv = fastSin01(segP * 0.5f);
            tgtEnv *= (segP < 0.06f) ? (segP * 16.67f) : 1.0f;
            env += (tgtEnv - env) * envSnap;

            // Synchronized AM + FM trill / vibrato (depth scaled by velocity)
            float tSin = 0.0f;
            if (trillInc > 0.0f) {
                phT += trillInc;
                if (phT >= 1.0f) phT -= 1.0f;
                tSin = fastSin01(phT);
            }
            float amMod = 1.0f - (rough * 0.55f + 0.14f) * velTrill * (0.5f - 0.5f * tSin) * (trillInc > 0.0f ? 1.0f : 0.0f);
            float fmVib = fastExp2(tSin * (0.04f + rough * 0.12f) * velTrill * (trillInc > 0.0f ? 1.0f : 0.0f));

            // Organic micro-jitter (gentle turbulent pitch drift, eliminates robotic purity)
            float wn = nextRandBipolar(rng);
            float drift = (wn - prevWn) * 0.0022f * (0.4f + rough);

            // True exponential (octave-space) pitch contour + short slew smoothing (whistles only)
            float glideOct = vs.fEndL * segP;
            if (a == SYRINX_ARCH_HIB || a == SYRINX_ARCH_MES) {
                glideOct += fastSin01(segP * 0.5f) * 0.08f;
            }
            float fTargetL = clampf(vs.fStartL * fastExp2(glideOct) * fmVib * (1.0f + drift), kMinFreqHz, kMaxFreqHz);
            fCurL += (fTargetL - fCurL) * slewCoeff;

            // Syrinx L: warm breath-coupled fluty membrane (less metallic DX7 FM, soft asymmetry)
            float incL = fCurL * kInvSynthSr;
            phL += incL; if (phL >= 1.0f) phL -= 1.0f;
            phM += incL * fmRatio; if (phM >= 1.0f) phM -= 1.0f;
            float bpNz = 0.0f;
            if (breathAmt > 0.005f || rough > 0.05f) {
                float hp = (wn - bpRG * s1 - s2) * bpH;
                float bp = bpG * hp + s1; s1 = bpG * hp + bp;
                float lp = bpG * bp + s2; s2 = bpG * bp + lp;
                bpNz = bp * (breathAmt + 0.05f) * (0.65f + 0.45f * tSin);
            }
            float modL = fastSin01(phM) * (fmDepth * 0.42f) + bpNz * 0.045f;
            float sigL = softClip(fastSin01(phL + modL) * 1.18f);
            prevWn = wn;
            float outL = (sigL + bpNz * 0.85f) * env * amMod;

            // Syrinx R: doubled membrane (standard) or autonomous starling grain/clicks (STR)
            float outR = outL;
            if (bicameral && rough > 0.08f) {
                if (vs.rMode == 1) {
                    // Resonant syringeal click trains: impulses shaped by short SVF (NO slew on pitch jumps)
                    cPh += cRate;
                    float clk = 0.0f;
                    if (cPh >= 1.0f) {
                        cPh -= 1.0f;
                        clk = (nextRand01(rng) > 0.15f) ? 1.8f : -1.8f;
                    }
                    float rhp = (clk - rRG * rs1 - rs2) * rH;
                    float rbp = rG * rhp + rs1; rs1 = rG * rhp + rbp;
                    float rlp = rG * rbp + rs2; rs2 = rG * rbp + rlp;
                    outR = (rbp * 0.85f + clk * 0.15f) * env * rough;
                } else if (vs.rMode == 0) {
                    // Fast FM/AM ring-mod rasp (30..150 Hz)
                    cPh += cRate; if (cPh >= 1.0f) cPh -= 1.0f;
                    fCurR += (vs.fTgtR - fCurR) * slewCoeff;
                    phR += clampf(fCurR, 300.0f, kMaxFreqHz) * kInvSynthSr;
                    if (phR >= 1.0f) phR -= 1.0f;
                    float ring = fastSin01(cPh);
                    outR = (fastSin01(phR + ring * 0.65f) * ring + wn * 0.18f) * env * rough;
                } else {
                    // Asynchronous second whistle
                    fCurR += (vs.fTgtR - fCurR) * slewCoeff;
                    phR += clampf(fCurR, 400.0f, kMaxFreqHz) * kInvSynthSr;
                    if (phR >= 1.0f) phR -= 1.0f;
                    outR = fastSin01(phR) * env * (0.4f + 0.6f * rough);
                }
            } else {
                // Standard dual-membrane subtle detune
                phR += clampf(fCurL * (1.003f + rough * 0.015f), kMinFreqHz, kMaxFreqHz) * kInvSynthSr;
                if (phR >= 1.0f) phR -= 1.0f;
                outR = (fastSin01(phR + modL * 0.85f) + bpNz * 0.85f) * env * amMod;
            }

            // Distance air-absorption LPF (quiet/distant birds sound darker)
            float mixL = outL * (0.5f + sep) + outR * (0.5f - sep);
            float mixR = outR * (0.5f + sep) + outL * (0.5f - sep);
            float mono = 0.5f * (mixL + mixR);
            dLp += (mono - dLp) * distC;
            float airBias = dLp - mono;
            float pOff = vs.panOff;
            accL[n] += (mixL + airBias * (1.0f - distC)) * (panL * (1.0f - pOff));
            accR[n] += (mixR + airBias * (1.0f - distC)) * (panR * (1.0f + pOff));
        }

        vs.phL = phL; vs.phModL = phM; vs.phR = phR; vs.phTrill = phT;
        vs.fCurL = fCurL; vs.fCurR = fCurR;
        vs.clickPh = cPh; vs.clickRate = cRate;
        vs.bpS1 = s1; vs.bpS2 = s2; vs.prevWn = prevWn;
        vs.rS1 = rs1; vs.rS2 = rs2; vs.distLp = dLp;
        vs.segProg = segP;
        vs.env = env;
    }

    k.rng = rng;

    // DualFormantSvf living throat cavity (Synton Syrinx inspired, zipper-free ramp):
    // UserCC4 (Throat) morphs continuously: Deep (280/780) -> Cavern (420/1650) -> Nasal (750/2450) -> Cry (1150/4200)
    static const float kFormantF1[4] = { 280.0f, 420.0f,  750.0f, 1150.0f };
    static const float kFormantF2[4] = { 780.0f, 1650.0f, 2450.0f, 4200.0f };
    float invAct = 1.0f / (float)activeCount;
    float throatPos = clampf(k.smCcPhrase + throatOffsetSum * invAct * 0.55f, 0.0f, 1.0f);
    float fPos = throatPos * 3.0f;
    int   fIdx = (int)fPos;
    if (fIdx > 2) fIdx = 2;
    float fFrac = fPos - (float)fIdx;
    // Scale/keytracking from ModWheel shrinks/enlarges the creature's cavity naturally
    float scaleTrack = fastExp2((k.smModWheel - 0.5f) * 0.85f);
    float tgtF1 = clampf((kFormantF1[fIdx] + (kFormantF1[fIdx + 1] - kFormantF1[fIdx]) * fFrac) * scaleTrack, 120.0f, 8950.0f);
    float tgtF2 = clampf((kFormantF2[fIdx] + (kFormantF2[fIdx + 1] - kFormantF2[fIdx]) * fFrac) * scaleTrack, 220.0f, 8950.0f);

    float tgtF1G = fastTan(3.14159265f * tgtF1 * kInvSynthSr);
    float tgtF2G = fastTan(3.14159265f * tgtF2 * kInvSynthSr);
    float f1G = (k.prevF1G > 0.001f) ? k.prevF1G : tgtF1G;
    float f2G = (k.prevF2G > 0.001f) ? k.prevF2G : tgtF2G;
    float f1dG = (tgtF1G - f1G) * (1.0f / (float)kHalfBlock);
    float f2dG = (tgtF2G - f2G) * (1.0f / (float)kHalfBlock);

    float avgQ = cavityQSum * invAct;
    float f1R = 0.28f - avgQ * 0.14f; // Q ~ 3.5 .. 7.1
    float f2R = 0.26f - avgQ * 0.13f; // Q ~ 3.8 .. 7.7
    // Pure at Feral=0 (8% subtle kiss), dramatic articulated cavity at Feral=1 (90%)
    float cavityMix = clampf(0.08f + maxFeral * 0.82f, 0.08f, 0.90f);
    float f1s1 = k.f1s1, f1s2 = k.f1s2, f2s1 = k.f2s1, f2s2 = k.f2s2;

    // 2x linear upsampling to 47916 Hz (16 -> 32 stereo interleaved frames)
    float prevL = k.prevOutL, prevR = k.prevOutR;
    for (int n = 0; n < kHalfBlock; ++n) {
        float l = accL[n];
        float r = accR[n];

        // Parallel F1 / F2 cavity bandpass SVF on shared throat signal (preserves L/R stereo width)
        float mIn = 0.5f * (l + r);
        f1G += f1dG;
        float f1RG = f1R + f1G;
        float f1H  = 1.0f / (1.0f + f1RG * f1G);
        float hp1  = (mIn - f1RG * f1s1 - f1s2) * f1H;
        float bp1  = f1G * hp1 + f1s1; f1s1 = f1G * hp1 + bp1;
        float lp1  = f1G * bp1 + f1s2; f1s2 = f1G * bp1 + lp1;

        f2G += f2dG;
        float f2RG = f2R + f2G;
        float f2H  = 1.0f / (1.0f + f2RG * f2G);
        float hp2  = (mIn - f2RG * f2s1 - f2s2) * f2H;
        float bp2  = f2G * hp2 + f2s1; f2s1 = f2G * hp2 + bp2;
        float lp2  = f2G * bp2 + f2s2; f2s2 = f2G * bp2 + lp2;

        float vowel = (bp1 * 0.72f + bp2 * 0.58f) * 1.15f;
        l = l * (1.0f - cavityMix * 0.65f) + vowel * cavityMix;
        r = r * (1.0f - cavityMix * 0.65f) + vowel * cavityMix;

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
    k.f1s1 = f1s1; k.f1s2 = f1s2; k.f2s1 = f2s1; k.f2s2 = f2s2;
    k.prevF1G = f1G; k.prevF2G = f2G;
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
