/*
 * OrgTimbre.cpp — 8-piece Acoustic / Modal Percussion Kit (ORG) for preenfm3-Evo.
 *
 * Designed for immediate musical playability and tight groove:
 *   - 0..3: Struck Membrane, Woodblock, Tabla/Conga, Tuned Log-Drum/Marimba (damped modal partials + pitch sweep)
 *   - 4:    Bongo strike (Rate<32) or rhythmic Guiro scrape (Rate>=32)
 *   - 5:    Tight groove Shaker / Cabasa / Rainstick (24-grain polyphonic micro-ping pool)
 *   - 6..7: Struck/Shaken Tambourine & Agogo/Crystal/Sleigh Bells + Global 12 dB Resonant SVF
 */
#include "OrgTimbre.h"
#include "Common.h"
#include "DrumBusDrive.h"
#include <math.h>
#include <string.h>

static constexpr float kSr         = 47916.0f;
static constexpr float kSynthSr    = 23958.0f;
static constexpr float kInvSynthSr = 1.0f / kSynthSr;
static constexpr int   kBlockSize  = 32;
static constexpr int   kHalfBlock  = 16;
static constexpr float kBlockRate  = kSr / (float) kBlockSize;
static constexpr int   kMaxOrgKits = 2;
static constexpr float kMaxModeHz  = 8950.0f; // Strict <9 kHz anti-aliasing clamp at kSynthSr = 23958 Hz
static constexpr int   kNumModes   = 4;       // Up to 4 parallel TPT SVF modal resonators

extern float sinTable[]; // 2048-entry sine LUT in DTCMRAM

static inline float fastSin01(float p) {
    return sinTable[((int)(p * 2048.0f)) & 0x7FF];
}

// Division-free tan(x) polynomial for 0 < x < 1.18 rad (<3% error @ 8.95 kHz, <0.5% below 6.5 kHz)
static inline float fastTan(float x) {
    float x2 = x * x;
    return x * (1.0f + x2 * (0.3333333f + x2 * (0.1333333f + x2 * (0.0539683f + x2 * 0.0218695f))));
}

static const char* const kVoiceNames[ORG_NUM_VOICES] = {
    "Kick", "Wood", "Tabla", "LogDr", "Bongo", "Shakr", "Tamb", "Bells"
};

static const char* const kPresetNames[ORG_NUM_PRESETS] = {
    "Acoust", "Afro", "Marimb", "Xmas"
};

static const uint8_t kDefaultVoiceNotes[ORG_NUM_VOICES] = {
    36, 38, 37, 43, 48, 42, 46, 51
};

static const uint8_t kVoiceFamily[ORG_NUM_VOICES] = {
    ORG_FAM_MEMBRANE, ORG_FAM_MEMBRANE, ORG_FAM_MEMBRANE, ORG_FAM_MEMBRANE,
    ORG_FAM_HYBRID,   ORG_FAM_SHAKER,   ORG_FAM_CYMBAL,   ORG_FAM_CYMBAL
};

struct OrgModeTemplate {
    float freqHz[kNumModes];
    float baseQ[kNumModes];
    float gain[kNumModes];
    float bodyHz;
    float bodyQ;
};

static const OrgModeTemplate kModeTemplates[ORG_NUM_VOICES] = {
    // 0: Kick / Surdo / Cajon Bass (warm fundamental 62 Hz + woody overtones)
    { { 62.0f, 128.0f, 245.0f, 0.0f }, { 3.0f, 3.8f, 4.5f, 0.0f }, { 1.00f, 0.45f, 0.22f, 0.0f }, 52.0f, 3.5f },
    // 1: Wood / Clave / Rim Slap (crisp hollow woodblock + snap)
    { { 680.0f, 1380.0f, 2450.0f, 0.0f }, { 6.0f, 12.0f, 11.0f, 0.0f }, { 0.90f, 1.00f, 0.55f, 0.0f }, 220.0f, 2.5f },
    // 2: Tabla / Conga / Hand Drum (singing harmonic membrane 195 / 310 / 485 Hz)
    { { 195.0f, 310.0f, 485.0f, 0.0f }, { 5.0f, 6.0f, 7.0f, 0.0f }, { 1.00f, 0.65f, 0.40f, 0.0f }, 120.0f, 2.8f },
    // 3: LogDr / Marimba / Kalimba (tuned musical bar 146.8 Hz D3 + 2x / 3.98x overtones)
    { { 146.83f, 293.66f, 584.4f, 0.0f }, { 6.0f, 8.0f, 9.0f, 0.0f }, { 1.00f, 0.50f, 0.28f, 0.0f }, 110.0f, 2.5f },
    // 4: Bongo / Guiro (bongo 310/490/980, or gourd scrape modes up to 2500 Hz)
    { { 310.0f, 490.0f, 980.0f, 2500.0f }, { 4.5f, 5.5f, 6.5f, 10.0f }, { 1.00f, 0.70f, 0.45f, 0.85f }, 190.0f, 2.5f },
    // 5: Shakr / Maraca & Cabasa (3200 / 6200 / 1450 Hz)
    { { 3200.0f, 6200.0f, 1450.0f, 0.0f }, { 7.5f, 10.5f, 4.0f, 0.0f }, { 1.00f, 0.75f, 0.30f, 0.0f }, 420.0f, 2.2f },
    // 6: Tamb / Pandeiro (4-mode brass jingle cluster, strictly <= 8950 Hz at 24 kHz)
    { { 2600.0f, 4800.0f, 6900.0f, 8650.0f }, { 5.0f, 24.0f, 32.0f, 22.0f }, { 0.45f, 0.90f, 1.00f, 0.80f }, 140.0f, 2.2f },
    // 7: Bells / Sleigh Bells (steel sleigh bells, strictly <= 8950 Hz at 24 kHz)
    { { 4100.0f, 5950.0f, 7450.0f, 8850.0f }, { 30.0f, 38.0f, 42.0f, 32.0f }, { 0.70f, 1.00f, 0.95f, 0.80f }, 1200.0f, 4.5f }
};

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

// plaits/dsp/noise/dust.h: randomly clocked, amplitude-normalized impulses (division-free!)
static inline float plaitsDust(uint32_t &s, float frequency) {
    if (nextRand01(s) < frequency) {
        return nextRand01(s);
    }
    return 0.0f;
}

static inline float msToDecayMul(float ms, float rateHz) {
    if (ms < 0.8f) ms = 0.8f;
    return fastExp2(-9.965784f / (ms * (rateHz * 0.001f)));
}

struct OrgVoiceState {
    uint8_t active;
    uint8_t family;
    uint8_t pendingTrig; // One-shot mallet impulse trigger for Plaits ModalVoice exciter
    uint8_t pad;

    float gestureEnv;
    float gestureDecay;
    float impulseEnv;
    float impulseDecay;
    float phase;          // Guiro tooth phase / Membrane pitch-sweep env
    float sylPhase;       // Wrist bounce phase (Cymbal) / smooth shaker env
    float gestureProg;
    float velocity;
    float curPanOffset;
    float clickSign;
    float sylEnv;
    float hitPitchMul;    // Per-hit human pitch micro-variation

    // Modal oscillator phases (for clean struck partials on Membrane/Wood/Bar!)
    float modePh[kNumModes];
    float modeEnv[kNumModes];
    float modeDec[kNumModes];

    // Plaits ResonatorSvf integrator states (s1, s2) for up to 4 modes + body + excitation_filter_
    float ic1[kNumModes];
    float ic2[kNumModes];
    float bodyIc1;
    float bodyIc2;
    float excIc1;
    float excIc2;
    float toneLp;
    float prevNoise;
    float hitFcMul; // Per-impact resonator pitch multiplier (stable under ResonatorSvf!)
};

// plaits/dsp/physical_modelling/resonator.h: ResonatorSvf coefficients
struct SvfCoeffs {
    float g, rPlusG, h;
};

struct OrgVoiceBlockPlan {
    SvfCoeffs modeSvf[kNumModes];
    SvfCoeffs bodySvf;
    SvfCoeffs excSvf;
    float gain[kNumModes];
    float modeInc[kNumModes];
    float bodyGain;
    float excAmp;
    float directNoiseMix;
    float rateInc;
    float sylInc;
    float human;
    float curve;
    float toneTilt;
    float toneLpC;
    float panL, panR;
    float width;
    float shakeProb;
    float sndDecay;
    float sndGain;
    float clickMix;
    float bounceAmt;
    float pitchBendRatio;
    uint8_t isScrapeMode;
    uint8_t numActiveModes;
};

struct OrgKitSlot {
    int8_t   ownerTimbre;
    uint32_t rng;

    float    lfoPhase;
    float    lfoVal;

    float    rawModWheel, rawPitchBend, rawCcRate, rawCcHuman, rawCcTune, rawCcDamp;
    float    smModWheel,  smPitchBend,  smCcRate,  smCcHuman,  smCcTune,  smCcDamp;

    float    svfIc1L, svfIc2L, svfIc1R, svfIc2R;
    DrumBusDriveState busDrive;
    float    prevOutL;
    float    prevOutR;

    OrgVoiceState voices[ORG_NUM_VOICES];
};

struct OrgBlockPlan {
    uint8_t activeMask;
    uint8_t activeCount;
    uint8_t fltMode; // 0=off, 1=LP, 2=HP
    float   svfA1, svfA2, svfA3, svfK;
    float   driveGain;
    float   driveMix;
    float   masterGain;
    OrgVoiceBlockPlan vp[ORG_NUM_VOICES];
};

static OrgKitSlot orgPool[kMaxOrgKits]             __attribute__((section(".ram_d2b_cached")));
static OrgParams  orgParams[NUMBER_OF_TIMBRES]     __attribute__((section(".ram_d2")));
static int8_t     orgSlotForTimbre[NUMBER_OF_TIMBRES];
static bool       orgInitialized = false;

static void fillFactoryPreset(OrgParams &p, uint8_t presetId) {
    memset(&p, 0, sizeof(OrgParams));
    if (presetId >= ORG_NUM_PRESETS) presetId = 0;
    p.presetId = presetId;

    auto setV = [&](int idx, uint8_t tune, uint8_t rate, uint8_t human, uint8_t len,
                    uint8_t curve, uint8_t syl, uint8_t damp, uint8_t spread,
                    uint8_t body, uint8_t tone, uint8_t pan, uint8_t lvl) {
        OrgVoiceParams &v = p.voice[idx];
        v.tune = tune; v.rate = rate; v.human = human; v.length = len;
        v.curve = curve; v.sylRate = syl; v.damp = damp; v.spread = spread;
        v.body = body; v.tone = tone; v.pan = pan; v.level = lvl;
    };

    switch (presetId) {
    case 0: // "Acoust" — Tight playable acoustic percussion kit (Plaits-tuned strike positions & mallet hardness)
        setV(ORG_VOICE_KICK,  58, 76, 10, 56, 96, 26, 54, 22, 94, 34, 64, 124);
        setV(ORG_VOICE_WOOD,  64, 62, 22, 34, 72, 96, 56, 86, 22, 92, 62, 118);
        setV(ORG_VOICE_TABLA, 64, 66, 18, 48, 92, 58, 78, 78, 44, 76, 74, 116);
        setV(ORG_VOICE_LOGDR, 64, 18, 12, 66, 68, 22, 96, 28, 24, 52, 48, 114);
        setV(ORG_VOICE_BONGO, 64, 24, 18, 36, 84, 88, 62, 94, 20, 86, 82, 112);
        setV(ORG_VOICE_SHAKR, 64, 82, 52, 34, 42, 48, 38, 72, 22, 94, 52, 106);
        setV(ORG_VOICE_TAMB,  64, 48, 40, 44, 48, 56, 94, 92, 30,104, 78, 110);
        setV(ORG_VOICE_BELLS, 54, 14, 16, 68, 64, 68,108, 84,  0,100, 56, 108);
        p.drive = 18; p.width = 52; p.swarm = 16;
        p.lfoRate = 22; p.lfoDepth = 0; p.lfoDest = ORG_LFO_CUTOFF;
        p.slew = 32; p.kitLevel = 114; p.cutoff = 64; p.reso = 20;
        break;

    case 1: // "Afro" — Deep Surdo, Rim-Shot Clave, Conga, Guiro, Shaker & Pandeiro
        setV(ORG_VOICE_KICK,  52, 72, 14, 72, 96, 16, 68, 14,112, 22, 64, 124);
        setV(ORG_VOICE_WOOD,  74, 22, 14, 20, 74,118, 66,104, 14,108, 52, 114);
        setV(ORG_VOICE_TABLA, 56, 76, 22, 56,102, 48, 84, 82, 52, 68, 76, 118);
        setV(ORG_VOICE_LOGDR, 58, 22, 14, 70, 70, 20, 98, 26, 28, 42, 44, 114);
        setV(ORG_VOICE_BONGO, 62, 58, 28, 60, 82, 74, 68,108, 12, 90, 84, 112);
        setV(ORG_VOICE_SHAKR, 60, 90, 62, 42, 46, 64, 46, 84, 28, 96, 48, 108);
        setV(ORG_VOICE_TAMB,  60, 60, 46, 50, 50, 68, 92, 90,104, 88, 64, 116);
        setV(ORG_VOICE_BELLS, 48, 12, 14, 72, 64, 82,114, 98,  0,100, 54, 110);
        p.drive = 26; p.width = 60; p.swarm = 24;
        p.lfoRate = 26; p.lfoDepth = 0; p.lfoDest = ORG_LFO_DAMP;
        p.slew = 36; p.kitLevel = 114; p.cutoff = 62; p.reso = 24;
        break;

    case 2: // "Marimb" — Soft Felt Mallet Bars, Singing Kalimba & Silky Dust Rainstick
        setV(ORG_VOICE_KICK,  54, 44, 10, 68, 84, 12, 82, 12, 92, 22, 64, 122);
        setV(ORG_VOICE_WOOD,  60, 16, 12, 38, 68, 28, 92, 24, 12, 46, 56, 112);
        setV(ORG_VOICE_TABLA, 68, 32, 16, 62, 74, 22, 96, 30, 26, 50, 72, 114);
        setV(ORG_VOICE_LOGDR, 64, 12,  8, 98, 64, 14,120, 18, 18, 48, 46, 122);
        setV(ORG_VOICE_BONGO, 72, 16, 12, 56, 68, 26,104, 34, 10, 56, 82, 114);
        setV(ORG_VOICE_SHAKR, 58, 30, 88,108, 48, 28, 86, 64, 14, 78, 50, 106);
        setV(ORG_VOICE_TAMB,  66, 14, 16, 82, 64, 20,120, 94,  0,106, 76, 110);
        setV(ORG_VOICE_BELLS, 60, 10, 12,102, 64, 32,126, 82,  0,112, 56, 114);
        p.drive = 10; p.width = 68; p.swarm = 16;
        p.lfoRate = 18; p.lfoDepth = 0; p.lfoDest = ORG_LFO_TUNE;
        p.slew = 44; p.kitLevel = 114; p.cutoff = 64; p.reso = 18;
        break;

    case 3: // "Xmas" — Sparkling Brass Tambourines & Bright Steel Sleigh Bells
        setV(ORG_VOICE_KICK,  62, 72, 12, 52, 92, 30, 52, 24, 92, 40, 64, 122);
        setV(ORG_VOICE_WOOD,  68, 26, 16, 22, 76,104, 60, 98, 22,102, 56, 112);
        setV(ORG_VOICE_TABLA, 66, 56, 18, 48, 84, 52, 78, 76, 38, 84, 74, 114);
        setV(ORG_VOICE_LOGDR, 70, 14, 12, 72, 64, 42,108, 86, 14, 98, 48, 112);
        setV(ORG_VOICE_BONGO, 74, 20, 16, 36, 74, 86, 74,104, 14,102, 82, 112);
        setV(ORG_VOICE_SHAKR, 68, 92, 58, 40, 44, 68, 52, 96, 26,114, 50, 108);
        setV(ORG_VOICE_TAMB,  66, 82, 46, 54, 36, 84,114,112, 32,118, 78, 120);
        setV(ORG_VOICE_BELLS, 64, 94, 56, 72, 48, 98,122,108, 14,120, 52, 120);
        p.drive = 14; p.width = 76; p.swarm = 28;
        p.lfoRate = 30; p.lfoDepth = 0; p.lfoDest = ORG_LFO_TUNE;
        p.slew = 36; p.kitLevel = 112; p.cutoff = 64; p.reso = 20;
        break;
    }
}

static void clearKitSlot(OrgKitSlot &k, int8_t owner) {
    memset(&k, 0, sizeof(OrgKitSlot));
    k.ownerTimbre = owner;
    k.rng = 0x7B4D219Fu ^ ((uint32_t)(owner + 1) * 0x9E3779B9u);
}

__attribute__((noinline))
void orgInit() {
    orgInitialized = true;
    for (int i = 0; i < kMaxOrgKits; ++i) {
        clearKitSlot(orgPool[i], -1);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        orgSlotForTimbre[t] = -1;
        fillFactoryPreset(orgParams[t], 0);
    }
}

static int acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return -1;
    if (!orgInitialized) orgInit();
    int s = orgSlotForTimbre[timbre];
    if (s >= 0 && s < kMaxOrgKits && orgPool[s].ownerTimbre == timbre) {
        return s;
    }
    int pick = -1;
    for (int i = 0; i < kMaxOrgKits; ++i) {
        if (orgPool[i].ownerTimbre < 0) {
            pick = i;
            break;
        }
    }
    if (pick < 0) {
        pick = timbre % kMaxOrgKits;
        int8_t prev = orgPool[pick].ownerTimbre;
        if (prev >= 0 && prev < NUMBER_OF_TIMBRES) {
            orgSlotForTimbre[prev] = -1;
        }
    }
    clearKitSlot(orgPool[pick], (int8_t)timbre);
    orgSlotForTimbre[timbre] = (int8_t)pick;
    return pick;
}

void orgReset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!orgInitialized) orgInit();
    int s = orgSlotForTimbre[timbre];
    if (s >= 0 && s < kMaxOrgKits && orgPool[s].ownerTimbre == timbre) {
        clearKitSlot(orgPool[s], (int8_t)timbre);
    }
}

void orgLoadPreset(int timbre, uint8_t presetId) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!orgInitialized) orgInit();
    fillFactoryPreset(orgParams[timbre], presetId);
}

static int mapNoteToVoice(uint8_t note) {
    switch (note) {
    // Standard GM Drumkit + Latin Percussion mapping
    case 35: case 36: case 73: return ORG_VOICE_KICK;
    case 38: case 39: case 40: case 69: return ORG_VOICE_WOOD;
    case 37: case 70: return ORG_VOICE_TABLA;
    case 41: case 43: case 45: case 75: return ORG_VOICE_LOGDR;
    case 47: case 48: case 50: case 76: case 77: return ORG_VOICE_BONGO;
    case 42: case 44: case 54: return ORG_VOICE_SHAKR;
    case 46: case 56: case 58: return ORG_VOICE_TAMB;
    case 49: case 51: case 52: case 53: case 55: case 57: case 59: case 81: case 82:
        return ORG_VOICE_BELLS;
    default:
        return (int)(note % ORG_NUM_VOICES);
    }
}

void orgNoteOn(int timbre, uint8_t note, uint8_t velocity) {
    orgNoteOnFreq(timbre, note, velocity, 0.0f);
}

void orgNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz) {
    if (velocity == 0) return;
    int s = acquireSlot(timbre);
    if (s < 0) return;

    OrgKitSlot &k = orgPool[s];
    const OrgParams &p = orgParams[timbre];
    const uint8_t n7 = note & 0x7Fu;
    int vIdx = mapNoteToVoice(n7);
    const OrgVoiceParams &vp = p.voice[vIdx];
    OrgVoiceState &vs = k.voices[vIdx];

    float velNorm = (float)velocity * (1.0f / 127.0f);
    vs.active   = 1;
    vs.family   = kVoiceFamily[vIdx];
    vs.velocity = 0.25f + 0.75f * velNorm * velNorm;

    // Musical per-voice length scaling
    float lenNorm = (float)vp.length * (1.0f / 127.0f);
    float lenMs = (vs.family == ORG_FAM_SHAKER)
                  ? (18.0f * fastExp2(lenNorm * 6.45f))
                  : (28.0f * fastExp2(lenNorm * 5.80f)); // 28 ms .. 1550 ms
    vs.gestureEnv   = 1.0f;
    vs.gestureDecay = msToDecayMul(lenMs, kSynthSr);

    float humanNorm = clampf(((float)vp.human + (float)p.swarm * 0.35f) * (1.0f / 127.0f), 0.0f, 1.0f);
    vs.hitPitchMul  = fastExp2(nextRandBipolar(k.rng) * humanNorm * 0.045f); // +-0.5 semitone subtle organic drift
    if (scalaFreqHz > 0.0f) {
        float equalHz = 440.0f * fastExp2(((float)n7 - 69.0f) * (1.0f / 12.0f));
        vs.hitPitchMul *= clampf(scalaFreqHz / equalHz, 0.25f, 4.0f);
    }

    // Initialize clean modal partials for struck drums / wood / bars
    float dampNorm = (float)vp.damp * (1.0f / 127.0f);
    float ringBaseMs = (vIdx == ORG_VOICE_KICK)
                       ? (45.0f * fastExp2(lenNorm * 4.2f))
                       : (24.0f * fastExp2(dampNorm * 5.2f) * (0.55f + 0.65f * lenNorm));
    float hardNorm = (float)vp.sylRate * (1.0f / 127.0f);
    for (int m = 0; m < kNumModes; ++m) {
        if ((vs.family == ORG_FAM_MEMBRANE && !(vIdx == ORG_VOICE_WOOD && vp.rate >= 48))
            || (vs.family == ORG_FAM_HYBRID && vp.rate < 32)) {
            vs.modePh[m]  = 0.0f;
            vs.modeEnv[m] = (m == 0) ? 1.0f : ((m == 1) ? (0.35f + 0.45f * hardNorm) : (0.18f + 0.48f * hardNorm));
            float mMs = ringBaseMs * (m == 0 ? 1.0f : (m == 1 ? 0.58f : 0.32f));
            vs.modeDec[m] = msToDecayMul(mMs, kSynthSr);
        } else {
            vs.modeEnv[m] = 0.0f;
            vs.modeDec[m] = 0.9f;
        }
    }

    vs.phase       = (vs.family == ORG_FAM_MEMBRANE || vs.family == ORG_FAM_HYBRID) ? 1.0f : 0.99f;
    vs.sylPhase    = 0.99f;
    vs.gestureProg = 0.0f;
    vs.impulseEnv  = 1.0f;
    float impMs = (vs.family == ORG_FAM_CYMBAL) ? 1.5f
                : ((vs.family == ORG_FAM_SHAKER) ? 1.2f : 1.4f);
    vs.impulseDecay = msToDecayMul(impMs, kSynthSr);
    vs.curPanOffset = 0.0f;
    vs.clickSign    = 1.0f;
    vs.hitFcMul     = 1.0f;
    vs.pendingTrig  = 1;
    if (vs.family == ORG_FAM_SHAKER) {
        // Keep current envelopes if already ringing to avoid retrigger step clicks
        if (vs.gestureEnv < 0.02f) {
            vs.sylEnv     = 0.0f;
            vs.impulseEnv = 0.0f;
            vs.sylPhase   = 0.0f;
        }
    } else {
        vs.sylEnv = (vIdx == ORG_VOICE_WOOD && vp.rate >= 88) ? 0.0f : 1.0f;
        if (vs.family == ORG_FAM_CYMBAL) {
            vs.impulseEnv = 1.0f;
        } else if (vIdx == ORG_VOICE_WOOD && vp.rate >= 48) {
            vs.phase = 0.99f;
            vs.impulseEnv = (vp.rate >= 88) ? 0.0f : 1.6f;
        }
    }
}

void orgSetModSource(int timbre, int source, float value) {
    int s = acquireSlot(timbre);
    if (s < 0) return;
    OrgKitSlot &k = orgPool[s];

    switch (source) {
    case MATRIX_SOURCE_MODWHEEL:  k.rawModWheel  = clampf(value, 0.0f, 1.0f);  break;
    case MATRIX_SOURCE_PITCHBEND: k.rawPitchBend = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC1:
    case MATRIX_SOURCE_USER_CC1:  k.rawCcRate    = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC2:
    case MATRIX_SOURCE_USER_CC2:  k.rawCcHuman   = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC3:
    case MATRIX_SOURCE_USER_CC3:  k.rawCcTune    = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_CC4:
    case MATRIX_SOURCE_USER_CC4:  k.rawCcDamp    = clampf(value, -1.0f, 1.0f); break;
    default: break;
    }
}

// plaits/dsp/physical_modelling/resonator.h: ResonatorSvf coefficient setup.
// Strictly clamped <= kMaxModeHz (8950 Hz @ kSynthSr = 23958 Hz).
static inline void computeSvfCoeffs(float fc, float q, SvfCoeffs &c, float &outGain) {
    fc = clampf(fc, 28.0f, kMaxModeHz);
    q  = clampf(q, 0.70f, 160.0f);
    float g = fastTan(3.14159265f * fc * kInvSynthSr);
    float r = 1.0f / q;
    c.g      = g;
    c.rPlusG = r + g;
    c.h      = 1.0f / (1.0f + r * g + g * g);
    // Smooth Nyquist rolloff (1 - 2 * f) from resonator.cc + balanced level across Q/fc
    float nyqAtten = clampf(1.0f - (fc * kInvSynthSr) * 2.0f, 0.12f, 1.0f);
    outGain = r * nyqAtten * (0.72f + 0.32f * sqrtf(1.0f / (g + 0.08f)));
}

static inline float svfProcessBp(float x, const SvfCoeffs &c, float &s1, float &s2) {
    float hp = (x - c.rPlusG * s1 - s2) * c.h;
    float bp = c.g * hp + s1;
    s1 = c.g * hp + bp;
    float lp = c.g * bp + s2;
    s2 = c.g * bp + lp;
    return bp;
}

static inline float svfProcessLp(float x, const SvfCoeffs &c, float &s1, float &s2) {
    float hp = (x - c.rPlusG * s1 - s2) * c.h;
    float bp = c.g * hp + s1;
    s1 = c.g * hp + bp;
    float lp = c.g * bp + s2;
    s2 = c.g * bp + lp;
    return lp;
}

__attribute__((noinline))
static void orgPrepareBlock(OrgKitSlot &k, const OrgParams &p, float volumeGain, OrgBlockPlan &plan) {
    float slewMs = 2.0f + ((float)p.slew * (1.0f / 127.0f)) * 160.0f;
    float smC = 2.5f / (2.5f + slewMs * (kBlockRate * 0.001f));
    k.smModWheel  += (k.rawModWheel  - k.smModWheel)  * smC;
    k.smPitchBend += (k.rawPitchBend - k.smPitchBend) * smC;
    k.smCcRate    += (k.rawCcRate    - k.smCcRate)    * smC;
    k.smCcHuman   += (k.rawCcHuman   - k.smCcHuman)   * smC;
    k.smCcTune    += (k.rawCcTune    - k.smCcTune)    * smC;
    k.smCcDamp    += (k.rawCcDamp    - k.smCcDamp)    * smC;

    float lfoHz = 0.15f * fastExp2((float)p.lfoRate * (7.54f / 127.0f));
    k.lfoPhase += lfoHz * (1.0f / kBlockRate);
    if (k.lfoPhase >= 1.0f) k.lfoPhase -= 1.0f;
    k.lfoVal = fastSin01(k.lfoPhase);

    uint8_t activeMask = 0;
    uint8_t activeCount = 0;
    for (int i = 0; i < ORG_NUM_VOICES; ++i) {
        if (k.voices[i].active) {
            activeMask |= (uint8_t)(1u << i);
            ++activeCount;
        }
    }
    plan.activeMask  = activeMask;
    plan.activeCount = activeCount;
    if (activeMask == 0) return;

    float lfoSig = k.lfoVal * ((float)p.lfoDepth * (1.0f / 127.0f));
    float globTuneSemis = k.smPitchBend * 12.0f + k.smCcTune * 12.0f;
    float globRateOcts  = k.smCcRate * 1.2f + k.smModWheel * 0.65f;
    float globDampAdd   = k.smCcDamp * 0.45f;
    float globCutOffset = k.smCcDamp * 32.0f;

    if (p.lfoDest == ORG_LFO_TUNE   || p.lfoDest == ORG_LFO_ALL) globTuneSemis += lfoSig * 6.0f;
    if (p.lfoDest == ORG_LFO_RATE   || p.lfoDest == ORG_LFO_ALL) globRateOcts  += lfoSig * 0.9f;
    if (p.lfoDest == ORG_LFO_DAMP   || p.lfoDest == ORG_LFO_ALL) globDampAdd   += lfoSig * 0.35f;
    if (p.lfoDest == ORG_LFO_CUTOFF || p.lfoDest == ORG_LFO_ALL) globCutOffset += lfoSig * 32.0f;

    const float widthNorm = (float)p.width * (1.0f / 127.0f);

    for (int i = 0; i < ORG_NUM_VOICES; ++i) {
        if ((activeMask & (1u << i)) == 0) continue;
        const OrgVoiceParams &v = p.voice[i];
        const OrgModeTemplate &tmpl = kModeTemplates[i];
        OrgVoiceBlockPlan &vp = plan.vp[i];

        float tuneSemis = ((float)v.tune - 64.0f) * (36.0f / 63.0f) + globTuneSemis;
        float tuneMul   = fastExp2(tuneSemis * (1.0f / 12.0f)) * k.voices[i].hitPitchMul;
        float spread    = ((float)v.spread - 64.0f) * (0.68f / 63.0f);
        float dampNorm  = clampf((float)v.damp * (1.0f / 127.0f) + globDampAdd, 0.0f, 1.0f);
        float tone      = clampf(((float)v.tone - 64.0f) * (1.0f / 63.0f) + k.smCcTune * 0.35f, -1.0f, 1.0f);

        uint8_t nModes = 0;
        const float brightness = clampf((float)v.tone * (1.0f / 127.0f), 0.05f, 0.98f);
        const float sylNorm = (float)v.sylRate * (1.0f / 127.0f);
        const float bodyNorm = (float)v.body * (1.0f / 127.0f);
        const bool isBells = (i == ORG_VOICE_BELLS);

        if (!isBells) {
            // plaits/dsp/physical_modelling/resonator.cc:
            // frequency-proportional Q (1 + f_norm * qBase) + per-mode q_loss from brightness
            const float dampScale = fastExp2((dampNorm - 0.5f) * 3.0f);
            const float qLoss = brightness * (2.0f - brightness) * 0.85f + 0.15f;
            const float hitMul = clampf(k.voices[i].hitFcMul, 0.90f, 1.12f);
            float qLossMul = 1.0f;
            for (int m = 0; m < kNumModes; ++m) {
                if (tmpl.freqHz[m] <= 0.0f) {
                    vp.modeSvf[m].g = vp.modeSvf[m].rPlusG = vp.modeSvf[m].h = 0.0f;
                    vp.gain[m] = vp.modeInc[m] = 0.0f;
                    continue;
                }
                ++nModes;
                float mSpread = clampf(1.0f + spread * (float)(m - 1), 0.25f, 2.3f);
                float fc = clampf(tmpl.freqHz[m] * tuneMul * mSpread * hitMul, 28.0f, kMaxModeHz);
                float modeF = fc * kInvSynthSr;
                float qBase = tmpl.baseQ[m] * dampScale * qLossMul;
                float q = clampf(1.0f + modeF * (qBase * 8.0f), 0.85f, 140.0f);
                float rGain;
                computeSvfCoeffs(fc, q, vp.modeSvf[m], rGain);
                float pos = clampf((float)v.spread * (1.0f / 127.0f), 0.05f, 0.95f);
                float posW = 0.55f + 0.45f * fabsf(fastSin01(pos * (float)(m + 1) * 0.5f));
                float tilt = 1.0f + tone * 0.45f * (float)(m - 1);
                vp.gain[m]    = tmpl.gain[m] * rGain * posW * clampf(tilt, 0.18f, 2.0f);
                vp.modeInc[m] = modeF;
                qLossMul *= qLoss;
            }
            vp.numActiveModes = nModes;

            if (kVoiceFamily[i] == ORG_FAM_CYMBAL || kVoiceFamily[i] == ORG_FAM_MEMBRANE) {
                float bGain;
                computeSvfCoeffs(tmpl.bodyHz * tuneMul, tmpl.bodyQ, vp.bodySvf, bGain);
                vp.bodyGain = bodyNorm * bGain * 1.25f;
                vp.directNoiseMix = (i == ORG_VOICE_WOOD) ? (bodyNorm * 0.22f) : ((i == ORG_VOICE_TAMB) ? 0.14f : 0.02f);
            } else {
                vp.bodySvf.g = vp.bodySvf.rPlusG = vp.bodySvf.h = 0.0f;
                vp.bodyGain = 0.0f;
                vp.directNoiseMix = bodyNorm * 0.45f;
            }

            // Per-voice Plaits excitation_filter_ LPF (modal_voice.cc)
            const bool isStruckV = (kVoiceFamily[i] == ORG_FAM_MEMBRANE && !(i == ORG_VOICE_WOOD && v.rate >= 48))
                                || (kVoiceFamily[i] == ORG_FAM_HYBRID && v.rate < 32);
            float excCut = isStruckV
                           ? (180.0f * fastExp2(sylNorm * 5.2f))
                           : (900.0f * fastExp2(brightness * 3.15f));
            float excQ = isStruckV ? 1.5f : ((kVoiceFamily[i] == ORG_FAM_SHAKER) ? 0.70f : 1.05f);
            float excDummy;
            computeSvfCoeffs(excCut, excQ, vp.excSvf, excDummy);
            vp.excAmp = isStruckV
                        ? ((1.4f + 1.2f * sylNorm) * (1.0f - dampNorm * 0.30f))
                        : (0.85f + 0.65f * sylNorm);
        } else {
            // ORG_VOICE_BELLS uses 2-op metallic FM — skip unused 4-mode SVF & excSvf setup
            vp.numActiveModes = 0;
            vp.bodyGain = 0.0f;
            vp.directNoiseMix = 0.0f;
            vp.excAmp = 1.0f;
        }

        float rateNorm = (float)v.rate * (1.0f / 127.0f);
        float rateMul  = fastExp2(globRateOcts);
        float curveVal = ((float)v.curve - 64.0f) * (1.0f / 63.0f);

        vp.isScrapeMode = 0;
        vp.shakeProb    = 0.0f;
        vp.bounceAmt    = 0.0f;
        vp.pitchBendRatio = 0.0f;
        vp.sndDecay     = 0.94f;
        vp.sndGain      = 0.35f;

        if (i == ORG_VOICE_WOOD && v.rate >= 48) {
            // Hand Clap / Palmas (48..87) or Crowd Applause (88..127)
            // Cupped-palm modal formant bank (860 / 1820 / 3400 Hz) using TPT SVF
            static const float kClapHz[3] = { 860.0f, 1820.0f, 3400.0f };
            static const float kClapQ[3]  = { 2.4f, 3.8f, 4.2f };
            static const float kClapG[3]  = { 0.95f, 1.00f, 0.78f };
            for (int m = 0; m < 3; ++m) {
                float fc = clampf(kClapHz[m] * tuneMul * clampf(1.0f + spread * (float)(m - 1), 0.4f, 1.9f), 28.0f, kMaxModeHz);
                float q  = clampf(kClapQ[m] * fastExp2((dampNorm - 0.5f) * 1.8f), 0.8f, 28.0f);
                float rGain;
                computeSvfCoeffs(fc, q, vp.modeSvf[m], rGain);
                vp.gain[m]   = kClapG[m] * rGain * clampf(1.0f + tone * 0.45f * (float)(m - 1), 0.2f, 2.0f);
            }
            vp.numActiveModes = 3;
            vp.isScrapeMode = 2; // Flag for Clap / Applause mode
            if (v.rate < 88) {
                // Solo / Palmas: 3-4 rapid finger/palm micro-slaps (60 .. 135 Hz burst rate)
                float slapHz = 65.0f + ((float)(v.rate - 48) * (75.0f / 40.0f));
                vp.rateInc   = slapHz * kInvSynthSr;
                vp.shakeProb = 0.0f;
                vp.sndDecay  = 0.88f + sylNorm * 0.05f;
                vp.sndGain   = 1.55f;
            } else {
                // Crowd Applause: PhISEM stochastic claps across stereo field
                float cNorm = (float)(v.rate - 88) * (1.0f / 39.0f);
                vp.shakeProb = 0.008f + cNorm * 0.055f;
                vp.sndDecay  = 0.91f + sylNorm * 0.04f;
                vp.sndGain   = 1.45f;
            }
            vp.directNoiseMix = 0.16f + sylNorm * 0.20f;
        } else if (kVoiceFamily[i] == ORG_FAM_MEMBRANE || (kVoiceFamily[i] == ORG_FAM_HYBRID && v.rate < 32)) {
            float sweepAmt = rateNorm * 1.45f;
            if (curveVal < 0.0f) sweepAmt *= (1.0f + curveVal * 0.65f);
            else sweepAmt *= (1.0f + curveVal * 0.45f);
            vp.pitchBendRatio = sweepAmt;
            vp.rateInc = 1.0f / (clampf(8.0f + (1.0f - sylNorm) * 28.0f, 6.0f, 45.0f) * 0.001f * kSynthSr);
            vp.clickMix = 0.35f + sylNorm * 0.65f;
        } else if (kVoiceFamily[i] == ORG_FAM_HYBRID) {
            vp.isScrapeMode = 1;
            float hz = 14.0f * fastExp2(rateNorm * 5.2f) * rateMul;
            vp.rateInc  = clampf(hz, 8.0f, 900.0f) * kInvSynthSr;
            vp.sndDecay = 0.92f + sylNorm * 0.045f;
            vp.sndGain  = 1.15f + sylNorm * 0.85f;
            vp.clickMix = 0.25f + sylNorm * 0.55f;
        } else if (kVoiceFamily[i] == ORG_FAM_SHAKER) {
            vp.shakeProb = clampf(0.005f * fastExp2(rateNorm * 6.5f), 0.004f, 0.35f);
            vp.sndDecay  = 0.92f + sylNorm * 0.045f;
            vp.sndGain   = 1.40f + sylNorm * 1.10f;
            vp.clickMix  = 0.25f + sylNorm * 0.65f;
        } else {
            float bounceHz = 3.5f + sylNorm * 18.5f;
            vp.sylInc  = bounceHz * kInvSynthSr;
            vp.rateInc = clampf(10.0f * fastExp2(rateNorm * 5.0f) * rateMul, 5.0f, 800.0f) * kInvSynthSr;
            if (v.rate < 32) {
                vp.shakeProb = 0.0f;
            } else {
                float rShake = (float)(v.rate - 32) * (1.0f / 95.0f);
                vp.shakeProb = clampf(0.004f + rShake * rShake * 0.032f, 0.003f, 0.045f);
            }
            if (i == ORG_VOICE_BELLS) {
                float bellMs = 25.0f * fastExp2(dampNorm * 3.15f);
                vp.sndDecay  = msToDecayMul(bellMs, kSynthSr);
                vp.sndGain   = 1.0f;
                vp.modeInc[0] = clampf(2900.0f * tuneMul, 350.0f, kMaxModeHz) * kInvSynthSr;
            } else {
                vp.sndDecay  = 0.92f;
                vp.sndGain   = 1.45f;
            }
            vp.clickMix  = 0.45f;
            vp.bounceAmt = sylNorm;
        }

        vp.human    = clampf((float)v.human * (1.0f / 127.0f) + k.smCcHuman * 0.5f, 0.0f, 1.0f);
        vp.curve    = curveVal;
        vp.width    = widthNorm * 0.45f;
        vp.toneTilt = tone;
        vp.toneLpC  = (tone < 0.0f) ? (0.45f + tone * 0.35f) : 0.45f;

        float panNorm = ((float)v.pan - 64.0f) * (1.0f / 63.0f);
        float lvlGain = ((float)v.level * (1.0f / 127.0f)) * k.voices[i].velocity * 1.45f;
        float pf = 0.5f + 0.42f * panNorm;
        vp.panR = pf * lvlGain;
        vp.panL = (1.0f - pf) * lvlGain;
    }

    // Global 12 dB Resonant SVF (Bipolar: <62 LP, 62..66 Bypass, >66 HP)
    float cutParam = clampf((float)p.cutoff + globCutOffset, 0.0f, 127.0f);
    uint8_t fltMode = 0;
    float fc = 4000.0f;
    if (cutParam < 62.0f) {
        fltMode = 1;
        fc = 95.0f * fastExp2((cutParam * (1.0f / 62.0f)) * 6.75f);
    } else if (cutParam > 66.0f) {
        fltMode = 2;
        fc = 70.0f * fastExp2(((cutParam - 66.0f) * (1.0f / 61.0f)) * 6.45f);
    } else if (p.reso > 26) {
        fltMode = 1;
        fc = 7500.0f;
    }
    plan.fltMode = fltMode;
    if (fltMode != 0) {
        if (fc > kMaxModeHz) fc = kMaxModeHz;
        float g = fastTan(3.14159265f * fc * kInvSynthSr);
        plan.svfK  = 1.65f - ((float)p.reso * (1.0f / 127.0f)) * 1.50f;
        plan.svfA1 = 1.0f / (1.0f + g * (g + plan.svfK));
        plan.svfA2 = g * plan.svfA1;
        plan.svfA3 = g * plan.svfA2;
    } else {
        plan.svfA1 = plan.svfA2 = plan.svfA3 = 0.0f;
        plan.svfK = 1.4f;
    }

    float drv = (float)p.drive * (1.0f / 127.0f);
    plan.driveMix   = drv;
    plan.driveGain  = 1.0f + drv * 2.2f;
    plan.masterGain = ((float)p.kitLevel * (1.0f / 127.0f)) * volumeGain * 1.35f;
}

uint8_t orgRenderBlock(int timbre, float *outStereo, float volumeGain) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || !orgInitialized) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }
    int s = orgSlotForTimbre[timbre];
    if (s < 0 || s >= kMaxOrgKits || orgPool[s].ownerTimbre != timbre) {
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }

    OrgKitSlot &k = orgPool[s];
    OrgBlockPlan plan;
    orgPrepareBlock(k, orgParams[timbre], volumeGain, plan);

    if (plan.activeMask == 0) {
        k.busDrive.reset();
        k.prevOutL = 0.0f;
        k.prevOutR = 0.0f;
        memset(outStereo, 0, sizeof(float) * kBlockSize * 2);
        return 0;
    }

    float accL[kHalfBlock];
    float accR[kHalfBlock];
    for (int n = 0; n < kHalfBlock; ++n) {
        accL[n] = 0.0f;
        accR[n] = 0.0f;
    }

    uint32_t rng = k.rng;

    for (int i = 0; i < ORG_NUM_VOICES; ++i) {
        if ((plan.activeMask & (1u << i)) == 0) continue;
        OrgVoiceState &vs = k.voices[i];
        const OrgVoiceBlockPlan &vp = plan.vp[i];

        float gEnv     = vs.gestureEnv;
        float iEnv     = vs.impulseEnv;
        float phase    = vs.phase;
        float sylPhase = vs.sylPhase;
        float gProg    = vs.gestureProg;
        float curPan   = vs.curPanOffset;
        float toneLp   = vs.toneLp;
        float clkSign  = vs.clickSign;
        float sylEnv   = vs.sylEnv;
        float prevWn   = vs.prevNoise;
        float hitFcMul = vs.hitFcMul;
        float excIc1   = vs.excIc1;
        float excIc2   = vs.excIc2;
        uint8_t pTrig  = vs.pendingTrig;
        vs.pendingTrig = 0;

        float ic1[kNumModes], ic2[kNumModes];
        float mPh[kNumModes], mEnv[kNumModes], mDec[kNumModes];
        for (int m = 0; m < kNumModes; ++m) {
            ic1[m] = vs.ic1[m];
            ic2[m] = vs.ic2[m];
            mPh[m] = vs.modePh[m];
            mEnv[m] = vs.modeEnv[m];
            mDec[m] = vs.modeDec[m];
        }
        float bIc1 = vs.bodyIc1, bIc2 = vs.bodyIc2;

        const float gDec       = vs.gestureDecay;
        const float iDec       = vs.impulseDecay;
        const float rateInc    = vp.rateInc;
        const float sylInc     = vp.sylInc;
        const float human      = vp.human;
        const float curve      = vp.curve;
        const float shakeProb  = vp.shakeProb;
        const bool  isScrape   = (vp.isScrapeMode == 1);
        const bool  isClap     = (vp.isScrapeMode == 2);
        const bool  hasBody    = (vp.bodyGain > 0.005f);
        const float bodyG      = vp.bodyGain;
        const float nzMix      = vp.directNoiseMix;
        const float toneTilt   = vp.toneTilt;
        const float toneLpC    = vp.toneLpC;
        const float width      = vp.width;
        const float sndDec     = vp.sndDecay;
        const float sndGain    = vp.sndGain;
        const float clickMix   = vp.clickMix;
        const float bounceAmt  = vp.bounceAmt;
        const float pitchBend  = vp.pitchBendRatio;
        const float panL       = vp.panL;
        const float panR       = vp.panR;
        const uint8_t fam      = vs.family;
        const uint8_t nModes   = vp.numActiveModes;
        const bool isStruck    = ((fam == ORG_FAM_MEMBRANE && !isClap) || (fam == ORG_FAM_HYBRID && !isScrape));

        const SvfCoeffs excC = vp.excSvf;
        const float eg = excC.g, erg = excC.rPlusG, eh = excC.h;
        const float mG0 = vp.modeSvf[0].g, mR0 = vp.modeSvf[0].rPlusG, mH0 = vp.modeSvf[0].h, mA0 = vp.gain[0];
        const float mG1 = vp.modeSvf[1].g, mR1 = vp.modeSvf[1].rPlusG, mH1 = vp.modeSvf[1].h, mA1 = vp.gain[1];
        const float mG2 = vp.modeSvf[2].g, mR2 = vp.modeSvf[2].rPlusG, mH2 = vp.modeSvf[2].h, mA2 = vp.gain[2];
        const float mG3 = vp.modeSvf[3].g, mR3 = vp.modeSvf[3].rPlusG, mH3 = vp.modeSvf[3].h, mA3 = vp.gain[3];
        const float bG_g = vp.bodySvf.g, bR_g = vp.bodySvf.rPlusG, bH_g = vp.bodySvf.h;
        const bool  hasM3 = (nModes >= 4);
        const bool  toneDark = (toneTilt < 0.0f);
        const float toneK = toneDark ? (-toneTilt * 0.75f) : (toneTilt * 0.55f);

        float sigBuf[kHalfBlock];
        float panBuf[kHalfBlock];

        if (isStruck) {
            const float mi0 = vp.modeInc[0], mi1 = vp.modeInc[1], mi2 = vp.modeInc[2];
            const float excPeak = vp.excAmp * vs.velocity;
            float s10 = ic1[0], s20 = ic2[0];
            float s11 = ic1[1], s21 = ic2[1];
            float s12 = ic1[2], s22 = ic2[2];
            const bool excActive = (pTrig != 0) || (fabsf(excIc1) + fabsf(excIc2) > 0.0005f);

            for (int n = 0; n < kHalfBlock; ++n) {
                float wn = nextRandBipolar(rng);
                float pMul = 1.0f + pitchBend * phase;
                phase *= (1.0f - rateInc);
                if (phase < 0.0005f) phase = 0.0f;

                float modalSum = 0.0f;
                if (mEnv[0] > 0.0005f) {
                    mPh[0] += mi0 * pMul; if (mPh[0] >= 1.0f) mPh[0] -= 1.0f;
                    modalSum += fastSin01(mPh[0]) * mEnv[0]; mEnv[0] *= mDec[0];
                }
                if (mEnv[1] > 0.0005f) {
                    mPh[1] += mi1 * pMul; if (mPh[1] >= 1.0f) mPh[1] -= 1.0f;
                    modalSum += fastSin01(mPh[1]) * mEnv[1]; mEnv[1] *= mDec[1];
                }
                if (mEnv[2] > 0.0005f) {
                    mPh[2] += mi2 * pMul; if (mPh[2] >= 1.0f) mPh[2] -= 1.0f;
                    modalSum += fastSin01(mPh[2]) * mEnv[2]; mEnv[2] *= mDec[2];
                }

                float mallet = 0.0f;
                if (excActive || pTrig) {
                    float rawClick = 0.0f;
                    if (pTrig) { rawClick = excPeak; pTrig = 0; }
                    float ehp = (rawClick - erg * excIc1 - excIc2) * eh;
                    float ebp = eg * ehp + excIc1; excIc1 = eg * ehp + ebp;
                    float elp = eg * ebp + excIc2; excIc2 = eg * ebp + elp;
                    mallet = elp;
                }
                float exc = mallet + wn * iEnv * clickMix * 0.18f;

                // 3-mode unrolled ResonatorSvf bank in registers
                float hp0 = (exc - mR0 * s10 - s20) * mH0;
                float bp0 = mG0 * hp0 + s10; s10 = mG0 * hp0 + bp0;
                float lp0 = mG0 * bp0 + s20; s20 = mG0 * bp0 + lp0;

                float hp1 = (exc - mR1 * s11 - s21) * mH1;
                float bp1 = mG1 * hp1 + s11; s11 = mG1 * hp1 + bp1;
                float lp1 = mG1 * bp1 + s21; s21 = mG1 * bp1 + lp1;

                float hp2 = (exc - mR2 * s12 - s22) * mH2;
                float bp2 = mG2 * hp2 + s12; s12 = mG2 * hp2 + bp2;
                float lp2 = mG2 * bp2 + s22; s22 = mG2 * bp2 + lp2;

                float resModal = bp0 * mA0 + bp1 * mA1 + bp2 * mA2;
                float resBody = 0.0f;
                if (hasBody) {
                    float bx = exc + modalSum * 0.22f;
                    float bh = (bx - bR_g * bIc1 - bIc2) * bH_g;
                    float bb = bG_g * bh + bIc1; bIc1 = bG_g * bh + bb;
                    float bl = bG_g * bb + bIc2; bIc2 = bG_g * bb + bl;
                    resBody = bb * bodyG;
                }
                sigBuf[n] = modalSum * 0.30f + resModal * 0.70f + resBody + exc * (0.16f + nzMix);
                panBuf[n] = curPan;
                iEnv *= iDec;
            }
            ic1[0] = s10; ic2[0] = s20;
            ic1[1] = s11; ic2[1] = s21;
            ic1[2] = s12; ic2[2] = s22;
        } else if (i == ORG_VOICE_BELLS) {
            static const float kStrapRatios[4] = { 0.88f, 1.00f, 1.14f, 1.29f };
            if (gProg < 0.0002f) {
                mPh[0] = 0.0f; mPh[1] = 0.0f;
                mEnv[0] = 1.0f; mEnv[1] = 1.0f;
                mDec[0] = vp.sndDecay; mDec[1] = vp.sndDecay * 0.9994f;
                phase = 0.0f;
            }
            for (int n = 0; n < kHalfBlock; ++n) {
                float wn = nextRandBipolar(rng);
                float hpWn = wn - prevWn * 0.72f;
                prevWn = wn;
                if (shakeProb > 0.0f && gEnv > 0.02f) {
                    float speedMod = 1.0f + curve * (gProg - 0.5f) * 1.65f;
                    if (speedMod < 0.20f) speedMod = 0.20f;
                    float waveMod = 1.0f;
                    if (bounceAmt > 0.02f) {
                        sylPhase += sylInc;
                        if (sylPhase >= 1.0f) sylPhase -= 1.0f;
                        float pulse = (sylPhase < 0.38f) ? (1.0f - sylPhase * 2.2f) : 0.12f;
                        waveMod = (1.0f - bounceAmt * 0.75f) + bounceAmt * 1.35f * pulse;
                    }
                    if (nextRand01(rng) < shakeProb * gEnv * speedMod * waveMod) {
                        int bIdx = ((int)(nextRand01(rng) * 3.99f)) & 3;
                        phase = kStrapRatios[bIdx];
                        mEnv[0] = (0.45f + 0.55f * nextRand01(rng)) * gEnv;
                        mEnv[1] = mEnv[0];
                        iEnv = mEnv[0];
                        curPan = nextRandBipolar(rng) * width * 0.70f;
                    }
                }
                float bMul = (phase > 0.1f) ? phase : 1.0f;
                float fmCarInc = vp.modeInc[0] * bMul;
                mPh[0] += fmCarInc; if (mPh[0] >= 1.0f) mPh[0] -= 1.0f;
                mPh[1] += fmCarInc * 1.41421f; if (mPh[1] >= 1.0f) mPh[1] -= 1.0f;
                float mod = fastSin01(mPh[1]) * (0.45f * mEnv[1]);
                float bellSig = fastSin01(mPh[0] + mod) * mEnv[0];
                float bellHi = fastSin01(mPh[0] * 1.58f) * (mEnv[1] * 0.35f);
                sigBuf[n] = (bellSig * 0.65f + bellHi + hpWn * iEnv * 0.18f) * 0.75f;
                panBuf[n] = curPan;
                mEnv[0] *= mDec[0];
                mEnv[1] *= mDec[1];
                gProg += 0.00025f;
            }
            if (gProg > 1.0f) gProg = 1.0f;
        } else {
            float s10 = ic1[0], s20 = ic2[0];
            float s11 = ic1[1], s21 = ic2[1];
            float s12 = ic1[2], s22 = ic2[2];
            float s13 = ic1[3], s23 = ic2[3];
            const float riseRate = (curve < 0.0f) ? (0.004f - curve * 0.007f) : (0.004f / (1.0f + curve * 2.5f));

            for (int n = 0; n < kHalfBlock; ++n) {
                float wn = nextRandBipolar(rng);
                float hpWn = wn - prevWn * 0.72f;
                prevWn = wn;

                float rawExc = 0.0f;
                if (gEnv > 0.003f) {
                    if (isClap) {
                        if (shakeProb > 0.0f) {
                            sylEnv += (1.0f - sylEnv) * 0.0035f;
                            float env = gEnv * sylEnv;
                            float dustF = clampf(shakeProb * env * 1.4f, 0.0f, 0.5f);
                            float d = plaitsDust(rng, dustF) * (4.0f - dustF * 3.0f);
                            if (d > 0.0f) {
                                iEnv += sndGain * env * 0.55f;
                                if (iEnv > 3.2f) iEnv = 3.2f;
                                curPan = nextRandBipolar(rng) * width * 0.85f;
                            }
                            rawExc = (d * 0.65f + hpWn * iEnv * 0.55f) * vp.excAmp;
                        } else {
                            if (gProg < 0.025f) {
                                phase += rateInc * (1.0f + nextRandBipolar(rng) * human * 0.25f);
                                if (phase >= 1.0f) {
                                    phase -= 1.0f;
                                    iEnv += sndGain * (0.70f + 0.30f * nextRand01(rng));
                                    if (iEnv > 3.2f) iEnv = 3.2f;
                                    rawExc += 1.4f;
                                }
                            }
                            rawExc += hpWn * iEnv * (0.35f + 0.65f * gEnv);
                        }
                    } else if (isScrape) {
                        float speedMod = 1.0f + curve * (gProg - 0.5f) * 1.65f;
                        if (speedMod < 0.25f) speedMod = 0.25f;
                        phase += rateInc * speedMod;
                        if (phase >= 1.0f) {
                            phase -= 1.0f + nextRandBipolar(rng) * human * 0.35f;
                            if (phase < 0.0f) phase = 0.0f;
                            iEnv += sndGain * (1.0f - human * 0.45f * nextRand01(rng)) * gEnv;
                            if (iEnv > 3.5f) iEnv = 3.5f;
                            rawExc += (1.1f + 0.6f * nextRand01(rng)) * gEnv;
                            hitFcMul = 1.0f + nextRandBipolar(rng) * human * 0.06f;
                            curPan = nextRandBipolar(rng) * width;
                        }
                        rawExc += hpWn * iEnv * 0.35f;
                    } else if (fam == ORG_FAM_SHAKER) {
                        sylEnv += (1.0f - sylEnv) * riseRate;
                        float env = gEnv * sylEnv;
                        float dustF = clampf(shakeProb * env * 1.8f, 0.0f, 0.45f);
                        float d = plaitsDust(rng, dustF) * (4.0f - dustF * 3.0f);
                        if (d > 0.0f) {
                            iEnv += sndGain * env * 0.45f;
                            if (iEnv > 3.0f) iEnv = 3.0f;
                            float tgtPan = nextRandBipolar(rng) * width * 0.65f;
                            curPan += (tgtPan - curPan) * 0.20f;
                        }
                        sylPhase += (iEnv - sylPhase) * 0.12f;
                        rawExc = d * env * 0.70f + (wn + (hpWn - wn) * clickMix) * sylPhase * sylEnv * 0.45f;
                    } else {
                        if (shakeProb > 0.0f) {
                            float speedMod = 1.0f + curve * (gProg - 0.5f) * 1.65f;
                            if (speedMod < 0.20f) speedMod = 0.20f;
                            float waveMod = 1.0f;
                            if (bounceAmt > 0.02f) {
                                sylPhase += sylInc;
                                if (sylPhase >= 1.0f) sylPhase -= 1.0f;
                                float pulse = (sylPhase < 0.38f) ? (1.0f - sylPhase * 2.2f) : 0.12f;
                                waveMod = (1.0f - bounceAmt * 0.75f) + bounceAmt * 1.35f * pulse;
                            }
                            float dustF = clampf(shakeProb * gEnv * speedMod * waveMod * 1.5f, 0.0f, 0.45f);
                            float d = plaitsDust(rng, dustF) * (4.0f - dustF * 3.0f);
                            if (d > 0.0f) {
                                iEnv += sndGain * gEnv * 0.65f;
                                if (iEnv > 3.5f) iEnv = 3.5f;
                                rawExc += d * gEnv * 0.85f;
                                hitFcMul = 1.0f + nextRandBipolar(rng) * human * 0.045f;
                                curPan = nextRandBipolar(rng) * width * 0.75f;
                            }
                        }
                        rawExc += hpWn * iEnv * 0.55f;
                    }
                }

                // excitation_filter_ LPF (bypass when completely silent)
                float exc = 0.0f;
                if (rawExc != 0.0f || fabsf(excIc1) + fabsf(excIc2) > 0.0005f) {
                    float ehp = (rawExc - erg * excIc1 - excIc2) * eh;
                    float ebp = eg * ehp + excIc1; excIc1 = eg * ehp + ebp;
                    float elp = eg * ebp + excIc2; excIc2 = eg * ebp + elp;
                    exc = elp;
                }

                // 3-4 mode unrolled ResonatorSvf bank in registers
                float hp0 = (exc - mR0 * s10 - s20) * mH0;
                float bp0 = mG0 * hp0 + s10; s10 = mG0 * hp0 + bp0;
                float lp0 = mG0 * bp0 + s20; s20 = mG0 * bp0 + lp0;

                float hp1 = (exc - mR1 * s11 - s21) * mH1;
                float bp1 = mG1 * hp1 + s11; s11 = mG1 * hp1 + bp1;
                float lp1 = mG1 * bp1 + s21; s21 = mG1 * bp1 + lp1;

                float hp2 = (exc - mR2 * s12 - s22) * mH2;
                float bp2 = mG2 * hp2 + s12; s12 = mG2 * hp2 + bp2;
                float lp2 = mG2 * bp2 + s22; s22 = mG2 * bp2 + lp2;

                float res = bp0 * mA0 + bp1 * mA1 + bp2 * mA2;
                if (hasM3) {
                    float hp3 = (exc - mR3 * s13 - s23) * mH3;
                    float bp3 = mG3 * hp3 + s13; s13 = mG3 * hp3 + bp3;
                    float lp3 = mG3 * bp3 + s23; s23 = mG3 * bp3 + lp3;
                    res += bp3 * mA3;
                }
                if (hasBody) {
                    float bExc = (gProg < 0.02f) ? (exc * 1.4f + gEnv * 0.45f) : exc * 0.25f;
                    float bh = (bExc - bR_g * bIc1 - bIc2) * bH_g;
                    float bb = bG_g * bh + bIc1; bIc1 = bG_g * bh + bb;
                    float bl = bG_g * bb + bIc2; bIc2 = bG_g * bb + bl;
                    res += bb * bodyG;
                }
                sigBuf[n] = softClip((res + exc * nzMix) * 1.15f);
                panBuf[n] = curPan;
                iEnv *= sndDec;
                gProg += 0.00025f;
            }
            if (gProg > 1.0f) gProg = 1.0f;
            ic1[0] = s10; ic2[0] = s20;
            ic1[1] = s11; ic2[1] = s21;
            ic1[2] = s12; ic2[2] = s22;
            ic1[3] = s13; ic2[3] = s23;
        }

        // Common post-processing: tone tilt + stereo pan + gesture envelope decay
        for (int n = 0; n < kHalfBlock; ++n) {
            float sig = sigBuf[n];
            toneLp += (sig - toneLp) * toneLpC;
            sig += (toneDark ? (toneLp - sig) : (sig - toneLp)) * toneK;
            float cp = panBuf[n];
            accL[n] += sig * (panL * (1.0f - cp));
            accR[n] += sig * (panR * (1.0f + cp));
            gEnv *= gDec;
        }
        if (isStruck) {
            gProg += 0.00025f * (float)kHalfBlock;
            if (gProg > 1.0f) gProg = 1.0f;
        }

        vs.gestureEnv   = gEnv;
        vs.impulseEnv   = iEnv;
        vs.phase        = phase;
        vs.sylPhase     = sylPhase;
        vs.gestureProg  = gProg;
        vs.curPanOffset = curPan;
        vs.toneLp       = toneLp;
        vs.clickSign    = clkSign;
        vs.sylEnv       = sylEnv;
        vs.prevNoise    = prevWn;
        vs.hitFcMul     = hitFcMul;
        vs.excIc1       = excIc1;
        vs.excIc2       = excIc2;
        float modeEnergy = fabsf(bIc1) + fabsf(bIc2);
        for (int m = 0; m < kNumModes; ++m) {
            vs.ic1[m]     = ic1[m];
            vs.ic2[m]     = ic2[m];
            vs.modePh[m]  = mPh[m];
            vs.modeEnv[m] = mEnv[m];
            modeEnergy   += fabsf(ic1[m]) + fabsf(ic2[m]) + mEnv[m];
        }
        vs.bodyIc1 = bIc1; vs.bodyIc2 = bIc2;

        if (gEnv < 0.0005f && modeEnergy < 0.0004f) {
            vs.active = 0;
            vs.gestureEnv = 0.0f;
        }
    }
    k.rng = rng;

    const float drvGain  = plan.driveGain;
    const float drvMix   = plan.driveMix;
    const float lowGlue  = 1.0f + drvMix * 0.35f;
    const float invDrive = 1.0f / (0.68f + 0.32f * drvGain);
    const float lpBlend  = drvMix * 0.55f;
    const float mGain    = plan.masterGain;
    const bool  hasDrive = (drvMix > 0.01f);
    const uint8_t fltMode = plan.fltMode;
    const float svfA1 = plan.svfA1, svfA2 = plan.svfA2, svfA3 = plan.svfA3, svfK = plan.svfK;

    float ic1L = k.svfIc1L, ic2L = k.svfIc2L;
    float ic1R = k.svfIc1R, ic2R = k.svfIc2R;
    float prevL = k.prevOutL;
    float prevR = k.prevOutR;

    for (int n = 0; n < kHalfBlock; ++n) {
        float l = accL[n];
        float r = accR[n];

        if (hasDrive) {
            float dl = l;
            float dr = r;
            k.busDrive.processStereo(dl, dr, drvGain, lowGlue, invDrive, lpBlend, false);
            l = l * (1.0f - drvMix) + dl * drvMix;
            r = r * (1.0f - drvMix) + dr * drvMix;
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

        float curL = softClip(l * mGain);
        float curR = softClip(r * mGain);

        int idx = n * 4;
        outStereo[idx + 0] = 0.5f * (prevL + curL) + 0.14f * (curL - prevL);
        outStereo[idx + 1] = 0.5f * (prevR + curR) + 0.14f * (curR - prevR);
        outStereo[idx + 2] = curL;
        outStereo[idx + 3] = curR;
        prevL = curL;
        prevR = curR;
    }

    k.svfIc1L = ic1L; k.svfIc2L = ic2L;
    k.svfIc1R = ic1R; k.svfIc2R = ic2R;
    k.prevOutL = prevL;
    k.prevOutR = prevR;

    return plan.activeCount;
}

uint8_t orgGetParam(int timbre, int paramId) {
    if (!orgInitialized) orgInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= ORG_PARAM_COUNT) {
        return 0;
    }
    const OrgParams &p = orgParams[timbre];
    if (paramId < ORG_GLOBAL_BASE) {
        int v = paramId / ORG_VP_COUNT;
        int vp = paramId % ORG_VP_COUNT;
        const OrgVoiceParams &vv = p.voice[v];
        switch (vp) {
        case ORG_VP_TUNE:    return vv.tune;
        case ORG_VP_RATE:    return vv.rate;
        case ORG_VP_HUMAN:   return vv.human;
        case ORG_VP_LENGTH:  return vv.length;
        case ORG_VP_CURVE:   return vv.curve;
        case ORG_VP_SYLRATE: return vv.sylRate;
        case ORG_VP_DAMP:    return vv.damp;
        case ORG_VP_SPREAD:  return vv.spread;
        case ORG_VP_BODY:    return vv.body;
        case ORG_VP_TONE:    return vv.tone;
        case ORG_VP_PAN:     return vv.pan;
        case ORG_VP_LEVEL:   return vv.level;
        default: return 0;
        }
    }
    switch (paramId) {
    case ORG_GP_DRIVE:     return p.drive;
    case ORG_GP_WIDTH:     return p.width;
    case ORG_GP_SWARM:     return p.swarm;
    case ORG_GP_LFO_RATE:  return p.lfoRate;
    case ORG_GP_LFO_DEPTH: return p.lfoDepth;
    case ORG_GP_LFO_DEST:  return p.lfoDest;
    case ORG_GP_SLEW:      return p.slew;
    case ORG_GP_KIT_LEVEL: return p.kitLevel;
    case ORG_GP_PRESET_ID: return p.presetId;
    case ORG_GP_CUTOFF:    return p.cutoff;
    case ORG_GP_RESO:      return p.reso;
    default: return 0;
    }
}

void orgSetParam(int timbre, int paramId, uint8_t value) {
    if (!orgInitialized) orgInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= ORG_PARAM_COUNT) {
        return;
    }
    OrgParams &p = orgParams[timbre];
    if (paramId < ORG_GLOBAL_BASE) {
        if (value > 127) value = 127;
        int v = paramId / ORG_VP_COUNT;
        int vp = paramId % ORG_VP_COUNT;
        OrgVoiceParams &vv = p.voice[v];
        switch (vp) {
        case ORG_VP_TUNE:    vv.tune    = value; break;
        case ORG_VP_RATE:    vv.rate    = value; break;
        case ORG_VP_HUMAN:   vv.human   = value; break;
        case ORG_VP_LENGTH:  vv.length  = value; break;
        case ORG_VP_CURVE:   vv.curve   = value; break;
        case ORG_VP_SYLRATE: vv.sylRate = value; break;
        case ORG_VP_DAMP:    vv.damp    = value; break;
        case ORG_VP_SPREAD:  vv.spread  = value; break;
        case ORG_VP_BODY:    vv.body    = value; break;
        case ORG_VP_TONE:    vv.tone    = value; break;
        case ORG_VP_PAN:     vv.pan     = value; break;
        case ORG_VP_LEVEL:   vv.level   = value; break;
        default: break;
        }
        return;
    }
    switch (paramId) {
    case ORG_GP_DRIVE:     p.drive    = (value > 127) ? 127 : value; break;
    case ORG_GP_WIDTH:     p.width    = (value > 127) ? 127 : value; break;
    case ORG_GP_SWARM:     p.swarm    = (value > 127) ? 127 : value; break;
    case ORG_GP_LFO_RATE:  p.lfoRate  = (value > 127) ? 127 : value; break;
    case ORG_GP_LFO_DEPTH: p.lfoDepth = (value > 127) ? 127 : value; break;
    case ORG_GP_LFO_DEST:  p.lfoDest  = (value > ORG_LFO_ALL) ? ORG_LFO_ALL : value; break;
    case ORG_GP_SLEW:      p.slew     = (value > 127) ? 127 : value; break;
    case ORG_GP_KIT_LEVEL: p.kitLevel = (value > 127) ? 127 : value; break;
    case ORG_GP_PRESET_ID:
        if (value >= ORG_NUM_PRESETS) value = ORG_NUM_PRESETS - 1;
        fillFactoryPreset(p, value);
        break;
    case ORG_GP_CUTOFF:    p.cutoff   = (value > 127) ? 127 : value; break;
    case ORG_GP_RESO:      p.reso     = (value > 127) ? 127 : value; break;
    default: break;
    }
}

void orgCopyParamsOut(int timbre, void *dst) {
    if (!orgInitialized) orgInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == 0) return;
    memcpy(dst, &orgParams[timbre], sizeof(OrgParams));
}

void orgCopyParamsIn(int timbre, const void *src) {
    if (!orgInitialized) orgInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == 0) return;
    memcpy(&orgParams[timbre], src, sizeof(OrgParams));
}

const char* orgGetVoiceName(int voice) {
    if (voice < 0 || voice >= ORG_NUM_VOICES) return "Kick";
    return kVoiceNames[voice];
}

const char* orgGetPresetName(int presetId) {
    if (presetId < 0 || presetId >= ORG_NUM_PRESETS) return kPresetNames[0];
    return kPresetNames[presetId];
}

uint8_t orgGetVoiceDefaultNote(int voice) {
    if (voice < 0 || voice >= ORG_NUM_VOICES) return 36;
    return kDefaultVoiceNotes[voice];
}

uint8_t orgGetVoiceFamily(int voice) {
    if (voice < 0 || voice >= ORG_NUM_VOICES) return ORG_FAM_MEMBRANE;
    return kVoiceFamily[voice];
}
