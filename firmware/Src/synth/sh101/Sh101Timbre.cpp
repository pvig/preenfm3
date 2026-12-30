/*
 * Sh101Timbre.cpp — Roland SH-101 mono/poly synthesizer engine for preenfm3-Evo.
 * Native 48 kHz (no oversampling), PolyBLEP VCO + Sub + Noise, asymmetric mixer
 * saturation, ZDF/TPT 4-pole IR3109 OTA Ladder with asymmetric tanh feedback
 * and subtle 2.2% pre-filter Self-FM, BA662-style snappy ADSR, and S&H/Noise LFO.
 * Voices = 1 -> Mono/Legato Slide; Voices > 1 -> Polyphonic (up to 6 voices).
 * All state lives in .ram_d2b_cached (0 B DTCMRAM).
 */
#include "Sh101Timbre.h"

#include <math.h>
#include <string.h>
#include "Common.h"

static constexpr int   kMaxSh101Slots = 4;
static constexpr int   kMaxPolyVoices = 6;
static constexpr int   kMaxNoteStack  = 12;
static constexpr float kSh101Sr       = (float)PREENFM_FREQUENCY; // ~47916 Hz
static constexpr float kInvSh101Sr    = 1.0f / kSh101Sr;

struct Sh101NoteEntry {
    uint8_t note;
    uint8_t velocity;
    float   freqHz;
};

struct Sh101Voice {
    uint8_t  active;
    uint8_t  gate;
    uint8_t  envStage;   // 0=idle, 1=atk, 2=dec, 3=rel
    int8_t   note;
    uint32_t age;

    // Pitch & Glide
    float    curFreqHz;
    float    targetFreqHz;
    float    hitAccent;
    float    velGain;
    float    vcaGateEnv;

    // VCO & Sub phases
    float    oscPhase;
    float    subPhase;
    float    subLp;

    // ADSR & IR3109 4-pole ZDF/TPT ladder states
    float    envVal;
    float    s0, s1, s2, s3, fbLp;
    float    smCutHz;
};

struct Sh101Slot {
    int8_t   ownerTimbre;
    uint8_t  polyMode;   // 0=Mono/Legato, 1=Poly
    uint8_t  noteCount;
    uint32_t ageCounter;
    float    lastFreqHz;
    Sh101NoteEntry stack[kMaxNoteStack];
    Sh101Voice     voices[kMaxPolyVoices];

    // Shared per-timbre LFO, thermal drift & RNG
    float    lfoPhase;
    float    lfoVal;
    float    shHold;
    float    driftPhase;
    float    driftVal;
    uint32_t rng;

    // Real-time MIDI / SeqGen modulation sources
    float    modWheel;
    float    pitchBend;
    float    ccCut;
    float    ccEnvMod;
    float    ccPw;
    float    ccGlide;
};

static Sh101Slot   sh101Slots[kMaxSh101Slots]       __attribute__((section(".ram_d2b_cached")));
static Sh101Params sh101Params[NUMBER_OF_TIMBRES]     __attribute__((section(".ram_d2b_cached")));
static int8_t      sh101TimbreSlot[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d2b_cached")));
static uint8_t     sh101Initialized = 0u;

static inline float clampf(float x, float lo, float hi) {
    return (x < lo) ? lo : ((x > hi) ? hi : x);
}

static inline float softClip(float x) {
    if (x < -1.5f) return -1.0f;
    if (x >  1.5f) return  1.0f;
    return x * (1.0f - 0.14814815f * x * x);
}

static inline float fastTan(float x) {
    float x2 = x * x;
    return x * (1.0f + x2 * (0.3333333f + x2 * 0.1333333f));
}

static inline float fastLog2(float x) {
    union { float f; uint32_t u; } v = { x };
    float y = (float)v.u * 1.1920928955078125e-7f;
    return y - 126.94269504f;
}

static inline float fastExp2(float x) {
    if (x < -10.0f) x = -10.0f;
    if (x >  10.0f) x =  10.0f;
    float xi = floorf(x);
    float f = x - xi;
    float p = 1.0f + f * (0.6931472f + f * (0.2402265f + f * 0.0666263f));
    union { float fl; uint32_t u; } v;
    v.u = (uint32_t)((int32_t)xi + 127) << 23;
    return p * v.fl;
}

static inline float fastSin01(float ph) {
    float x = ph - floorf(ph);
    float y = (x < 0.5f) ? (16.0f * x * (0.5f - x)) : (-16.0f * (x - 0.5f) * (1.0f - x));
    return 0.225f * (y * fabsf(y) - y) + y;
}

static inline float polyBlep(float t, float dt) {
    if (t < dt) {
        t /= dt;
        return t + t - t * t - 1.0f;
    } else if (t > 1.0f - dt) {
        t = (t - 1.0f) / dt;
        return t * t + t + t + 1.0f;
    }
    return 0.0f;
}

static inline float nextRandBipolar(uint32_t &s) {
    s = s * 1664525u + 1013904223u;
    return (float)((int32_t)s >> 8) * (1.0f / 8388608.0f);
}

static inline float msToDecayMul(float ms) {
    if (ms < 0.25f) ms = 0.25f;
    return expf(-1000.0f / (ms * kSh101Sr));
}

static void initDefaultParams(Sh101Params &p) {
    p.val[SH101_P_SAW]        = 104;
    p.val[SH101_P_PULSE]      = 42;
    p.val[SH101_P_PW]         = 64;
    p.val[SH101_P_SUB_LVL]    = 84;
    p.val[SH101_P_SUB_MODE]   = 0;
    p.val[SH101_P_NOISE]      = 0;

    p.val[SH101_P_CUTOFF]     = 48;
    p.val[SH101_P_RESO]       = 56;
    p.val[SH101_P_ENV_MOD]    = 76;
    p.val[SH101_P_LFO_MOD]    = 0;
    p.val[SH101_P_KEYTRACK]   = 80;
    p.val[SH101_P_DRIVE]      = 24;

    p.val[SH101_P_ATTACK]     = 0;
    p.val[SH101_P_DECAY]      = 46;
    p.val[SH101_P_SUSTAIN]    = 28;
    p.val[SH101_P_RELEASE]    = 30;
    p.val[SH101_P_VCA_MODE]   = 0;
    p.val[SH101_P_VEL_ACCENT] = 64;

    p.val[SH101_P_LFO_RATE]   = 44;
    p.val[SH101_P_LFO_WAVE]   = 0;
    p.val[SH101_P_LFO_PITCH]  = 0;
    p.val[SH101_P_LFO_PWM]    = 24;
    p.val[SH101_P_GLIDE]      = 0;
    p.val[SH101_P_VOLUME]     = 100;
    p.val[SH101_P_ENV_PWM]    = 0;
    p.val[SH101_P_FLT_SLEW]   = 36;
    p.val[SH101_P_OVERSAMPLE] = 0; // Auto: 2x Mono / 1x Poly
}

static void clearVoice(Sh101Voice &v) {
    memset(&v, 0, sizeof(v));
    v.note         = -1;
    v.curFreqHz    = 110.0f;
    v.targetFreqHz = 110.0f;
    v.smCutHz      = 800.0f;
}

static void clearSlot(Sh101Slot &s, int8_t owner) {
    memset(&s, 0, sizeof(s));
    s.ownerTimbre = owner;
    s.lastFreqHz  = 110.0f;
    s.rng         = 0x13572468u + (uint32_t)(owner + 1) * 977u;
    for (int i = 0; i < kMaxPolyVoices; ++i) {
        clearVoice(s.voices[i]);
    }
}

static bool slotIsActive(const Sh101Slot &s) {
    for (int i = 0; i < kMaxPolyVoices; ++i) {
        if (s.voices[i].active) return true;
    }
    return false;
}

static Sh101Slot *acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return nullptr;
    if (!sh101Initialized) sh101Init();
    int8_t idx = sh101TimbreSlot[timbre];
    if (idx >= 0 && idx < kMaxSh101Slots && sh101Slots[idx].ownerTimbre == timbre) {
        return &sh101Slots[idx];
    }
    for (int i = 0; i < kMaxSh101Slots; ++i) {
        if (sh101Slots[i].ownerTimbre < 0) {
            clearSlot(sh101Slots[i], (int8_t)timbre);
            sh101TimbreSlot[timbre] = (int8_t)i;
            return &sh101Slots[i];
        }
    }
    for (int i = 0; i < kMaxSh101Slots; ++i) {
        if (!slotIsActive(sh101Slots[i])) {
            if (sh101Slots[i].ownerTimbre >= 0) {
                sh101TimbreSlot[sh101Slots[i].ownerTimbre] = -1;
            }
            clearSlot(sh101Slots[i], (int8_t)timbre);
            sh101TimbreSlot[timbre] = (int8_t)i;
            return &sh101Slots[i];
        }
    }
    if (sh101Slots[0].ownerTimbre >= 0) {
        sh101TimbreSlot[sh101Slots[0].ownerTimbre] = -1;
    }
    clearSlot(sh101Slots[0], (int8_t)timbre);
    sh101TimbreSlot[timbre] = 0;
    return &sh101Slots[0];
}

void sh101Init() {
    if (sh101Initialized) return;
    for (int i = 0; i < kMaxSh101Slots; ++i) {
        clearSlot(sh101Slots[i], -1);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        sh101TimbreSlot[t] = -1;
        initDefaultParams(sh101Params[t]);
    }
    sh101Initialized = 1u;
}

void sh101Reset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!sh101Initialized) sh101Init();
    Sh101Slot *s = acquireSlot(timbre);
    if (s != nullptr) {
        clearSlot(*s, (int8_t)timbre);
    }
}

void sh101AllNotesOff(int timbre) {
    if (!sh101Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    int8_t idx = sh101TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxSh101Slots || sh101Slots[idx].ownerTimbre != timbre) return;
    Sh101Slot &s = sh101Slots[idx];
    s.noteCount = 0u;
    for (int i = 0; i < kMaxPolyVoices; ++i) {
        s.voices[i].gate = 0u;
        if (s.voices[i].envStage != 0u) s.voices[i].envStage = 3u;
    }
}

static int pickPolyVoice(Sh101Slot &s, uint8_t n7, int limit) {
    // 1. Reuse voice already playing this exact note
    for (int i = 0; i < limit; ++i) {
        if (s.voices[i].active && s.voices[i].note == (int8_t)n7) return i;
    }
    // 2. Pick first inactive voice
    for (int i = 0; i < limit; ++i) {
        if (!s.voices[i].active) return i;
    }
    // 3. Steal oldest released voice
    int pick = -1;
    uint32_t bestAge = 0xFFFFFFFFu;
    for (int i = 0; i < limit; ++i) {
        if (s.voices[i].gate == 0u && s.voices[i].age < bestAge) {
            bestAge = s.voices[i].age;
            pick = i;
        }
    }
    if (pick >= 0) return pick;
    // 4. Steal oldest active voice
    bestAge = 0xFFFFFFFFu;
    pick = 0;
    for (int i = 0; i < limit; ++i) {
        if (s.voices[i].age < bestAge) {
            bestAge = s.voices[i].age;
            pick = i;
        }
    }
    return pick;
}

void sh101NoteOn(int timbre, uint8_t note, uint8_t velocity, uint8_t maxVoices) {
    sh101NoteOnFreq(timbre, note, velocity, 0.0f, maxVoices);
}

void sh101NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz, uint8_t maxVoices) {
    if (velocity == 0u) {
        sh101NoteOff(timbre, note);
        return;
    }
    if (maxVoices == 0u) return;
    Sh101Slot *sp = acquireSlot(timbre);
    if (sp == nullptr) return;
    Sh101Slot &s = *sp;

    uint8_t n7 = (uint8_t)(note & 0x7Fu);
    float freqHz = (scalaFreqHz > 0.0f)
                 ? clampf(scalaFreqHz, 12.0f, 16000.0f)
                 : (440.0f * fastExp2(((float)n7 - 69.0f) * (1.0f / 12.0f)));

    const Sh101Params &p = sh101Params[timbre];
    float effGlide = clampf((float)p.val[SH101_P_GLIDE] * (1.0f / 127.0f) + s.ccGlide, 0.0f, 1.0f);
    float velNorm  = (float)(velocity & 0x7Fu) * (1.0f / 127.0f);
    float accAmt   = (float)p.val[SH101_P_VEL_ACCENT] * (1.0f / 127.0f);
    float accKick  = (velocity >= 100u) ? (0.35f + 0.65f * velNorm) : (velNorm * 0.72f);
    float hitAcc   = accAmt * accKick;
    float vGain    = (1.0f - accAmt * 0.55f) + accAmt * 0.55f * velNorm;
    if (velocity >= 100u) vGain += accAmt * 0.22f;

    int limit = (int)maxVoices;
    if (limit > kMaxPolyVoices) limit = kMaxPolyVoices;

    if (limit <= 1) {
        // Mono / Legato Slide mode
        s.polyMode = 0u;
        Sh101Voice &v = s.voices[0];
        bool legato = (s.noteCount > 0u && v.gate != 0u);

        int found = -1;
        for (int i = 0; i < (int)s.noteCount; ++i) {
            if (s.stack[i].note == n7) { found = i; break; }
        }
        if (found >= 0) {
            for (int i = found; i < (int)s.noteCount - 1; ++i) {
                s.stack[i] = s.stack[i + 1];
            }
            s.noteCount--;
        } else if (s.noteCount >= kMaxNoteStack) {
            for (int i = 0; i < kMaxNoteStack - 1; ++i) {
                s.stack[i] = s.stack[i + 1];
            }
            s.noteCount--;
        }
        s.stack[s.noteCount++] = { n7, velocity, freqHz };

        v.note         = (int8_t)n7;
        v.targetFreqHz = freqHz;
        if (effGlide <= 0.005f || (!legato && !v.active)) {
            v.curFreqHz = freqHz;
        }
        v.hitAccent = hitAcc;
        v.velGain   = vGain;
        v.gate      = 1u;
        v.active    = 1u;
        v.age       = ++s.ageCounter;
        if (!legato) {
            v.envStage = 1u; // BA662 retrigger from current envVal
        }
        s.lastFreqHz = freqHz;
    } else {
        // Polyphonic mode (up to 6 voices)
        s.polyMode = 1u;
        s.noteCount = 0u;
        int vi = pickPolyVoice(s, n7, limit);
        Sh101Voice &v = s.voices[vi];
        v.note         = (int8_t)n7;
        v.targetFreqHz = freqHz;
        if (effGlide > 0.005f && s.lastFreqHz >= 12.0f) {
            if (!v.active) v.curFreqHz = s.lastFreqHz;
        } else {
            v.curFreqHz = freqHz;
        }
        s.lastFreqHz = freqHz;
        v.hitAccent  = hitAcc;
        v.velGain    = vGain;
        v.gate       = 1u;
        v.active     = 1u;
        v.age        = ++s.ageCounter;
        v.envStage   = 1u;
    }
}

void sh101NoteOff(int timbre, uint8_t note) {
    if (!sh101Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    int8_t idx = sh101TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxSh101Slots || sh101Slots[idx].ownerTimbre != timbre) return;
    Sh101Slot &s = sh101Slots[idx];
    uint8_t n7 = (uint8_t)(note & 0x7Fu);

    if (!s.polyMode) {
        Sh101Voice &v = s.voices[0];
        int found = -1;
        for (int i = 0; i < (int)s.noteCount; ++i) {
            if (s.stack[i].note == n7) { found = i; break; }
        }
        if (found >= 0) {
            for (int i = found; i < (int)s.noteCount - 1; ++i) {
                s.stack[i] = s.stack[i + 1];
            }
            s.noteCount--;
        }
        if (s.noteCount > 0u) {
            const Sh101NoteEntry &top = s.stack[s.noteCount - 1];
            v.note         = (int8_t)top.note;
            v.targetFreqHz = top.freqHz;
            const Sh101Params &p = sh101Params[timbre];
            float effGlide = clampf((float)p.val[SH101_P_GLIDE] * (1.0f / 127.0f) + s.ccGlide, 0.0f, 1.0f);
            if (effGlide <= 0.005f) {
                v.curFreqHz = top.freqHz;
            }
        } else {
            v.gate = 0u;
            if (v.envStage != 0u) v.envStage = 3u;
        }
    } else {
        for (int i = 0; i < kMaxPolyVoices; ++i) {
            Sh101Voice &v = s.voices[i];
            if (v.active && v.gate != 0u && v.note == (int8_t)n7) {
                v.gate = 0u;
                if (v.envStage != 0u) v.envStage = 3u;
            }
        }
    }
}

void sh101SetModSource(int timbre, int source, float value) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    Sh101Slot *sp = acquireSlot(timbre);
    if (sp == nullptr) return;
    switch (source) {
    case MATRIX_SOURCE_MODWHEEL:  sp->modWheel  = clampf(value, 0.0f, 1.0f);  break;
    case MATRIX_SOURCE_PITCHBEND: sp->pitchBend = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC1:  sp->ccCut     = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC2:  sp->ccEnvMod  = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC3:  sp->ccPw      = clampf(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC4:  sp->ccGlide   = clampf(value, 0.0f, 1.0f);  break;
    default: break;
    }
}

uint8_t sh101RenderBlock(int timbre, float *outStereo, float volumeGain) {
    memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
    if (!sh101Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        return 0u;
    }
    int8_t idx = sh101TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxSh101Slots || sh101Slots[idx].ownerTimbre != timbre) {
        return 0u;
    }

    Sh101Slot &s = sh101Slots[idx];
    if (!slotIsActive(s)) {
        return 0u;
    }

    const Sh101Params &p = sh101Params[timbre];

    // 1. Control-rate LFO + slow thermal drift
    const float blocksPerSec = kSh101Sr / (float)BLOCK_SIZE;
    float lfoRateNorm = (float)p.val[SH101_P_LFO_RATE] * (1.0f / 127.0f);
    float lfoHz = 0.15f * fastExp2(lfoRateNorm * 7.38f); // 0.15 .. 25 Hz
    s.lfoPhase += lfoHz / blocksPerSec;
    if (s.lfoPhase >= 1.0f) {
        s.lfoPhase -= 1.0f;
        s.shHold = nextRandBipolar(s.rng);
    }

    uint8_t lfoWave = p.val[SH101_P_LFO_WAVE];
    float lfoRaw = 0.0f;
    if (lfoWave == 0u) {
        lfoRaw = (s.lfoPhase < 0.5f) ? (4.0f * s.lfoPhase - 1.0f) : (3.0f - 4.0f * s.lfoPhase);
    } else if (lfoWave == 1u) {
        lfoRaw = (s.lfoPhase < 0.5f) ? 1.0f : -1.0f;
    } else if (lfoWave == 2u) {
        lfoRaw = s.shHold;
    } else {
        lfoRaw = s.lfoVal + (nextRandBipolar(s.rng) - s.lfoVal) * 0.25f;
    }
    s.lfoVal = lfoRaw;

    s.driftPhase += 0.18f / blocksPerSec;
    if (s.driftPhase >= 1.0f) s.driftPhase -= 1.0f;
    s.driftVal = fastSin01(s.driftPhase) * 0.004f;

    // 2. Shared timbre parameters
    float effGlide = clampf((float)p.val[SH101_P_GLIDE] * (1.0f / 127.0f) + s.ccGlide, 0.0f, 1.0f);
    float glideCoeff = 1.0f;
    if (effGlide > 0.005f) {
        float glideMs = 4.0f * fastExp2(effGlide * 6.5f);
        glideCoeff = 1.0f - expf(-1000.0f / (glideMs * blocksPerSec));
    }

    float lfoPitchAmt = (float)p.val[SH101_P_LFO_PITCH] * (1.0f / 127.0f) * 0.55f + s.modWheel * 0.35f;
    float basePitchSemis = s.pitchBend * 2.0f + s.lfoVal * lfoPitchAmt;

    const float sawLvl   = (float)p.val[SH101_P_SAW]     * (1.0f / 127.0f) * 0.52f;
    const float pulseLvl = (float)p.val[SH101_P_PULSE]   * (1.0f / 127.0f) * 0.52f;
    const float subLvl   = (float)p.val[SH101_P_SUB_LVL] * (1.0f / 127.0f) * 0.58f;
    const float noiseLvl = (float)p.val[SH101_P_NOISE]   * (1.0f / 127.0f) * 0.85f;
    const float subPw    = (p.val[SH101_P_SUB_MODE] == 2u) ? 0.25f : 0.50f;
    const float subMul   = (p.val[SH101_P_SUB_MODE] == 0u) ? 0.5f  : 0.25f;

    float pwBase = 0.06f + ((float)p.val[SH101_P_PW] * (1.0f / 127.0f)) * 0.88f;
    float lfoPwm = (float)p.val[SH101_P_LFO_PWM] * (1.0f / 127.0f) * 0.38f;
    float envPwmAmt = (float)p.val[SH101_P_ENV_PWM] * (1.0f / 127.0f) * 0.44f;
    const float pwStatic = pwBase + s.lfoVal * lfoPwm + s.ccPw * 0.38f;

    float atkMs = 0.30f * fastExp2(((float)p.val[SH101_P_ATTACK] * (1.0f / 127.0f)) * 13.0f);
    float decMs = 8.0f  * fastExp2(((float)p.val[SH101_P_DECAY]  * (1.0f / 127.0f)) * 9.5f);
    float relMs = 8.0f  * fastExp2(((float)p.val[SH101_P_RELEASE]* (1.0f / 127.0f)) * 9.5f);
    const float susLvl = (float)p.val[SH101_P_SUSTAIN] * (1.0f / 127.0f);
    const float atkInc = 1.25f / (atkMs * 0.001f * kSh101Sr);
    const float decMul = msToDecayMul(decMs);
    const float relMul = msToDecayMul(relMs);
    const bool  gateMode = (p.val[SH101_P_VCA_MODE] != 0u);
    const float gateInc  = 1.0f / (0.00035f * kSh101Sr);

    float cutNorm = (float)p.val[SH101_P_CUTOFF] * (1.0f / 127.0f);
    float baseHz  = 24.0f * fastExp2(cutNorm * 9.3f);
    float ktrk    = (float)p.val[SH101_P_KEYTRACK] * (1.0f / 127.0f);
    float envModOct = clampf((float)p.val[SH101_P_ENV_MOD] * (1.0f / 127.0f) + s.ccEnvMod * 0.65f, 0.0f, 1.5f) * 5.2f;
    float lfoCutOct = ((float)p.val[SH101_P_LFO_MOD] * (1.0f / 127.0f) + s.modWheel * 0.35f) * s.lfoVal * 2.5f;
    float ccCutOct  = s.ccCut * 3.0f;

    float resNorm = (float)p.val[SH101_P_RESO] * (1.0f / 127.0f);
    const float k = resNorm * resNorm * 4.12f;

    float fltSlewMs = 0.30f + ((float)p.val[SH101_P_FLT_SLEW] * (1.0f / 127.0f)) * 3.70f;
    const float riseSlew = 1.0f - expf(-1000.0f / (fltSlewMs * blocksPerSec));

    const float drvNorm = (float)p.val[SH101_P_DRIVE] * (1.0f / 127.0f);
    const float drvGain = 1.0f + drvNorm * 2.6f;
    const float volNorm = (float)p.val[SH101_P_VOLUME] * (1.0f / 127.0f);
    const float polyHeadroom = s.polyMode ? 0.68f : 1.0f;
    const float baseGain = volNorm * volNorm * 1.30f * volumeGain * polyHeadroom;

    const int maxV = s.polyMode ? kMaxPolyVoices : 1;
    int activeInSlot = 0;
    for (int vi = 0; vi < maxV; ++vi) {
        if (s.voices[vi].active) activeInSlot++;
    }
    const uint8_t qual = p.val[SH101_P_OVERSAMPLE];
    // Protect CPU budget: allow 2x for 1..2 active voices; fall back to 1x on 3+ poly voices
    const bool use2x = (activeInSlot <= 2) && ((qual == 2u) || (qual == 0u && !s.polyMode));
    const float synthSr = use2x ? (kSh101Sr * 2.0f) : kSh101Sr;
    const float invSynthSr = 1.0f / synthSr;
    const float subRc = use2x ? 0.45f : 0.72f;
    const float fbRc  = use2x ? 0.50f : 0.72f;
    uint8_t activeCount = 0u;
    uint32_t rng = s.rng;

    for (int vi = 0; vi < maxV; ++vi) {
        Sh101Voice &v = s.voices[vi];
        if (!v.active) continue;

        if (effGlide > 0.005f) {
            v.curFreqHz += (v.targetFreqHz - v.curFreqHz) * glideCoeff;
        } else {
            v.curFreqHz = v.targetFreqHz;
        }

        float polyDrift = s.polyMode ? (((float)((int32_t)((v.age * 2654435761u) >> 29) - 4)) * 0.008f) : 0.0f;
        float instFreqHz = clampf(v.curFreqHz * fastExp2((basePitchSemis + polyDrift) * (1.0f / 12.0f)), 10.0f, 16000.0f);
        const float dt    = instFreqHz * invSynthSr;
        const float subDt = dt * subMul;

        float trackMul = fastExp2(ktrk * fastLog2(instFreqHz * (1.0f / 261.6256f)));
        float accCutOct = v.hitAccent * 1.45f;
        float envForCut = v.envVal;
        if (v.envStage == 1u) {
            float peek = v.envVal + atkInc * 16.0f;
            envForCut = (peek > 1.0f) ? 1.0f : peek;
        }
        float targetCutHz = clampf(
            baseHz * trackMul * fastExp2(envForCut * envModOct + lfoCutOct + accCutOct + ccCutOct + s.driftVal),
            18.0f, kSh101Sr * 0.43f);
        float cutSlew = (targetCutHz > v.smCutHz) ? riseSlew : 0.45f;
        v.smCutHz += (targetCutHz - v.smCutHz) * cutSlew;

        float g = fastTan(3.14159265f * v.smCutHz * invSynthSr);
        const float G  = g / (1.0f + g);
        const float G2 = G * G;
        const float G4 = G2 * G2;
        float highRoll = use2x
                       ? clampf((v.smCutHz - 13500.0f) * (1.0f / 10000.0f), 0.0f, 1.0f)
                       : clampf((v.smCutHz - 5500.0f)  * (1.0f / 11000.0f), 0.0f, 1.0f);
        const float kEff     = k * (1.0f - (use2x ? 0.16f : 0.34f) * highRoll);
        const float fmDepth  = 0.022f * (1.0f - (use2x ? 0.50f : 0.88f) * highRoll);
        const float invDenom = 1.0f / (1.0f + kEff * G4);
        const float vGain = baseGain * v.velGain;

        float oscPh = v.oscPhase;
        float subPh = v.subPhase;
        float subLp = v.subLp;
        float env   = v.envVal;
        float vcaG  = v.vcaGateEnv;
        uint8_t stage = v.envStage;
        float s0 = v.s0, s1 = v.s1, s2 = v.s2, s3 = v.s3, fbLp = v.fbLp;
        float *out = outStereo;

        auto stepVcoVcf = [&](float curEnv) -> float {
            oscPh += dt;    if (oscPh >= 1.0f) oscPh -= 1.0f;
            subPh += subDt; if (subPh >= 1.0f) subPh -= 1.0f;

            float mix = 0.0f;
            if (sawLvl > 0.002f) {
                float saw = (2.0f * oscPh - 1.0f) - polyBlep(oscPh, dt);
                mix += saw * sawLvl;
            }
            if (pulseLvl > 0.002f) {
                float pw = (envPwmAmt > 0.001f) ? clampf(pwStatic + curEnv * envPwmAmt, 0.06f, 0.94f) : clampf(pwStatic, 0.06f, 0.94f);
                float pls = (oscPh < pw) ? 1.0f : -1.0f;
                pls += polyBlep(oscPh, dt);
                float t2 = oscPh + 1.0f - pw; if (t2 >= 1.0f) t2 -= 1.0f;
                pls -= polyBlep(t2, dt);
                mix += pls * pulseLvl;
            }
            if (subLvl > 0.002f) {
                float sub = (subPh < subPw) ? 1.0f : -1.0f;
                sub += polyBlep(subPh, subDt);
                float t2 = subPh + 1.0f - subPw; if (t2 >= 1.0f) t2 -= 1.0f;
                sub -= polyBlep(t2, subDt);
                subLp += subRc * (sub - subLp);
                mix += subLp * subLvl;
            }
            if (noiseLvl > 0.002f) {
                mix += nextRandBipolar(rng) * noiseLvl;
            }

            float fmMod = mix * fmDepth;
            mix = softClip(mix + 0.045f * mix * mix);

            float Gloc  = clampf(G * (1.0f + fmMod), 0.001f, 0.96f);
            float Gloc2 = Gloc * Gloc;
            float Gloc3 = Gloc2 * Gloc;
            float invD  = invDenom * (1.0f - (4.0f * kEff * G4) * invDenom * fmMod);

            float S = Gloc3 * s0 + Gloc2 * s1 + Gloc * s2 + s3;
            float fbIn = softClip(S + 0.05f * S * S);
            fbLp += fbRc * (fbIn - fbLp);
            float u = (mix - kEff * fbLp) * invD;

            float f0 = (u - s0) * Gloc;  float y0 = f0 + s0; s0 = y0 + f0;
            float f1 = (y0 - s1) * Gloc; float y1 = f1 + s1; s1 = y1 + f1;
            float f2 = (y1 - s2) * Gloc; float y2 = f2 + s2; s2 = y2 + f2;
            float f3 = (y2 - s3) * Gloc; float y3 = f3 + s3; s3 = y3 + f3;
            return y3;
        };

        for (int n = 0; n < BLOCK_SIZE; ++n) {
            if (stage == 1u) {
                env += atkInc;
                if (env >= 1.0f) { env = 1.0f; stage = 2u; }
            } else if (stage == 2u) {
                env = susLvl + (env - susLvl) * decMul;
            } else if (stage == 3u) {
                env *= relMul;
                if (env < 0.0003f) { env = 0.0f; stage = 0u; v.active = 0u; }
            }

            if (v.gate != 0u) {
                vcaG += gateInc; if (vcaG > 1.0f) vcaG = 1.0f;
            } else {
                vcaG *= relMul;
            }

            float y3 = use2x ? 0.5f * (stepVcoVcf(env) + stepVcoVcf(env)) : stepVcoVcf(env);

            float vca = gateMode ? vcaG : env;
            float smp = y3 * vca;
            if (drvNorm > 0.01f) {
                smp = softClip(smp * drvGain);
            }
            smp *= vGain;

            *out++ += smp;
            *out++ += smp;
        }

        v.oscPhase   = oscPh;
        v.subPhase   = subPh;
        v.subLp      = subLp;
        v.envVal     = env;
        v.vcaGateEnv = vcaG;
        v.envStage   = stage;
        v.s0 = s0; v.s1 = s1; v.s2 = s2; v.s3 = s3; v.fbLp = fbLp;

        if (gateMode && v.gate == 0u && vcaG < 0.0003f && stage == 0u) {
            v.active = 0u;
        }
        if (v.active) activeCount++;
    }

    s.rng = rng;
    return activeCount;
}

uint8_t sh101GetParam(int timbre, int paramId) {
    if (!sh101Initialized) sh101Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= SH101_P_COUNT) return 0u;
    return sh101Params[timbre].val[paramId];
}

void sh101SetParam(int timbre, int paramId, uint8_t value) {
    if (!sh101Initialized) sh101Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= SH101_P_COUNT) return;
    if (paramId == SH101_P_SUB_MODE && value > 2u) value = 2u;
    else if (paramId == SH101_P_OVERSAMPLE && value > 2u) value = 2u;
    else if (paramId == SH101_P_VCA_MODE && value > 1u) value = 1u;
    else if (paramId == SH101_P_LFO_WAVE && value > 3u) value = 3u;
    else if (value > 127u) value = 127u;
    sh101Params[timbre].val[paramId] = value;
}

void sh101CopyParamsOut(int timbre, void *dst) {
    if (!sh101Initialized) sh101Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == nullptr) return;
    memcpy(dst, &sh101Params[timbre], sizeof(Sh101Params));
}

void sh101CopyParamsIn(int timbre, const void *src) {
    if (!sh101Initialized) sh101Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == nullptr) return;
    memcpy(&sh101Params[timbre], src, sizeof(Sh101Params));
    for (int i = 0; i < SH101_P_COUNT; ++i) {
        sh101SetParam(timbre, i, sh101Params[timbre].val[i]);
    }
}

bool sh101HandleMidiCC(int timbre, uint8_t cc, uint8_t ccValue) {
    uint8_t val = (uint8_t)(ccValue & 0x7Fu);
    int paramId = -1;
    switch (cc) {
    case 74: paramId = SH101_P_CUTOFF;  break;
    case 71: paramId = SH101_P_RESO;    break;
    case 73: paramId = SH101_P_ATTACK;  break;
    case 75: paramId = SH101_P_DECAY;   break;
    case 72: paramId = SH101_P_RELEASE; break;
    case 5:  paramId = SH101_P_GLIDE;   break;
    case 70: paramId = SH101_P_ENV_MOD; break;
    default: return false;
    }
    sh101SetParam(timbre, paramId, val);
    return true;
}
