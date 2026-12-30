/*
 * Sh101Timbre.cpp — Roland SH-101 mono synthesizer engine for preenfm3-Evo.
 * Native 48 kHz (no oversampling), PolyBLEP VCO + Sub + Noise, asymmetric mixer
 * saturation, ZDF/TPT 4-pole IR3109 OTA Ladder with tanh resonance feedback,
 * BA662-style snappy ADSR, and S&H/Noise LFO. All state in .ram_d2b_cached.
 */
#include "Sh101Timbre.h"

#include <math.h>
#include <string.h>
#include "Common.h"

static constexpr int   kMaxSh101Slots = 4;
static constexpr int   kMaxNoteStack  = 12;
static constexpr float kSh101Sr       = (float)PREENFM_FREQUENCY; // ~47916 Hz
static constexpr float kInvSh101Sr    = 1.0f / kSh101Sr;

struct Sh101NoteEntry {
    uint8_t note;
    uint8_t velocity;
    float   freqHz;
};

struct Sh101Slot {
    int8_t   ownerTimbre;
    uint8_t  active;
    uint8_t  gate;
    uint8_t  envStage;   // 0=idle, 1=atk, 2=dec, 3=rel
    uint8_t  noteCount;
    Sh101NoteEntry stack[kMaxNoteStack];

    // Pitch & Glide
    float    curFreqHz;
    float    targetFreqHz;
    float    hitAccent;   // 0..1 velocity accent
    float    velGain;     // 0.2..1.0 VCA velocity scaling
    float    vcaGateEnv;  // fast 0.35 ms gate envelope for VCA=Gate mode

    // VCO & Sub phases
    float    oscPhase;
    float    subPhase;
    float    subLp;

    // ADSR & LFO
    float    envVal;
    float    lfoPhase;
    float    lfoVal;
    float    shHold;
    float    driftPhase;
    float    driftVal;
    uint32_t rng;

    // IR3109 4-pole ZDF/TPT ladder states
    float    s0, s1, s2, s3;
    float    smCutHz;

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

static inline float tanhFast(float x) {
    if (x < -3.0f) return -1.0f;
    if (x >  3.0f) return  1.0f;
    float x2 = x * x;
    return x * (27.0f + x2) / (27.0f + 9.0f * x2);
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
    // Bhaskara/parabolic fast sin for LFO & thermal drift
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
    p.val[SH101_P_SUB_MODE]   = 0;   // -1 Oct Square
    p.val[SH101_P_NOISE]      = 0;

    p.val[SH101_P_CUTOFF]     = 48;
    p.val[SH101_P_RESO]       = 56;
    p.val[SH101_P_ENV_MOD]    = 76;
    p.val[SH101_P_LFO_MOD]    = 0;
    p.val[SH101_P_KEYTRACK]   = 80;
    p.val[SH101_P_DRIVE]      = 24;

    p.val[SH101_P_ATTACK]     = 0;   // ~0.3 ms snappy click
    p.val[SH101_P_DECAY]      = 46;
    p.val[SH101_P_SUSTAIN]    = 28;
    p.val[SH101_P_RELEASE]    = 30;
    p.val[SH101_P_VCA_MODE]   = 0;   // Env
    p.val[SH101_P_VEL_ACCENT] = 64;

    p.val[SH101_P_LFO_RATE]   = 44;
    p.val[SH101_P_LFO_WAVE]   = 0;   // Tri
    p.val[SH101_P_LFO_PITCH]  = 0;
    p.val[SH101_P_LFO_PWM]    = 24;
    p.val[SH101_P_GLIDE]      = 0;
    p.val[SH101_P_VOLUME]     = 100;
}

static void clearSlot(Sh101Slot &s, int8_t owner) {
    memset(&s, 0, sizeof(s));
    s.ownerTimbre  = owner;
    s.curFreqHz    = 110.0f;
    s.targetFreqHz = 110.0f;
    s.smCutHz      = 800.0f;
    s.rng          = 0x13572468u + (uint32_t)(owner + 1) * 977u;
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
        if (!sh101Slots[i].active) {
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
    s.gate = 0u;
    if (s.envStage != 0u) s.envStage = 3u;
}

void sh101NoteOn(int timbre, uint8_t note, uint8_t velocity) {
    sh101NoteOnFreq(timbre, note, velocity, 0.0f);
}

void sh101NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz) {
    if (velocity == 0u) {
        sh101NoteOff(timbre, note);
        return;
    }
    Sh101Slot *sp = acquireSlot(timbre);
    if (sp == nullptr) return;
    Sh101Slot &s = *sp;

    uint8_t n7 = (uint8_t)(note & 0x7Fu);
    float freqHz = (scalaFreqHz > 0.0f)
                 ? clampf(scalaFreqHz, 12.0f, 16000.0f)
                 : (440.0f * fastExp2(((float)n7 - 69.0f) * (1.0f / 12.0f)));

    bool legato = (s.noteCount > 0u && s.gate != 0u);

    // Push or move note to top of mono stack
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

    s.targetFreqHz = freqHz;
    if (!legato && s.curFreqHz < 12.0f) {
        s.curFreqHz = freqHz;
    }
    // Snap immediately when Glide == 0
    const Sh101Params &p = sh101Params[timbre];
    float effGlide = clampf((float)p.val[SH101_P_GLIDE] * (1.0f / 127.0f) + s.ccGlide, 0.0f, 1.0f);
    if (effGlide <= 0.005f || (!legato && !s.active)) {
        s.curFreqHz = freqHz;
    }

    float velNorm = (float)(velocity & 0x7Fu) * (1.0f / 127.0f);
    float accAmt  = (float)p.val[SH101_P_VEL_ACCENT] * (1.0f / 127.0f);
    // 303-like accent punch on high velocities (>= 100) + continuous velocity scaling
    float accKick = (velocity >= 100u) ? (0.35f + 0.65f * velNorm) : (velNorm * 0.72f);
    s.hitAccent = accAmt * accKick;
    s.velGain   = (1.0f - accAmt * 0.55f) + accAmt * 0.55f * velNorm;
    if (velocity >= 100u) s.velGain += accAmt * 0.22f;

    s.gate = 1u;
    s.active = 1u;
    if (!legato) {
        // Retrigger ADSR from current envVal (BA662 capacitor behavior, zero click!)
        s.envStage = 1u;
    }
}

void sh101NoteOff(int timbre, uint8_t note) {
    if (!sh101Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    int8_t idx = sh101TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxSh101Slots || sh101Slots[idx].ownerTimbre != timbre) return;
    Sh101Slot &s = sh101Slots[idx];
    uint8_t n7 = (uint8_t)(note & 0x7Fu);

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
        // Legato slide back to previous held note
        const Sh101NoteEntry &top = s.stack[s.noteCount - 1];
        s.targetFreqHz = top.freqHz;
        const Sh101Params &p = sh101Params[timbre];
        float effGlide = clampf((float)p.val[SH101_P_GLIDE] * (1.0f / 127.0f) + s.ccGlide, 0.0f, 1.0f);
        if (effGlide <= 0.005f) {
            s.curFreqHz = top.freqHz;
        }
    } else {
        s.gate = 0u;
        if (s.envStage != 0u) {
            s.envStage = 3u;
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
    if (!sh101Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }
    int8_t idx = sh101TimbreSlot[timbre];
    if (idx < 0 || idx >= kMaxSh101Slots || sh101Slots[idx].ownerTimbre != timbre || !sh101Slots[idx].active) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }

    Sh101Slot &s = sh101Slots[idx];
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
        lfoRaw = (s.lfoPhase < 0.5f) ? (4.0f * s.lfoPhase - 1.0f) : (3.0f - 4.0f * s.lfoPhase); // Tri
    } else if (lfoWave == 1u) {
        lfoRaw = (s.lfoPhase < 0.5f) ? 1.0f : -1.0f; // Square
    } else if (lfoWave == 2u) {
        lfoRaw = s.shHold; // Clocked S&H
    } else {
        lfoRaw = s.lfoVal + (nextRandBipolar(s.rng) - s.lfoVal) * 0.25f; // Noise
    }
    s.lfoVal = lfoRaw;

    // Slow thermal cutoff drift (0.18 Hz, +-5 cents)
    s.driftPhase += 0.18f / blocksPerSec;
    if (s.driftPhase >= 1.0f) s.driftPhase -= 1.0f;
    s.driftVal = fastSin01(s.driftPhase) * 0.004f;

    // 2. Glide (exponential pitch slew at block rate)
    float effGlide = clampf((float)p.val[SH101_P_GLIDE] * (1.0f / 127.0f) + s.ccGlide, 0.0f, 1.0f);
    if (effGlide > 0.005f) {
        float glideMs = 4.0f * fastExp2(effGlide * 6.5f); // 4 ms .. 360 ms
        float coeff = 1.0f - expf(-1000.0f / (glideMs * blocksPerSec));
        s.curFreqHz += (s.targetFreqHz - s.curFreqHz) * coeff;
    } else {
        s.curFreqHz = s.targetFreqHz;
    }

    // 3. Pitch + LFO Pitch + PitchBend
    float lfoPitchAmt = (float)p.val[SH101_P_LFO_PITCH] * (1.0f / 127.0f) * 0.55f + s.modWheel * 0.35f;
    float pitchSemis  = s.pitchBend * 2.0f + s.lfoVal * lfoPitchAmt;
    float instFreqHz  = clampf(s.curFreqHz * fastExp2(pitchSemis * (1.0f / 12.0f)), 10.0f, 16000.0f);
    const float dt    = instFreqHz * kInvSh101Sr;
    const float subDt = dt * ((p.val[SH101_P_SUB_MODE] == 0u) ? 0.5f : 0.25f);

    // 4. VCO mixer levels & PWM (clamped [0.06, 0.94])
    const float sawLvl   = (float)p.val[SH101_P_SAW]     * (1.0f / 127.0f) * 0.52f;
    const float pulseLvl = (float)p.val[SH101_P_PULSE]   * (1.0f / 127.0f) * 0.52f;
    const float subLvl   = (float)p.val[SH101_P_SUB_LVL] * (1.0f / 127.0f) * 0.58f;
    const float noiseLvl = (float)p.val[SH101_P_NOISE]   * (1.0f / 127.0f) * 0.38f;
    const float subPw    = (p.val[SH101_P_SUB_MODE] == 2u) ? 0.25f : 0.50f;

    float pwBase = 0.06f + ((float)p.val[SH101_P_PW] * (1.0f / 127.0f)) * 0.88f;
    float lfoPwm = (float)p.val[SH101_P_LFO_PWM] * (1.0f / 127.0f) * 0.38f;
    const float pw = clampf(pwBase + s.lfoVal * lfoPwm + s.ccPw * 0.38f, 0.06f, 0.94f);

    // 5. ADSR coefficients (BA662 snappy curves: min attack ~0.3 ms)
    float atkMs = 0.30f * fastExp2(((float)p.val[SH101_P_ATTACK] * (1.0f / 127.0f)) * 13.0f); // 0.3 ms .. 2.4 s
    float decMs = 8.0f  * fastExp2(((float)p.val[SH101_P_DECAY]  * (1.0f / 127.0f)) * 9.5f);  // 8 ms .. 5.8 s
    float relMs = 8.0f  * fastExp2(((float)p.val[SH101_P_RELEASE]* (1.0f / 127.0f)) * 9.5f);
    const float susLvl = (float)p.val[SH101_P_SUSTAIN] * (1.0f / 127.0f);
    const float atkInc = 1.25f / (atkMs * 0.001f * kSh101Sr); // aims 1.25 -> snappy analog curve
    const float decMul = msToDecayMul(decMs);
    const float relMul = msToDecayMul(relMs);
    const bool  gateMode = (p.val[SH101_P_VCA_MODE] != 0u);
    const float gateInc  = 1.0f / (0.00035f * kSh101Sr);

    // 6. IR3109 VCF coefficients (computed smoothly per block)
    float cutNorm = (float)p.val[SH101_P_CUTOFF] * (1.0f / 127.0f);
    float baseHz  = 24.0f * fastExp2(cutNorm * 9.3f); // ~24 Hz .. 15 kHz
    float ktrk    = (float)p.val[SH101_P_KEYTRACK] * (1.0f / 127.0f);
    float trackMul = fastExp2(ktrk * log2f(instFreqHz / 261.6256f));
    float envModOct = clampf((float)p.val[SH101_P_ENV_MOD] * (1.0f / 127.0f) + s.ccEnvMod * 0.65f, 0.0f, 1.5f) * 5.2f;
    float lfoCutOct = ((float)p.val[SH101_P_LFO_MOD] * (1.0f / 127.0f) + s.modWheel * 0.35f) * s.lfoVal * 2.5f;
    float accCutOct = s.hitAccent * 1.45f;
    float ccCutOct  = s.ccCut * 3.0f;

    float targetCutHz = clampf(
        baseHz * trackMul * fastExp2(s.envVal * envModOct + lfoCutOct + accCutOct + ccCutOct + s.driftVal),
        18.0f, kSh101Sr * 0.43f);
    s.smCutHz += (targetCutHz - s.smCutHz) * 0.45f;

    float g = tanf(3.14159265f * s.smCutHz * kInvSh101Sr);
    const float G  = g / (1.0f + g);
    const float G2 = G * G;
    const float G3 = G2 * G;
    const float G4 = G2 * G2;

    float resNorm = (float)p.val[SH101_P_RESO] * (1.0f / 127.0f);
    // k = 4.0 is self-oscillation threshold; 4.12 gives musical IR3109 self-oscillation stabilized by tanhFast
    const float k = resNorm * resNorm * 4.12f;
    const float invDenom = 1.0f / (1.0f + k * G4);

    const float drvNorm = (float)p.val[SH101_P_DRIVE] * (1.0f / 127.0f);
    const float drvGain = 1.0f + drvNorm * 2.6f;
    const float volNorm = (float)p.val[SH101_P_VOLUME] * (1.0f / 127.0f);
    const float masterGain = volNorm * volNorm * 1.30f * volumeGain * s.velGain;

    float oscPh = s.oscPhase;
    float subPh = s.subPhase;
    float subLp = s.subLp;
    float env   = s.envVal;
    float vcaG  = s.vcaGateEnv;
    uint8_t stage = s.envStage;
    float s0 = s.s0, s1 = s.s1, s2 = s.s2, s3 = s.s3;
    uint32_t rng = s.rng;

    for (int n = 0; n < BLOCK_SIZE; ++n) {
        // ADSR step
        if (stage == 1u) {
            env += atkInc;
            if (env >= 1.0f) { env = 1.0f; stage = 2u; }
        } else if (stage == 2u) {
            env = susLvl + (env - susLvl) * decMul;
        } else if (stage == 3u) {
            env *= relMul;
            if (env < 0.0003f) { env = 0.0f; stage = 0u; s.active = 0u; }
        }

        if (s.gate != 0u) {
            vcaG += gateInc; if (vcaG > 1.0f) vcaG = 1.0f;
        } else {
            vcaG *= relMul;
        }

        // VCO PolyBLEP
        oscPh += dt;    if (oscPh >= 1.0f) oscPh -= 1.0f;
        subPh += subDt; if (subPh >= 1.0f) subPh -= 1.0f;

        float mix = 0.0f;
        if (sawLvl > 0.002f) {
            float saw = (2.0f * oscPh - 1.0f) - polyBlep(oscPh, dt);
            mix += saw * sawLvl;
        }
        if (pulseLvl > 0.002f) {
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
            subLp += 0.72f * (sub - subLp); // Gentle RC smoothing (~17 kHz)
            mix += subLp * subLvl;
        }
        if (noiseLvl > 0.002f) {
            mix += nextRandBipolar(rng) * noiseLvl;
        }

        // Subtle 2.2% pre-filter Self-FM on filter coefficient G (no tanf/div in audio loop)
        float fmMod = mix * 0.022f;
        // Asymmetric soft mixer saturation before VCF
        mix = tanhFast(mix + 0.045f * mix * mix);

        float Gloc  = clampf(G * (1.0f + fmMod), 0.001f, 0.96f);
        float Gloc2 = Gloc * Gloc;
        float Gloc3 = Gloc2 * Gloc;
        float invD  = invDenom * (1.0f - (4.0f * k * G4) * invDenom * fmMod);

        // ZDF/TPT 4-pole IR3109 Ladder with slightly asymmetric tanhFast in resonance feedback
        float S = Gloc3 * s0 + Gloc2 * s1 + Gloc * s2 + s3;
        float u = (mix - k * tanhFast(S + 0.05f * S * S)) * invD;

        float v0 = (u - s0) * Gloc;  float y0 = v0 + s0; s0 = y0 + v0;
        float v1 = (y0 - s1) * Gloc; float y1 = v1 + s1; s1 = y1 + v1;
        float v2 = (y1 - s2) * Gloc; float y2 = v2 + s2; s2 = y2 + v2;
        float v3 = (y2 - s3) * Gloc; float y3 = v3 + s3; s3 = y3 + v3;

        float vca = gateMode ? vcaG : env;
        float out = y3 * vca;
        if (drvNorm > 0.01f) {
            out = tanhFast(out * drvGain);
        }
        out *= masterGain;

        *outStereo++ = out;
        *outStereo++ = out;
    }

    s.oscPhase = oscPh;
    s.subPhase = subPh;
    s.subLp    = subLp;
    s.envVal   = env;
    s.vcaGateEnv = vcaG;
    s.envStage = stage;
    s.s0 = s0; s.s1 = s1; s.s2 = s2; s.s3 = s3;
    s.rng = rng;

    if (gateMode && s.gate == 0u && vcaG < 0.0003f && stage == 0u) {
        s.active = 0u;
    }
    return s.active;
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
