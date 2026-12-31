/*
 * Drum606Timbre.cpp — Native 47.9 kHz analog-modeled TR-606 (Drumatix) engine.
 * All DSP state lives in .ram_d2 (0 B DTCMRAM, 0 B ROM samples).
 */
#include "Drum606Timbre.h"

#include <math.h>
#include <string.h>
#include "Common.h"

static constexpr int   kMaxDrum606Kits = 2;
static constexpr float kSr             = (float) PREENFM_FREQUENCY;
static constexpr float kInvSr          = 1.0f / kSr;

extern float sinTable[]; // 2048-entry sine LUT in zero-wait-state DTCMRAM

static inline float fastSin01(float p) {
    return sinTable[((int)(p * 2048.0f)) & 0x7FF];
}

// Zero-divide cubic soft clipper on [-1.5, 1.5] -> [-1, 1]
static inline float softClip(float x) {
    if (x > 1.5f)  return 1.0f;
    if (x < -1.5f) return -1.0f;
    return x * (1.0f - 0.14814815f * x * x);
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

// Boss DR-110 4-oscillator inharmonic metallic bank (Hz), shifted -1 semitone (x 2^(-1/12))
static constexpr float kMetalBaseFreq[4] = {
    300.2f, 438.9f, 774.0f, 1084.5f
};

struct D606SvfCoeff {
    float a1, a2, a3, k;
};

static inline D606SvfCoeff makeSvfCoeff(float fc, float k) {
    if (fc < 60.0f) fc = 60.0f;
    if (fc > kSr * 0.42f) fc = kSr * 0.42f;
    // Fast 5th-order tan(x) approximation (no libm tanf)
    float x = 3.14159265f * fc * kInvSr;
    float x2 = x * x;
    float g = x * (1.0f + x2 * (0.3333333f + x2 * 0.1333333f));
    float a1 = 1.0f / (1.0f + g * (g + k));
    float a2 = g * a1;
    float a3 = g * a2;
    return { a1, a2, a3, k };
}

struct D606Svf {
    float ic1;
    float ic2;
    void reset() { ic1 = 0.0f; ic2 = 0.0f; }
    inline void step(float in, const D606SvfCoeff &c, float &lp, float &bp, float &hp) {
        float v3 = in - ic2;
        float v1 = c.a1 * ic1 + c.a2 * v3;
        float v2 = ic2 + c.a2 * ic1 + c.a3 * v3;
        ic1 = 2.0f * v1 - ic1;
        ic2 = 2.0f * v2 - ic2;
        lp = v2;
        bp = v1;
        hp = in - c.k * v1 - v2;
    }
};

struct D606KitSlot {
    // Bass Drum
    float bdPhase, bdSubPhase, bdAmpEnv, bdAmpMul, bdPitchEnv, bdPitchMul, bdPitchEnv2, bdPitchMul2;
    float bdClickEnv, bdClickMul, bdClickLp, bdBaseFreq, bdGain;
    float bdAtk, bdAtkInc, bdPitchDepth;
    // Snare Drum
    float sdPhase1, sdPhase2, sdBodyEnv, sdBodyMul, sdNoiseEnv, sdNoiseMul, sdFreq1, sdFreq2, sdGain, sdSnappy;
    D606Svf sdHpf;
    // DR-110 Hand Clap (multi-trigger sawtooth bursts + exponential tail)
    float cpBurstEnv, cpBurstMul, cpTailEnv, cpTailMul, cpGain;
    float cpTimer, cpPeriod;
    uint8_t cpPulseLeft;
    D606Svf cpBpf;
    // Low Tom & High Tom
    float tomPhase[2], tomAmpEnv[2], tomAmpMul[2], tomPitchEnv[2], tomPitchMul[2], tomBaseFreq[2], tomGain[2];
    // Shared 4-oscillator DR-110 metallic bank (318, 465, 820, 1149 Hz)
    float metalPhase[4];
    // Shared Closed/Open Hat circuit & Cymbal (2x RC HPF + Bridged-T + post-filter Swing-BJT VCA)
    float hatEnv, hatMul, hatGain, hatHpLp1, hatHpLp2;
    uint8_t hatIsOh;
    float cyFastEnv, cyFastMul, cySlowEnv, cySlowMul, cyGain, cyHpLp1, cyHpLp2, cyOutHpLp;
    float cySparkEnv, cySparkMul, cyBodyAtk;
    D606Svf hatFlt;
    D606Svf cymBp1;
    D606Svf cymBp2;
    // Analog Drum Bus Drive states (~110 Hz bass-preserving split + DC block + ~11 kHz air smooth)
    float busLowL, busLowR;
    float busLpL, busLpR;
    float busDcL, busDcR;
    // Shared 18-stage CD4006 1-bit LFSR state (feeds BD click, SD, CP, CH, OH, CY)
    uint32_t rng;
    int8_t   ownerTimbre;
};

static D606KitSlot   d606Pool[kMaxDrum606Kits] __attribute__((section(".ram_d2b_cached")));
static Drum606Params d606Params[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d2b_cached")));
static uint8_t       d606MuteMask[NUMBER_OF_TIMBRES]; // Bit p=1 -> part muted
static int8_t        d606TimbreSlot[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d2b_cached")));
static uint8_t       d606Initialized = 0u; // Zeroed in .bss on boot

static inline float envDecayMul(float ms) {
    // 60 dB decay (~e^-6.9) over ms milliseconds
    float samples = ms * (kSr * 0.001f);
    if (samples < 16.0f) samples = 16.0f;
    return expf(-6.907755f / samples);
}

// Boss DR-110 shared 18-stage CMOS LFSR (CD4006 + XOR feedback, maximal period 2^18 - 1 = 262,143).
// Clocked twice per sample (~95.8 kHz, matching DR-110's ~80 kHz shift clock) with 1-bit rail-to-rail output.
static inline float stepDr110Lfsr(uint32_t &lfsr) {
    uint32_t s = lfsr & 0x3FFFFu;
    if (unlikely(s == 0u)) s = 0x2ACE1u;
    uint32_t b0 = ((s >> 17) ^ (s >> 10)) & 1u;
    s = ((s << 1) | b0) & 0x3FFFFu;
    uint32_t b1 = ((s >> 17) ^ (s >> 10)) & 1u;
    s = ((s << 1) | b1) & 0x3FFFFu;
    lfsr = s;
    return (b1 != 0u) ? 0.58f : -0.58f;
}

static void initDefaultParams(Drum606Params &p) {
    p.val[D606_BD_LEVEL]  = 112;
    p.val[D606_BD_TUNE]   = 56;
    p.val[D606_BD_DECAY]  = 58;
    p.val[D606_BD_CLICK]  = 64;

    p.val[D606_SD_LEVEL]  = 104;
    p.val[D606_SD_TUNE]   = 64;
    p.val[D606_SD_DECAY]  = 56;
    p.val[D606_SD_SNAPPY] = 88;

    p.val[D606_LT_LEVEL]  = 84;
    p.val[D606_LT_TUNE]   = 56;
    p.val[D606_LT_DECAY]  = 58;

    p.val[D606_HT_LEVEL]  = 84;
    p.val[D606_HT_TUNE]   = 72;
    p.val[D606_HT_DECAY]  = 52;

    p.val[D606_CH_LEVEL]  = 88;
    p.val[D606_CH_DECAY]  = 40;
    p.val[D606_CH_TONE]   = 82;
    p.val[D606_CH_RESO]   = 48;
    p.val[D606_CH_NOISE]  = 16;

    p.val[D606_OH_LEVEL]  = 90;
    p.val[D606_OH_DECAY]  = 72;
    p.val[D606_OH_TONE]   = 82;
    p.val[D606_OH_RESO]   = 48;
    p.val[D606_OH_NOISE]  = 16;

    p.val[D606_CY_LEVEL]  = 86;
    p.val[D606_CY_DECAY]  = 84;
    p.val[D606_CY_TONE]   = 76;
    p.val[D606_CY_RESO]   = 64; // Bipolar Impact: 0=Spark/Ping, 64=DR-110 default, 127=Swell
    p.val[D606_CY_MIX]    = 68;
    p.val[D606_CY_NOISE]  = 14;

    p.val[D606_KIT_ACCENT] = 96;
    p.val[D606_KIT_METAL]  = 64;
    p.val[D606_KIT_DRIVE]  = 24;
    p.val[D606_KIT_SPREAD] = 64;

    p.val[D606_CP_LEVEL]  = 104;
    p.val[D606_CP_TONE]   = 64;
    p.val[D606_CP_DECAY]  = 56;
    p.val[D606_CP_SPREAD] = 56;

    p.val[D606_KIT_BALANCE] = 64;
}

static void clearSlot(D606KitSlot &slot) {
    int8_t owner = slot.ownerTimbre;
    memset(&slot, 0, sizeof(slot));
    slot.ownerTimbre = owner;
    slot.rng = 0x2ACE1u;
}

static D606KitSlot *acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return nullptr;
    if (!d606Initialized) drum606Init();

    int8_t s = d606TimbreSlot[timbre];
    if (s >= 0 && s < kMaxDrum606Kits && d606Pool[s].ownerTimbre == timbre) {
        return &d606Pool[s];
    }
    int pick = -1;
    for (int i = 0; i < kMaxDrum606Kits; ++i) {
        if (d606Pool[i].ownerTimbre < 0) {
            pick = i;
            break;
        }
    }
    if (pick < 0) {
        pick = timbre % kMaxDrum606Kits;
        int prev = d606Pool[pick].ownerTimbre;
        if (prev >= 0 && prev < NUMBER_OF_TIMBRES) {
            d606TimbreSlot[prev] = -1;
        }
    }
    d606Pool[pick].ownerTimbre = (int8_t) timbre;
    clearSlot(d606Pool[pick]);
    d606TimbreSlot[timbre] = (int8_t) pick;
    return &d606Pool[pick];
}

void drum606Init() {
    if (d606Initialized) return;
    for (int i = 0; i < kMaxDrum606Kits; ++i) {
        d606Pool[i].ownerTimbre = -1;
        clearSlot(d606Pool[i]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        initDefaultParams(d606Params[t]);
        d606TimbreSlot[t] = -1;
    }
    d606Initialized = 1u;
}

void drum606Reset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!d606Initialized) drum606Init();
    d606MuteMask[timbre] = 0u;
    D606KitSlot *slot = acquireSlot(timbre);
    if (slot != nullptr) {
        clearSlot(*slot);
    }
}

bool drum606IsPartEnabled(int timbre, int part) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || part < 0 || part >= D606_PART_COUNT) return false;
    return (d606MuteMask[timbre] & (uint8_t) (1u << part)) == 0u;
}

void drum606SetPartEnabled(int timbre, int part, bool enabled) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || part < 0 || part >= D606_PART_COUNT) return;
    if (enabled) {
        d606MuteMask[timbre] &= (uint8_t) ~(1u << part);
    } else {
        d606MuteMask[timbre] |= (uint8_t) (1u << part);
    }
}

void drum606SetAllPartsEnabled(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    d606MuteMask[timbre] = 0u;
}

void drum606NoteOn(int timbre, uint8_t note, uint8_t velocity) {
    drum606NoteOnFreq(timbre, note, velocity, 0.0f);
}

void drum606NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || velocity == 0u) return;
    D606KitSlot *slot = acquireSlot(timbre);
    if (slot == nullptr) return;

    const uint8_t n7 = (uint8_t) (note & 0x7Fu);
    float scalaMul = 1.0f;
    if (scalaFreqHz > 0.0f) {
        float equalHz = 440.0f * exp2f(((float) n7 - 69.0f) * (1.0f / 12.0f));
        scalaMul = scalaFreqHz / equalHz;
        if (scalaMul < 0.25f) scalaMul = 0.25f;
        else if (scalaMul > 4.0f) scalaMul = 4.0f;
    }

    const Drum606Params &p = d606Params[timbre];
    const float accentAmt = (float) p.val[D606_KIT_ACCENT] * (1.0f / 127.0f);
    const float velNorm = (float) (velocity & 0x7Fu) * (1.0f / 127.0f);
    const float vGain = (1.0f - accentAmt * 0.65f) + accentAmt * 0.65f * velNorm;

    const uint8_t muteMask = d606MuteMask[timbre];

    switch (n7) {
    case 35:
    case 36: { // Bass Drum
        if (muteMask & (1u << D606_PART_BD)) return;
        const float clickN = (float) p.val[D606_BD_CLICK] * (1.0f / 127.0f);
        // Keep phase continuous on retrigger while still ringing (avoids a hard step)
        if (slot->bdAmpEnv < 0.02f) {
            slot->bdPhase = 0.0f;
            slot->bdSubPhase = 0.0f;
            slot->bdAtk = 0.0f;
            slot->bdClickLp = 0.0f;
        } else {
            slot->bdAtk *= 0.5f;
        }
        // Click=0 -> ~3 ms soft attack, Click=127 -> instant attack
        slot->bdAtkInc = 1.0f / (1.0f + (1.0f - clickN) * 0.003f * 47916.0f);
        // Click also controls pitch-envelope punch depth (soft thump .. sharp knock)
        slot->bdPitchDepth = 1.1f + 2.3f * clickN;
        slot->bdBaseFreq = (38.0f + (float) p.val[D606_BD_TUNE] * (48.0f / 127.0f)) * scalaMul;
        slot->bdAmpEnv = 1.0f;
        slot->bdAmpMul = envDecayMul(80.0f + (float) p.val[D606_BD_DECAY] * (460.0f / 127.0f));
        slot->bdPitchEnv = 1.0f;
        slot->bdPitchMul = envDecayMul(5.5f);
        slot->bdPitchEnv2 = 1.0f;
        slot->bdPitchMul2 = envDecayMul(24.0f);
        slot->bdClickEnv = 0.25f + 0.75f * clickN;
        slot->bdClickMul = envDecayMul(2.2f + clickN * 3.5f);
        slot->bdGain = ((float) p.val[D606_BD_LEVEL] * (1.0f / 127.0f)) * vGain * 1.05f;
        break;
    }
    case 38:
    case 40: { // Snare Drum
        if (muteMask & (1u << D606_PART_SD)) return;
        slot->sdPhase1 = 0.0f;
        slot->sdPhase2 = 0.0f;
        float tuneMul = (0.72f + (float) p.val[D606_SD_TUNE] * (0.65f / 127.0f)) * scalaMul;
        slot->sdFreq1 = 185.0f * tuneMul;
        slot->sdFreq2 = 335.0f * tuneMul;
        slot->sdBodyEnv = 1.0f;
        slot->sdBodyMul = envDecayMul(75.0f + (float) p.val[D606_SD_DECAY] * (160.0f / 127.0f));
        slot->sdNoiseEnv = 1.0f;
        slot->sdNoiseMul = envDecayMul(90.0f + (float) p.val[D606_SD_DECAY] * (320.0f / 127.0f));
        slot->sdSnappy = (float) p.val[D606_SD_SNAPPY] * (1.0f / 127.0f);
        slot->sdGain = ((float) p.val[D606_SD_LEVEL] * (1.0f / 127.0f)) * vGain * 0.95f;
        break;
    }
    case 39: { // DR-110 Hand Clap (3-4 sawtooth bursts + exponential reverb tail)
        if (muteMask & (1u << D606_PART_SD)) return;
        slot->cpBurstEnv  = 1.0f;
        slot->cpBurstMul  = envDecayMul(18.0f);
        slot->cpTailEnv   = 0.0f;
        slot->cpTailMul   = envDecayMul(90.0f + (float) p.val[D606_CP_DECAY] * (360.0f / 127.0f));
        float spreadMs    = 7.5f + (float) p.val[D606_CP_SPREAD] * (8.5f / 127.0f);
        slot->cpPeriod    = spreadMs * (kSr * 0.001f);
        slot->cpTimer     = 0.0f;
        slot->cpPulseLeft = 3u;
        slot->cpGain      = ((float) p.val[D606_CP_LEVEL] * (1.0f / 127.0f)) * vGain * 1.15f;
        break;
    }
    case 41:
    case 43:
    case 45: { // Low Tom
        if (muteMask & (1u << D606_PART_LT)) return;
        slot->tomPhase[0] = 0.0f;
        slot->tomBaseFreq[0] = (75.0f + (float) p.val[D606_LT_TUNE] * (55.0f / 127.0f)) * scalaMul;
        slot->tomAmpEnv[0] = 1.0f;
        slot->tomAmpMul[0] = envDecayMul(95.0f + (float) p.val[D606_LT_DECAY] * (360.0f / 127.0f));
        slot->tomPitchEnv[0] = 1.0f;
        slot->tomPitchMul[0] = envDecayMul(42.0f);
        slot->tomGain[0] = ((float) p.val[D606_LT_LEVEL] * (1.0f / 127.0f)) * vGain * 0.56f;
        break;
    }
    case 47:
    case 48:
    case 50: { // High Tom
        if (muteMask & (1u << D606_PART_HT)) return;
        slot->tomPhase[1] = 0.0f;
        slot->tomBaseFreq[1] = (125.0f + (float) p.val[D606_HT_TUNE] * (95.0f / 127.0f)) * scalaMul;
        slot->tomAmpEnv[1] = 1.0f;
        slot->tomAmpMul[1] = envDecayMul(85.0f + (float) p.val[D606_HT_DECAY] * (300.0f / 127.0f));
        slot->tomPitchEnv[1] = 1.0f;
        slot->tomPitchMul[1] = envDecayMul(35.0f);
        slot->tomGain[1] = ((float) p.val[D606_HT_LEVEL] * (1.0f / 127.0f)) * vGain * 0.56f;
        break;
    }
    case 42:
    case 44: { // Closed Hi-Hat (discharges shared DR-110 CH/OH envelope capacitor)
        if (muteMask & (1u << D606_PART_CH)) return;
        slot->hatIsOh = 0u;
        slot->hatEnv  = 1.0f;
        slot->hatMul  = envDecayMul(26.0f + (float) p.val[D606_CH_DECAY] * (105.0f / 127.0f));
        slot->hatGain = ((float) p.val[D606_CH_LEVEL] * (1.0f / 127.0f)) * vGain * 1.32f;
        break;
    }
    case 46: { // Open Hi-Hat (shared DR-110 CH/OH envelope capacitor)
        if (muteMask & (1u << D606_PART_OH)) return;
        slot->hatIsOh = 1u;
        slot->hatEnv  = 1.0f;
        slot->hatMul  = envDecayMul(130.0f + (float) p.val[D606_OH_DECAY] * (680.0f / 127.0f));
        slot->hatGain = ((float) p.val[D606_OH_LEVEL] * (1.0f / 127.0f)) * vGain * 1.38f;
        break;
    }
    case 49:
    case 51:
    case 57:
    case 59: { // Cymbal (DR-110 sharp HF ping/spark surge + dipped body swell + quadratic decay up to ~5.2 s)
        if (muteMask & (1u << D606_PART_CY)) return;
        const float cyDecN = (float) p.val[D606_CY_DECAY] * (1.0f / 127.0f);
        slot->cySparkEnv = 1.0f;
        slot->cySparkMul = envDecayMul(14.0f); // 14 ms ultra-high stick/trigger burst
        slot->cyFastEnv  = 1.0f;
        slot->cyFastMul  = envDecayMul(65.0f); // DR-110 65 ms High-Metal ping transient
        // Momentarily dip ringing low-metal wash on retrigger so the HF strike jumps out cleanly
        slot->cyBodyAtk  = (slot->cySlowEnv > 0.05f) ? 0.18f : 0.0f;
        slot->cySlowEnv  = 1.0f;
        slot->cySlowMul  = envDecayMul(240.0f + 960.0f * cyDecN + 4000.0f * cyDecN * cyDecN);
        slot->cyGain     = ((float) p.val[D606_CY_LEVEL] * (1.0f / 127.0f)) * vGain * 1.05f;
        break;
    }
    default:
        break;
    }
}

uint8_t drum606RenderBlock(int timbre, float *outStereo, float volumeGain) {
    if (!d606Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }
    int8_t s = d606TimbreSlot[timbre];
    if (s < 0 || s >= kMaxDrum606Kits || d606Pool[s].ownerTimbre != timbre) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }

    D606KitSlot &slot = d606Pool[s];
    const Drum606Params &p = d606Params[timbre];

    const float metalScale = 0.75f + (float) p.val[D606_KIT_METAL] * (0.55f / 127.0f);
    const float spreadScale = 0.55f + (float) p.val[D606_KIT_SPREAD] * (0.90f / 127.0f);
    float metalInc[4];
    {
        const float f0 = kMetalBaseFreq[0];
        const float invF0 = 1.0f / f0;
        const float mFactor = f0 * metalScale * kInvSr;
        for (int m = 0; m < 4; ++m) {
            float ratio = 1.0f + (kMetalBaseFreq[m] * invF0 - 1.0f) * spreadScale;
            metalInc[m] = ratio * mFactor;
        }
    }

    bool anyMetal = (slot.hatEnv > 1e-4f || slot.cySlowEnv > 1e-4f);
    if (!anyMetal) {
        // Keep the 4 CMOS square oscillators & 18-bit LFSR free-running between hits (0 audio-rate cost)
        for (int m = 0; m < 4; ++m) {
            float ph = slot.metalPhase[m] + metalInc[m] * (float) BLOCK_SIZE;
            slot.metalPhase[m] = ph - (float) ((int) ph);
        }
        (void) stepDr110Lfsr(slot.rng);
    }

    const bool cpActive = (slot.cpBurstEnv > 1e-4f || slot.cpTailEnv > 1e-4f);
    bool anyActive = anyMetal || cpActive || (slot.bdAmpEnv > 1e-4f) || (slot.sdBodyEnv > 1e-4f)
                     || (slot.sdNoiseEnv > 1e-4f) || (slot.tomAmpEnv[0] > 1e-4f)
                     || (slot.tomAmpEnv[1] > 1e-4f);

    if (!anyActive) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }

    // Block-rate filter coefficients (precomputed once per block, only when active)
    const bool hatActive = (slot.hatEnv > 1e-4f);
    const bool cymActive = (slot.cySlowEnv > 1e-4f);
    const bool sdNoiseActive = (slot.sdNoiseEnv > 1e-4f);

    const bool useOhParams = (slot.hatIsOh != 0u);
    const float hatTone  = (float) p.val[useOhParams ? D606_OH_TONE  : D606_CH_TONE];
    const float hatReso  = (float) p.val[useOhParams ? D606_OH_RESO  : D606_CH_RESO];
    const float hatNoise = 0.55f + (float) p.val[useOhParams ? D606_OH_NOISE : D606_CH_NOISE] * (0.75f / 127.0f);
    // Authentic DR-110 Bridged-T resonance (Q ~ 1.4 .. 5.0, ~2.2 at default Reso=48)
    const float kHat     = 0.72f - hatReso * (0.52f / 127.0f);

    // Fixed DR-110 Bridged-T damping (equivalent to former Reso = 15)
    const float kCym1    = 0.75f;
    const float kCym2    = 0.68f;
    const float cymHiMix = (float) p.val[D606_CY_MIX] * (1.0f / 127.0f);
    const float cymNoise = 0.22f + (float) p.val[D606_CY_NOISE] * (0.75f / 127.0f);

    // Bipolar Cymbal Impact (reuses D606_CY_RESO slot):
    // 0 = sharp Spark/Ping, 64 = exact current DR-110 balance, 127 = smooth Swell
    const float impNorm = ((float) p.val[D606_CY_RESO] - 64.0f) * (1.0f / 63.0f); // -1..+1
    float cySparkScale, cyFastScale, cySwingDrive, cyBodyAtkInc, cyTailScale;
    if (impNorm <= 0.0f) {
        float u = -impNorm; // 0 (mid) -> 1 (max Spark/Ping)
        cySparkScale = 0.95f + 0.85f * u;
        cyFastScale  = 1.15f + 0.55f * u;
        cySwingDrive = 1.50f + 1.15f * u;
        cyBodyAtkInc = 0.0032f + 0.014f * u; // 6.5 ms -> ~1.2 ms
        cyTailScale  = 0.16f;
    } else {
        float u = impNorm; // 0 (mid) -> 1 (max Swell)
        cySparkScale = 0.95f * (1.0f - u);
        cyFastScale  = 1.15f * (1.0f - 0.85f * u);
        cySwingDrive = 1.50f * (1.0f - 0.90f * u);
        // Quadratic swell curve: 6.5 ms -> ~240 ms fade-in on the cymbal body
        float atkMs  = 6.5f + 233.5f * u * u;
        cyBodyAtkInc = 1.0f / (atkMs * (kSr * 0.001f));
        cyTailScale  = 0.16f + 0.24f * u;
    }

    // DR-110 Bridged-T band-pass centers: High Metal ~7074 Hz, Low Metal ~3444 Hz at center tone
    D606SvfCoeff cHat  = hatActive     ? makeSvfCoeff(4800.0f + hatTone * (4600.0f / 127.0f), kHat) : D606SvfCoeff{};
    D606SvfCoeff cCym1 = cymActive     ? makeSvfCoeff(2800.0f + (float) p.val[D606_CY_TONE] * (2200.0f / 127.0f), kCym1) : D606SvfCoeff{};
    D606SvfCoeff cCym2 = cymActive     ? makeSvfCoeff(5000.0f + (float) p.val[D606_CY_TONE] * (4600.0f / 127.0f), kCym2) : D606SvfCoeff{};
    D606SvfCoeff cSdHp = sdNoiseActive ? makeSvfCoeff(1400.0f + (float) p.val[D606_SD_SNAPPY] * (1800.0f / 127.0f), 0.9f) : D606SvfCoeff{};
    D606SvfCoeff cCpBp = cpActive      ? makeSvfCoeff(850.0f + (float) p.val[D606_CP_TONE] * (1400.0f / 127.0f), 0.38f) : D606SvfCoeff{};

    // DR-110 BALANCE pot: 0 = Drums only, 64 = neutral (1.0/1.0), 127 = Metals (Hats/Cymbal) only
    const float balNorm = ((float) p.val[D606_KIT_BALANCE] - 64.0f) * (1.0f / 63.0f);
    float drumBal  = 1.0f;
    float metalBal = 1.0f;
    if (balNorm < 0.0f) {
        drumBal  = 1.0f - 0.45f * balNorm;
        metalBal = 1.0f + balNorm;
        if (metalBal < 0.0f) metalBal = 0.0f;
    } else if (balNorm > 0.0f) {
        metalBal = 1.0f + 0.45f * balNorm;
        drumBal  = 1.0f - balNorm;
        if (drumBal < 0.0f) drumBal = 0.0f;
    }

    const float drvNorm  = (float) p.val[D606_KIT_DRIVE] * (1.0f / 127.0f);
    const float driveAmt = 1.0f + drvNorm * 3.2f; // 1.0x .. 4.2x on >110 Hz bus
    const float lowGlue  = 1.0f + drvNorm * 0.35f; // gentle sub glue only
    const bool  hasDrive = (drvNorm > 0.008f);
    const float invDrive = hasDrive ? (1.0f / (0.68f + 0.32f * driveAmt)) : 1.0f;
    const float lpBlend  = drvNorm * 0.65f; // gentle ~11 kHz smoothing scales with drive
    const float gain     = volumeGain * 2.4f;
    const float sdInc1   = slot.sdFreq1 * kInvSr;
    const float sdInc2   = slot.sdFreq2 * kInvSr;

    const bool needNoise = anyMetal || cpActive || sdNoiseActive || (slot.bdClickEnv > 1e-3f);

    float *out = outStereo;
    for (int i = 0; i < BLOCK_SIZE; ++i) {
        float mixL = 0.0f;
        float mixR = 0.0f;
        // Single shared DR-110 18-stage 1-bit LFSR feeding all percussion noise paths
        const float lfsrNoise = needNoise ? stepDr110Lfsr(slot.rng) : 0.0f;

        // 1. Bass Drum (center)
        if (slot.bdAmpEnv > 1e-4f) {
            float pCurve = 0.65f * slot.bdPitchEnv * slot.bdPitchEnv + 0.35f * slot.bdPitchEnv2;
            float freq = slot.bdBaseFreq * (1.0f + slot.bdPitchDepth * pCurve);
            slot.bdPhase += freq * kInvSr;
            if (slot.bdPhase >= 1.0f) slot.bdPhase -= 1.0f;
            slot.bdSubPhase += slot.bdBaseFreq * kInvSr;
            if (slot.bdSubPhase >= 1.0f) slot.bdSubPhase -= 1.0f;
            float body = fastSin01(slot.bdPhase) * 0.88f + fastSin01(slot.bdSubPhase) * 0.22f;

            // Short LP-filtered noise burst (~1.6 kHz, 2..6 ms) for organic beater attack
            float clickSig = 0.0f;
            if (slot.bdClickEnv > 1e-3f) {
                slot.bdClickLp += 0.18f * (lfsrNoise - slot.bdClickLp);
                clickSig = slot.bdClickLp * slot.bdClickEnv * 0.85f;
                slot.bdClickEnv *= slot.bdClickMul;
            } else {
                slot.bdClickEnv = 0.0f;
            }
            if (slot.bdAtk < 1.0f) {
                slot.bdAtk += slot.bdAtkInc;
                if (slot.bdAtk > 1.0f) slot.bdAtk = 1.0f;
            }
            // Dynamic asymmetric soft-clipping for warm 100-250 Hz punch during attack
            float rawBd = (body * slot.bdAtk + clickSig) * slot.bdAmpEnv;
            float driven = rawBd * (1.25f + 0.45f * slot.bdAmpEnv);
            float smp = softClip(driven + 0.14f * driven * driven) * slot.bdGain;
            mixL += smp;
            mixR += smp;
            slot.bdAmpEnv *= slot.bdAmpMul;
            slot.bdPitchEnv *= slot.bdPitchMul;
            slot.bdPitchEnv2 *= slot.bdPitchMul2;
        } else {
            slot.bdAmpEnv = 0.0f;
        }

        // 2. Snare Drum (center)
        if (slot.sdBodyEnv > 1e-4f || slot.sdNoiseEnv > 1e-4f) {
            float body = 0.0f;
            if (slot.sdBodyEnv > 1e-4f) {
                slot.sdPhase1 += sdInc1;
                if (slot.sdPhase1 >= 1.0f) slot.sdPhase1 -= 1.0f;
                slot.sdPhase2 += sdInc2;
                if (slot.sdPhase2 >= 1.0f) slot.sdPhase2 -= 1.0f;
                body = (fastSin01(slot.sdPhase1) * 0.65f + fastSin01(slot.sdPhase2) * 0.45f) * slot.sdBodyEnv;
                slot.sdBodyEnv *= slot.sdBodyMul;
            } else {
                slot.sdBodyEnv = 0.0f;
            }
            float snap = 0.0f;
            if (slot.sdNoiseEnv > 1e-4f) {
                float lp, bp, hp;
                slot.sdHpf.step(lfsrNoise, cSdHp, lp, bp, hp);
                snap = (hp * 0.65f + bp * 0.45f) * slot.sdNoiseEnv * slot.sdSnappy;
                slot.sdNoiseEnv *= slot.sdNoiseMul;
            } else {
                slot.sdNoiseEnv = 0.0f;
            }
            float smp = (body * 0.7f + snap * 1.1f) * slot.sdGain;
            mixL += smp;
            mixR += smp;
        }

        // 2b. DR-110 Hand Clap
        if (slot.cpBurstEnv > 1e-4f || slot.cpTailEnv > 1e-4f) {
            if (slot.cpPulseLeft > 0u) {
                slot.cpTimer += 1.0f;
                if (slot.cpTimer >= slot.cpPeriod) {
                    slot.cpTimer -= slot.cpPeriod;
                    slot.cpPulseLeft--;
                    slot.cpBurstEnv = 1.0f;
                    if (slot.cpPulseLeft == 0u) {
                        slot.cpTailEnv = 0.65f;
                    }
                }
            }
            float lp, bp, hp;
            slot.cpBpf.step(lfsrNoise, cCpBp, lp, bp, hp);
            float cpEnv = slot.cpBurstEnv * 0.85f + slot.cpTailEnv * 0.65f;
            float smp = bp * cpEnv * slot.cpGain;
            mixL += smp * 0.94f;
            mixR += smp * 1.06f;
            slot.cpBurstEnv *= slot.cpBurstMul;
            slot.cpTailEnv  *= slot.cpTailMul;
            if (slot.cpBurstEnv <= 1e-4f) slot.cpBurstEnv = 0.0f;
            if (slot.cpTailEnv  <= 1e-4f) slot.cpTailEnv  = 0.0f;
        }

        // 3. Low Tom (slightly left) & High Tom (slightly right)
        for (int t = 0; t < 2; ++t) {
            if (slot.tomAmpEnv[t] > 1e-4f) {
                float freq = slot.tomBaseFreq[t] * (1.0f + 0.65f * slot.tomPitchEnv[t]);
                slot.tomPhase[t] += freq * kInvSr;
                if (slot.tomPhase[t] >= 1.0f) slot.tomPhase[t] -= 1.0f;
                float smp = softClip(fastSin01(slot.tomPhase[t]) * 1.2f) * slot.tomAmpEnv[t] * slot.tomGain[t];
                mixL += smp * ((t == 0) ? 1.15f : 0.85f);
                mixR += smp * ((t == 0) ? 0.85f : 1.15f);
                slot.tomAmpEnv[t] *= slot.tomAmpMul[t];
                slot.tomPitchEnv[t] *= slot.tomPitchMul[t];
            } else {
                slot.tomAmpEnv[t] = 0.0f;
            }
        }

        mixL *= drumBal;
        mixR *= drumBal;

        // 4. Shared 4-oscillator PolyBLEP DR-110 metallic bank + CMOS intermod + S&H noise -> CH / OH / CY
        if (anyMetal) {
            float sqOsc[4];
            float metalSum = 0.0f;
            for (int m = 0; m < 4; ++m) {
                float ph = slot.metalPhase[m] + metalInc[m];
                if (ph >= 1.0f) ph -= 1.0f;
                slot.metalPhase[m] = ph;
                float sq = (ph < 0.5f) ? 0.25f : -0.25f;
                sq += 0.25f * polyBlep(ph, metalInc[m]);
                float ph2 = ph + 0.5f;
                if (ph2 >= 1.0f) ph2 -= 1.0f;
                sq -= 0.25f * polyBlep(ph2, metalInc[m]);
                sqOsc[m] = sq;
                metalSum += sq;
            }
            // Non-linear CMOS diode/resistor summing generates dense sum/difference sidebands
            float xmod = (sqOsc[0] * sqOsc[3] + sqOsc[1] * sqOsc[2]) * 2.4f;
            float metal = softClip(metalSum * 1.25f + xmod);
            float mNoise = lfsrNoise;

            if (slot.hatEnv > 1e-4f) {
                float lp, bp, hp;
                float hatIn = metal * (1.0f - hatNoise * 0.35f) + mNoise * hatNoise;
                // Single-BJT pre-filter VCA: Vbe conduction knee + asymmetric transient crunch
                float vca = slot.hatEnv * (0.38f + 0.62f * slot.hatEnv);
                float pre = hatIn * vca;
                float vcaOut = softClip(pre * 1.55f + 0.22f * pre * pre);
                // 2-stage RC coupling HPF (~3.0 kHz): strips square fundamentals & pings Bridged-T
                slot.hatHpLp1 += 0.30f * (vcaOut - slot.hatHpLp1);
                float hp1 = vcaOut - slot.hatHpLp1;
                slot.hatHpLp2 += 0.30f * (hp1 - slot.hatHpLp2);
                float hpCoupled = hp1 - slot.hatHpLp2;
                // High-Metal Bridged-T (~7.07 kHz) excited by pre-filtered VCA burst
                slot.hatFlt.step(hpCoupled, cHat, lp, bp, hp);
                float hatSmp = (bp * 0.82f + hp * 0.52f) * slot.hatGain * metalBal;
                slot.hatEnv *= slot.hatMul;
                mixL += hatSmp * 0.90f;
                mixR += hatSmp * 1.10f;
            } else {
                slot.hatEnv = 0.0f;
            }

            if (slot.cySlowEnv > 1e-4f) {
                float lp1, bp1, hp1, lp2, bp2, hp2;
                float cymIn = metal * (1.0f - cymNoise * 0.30f) + mNoise * cymNoise;
                // 2-stage RC coupling HPF (~3.2 kHz, -12 dB/oct): completely kills 318..1149 Hz fundamentals
                slot.cyHpLp1 += 0.32f * (cymIn - slot.cyHpLp1);
                float chp1 = cymIn - slot.cyHpLp1;
                slot.cyHpLp2 += 0.32f * (chp1 - slot.cyHpLp2);
                float cymHi = chp1 - slot.cyHpLp2;

                if (slot.cyBodyAtk < 1.0f) {
                    slot.cyBodyAtk += cyBodyAtkInc;
                    if (slot.cyBodyAtk > 1.0f) slot.cyBodyAtk = 1.0f;
                }
                // Filter FIRST through Low-Metal (~3.4 kHz) & High-Metal (~7.1 kHz) Bridged-T resonators
                slot.cymBp1.step(cymHi, cCym1, lp1, bp1, hp1);
                slot.cymBp2.step(cymHi, cCym2, lp2, bp2, hp2);

                // Smooth C1-continuous post-filter Swing-BJT VCA on 7.1 kHz Bridged-T band-pass
                float hiRaw = bp2 * 0.92f + hp2 * 0.24f;
                float hiEnv = slot.cyFastEnv * cyFastScale + slot.cySparkEnv * cySparkScale
                            + (cyTailScale * slot.cySlowEnv * slot.cyBodyAtk);
                float swingDrive = 1.0f + cySwingDrive * (slot.cyFastEnv * 0.50f + slot.cySparkEnv);
                float vIn = hiRaw * swingDrive;
                float asym = softClip(vIn + 0.24f * vIn * vIn);
                float hiVcaOut = asym * hiEnv;
                // Output RC coupling capacitor (~3.5 kHz HPF) strips rectified envelope DC thump
                slot.cyOutHpLp += 0.34f * (hiVcaOut - slot.cyOutHpLp);
                float hiBand = (hiVcaOut - slot.cyOutHpLp) * (0.68f + cymHiMix * 0.80f);

                float loBand = (bp1 * 0.52f + hp1 * 0.10f) * (1.0f - cymHiMix * 0.42f) * slot.cySlowEnv * slot.cyBodyAtk;
                float cySmp = (loBand + hiBand) * slot.cyGain * metalBal;
                mixL += cySmp * 1.10f;
                mixR += cySmp * 0.90f;
                slot.cySparkEnv *= slot.cySparkMul;
                slot.cyFastEnv  *= slot.cyFastMul;
                slot.cySlowEnv  *= slot.cySlowMul;
            } else {
                slot.cySparkEnv = 0.0f;
                slot.cyFastEnv  = 0.0f;
                slot.cySlowEnv  = 0.0f;
            }
        }

        if (hasDrive) {
            // Bass-preserving analog Drum Bus Drive:
            // Split ~110 Hz so kick sub stays tight without crushing hats/cymbals
            slot.busLowL += 0.0143f * (mixL - slot.busLowL);
            slot.busLowR += 0.0143f * (mixR - slot.busLowR);
            float hiL = mixL - slot.busLowL;
            float hiR = mixR - slot.busLowR;

            // Gentle glue on sub (<110 Hz)
            float loL = softClip(slot.busLowL * lowGlue);
            float loR = softClip(slot.busLowR * lowGlue);

            // Asymmetric console/tape saturation on >110 Hz (even+odd warmth) + DC block
            float dL = hiL * driveAmt;
            float dR = hiR * driveAmt;
            float satL = softClip(dL + 0.11f * dL * dL) * invDrive;
            float satR = softClip(dR + 0.11f * dR * dR) * invDrive;
            slot.busDcL += 0.0033f * (satL - slot.busDcL);
            slot.busDcR += 0.0033f * (satR - slot.busDcR);
            satL -= slot.busDcL;
            satR -= slot.busDcR;

            float outL = loL + satL;
            float outR = loR + satR;

            // Subtle ~11 kHz post-drive smoothing keeps clipped cymbals silky
            slot.busLpL += 0.59f * (outL - slot.busLpL);
            slot.busLpR += 0.59f * (outR - slot.busLpR);
            mixL = outL + lpBlend * (slot.busLpL - outL);
            mixR = outR + lpBlend * (slot.busLpR - outR);
        }

        *out++ = mixL * gain;
        *out++ = mixR * gain;
    }

    return 1u;
}

uint8_t drum606GetParam(int timbre, int paramId) {
    if (!d606Initialized) drum606Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= D606_PARAM_COUNT) {
        return 0u;
    }
    return d606Params[timbre].val[paramId];
}

void drum606SetParam(int timbre, int paramId, uint8_t value) {
    if (!d606Initialized) drum606Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= D606_PARAM_COUNT) {
        return;
    }
    if (value > 127u) value = 127u;
    d606Params[timbre].val[paramId] = value;
}

void drum606CopyParamsOut(int timbre, void *dst) {
    if (!d606Initialized) drum606Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == nullptr) return;
    memcpy(dst, &d606Params[timbre], sizeof(Drum606Params));
}

void drum606CopyParamsIn(int timbre, const void *src) {
    if (!d606Initialized) drum606Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == nullptr) return;
    memcpy(&d606Params[timbre], src, sizeof(Drum606Params));
}
