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

// Boss DR-110 4-oscillator inharmonic metallic bank (Hz): 318, 465, 820, 1149
static constexpr float kMetalBaseFreq[4] = {
    318.0f, 465.0f, 820.0f, 1149.0f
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
    // Shared 4-oscillator DR-110 metallic bank + CD4006 S&H noise
    float metalPhase[4];
    float metalNoiseHold;
    uint8_t metalNoiseDiv;
    // Closed Hat, Open Hat, Cymbal
    float chEnv, chMul, chGain;
    float ohEnv, ohMul, ohGain;
    float cyFastEnv, cyFastMul, cySlowEnv, cySlowMul, cyGain;
    D606Svf hatFlt;
    D606Svf cymBp1;
    D606Svf cymBp2;
    // PRNG for snare white noise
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

static void initDefaultParams(Drum606Params &p) {
    p.val[D606_BD_LEVEL]  = 112;
    p.val[D606_BD_TUNE]   = 56;
    p.val[D606_BD_DECAY]  = 58;
    p.val[D606_BD_CLICK]  = 64;

    p.val[D606_SD_LEVEL]  = 104;
    p.val[D606_SD_TUNE]   = 64;
    p.val[D606_SD_DECAY]  = 56;
    p.val[D606_SD_SNAPPY] = 88;

    p.val[D606_LT_LEVEL]  = 96;
    p.val[D606_LT_TUNE]   = 56;
    p.val[D606_LT_DECAY]  = 58;

    p.val[D606_HT_LEVEL]  = 96;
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
    p.val[D606_CY_RESO]   = 56;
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
}

static void clearSlot(D606KitSlot &slot) {
    int8_t owner = slot.ownerTimbre;
    memset(&slot, 0, sizeof(slot));
    slot.ownerTimbre = owner;
    slot.rng = 0x13579BDFu;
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
        slot->tomGain[0] = ((float) p.val[D606_LT_LEVEL] * (1.0f / 127.0f)) * vGain * 0.95f;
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
        slot->tomGain[1] = ((float) p.val[D606_HT_LEVEL] * (1.0f / 127.0f)) * vGain * 0.95f;
        break;
    }
    case 42:
    case 44: { // Closed Hi-Hat (chokes Open Hat with 3 ms fade)
        if (muteMask & (1u << D606_PART_CH)) return;
        slot->chEnv = 1.0f;
        slot->chMul = envDecayMul(25.0f + (float) p.val[D606_CH_DECAY] * (110.0f / 127.0f));
        slot->chGain = ((float) p.val[D606_CH_LEVEL] * (1.0f / 127.0f)) * vGain * 0.72f;
        if (slot->ohEnv > 0.0001f) {
            slot->ohMul = envDecayMul(3.5f);
        }
        break;
    }
    case 46: { // Open Hi-Hat (chokes Closed Hat with 3 ms fade)
        if (muteMask & (1u << D606_PART_OH)) return;
        slot->ohEnv = 1.0f;
        slot->ohMul = envDecayMul(120.0f + (float) p.val[D606_OH_DECAY] * (680.0f / 127.0f));
        slot->ohGain = ((float) p.val[D606_OH_LEVEL] * (1.0f / 127.0f)) * vGain * 0.76f;
        if (slot->chEnv > 0.0001f) {
            slot->chMul = envDecayMul(3.5f);
        }
        break;
    }
    case 49:
    case 51:
    case 57:
    case 59: { // Cymbal (dual-slope metallic shimmer)
        if (muteMask & (1u << D606_PART_CY)) return;
        slot->cyFastEnv = 1.0f;
        slot->cyFastMul = envDecayMul(60.0f); // DR-110 60 ms ping transient
        slot->cySlowEnv = 1.0f;
        slot->cySlowMul = envDecayMul(260.0f + (float) p.val[D606_CY_DECAY] * (1400.0f / 127.0f));
        slot->cyGain = ((float) p.val[D606_CY_LEVEL] * (1.0f / 127.0f)) * vGain * 0.72f;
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

    bool anyMetal = (slot.chEnv > 1e-4f || slot.ohEnv > 1e-4f || slot.cySlowEnv > 1e-4f);
    const bool cpActive = (slot.cpBurstEnv > 1e-4f || slot.cpTailEnv > 1e-4f);
    bool anyActive = anyMetal || cpActive || (slot.bdAmpEnv > 1e-4f) || (slot.sdBodyEnv > 1e-4f)
                     || (slot.sdNoiseEnv > 1e-4f) || (slot.tomAmpEnv[0] > 1e-4f)
                     || (slot.tomAmpEnv[1] > 1e-4f);

    if (!anyActive) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }

    // Block-rate filter coefficients (precomputed once per block, only when active)
    const float metalScale = 0.75f + (float) p.val[D606_KIT_METAL] * (0.55f / 127.0f);
    const float spreadScale = 0.55f + (float) p.val[D606_KIT_SPREAD] * (0.90f / 127.0f);
    float metalInc[4];
    if (anyMetal) {
        const float f0 = kMetalBaseFreq[0];
        const float invF0 = 1.0f / f0;
        const float mFactor = f0 * metalScale * kInvSr;
        for (int m = 0; m < 4; ++m) {
            float ratio = 1.0f + (kMetalBaseFreq[m] * invF0 - 1.0f) * spreadScale;
            metalInc[m] = ratio * mFactor;
        }
    }
    const bool hatActive = (slot.chEnv > 1e-4f || slot.ohEnv > 1e-4f);
    const bool cymActive = (slot.cySlowEnv > 1e-4f);
    const bool sdNoiseActive = (slot.sdNoiseEnv > 1e-4f);

    const bool useOhParams = (slot.ohEnv > slot.chEnv);
    const float hatTone  = (float) p.val[useOhParams ? D606_OH_TONE  : D606_CH_TONE];
    const float hatReso  = (float) p.val[useOhParams ? D606_OH_RESO  : D606_CH_RESO];
    const float hatNoise = 0.55f + (float) p.val[useOhParams ? D606_OH_NOISE : D606_CH_NOISE] * (0.75f / 127.0f);
    const float kHat     = 1.65f - hatReso * (1.20f / 127.0f);

    const float cymReso  = (float) p.val[D606_CY_RESO];
    const float kCym1    = 1.50f - cymReso * (1.10f / 127.0f);
    const float kCym2    = 1.60f - cymReso * (1.15f / 127.0f);
    const float cymHiMix = (float) p.val[D606_CY_MIX] * (1.0f / 127.0f);
    const float cymNoise = 0.55f + (float) p.val[D606_CY_NOISE] * (0.75f / 127.0f);

    // DR-110 Bridged-T band-pass centers: High Metal ~7074 Hz, Low Metal ~3444 Hz at center tone
    D606SvfCoeff cHat  = hatActive     ? makeSvfCoeff(4800.0f + hatTone * (4600.0f / 127.0f), kHat) : D606SvfCoeff{};
    D606SvfCoeff cCym1 = cymActive     ? makeSvfCoeff(2400.0f + (float) p.val[D606_CY_TONE] * (2100.0f / 127.0f), kCym1) : D606SvfCoeff{};
    D606SvfCoeff cCym2 = cymActive     ? makeSvfCoeff(4800.0f + (float) p.val[D606_CY_TONE] * (4600.0f / 127.0f), kCym2) : D606SvfCoeff{};
    D606SvfCoeff cSdHp = sdNoiseActive ? makeSvfCoeff(1400.0f + (float) p.val[D606_SD_SNAPPY] * (1800.0f / 127.0f), 0.9f) : D606SvfCoeff{};
    D606SvfCoeff cCpBp = cpActive      ? makeSvfCoeff(850.0f + (float) p.val[D606_CP_TONE] * (1400.0f / 127.0f), 0.38f) : D606SvfCoeff{};

    const float driveAmt = 1.0f + (float) p.val[D606_KIT_DRIVE] * (2.5f / 127.0f);
    const bool  hasDrive = (driveAmt > 1.01f);
    const float invDrive = hasDrive ? (1.0f / (0.65f + 0.35f * driveAmt)) : 1.0f;
    const float gain     = volumeGain * 2.4f;
    const float sdInc1   = slot.sdFreq1 * kInvSr;
    const float sdInc2   = slot.sdFreq2 * kInvSr;

    float *out = outStereo;
    for (int i = 0; i < BLOCK_SIZE; ++i) {
        float mixL = 0.0f;
        float mixR = 0.0f;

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
                slot.rng = 1664525u * slot.rng + 1013904223u;
                float nz = ((float) ((int32_t) slot.rng >> 16)) * (1.0f / 32768.0f);
                slot.bdClickLp += 0.18f * (nz - slot.bdClickLp);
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
                slot.rng = 1664525u * slot.rng + 1013904223u;
                float wn = ((float) ((int32_t) slot.rng >> 16)) * (1.0f / 32768.0f);
                float lp, bp, hp;
                slot.sdHpf.step(wn, cSdHp, lp, bp, hp);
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
            slot.rng = 1664525u * slot.rng + 1013904223u;
            float wn = ((float) ((int32_t) slot.rng >> 16)) * (1.0f / 32768.0f);
            float lp, bp, hp;
            slot.cpBpf.step(wn, cCpBp, lp, bp, hp);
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

        // 4. Shared 4-oscillator PolyBLEP DR-110 metallic bank + 1/3 white noise -> CH / OH / CY
        if (anyMetal) {
            float metal = 0.0f;
            for (int m = 0; m < 4; ++m) {
                float ph = slot.metalPhase[m] + metalInc[m];
                if (ph >= 1.0f) ph -= 1.0f;
                slot.metalPhase[m] = ph;
                float sq = (ph < 0.5f) ? 0.25f : -0.25f;
                sq += 0.25f * polyBlep(ph, metalInc[m]);
                float ph2 = ph + 0.5f;
                if (ph2 >= 1.0f) ph2 -= 1.0f;
                sq -= 0.25f * polyBlep(ph2, metalInc[m]);
                metal += sq;
            }
            // Gentle CMOS resistor-summing compression
            metal = softClip(metal * 1.45f);
            // CD4006-style S&H noise clocked at 1/3 sample rate (~16 kHz) for sandy grain
            if (slot.metalNoiseDiv == 0u) {
                slot.rng = 1664525u * slot.rng + 1013904223u;
                slot.metalNoiseHold = ((float) ((int32_t) slot.rng >> 16)) * (1.0f / 32768.0f);
                slot.metalNoiseDiv = 2u;
            } else {
                slot.metalNoiseDiv--;
            }
            float mNoise = slot.metalNoiseHold;

            if (slot.chEnv > 1e-4f || slot.ohEnv > 1e-4f) {
                float lp, bp, hp;
                float hatIn = metal * (1.0f - hatNoise * 0.35f) + mNoise * hatNoise;
                slot.hatFlt.step(hatIn, cHat, lp, bp, hp);
                float hatSrc = hp * 0.72f + bp * 0.45f;
                float hatSmp = 0.0f;
                if (slot.chEnv > 1e-4f) {
                    hatSmp += hatSrc * slot.chEnv * slot.chGain;
                    slot.chEnv *= slot.chMul;
                } else {
                    slot.chEnv = 0.0f;
                }
                if (slot.ohEnv > 1e-4f) {
                    hatSmp += hatSrc * slot.ohEnv * slot.ohGain;
                    slot.ohEnv *= slot.ohMul;
                } else {
                    slot.ohEnv = 0.0f;
                }
                mixL += hatSmp * 0.90f;
                mixR += hatSmp * 1.10f;
            }

            if (slot.cySlowEnv > 1e-4f) {
                float lp1, bp1, hp1, lp2, bp2, hp2;
                float cymIn = metal * (1.0f - cymNoise * 0.35f) + mNoise * cymNoise;
                slot.cymBp1.step(cymIn, cCym1, lp1, bp1, hp1);
                slot.cymBp2.step(cymIn, cCym2, lp2, bp2, hp2);
                // DR-110 Cymbal: 60 ms High-Metal ping + 10% tail on High Metal + long Low-Metal body
                float loBand = bp1 * (1.0f - cymHiMix * 0.45f) * slot.cySlowEnv;
                float hiBand = (bp2 * 0.80f + hp2 * 0.45f) * (0.45f + cymHiMix * 0.85f)
                             * (slot.cyFastEnv + 0.10f * slot.cySlowEnv);
                float cySmp = (loBand + hiBand) * slot.cyGain;
                mixL += cySmp * 1.10f;
                mixR += cySmp * 0.90f;
                slot.cyFastEnv *= slot.cyFastMul;
                slot.cySlowEnv *= slot.cySlowMul;
            } else {
                slot.cyFastEnv = 0.0f;
                slot.cySlowEnv = 0.0f;
            }
        }

        if (hasDrive) {
            mixL = softClip(mixL * driveAmt) * invDrive;
            mixR = softClip(mixR * driveAmt) * invDrive;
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
