/*
 * Drum909Timbre.cpp — Per-timbre 9W9 TR-909 drum machine adapter for preenfm3-Evo.
 * All kit DSP states & 44.1 kHz -> PREENFM_FREQUENCY resampler rings live in .ram_d2 (0 B DTCMRAM).
 */
#include "Drum909Timbre.h"

#include <math.h>
#include <string.h>
#include "Common.h"

extern "C" {
#include "drum909.h"
}

static_assert(DRUM909_DRUM_COUNT == DR_NUM, "Drum909Params drum count out of sync");
static_assert(DRUM909_MAX_PARAMS == DR_MAX_PARAMS, "Drum909Params param count out of sync");

static constexpr int kResampleRing   = 128;
static constexpr int kResampleMask   = 127;
static constexpr int kResampleChunk  = 32;
static constexpr int kMaxDrum909Kits = 2; // Up to 2 simultaneous TR-909 timbres (~17 KB in .ram_d2)

struct Drum909KitSlot {
    drum909_t kit;
    float     ringL[kResampleRing];
    float     ringR[kResampleRing];
    float     ringRev[kResampleRing];
    uint32_t  ringHead;
    uint32_t  ringTail;
    float     phase;
    // Analog Drum Bus Drive states (~110 Hz bass-preserving split + DC block + ~11 kHz air smooth)
    float     busLowL, busLowR;
    float     busDcL, busDcR;
    float     busLpL, busLpR;
    int8_t    ownerTimbre; // 0..NUMBER_OF_TIMBRES-1 or -1 if free
};

static inline float d909SoftClip(float x) {
    if (x > 3.0f) return 1.0f;
    if (x < -3.0f) return -1.0f;
    float x2 = x * x;
    return x * (27.0f + x2) / (27.0f + 9.0f * x2);
}

static Drum909KitSlot drum909Pool[kMaxDrum909Kits] __attribute__((section(".ram_d2")));
static Drum909Params  drum909Params[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d2")));
static float          drum909RevStereo[BLOCK_SIZE * 2] __attribute__((section(".ram_d2")));
static uint8_t        drum909RevActive[NUMBER_OF_TIMBRES];
static uint16_t       drum909MuteMask[NUMBER_OF_TIMBRES]; // Bit d=1 -> drum muted
static uint8_t        drum909ParamsInit[NUMBER_OF_TIMBRES]; // Zeroed in .bss on boot

// Standard GM drum map (matches preenfm3 V2 Drum909Engine)
static int gmNoteToDrum(int note) {
    switch (note) {
    case 35:
    case 36: return DR_BD;
    case 38:
    case 40: return DR_SD;
    case 41:
    case 43: return DR_LT;
    case 45:
    case 47: return DR_MT;
    case 48:
    case 50: return DR_HT;
    case 37: return DR_RS;
    case 39: return DR_CP;
    case 42:
    case 44: return DR_CH;
    case 46: return DR_OH;
    case 49:
    case 57: return DR_CR;
    case 51:
    case 59: return DR_RD;
    default: return -1;
    }
}

static void initParamDefaults(int timbre) {
    Drum909Params &p = drum909Params[timbre];
    memset(&p, 0, sizeof(p));
    for (int v = 0; v <= DR_KIT; v++) {
        const int count = drum909_nparams(v);
        for (int i = 0; i < count; i++) {
            p.pots[v][i] = (uint8_t) drum909_param(v, i)->def;
        }
    }
    drum909ParamsInit[timbre] = 1u;
}

static void resetResampler(Drum909KitSlot &slot) {
    slot.ringHead = 0u;
    slot.ringTail = 0u;
    slot.phase = 0.0f;
}

static Drum909KitSlot* findKitForTimbre(int timbre) {
    for (int k = 0; k < kMaxDrum909Kits; k++) {
        if (drum909Pool[k].ownerTimbre == (int8_t) timbre) {
            return &drum909Pool[k];
        }
    }
    return nullptr;
}

static Drum909KitSlot* acquireKitForTimbre(int timbre) {
    Drum909KitSlot *slot = findKitForTimbre(timbre);
    if (slot != nullptr) {
        return slot;
    }
    for (int k = 0; k < kMaxDrum909Kits; k++) {
        if (drum909Pool[k].ownerTimbre < 0) {
            drum909Pool[k].ownerTimbre = (int8_t) timbre;
            return &drum909Pool[k];
        }
    }
    // Reuse last slot if >2 timbres were switched to 909
    drum909Pool[kMaxDrum909Kits - 1].ownerTimbre = (int8_t) timbre;
    return &drum909Pool[kMaxDrum909Kits - 1];
}

void drum909ApplyParams(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    Drum909KitSlot *slot = findKitForTimbre(timbre);
    if (slot == nullptr) return;
    const Drum909Params &p = drum909Params[timbre];
    for (int v = 0; v <= DR_KIT; v++) {
        const int count = drum909_nparams(v);
        for (int i = 0; i < count; i++) {
            drum909_set(&slot->kit, v, i, p.pots[v][i]);
        }
    }
    drum909_pan_settle(&slot->kit);
}

void drum909Reset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!drum909ParamsInit[timbre]) {
        initParamDefaults(timbre);
    }
    drum909MuteMask[timbre] = 0u;
    Drum909KitSlot *slot = acquireKitForTimbre(timbre);
    drum909_init(&slot->kit);
    drum909ApplyParams(timbre);
    resetResampler(*slot);
}

bool drum909IsPartEnabled(int timbre, int drum) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || drum < 0 || drum >= DR_NUM) return false;
    return (drum909MuteMask[timbre] & (uint16_t) (1u << drum)) == 0u;
}

void drum909SetPartEnabled(int timbre, int drum, bool enabled) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || drum < 0 || drum >= DR_NUM) return;
    if (enabled) {
        drum909MuteMask[timbre] &= (uint16_t) ~(1u << drum);
    } else {
        drum909MuteMask[timbre] |= (uint16_t) (1u << drum);
    }
}

void drum909InitAll() {
    for (int k = 0; k < kMaxDrum909Kits; k++) {
        drum909Pool[k].ownerTimbre = -1;
        resetResampler(drum909Pool[k]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        initParamDefaults(t);
    }
}

void drum909NoteOn(int timbre, uint8_t note, uint8_t velocity) {
    drum909NoteOnFreq(timbre, note, velocity, 0.0f);
}

void drum909NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || velocity == 0u) return;
    const uint8_t n7 = (uint8_t) (note & 0x7Fu);
    const int drum = gmNoteToDrum((int) n7);
    if (drum < 0) return;
    if ((drum909MuteMask[timbre] & (uint16_t) (1u << drum)) != 0u) return;
    Drum909KitSlot *slot = findKitForTimbre(timbre);
    if (slot == nullptr) {
        drum909Reset(timbre);
        slot = findKitForTimbre(timbre);
        if (slot == nullptr) return;
    }
    float vel = (float) velocity * (1.0f / 127.0f);
    if (scalaFreqHz > 0.0f) {
        float equalHz = 440.0f * exp2f(((float) n7 - 69.0f) * (1.0f / 12.0f));
        drum909_trigger_tuned(&slot->kit, drum, vel, scalaFreqHz / equalHz);
    } else {
        drum909_trigger(&slot->kit, drum, vel);
    }
}

uint8_t drum909RenderBlock(int timbre, float *outStereo, float gain) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        memset(outStereo, 0, BLOCK_SIZE * 2 * sizeof(float));
        return 0u;
    }
    drum909RevActive[timbre] = 0u;
    Drum909KitSlot *slot = findKitForTimbre(timbre);
    if (slot == nullptr || drum909_active(&slot->kit) == 0) {
        memset(outStereo, 0, BLOCK_SIZE * 2 * sizeof(float));
        return 0u;
    }

    bool anyRev = false;
    for (int v = 0; v < DR_NUM; v++) {
        if (slot->kit.send_rev[v] > 0.0f) {
            anyRev = true;
            break;
        }
    }

    const float step = 44100.0f / (float) PREENFM_FREQUENCY;
    const float lastOffset = slot->phase + (float) (BLOCK_SIZE - 1) * step;
    int need = (int) lastOffset + 2 - (int) (slot->ringHead - slot->ringTail);
    if (need > 0) {
        if (need > 64) need = 64;
        float tmpL[64];
        float tmpR[64];
        float tmpRev[64];
        memset(tmpL, 0, (size_t) need * sizeof(float));
        memset(tmpR, 0, (size_t) need * sizeof(float));
        if (anyRev) {
            memset(tmpRev, 0, (size_t) need * sizeof(float));
        }
        drum909_render_st(&slot->kit, tmpL, tmpR, anyRev ? tmpRev : nullptr, nullptr, need);
        for (int i = 0; i < need; i++) {
            uint32_t idx = slot->ringHead & kResampleMask;
            slot->ringL[idx]   = tmpL[i];
            slot->ringR[idx]   = tmpR[i];
            slot->ringRev[idx] = anyRev ? tmpRev[i] : 0.0f;
            slot->ringHead++;
        }
    }

    float *out = outStereo;
    float *revOut = drum909RevStereo;
    if (anyRev) {
        drum909RevActive[timbre] = 1u;
        for (int o = 0; o < BLOCK_SIZE; o++) {
            const float p = slot->phase + (float) o * step;
            const uint32_t i = (uint32_t) p;
            const float f = p - (float) i;
            const uint32_t i0 = (slot->ringTail + i) & kResampleMask;
            const uint32_t i1 = (slot->ringTail + i + 1u) & kResampleMask;
            const float l0 = slot->ringL[i0],   l1 = slot->ringL[i1];
            const float r0 = slot->ringR[i0],   r1 = slot->ringR[i1];
            const float v0 = slot->ringRev[i0], v1 = slot->ringRev[i1];
            *out++ = (l0 + (l1 - l0) * f) * gain;
            *out++ = (r0 + (r1 - r0) * f) * gain;
            float rv = (v0 + (v1 - v0) * f) * gain;
            *revOut++ = rv;
            *revOut++ = rv;
        }
    } else {
        for (int o = 0; o < BLOCK_SIZE; o++) {
            const float p = slot->phase + (float) o * step;
            const uint32_t i = (uint32_t) p;
            const float f = p - (float) i;
            const uint32_t i0 = (slot->ringTail + i) & kResampleMask;
            const uint32_t i1 = (slot->ringTail + i + 1u) & kResampleMask;
            const float l0 = slot->ringL[i0], l1 = slot->ringL[i1];
            const float r0 = slot->ringR[i0], r1 = slot->ringR[i1];
            *out++ = (l0 + (l1 - l0) * f) * gain;
            *out++ = (r0 + (r1 - r0) * f) * gain;
        }
    }

    const float advance = slot->phase + (float) BLOCK_SIZE * step;
    const uint32_t whole = (uint32_t) advance;
    slot->phase = advance - (float) whole;
    slot->ringTail += whole;

    // Bass-preserving analog Drum Bus Drive (shared architecture with TR-606)
    const uint8_t busDrvRaw = drum909Params[timbre].pots[DR_KIT][2];
    if (busDrvRaw > 0u) {
        const float drvNorm  = (float) busDrvRaw * (1.0f / 127.0f);
        const float driveAmt = 1.0f + drvNorm * 3.2f; // 1.0x .. 4.2x on >110 Hz bus
        const float lowGlue  = 1.0f + drvNorm * 0.35f; // gentle sub glue only
        const float invDrive = 1.0f / (0.68f + 0.32f * driveAmt);
        const float lpBlend  = drvNorm * 0.65f;
        const float invGain  = (gain > 1e-5f) ? (1.0f / gain) : 0.0f;
        float *pOut = outStereo;
        for (int o = 0; o < BLOCK_SIZE; o++) {
            float mixL = pOut[0] * invGain;
            float mixR = pOut[1] * invGain;

            slot->busLowL += 0.0143f * (mixL - slot->busLowL);
            slot->busLowR += 0.0143f * (mixR - slot->busLowR);
            float hiL = mixL - slot->busLowL;
            float hiR = mixR - slot->busLowR;

            float loL = d909SoftClip(slot->busLowL * lowGlue);
            float loR = d909SoftClip(slot->busLowR * lowGlue);

            float dL = hiL * driveAmt;
            float dR = hiR * driveAmt;
            float satL = d909SoftClip(dL + 0.11f * dL * dL) * invDrive;
            float satR = d909SoftClip(dR + 0.11f * dR * dR) * invDrive;
            slot->busDcL += 0.0033f * (satL - slot->busDcL);
            slot->busDcR += 0.0033f * (satR - slot->busDcR);
            satL -= slot->busDcL;
            satR -= slot->busDcR;

            float outL = loL + satL;
            float outR = loR + satR;
            slot->busLpL += 0.59f * (outL - slot->busLpL);
            slot->busLpR += 0.59f * (outR - slot->busLpR);
            pOut[0] = (outL + lpBlend * (slot->busLpL - outL)) * gain;
            pOut[1] = (outR + lpBlend * (slot->busLpR - outR)) * gain;
            pOut += 2;
        }
    }

    return 1u;
}

bool drum909HasRevBlock(int timbre) {
    return (timbre >= 0 && timbre < NUMBER_OF_TIMBRES && drum909RevActive[timbre] != 0u);
}

float* drum909GetRevBlock() {
    return drum909RevStereo;
}

Drum909Params* drum909GetParams(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return nullptr;
    return &drum909Params[timbre];
}

void drum909SetParam(int timbre, int voice, int paramIdx, int value) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (voice < 0 || voice > DR_KIT) return;
    if (paramIdx < 0 || paramIdx >= drum909_nparams(voice)) return;
    const x0x_param_t *desc = drum909_param(voice, paramIdx);
    if (value < 0) value = 0;
    if (value > desc->max) value = desc->max;
    drum909Params[timbre].pots[voice][paramIdx] = (uint8_t) value;
    Drum909KitSlot *slot = findKitForTimbre(timbre);
    if (slot != nullptr) {
        drum909_set(&slot->kit, voice, paramIdx, value);
    }
}

int drum909GetParam(int timbre, int voice, int paramIdx) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return 0;
    if (voice < 0 || voice > DR_KIT) return 0;
    if (paramIdx < 0 || paramIdx >= drum909_nparams(voice)) return 0;
    return (int) drum909Params[timbre].pots[voice][paramIdx];
}
