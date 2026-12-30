/*
 * FminiTimbre.cpp — Polyphonic FMini (Felucca-Engines Minimoog VA) adapter for preenfm3-Evo.
 * Track DSP states live in .ram_d1 (via FminiDsp.c), voice tables in .ram_d1 (0 B DTCMRAM).
 */
#include "FminiTimbre.h"

#include <math.h>
#include <string.h>
#include "Common.h"
#include "FminiDsp.h"
#include "FminiParams.h"

static constexpr int kFminiPoolVoices = 12; // Up to 12 polyphonic voices per FMini timbre
static constexpr float kFminiOutputScale = 1.0f / 65536.0f;

struct FminiVoiceMeta {
    int8_t   note;     // 0..127 or -1 if free
    uint8_t  playing;  // 1 if sounding
    uint8_t  released; // 1 if in release stage
    uint32_t age;      // monotonic counter for oldest-voice stealing
};

struct FminiTimbreState {
    FminiParams    params;
    FminiVoiceMeta voices[kFminiPoolVoices];
    uint32_t       ageCounter;
    float          modWheel, pitchBend, ccCut, ccShape, ccLfoRate, ccGlide;
};

static FminiTimbreState fminiState[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d1")));
static uint8_t          fminiInitialized = 0u; // Zeroed in .bss on boot

static void initDefaultParams(FminiParams &p) {
    p.wave  = 0;   // Saw
    p.dtn   = 18;  // Warm detune
    p.mix   = 64;  // Balanced dual osc
    p.nois  = 0;
    p.cut   = 76;
    p.res   = 32;
    p.drv   = 24;
    p.ktr   = 48;
    p.ftype = 0;   // LP
    p.fenv  = 36;  // Classic punchy filter env
    p.atk      = 4;
    p.dec      = 48;
    p.sus      = 72;
    p.rel      = 32;
    p.shape    = 64;
    p.glide    = 0;
    p.lfoRate  = 48;
    p.lfoDepth = 0;
    p.lfoDest  = 2;  // PWM
    p.velCut   = 48;
}

void fminiInit() {
    if (fminiInitialized) return;
    memset(fminiState, 0, sizeof(fminiState));
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        initDefaultParams(fminiState[t].params);
        for (int v = 0; v < kFminiPoolVoices; ++v) {
            fminiState[t].voices[v].note = -1;
        }
        struct track *tr = fminiTrack(t);
        memset(tr, 0, sizeof(int16_t) * 11); // safe init before setParams
        fminiSetParams(tr, (const int16_t *) &fminiState[t].params);
    }
    fminiInitialized = 1u;
}

void fminiReset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!fminiInitialized) fminiInit();
    struct track *tr = fminiTrack(timbre);
    for (int v = 0; v < kFminiPoolVoices; ++v) {
        fminiKillVoice(tr, v);
        fminiState[timbre].voices[v].note = -1;
        fminiState[timbre].voices[v].playing = 0u;
        fminiState[timbre].voices[v].released = 0u;
        fminiState[timbre].voices[v].age = 0u;
    }
    fminiSetParams(tr, (const int16_t *) &fminiState[timbre].params);
}

void fminiAllNotesOff(int timbre) {
    if (!fminiInitialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    struct track *tr = fminiTrack(timbre);
    for (int v = 0; v < kFminiPoolVoices; ++v) {
        if (fminiState[timbre].voices[v].playing) {
            fminiNoteOff(tr, v);
            fminiState[timbre].voices[v].released = 1u;
        }
    }
}

static int fminiPickAndAllocateVoice(int timbre, int8_t key, uint8_t maxVoices) {
    int limit = (int) maxVoices;
    if (limit > kFminiPoolVoices) limit = kFminiPoolVoices;

    FminiTimbreState &st = fminiState[timbre];

    // 1. Reuse voice already playing this exact note
    int pick = -1;
    for (int v = 0; v < limit; ++v) {
        if (st.voices[v].playing && st.voices[v].note == key) {
            pick = v;
            break;
        }
    }
    // 2. Otherwise pick first free voice
    if (pick < 0) {
        for (int v = 0; v < limit; ++v) {
            if (!st.voices[v].playing) {
                pick = v;
                break;
            }
        }
    }
    // 3. Otherwise steal oldest released voice, or oldest active voice
    if (pick < 0) {
        uint32_t bestAge = 0xFFFFFFFFu;
        for (int v = 0; v < limit; ++v) {
            if (st.voices[v].released && st.voices[v].age < bestAge) {
                bestAge = st.voices[v].age;
                pick = v;
            }
        }
        if (pick < 0) {
            bestAge = 0xFFFFFFFFu;
            for (int v = 0; v < limit; ++v) {
                if (st.voices[v].age < bestAge) {
                    bestAge = st.voices[v].age;
                    pick = v;
                }
            }
        }
    }
    if (pick < 0) pick = 0;

    st.voices[pick].note = key;
    st.voices[pick].playing = 1u;
    st.voices[pick].released = 0u;
    st.voices[pick].age = ++st.ageCounter;
    return pick;
}

void fminiNoteOn(int timbre, uint8_t note, uint8_t velocity, uint8_t maxVoices) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || velocity == 0u || maxVoices == 0u) return;
    if (!fminiInitialized) fminiInit();

    int8_t key = (int8_t) (note & 0x7Fu);
    int pick = fminiPickAndAllocateVoice(timbre, key, maxVoices);
    fminiNoteOn(fminiTrack(timbre), pick, (int) key, (int) (velocity & 0x7Fu));
}

void fminiNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, uint8_t maxVoices, float freqHz) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || velocity == 0u || maxVoices == 0u) return;
    if (!fminiInitialized) fminiInit();

    int8_t key = (int8_t) (note & 0x7Fu);
    int pick = fminiPickAndAllocateVoice(timbre, key, maxVoices);
    int pitch16 = (int) key * 16;
    if (freqHz > 0.0f) {
        float p16f = (69.0f + 12.0f * log2f(freqHz * (1.0f / 440.0f))) * 16.0f;
        pitch16 = (int) lroundf(p16f);
        if (pitch16 < 0) pitch16 = 0;
        else if (pitch16 > 2047) pitch16 = 2047;
    }
    fminiNoteOnPitch16(fminiTrack(timbre), pick, (int) key, (int) (velocity & 0x7Fu), pitch16);
}

void fminiNoteOff(int timbre, uint8_t note) {
    if (!fminiInitialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    FminiTimbreState &st = fminiState[timbre];
    int8_t key = (int8_t) (note & 0x7Fu);
    struct track *tr = fminiTrack(timbre);
    for (int v = 0; v < kFminiPoolVoices; ++v) {
        if (st.voices[v].playing && !st.voices[v].released && st.voices[v].note == key) {
            fminiNoteOff(tr, v);
            st.voices[v].released = 1u;
        }
    }
}

uint8_t fminiRenderBlock(int timbre, float *outStereo, float volumeGain) {
    memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
    if (!fminiInitialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        return 0u;
    }

    FminiTimbreState &st = fminiState[timbre];
    struct track *tr = fminiTrack(timbre);
    fminiSetTrackMod(tr, st.modWheel, st.pitchBend, st.ccCut, st.ccShape, st.ccLfoRate, st.ccGlide);
    fminiTickTrackLfo(tr);
    int32_t vBuf[BLOCK_SIZE];
    uint8_t activeCount = 0u;
    // Scale int32 voice output to match FM/303 headroom
    const float scale = kFminiOutputScale * volumeGain * 2.2f;

    for (int v = 0; v < kFminiPoolVoices; ++v) {
        if (!st.voices[v].playing) continue;
        int alive = fminiRenderVoice(tr, v, vBuf, BLOCK_SIZE);
        float *out = outStereo;
        for (int i = 0; i < BLOCK_SIZE; ++i) {
            float smp = (float) vBuf[i] * scale;
            *out++ += smp;
            *out++ += smp;
        }
        if (alive) {
            activeCount++;
        } else {
            st.voices[v].playing = 0u;
            st.voices[v].released = 0u;
            st.voices[v].note = -1;
        }
    }
    return activeCount;
}

int16_t fminiGetParam(int timbre, int paramId) {
    if (!fminiInitialized) fminiInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= FMINI_P_COUNT) {
        return 0;
    }
    return ((const int16_t *) &fminiState[timbre].params)[paramId];
}

void fminiSetParam(int timbre, int paramId, int16_t value) {
    if (!fminiInitialized) fminiInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= FMINI_P_COUNT) {
        return;
    }
    ((int16_t *) &fminiState[timbre].params)[paramId] = value;
    fminiSetParams(fminiTrack(timbre), (const int16_t *) &fminiState[timbre].params);
}

void fminiCopyParamsOut(int timbre, void *dst) {
    if (!fminiInitialized) fminiInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == nullptr) return;
    memcpy(dst, &fminiState[timbre].params, sizeof(FminiParams));
}

static inline int16_t clampI16(int16_t v, int16_t lo, int16_t hi) {
    return (v < lo) ? lo : ((v > hi) ? hi : v);
}

void fminiCopyParamsIn(int timbre, const void *src) {
    if (!fminiInitialized) fminiInit();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == nullptr) return;
    FminiParams &p = fminiState[timbre].params;
    memcpy(&p, src, sizeof(FminiParams));
    p.wave  = clampI16(p.wave,  0, 6);
    p.dtn   = clampI16(p.dtn,   0, 127);
    p.mix   = clampI16(p.mix,   0, 127);
    p.nois  = clampI16(p.nois,  0, 127);
    p.cut   = clampI16(p.cut,   0, 127);
    p.res   = clampI16(p.res,   0, 127);
    p.drv   = clampI16(p.drv,   0, 127);
    p.ktr   = clampI16(p.ktr,   0, 127);
    p.ftype = clampI16(p.ftype, 0, 2);
    p.fenv  = clampI16(p.fenv,  -64, 63);
    p.atk      = clampI16(p.atk,      0, 127);
    p.dec      = clampI16(p.dec,      0, 127);
    p.sus      = clampI16(p.sus,      0, 127);
    p.rel      = clampI16(p.rel,      0, 127);
    p.shape    = clampI16(p.shape,    0, 127);
    p.glide    = clampI16(p.glide,    0, 127);
    p.lfoRate  = clampI16(p.lfoRate,  0, 127);
    p.lfoDepth = clampI16(p.lfoDepth, 0, 127);
    p.lfoDest  = clampI16(p.lfoDest,  0, 4);
    p.velCut   = clampI16(p.velCut,   0, 127);
    fminiSetParams(fminiTrack(timbre), (const int16_t *) &p);
}

bool fminiHandleMidiCC(int timbre, uint8_t cc, uint8_t ccValue) {
    int paramId;
    int16_t val = (int16_t) (ccValue & 0x7Fu);
    switch (cc) {
    case 74: paramId = FMINI_P_CUT;  break;
    case 71: paramId = FMINI_P_RES;  break;
    case 73: paramId = FMINI_P_ATK;  break;
    case 75: paramId = FMINI_P_DEC;  break;
    case 72: paramId = FMINI_P_REL;  break;
    case 12: paramId = FMINI_P_DRV;  break;
    case 70: paramId = FMINI_P_FENV; val = (int16_t) (val - 64); break;
    default:
        return false;
    }
    fminiSetParam(timbre, paramId, val);
    return true;
}

void fminiSetModSource(int timbre, int source, float value) {
    if (!fminiInitialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    FminiTimbreState &st = fminiState[timbre];
    auto clampF = [](float x, float lo, float hi) { return (x < lo) ? lo : ((x > hi) ? hi : x); };
    switch (source) {
    case MATRIX_SOURCE_MODWHEEL:  st.modWheel  = clampF(value, 0.0f, 1.0f);  break;
    case MATRIX_SOURCE_PITCHBEND: st.pitchBend = clampF(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC1:  st.ccCut     = clampF(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC2:  st.ccShape   = clampF(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC3:  st.ccLfoRate = clampF(value, -1.0f, 1.0f); break;
    case MATRIX_SOURCE_USER_CC4:  st.ccGlide   = clampF(value, 0.0f, 1.0f);  break;
    default: break;
    }
}
