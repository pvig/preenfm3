/*
 * Tb303Timbre.cpp — TB-303 (Open303 + Devilfish + ProCo RAT) pool for preenfm3-Evo.
 * All synth state lives in .ram_d2 (0 bytes DTCMRAM).
 */
#include "Tb303Timbre.h"

#include <math.h>
#include <string.h>
#include "Common.h"
#include "Tb303Params.h"
#include "drive.h"
#include "open303/rosic_Open303.h"

static constexpr int kMaxTb303Slots = 4;

struct Tb303Slot {
    rosic::Open303 engine;
    drive::Drive   drive;
    double         decayMin;
    double         decayMax;
    float          prevOut;
    int8_t         ownerTimbre;
    uint8_t        active;
    uint8_t        downFactor; // 1 = 48kHz, 2 = 24kHz (/2), 4 = 12kHz (/4)
};

static Tb303Slot   tb303Slots[kMaxTb303Slots] __attribute__((section(".ram_d2b_cached")));
static Tb303Params tb303Params[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d2b_cached")));
static int8_t      tb303TimbreSlot[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d2b_cached")));
static uint8_t     tb303Initialized = 0u; // Zeroed in .bss on boot so tb303Init() always runs

enum Tb303ControlChange {
    TB303_CC_VOLUME    = 7,
    TB303_CC_DRIVE     = 12,
    TB303_CC_DRIVE_MIX = 13,
    TB303_CC_ACCENT    = 16,
    TB303_CC_ENV_MOD   = 70,
    TB303_CC_RESONANCE = 71,
    TB303_CC_CUTOFF    = 74,
    TB303_CC_DECAY     = 75,
};

static inline float clamp01(float v) {
    if (v < 0.0f) return 0.0f;
    if (v > 1.0f) return 1.0f;
    return v;
}

static void initDefaultParams(Tb303Params &p) {
    p.cutoff       = 0.5f;
    p.resonance    = 0.55f;
    p.envMod       = 0.55f;
    p.decay        = 0.45f;
    p.accent       = 0.6f;
    p.volume       = 1.0f;
    p.waveform     = 0.0f; // Saw
    p.tuning       = 0.5f; // 440 Hz
    p.devil        = 0.0f; // Off
    p.normalDecay  = 0.5f;
    p.accentDecay  = 0.5f;
    p.feedbackHpf  = 0.5f;
    p.softAttack   = 0.0f;
    p.slideTime    = 0.3f;
    p.driveModel   = 0.0f; // Soft
    p.drive        = 0.0f;
    p.driveMix     = 1.0f;
    p.oversampling = 1.0f; // 2x
}

static void applyDevilMods(Tb303Slot &slot, const Tb303Params &p) {
    if (p.devil >= 0.5f) {
        slot.decayMin = 30.0;
        slot.decayMax = 3000.0;
        slot.engine.setAmpDecay(linToLin(p.normalDecay, 0.0, 1.0, 30.0, 3000.0));
        slot.engine.setAccentDecay(linToLin(p.accentDecay, 0.0, 1.0, 30.0, 3000.0));
        slot.engine.setFeedbackHighpass(linToExp(p.feedbackHpf, 0.0, 1.0, 350.0, 100.0));
        slot.engine.setNormalAttack(linToExp(p.softAttack, 0.0, 1.0, 0.3, 3000.0));
        slot.engine.setSlideTime(linToLin(p.slideTime, 0.0, 1.0, 2.0, 360.0));
    } else {
        slot.decayMin = 200.0;
        slot.decayMax = 2000.0;
        slot.engine.setAmpDecay(1230.0);
        slot.engine.setAccentDecay(200.0);
        slot.engine.setFeedbackHighpass(150.0);
        slot.engine.setNormalAttack(3.0);
        slot.engine.setSlideTime(60.0);
    }
    slot.engine.setDecay(linToExp(clamp01(p.decay), 0.0, 1.0, slot.decayMin, slot.decayMax));
}

static void applyParamToSlot(Tb303Slot &slot, const Tb303Params &p, int paramId) {
    switch (paramId) {
    case TB303_CUTOFF:
        slot.engine.setCutoff(linToExp(clamp01(p.cutoff), 0.0, 1.0, 314.0, 2394.0));
        break;
    case TB303_RESONANCE:
        slot.engine.setResonance(linToLin(clamp01(p.resonance), 0.0, 1.0, 0.0, 100.0));
        break;
    case TB303_ENV_MOD:
        slot.engine.setEnvMod(linToLin(clamp01(p.envMod), 0.0, 1.0, 0.0, 100.0));
        break;
    case TB303_DECAY:
        slot.engine.setDecay(linToExp(clamp01(p.decay), 0.0, 1.0, slot.decayMin, slot.decayMax));
        break;
    case TB303_ACCENT:
        slot.engine.setAccent(linToLin(clamp01(p.accent), 0.0, 1.0, 0.0, 100.0));
        break;
    case TB303_VOLUME:
        // Keep Open303 internal output at nominal 0 dB so Drive tone is independent of Volume;
        // post-drive audio-taper Volume is applied in tb303RenderBlock().
        slot.engine.setVolume(0.0);
        break;
    case TB303_WAVEFORM:
        slot.engine.setWaveform(p.waveform >= 0.5f ? 1.0 : 0.0);
        break;
    case TB303_TUNING:
        slot.engine.setTuning(linToLin(clamp01(p.tuning), 0.0, 1.0, 400.0, 480.0));
        break;
    case TB303_DEVIL:
    case TB303_NORMAL_DECAY:
    case TB303_ACCENT_DECAY:
    case TB303_FEEDBACK_HPF:
    case TB303_SOFT_ATTACK:
    case TB303_SLIDE_TIME:
        applyDevilMods(slot, p);
        break;
    case TB303_DRIVE_MODEL:
        slot.drive.set_model(p.driveModel >= 0.5f ? 1 : 0);
        break;
    case TB303_DRIVE:
    case TB303_DRIVE_MIX:
        break;
    case TB303_OVERSAMPLING: {
        uint8_t wantDown = (p.oversampling < -1.5f) ? 4u : ((p.oversampling < -0.5f) ? 2u : 1u);
        if (wantDown > 1u) {
            slot.engine.setOversampling(1);
        }
        if (slot.downFactor != wantDown) {
            slot.downFactor = wantDown;
            slot.prevOut = 0.0f;
            double sr = (double) PREENFM_FREQUENCY / (double) wantDown;
            slot.engine.setSampleRate((float) sr);
            slot.drive.prepare(sr);
        }
        if (wantDown == 1u) {
            slot.engine.setOversampling(p.oversampling < 0.5f ? 1 : (p.oversampling < 1.5f ? 2 : 4));
        }
        break;
    }
    default:
        break;
    }
}

static void applyAllParamsToSlot(Tb303Slot &slot, const Tb303Params &p) {
    slot.decayMin = 200.0;
    slot.decayMax = 2000.0;
    for (int id = 0; id < TB303_PARAM_COUNT; ++id) {
        applyParamToSlot(slot, p, id);
    }
}

static Tb303Slot *acquireSlot(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return nullptr;
    if (!tb303Initialized) {
        tb303Init();
    }
    int8_t s = tb303TimbreSlot[timbre];
    if (s >= 0 && s < kMaxTb303Slots && tb303Slots[s].ownerTimbre == timbre) {
        return &tb303Slots[s];
    }
    // Find a free slot or recycle the last slot
    int pick = -1;
    for (int i = 0; i < kMaxTb303Slots; ++i) {
        if (tb303Slots[i].ownerTimbre < 0) {
            pick = i;
            break;
        }
    }
    if (pick < 0) {
        pick = timbre % kMaxTb303Slots;
        int prevOwner = tb303Slots[pick].ownerTimbre;
        if (prevOwner >= 0 && prevOwner < NUMBER_OF_TIMBRES) {
            tb303TimbreSlot[prevOwner] = -1;
        }
    }
    Tb303Slot &slot = tb303Slots[pick];
    slot.ownerTimbre = (int8_t) timbre;
    slot.active = 0u;
    slot.downFactor = 1u;
    slot.prevOut = 0.0f;
    slot.engine.setSampleRate(PREENFM_FREQUENCY);
    slot.engine.allNotesOff();
    slot.drive.prepare((double) PREENFM_FREQUENCY);
    applyAllParamsToSlot(slot, tb303Params[timbre]);
    tb303TimbreSlot[timbre] = (int8_t) pick;
    return &slot;
}

void tb303Init() {
    if (tb303Initialized) return;
    for (int i = 0; i < kMaxTb303Slots; ++i) {
        tb303Slots[i].ownerTimbre = -1;
        tb303Slots[i].active = 0u;
        tb303Slots[i].decayMin = 200.0;
        tb303Slots[i].decayMax = 2000.0;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        initDefaultParams(tb303Params[t]);
        tb303TimbreSlot[t] = -1;
    }
    tb303Initialized = 1u;
}

void tb303Reset(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    if (!tb303Initialized) {
        tb303Init();
    }
    Tb303Slot *slot = acquireSlot(timbre);
    if (slot != nullptr) {
        slot->downFactor = 1u;
        slot->prevOut = 0.0f;
        slot->engine.setSampleRate(PREENFM_FREQUENCY);
        slot->engine.allNotesOff();
        slot->drive.prepare((double) PREENFM_FREQUENCY);
        applyAllParamsToSlot(*slot, tb303Params[timbre]);
        slot->active = 0u;
    }
}

void tb303AllNotesOff(int timbre) {
    if (!tb303Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    int8_t s = tb303TimbreSlot[timbre];
    if (s >= 0 && s < kMaxTb303Slots && tb303Slots[s].ownerTimbre == timbre) {
        tb303Slots[s].engine.allNotesOff();
    }
}

void tb303NoteOn(int timbre, uint8_t note, uint8_t velocity) {
    Tb303Slot *slot = acquireSlot(timbre);
    if (slot == nullptr) return;
    slot->engine.setScaleFrequencies(nullptr);
    slot->engine.noteOn((int)(note & 0x7Fu), (int)(velocity & 0x7Fu), 0.0);
    slot->active = 1u;
}

void tb303NoteOnScale(int timbre, uint8_t note, uint8_t velocity, const float *scaleFreqs) {
    Tb303Slot *slot = acquireSlot(timbre);
    if (slot == nullptr) return;
    slot->engine.setScaleFrequencies(scaleFreqs);
    slot->engine.noteOn((int)(note & 0x7Fu), (int)(velocity & 0x7Fu), 0.0);
    slot->active = 1u;
}

void tb303NoteOff(int timbre, uint8_t note) {
    if (!tb303Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) return;
    int8_t s = tb303TimbreSlot[timbre];
    if (s >= 0 && s < kMaxTb303Slots && tb303Slots[s].ownerTimbre == timbre) {
        tb303Slots[s].engine.noteOn((int)(note & 0x7Fu), 0, 0.0);
    }
}

uint8_t tb303RenderBlock(int timbre, float *outStereo, float volumeGain) {
    if (!tb303Initialized || timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }
    int8_t s = tb303TimbreSlot[timbre];
    if (s < 0 || s >= kMaxTb303Slots || tb303Slots[s].ownerTimbre != timbre || !tb303Slots[s].active) {
        memset(outStereo, 0, sizeof(float) * BLOCK_SIZE * 2);
        return 0u;
    }

    Tb303Slot &slot = tb303Slots[s];
    const Tb303Params &p = tb303Params[timbre];

    const int df = (slot.downFactor == 4u) ? 4 : ((slot.downFactor == 2u) ? 2 : 1);
    const int nSamp = BLOCK_SIZE / df;
    float buf[BLOCK_SIZE];
    float peak = 0.0f;
    for (int i = 0; i < nSamp; ++i) {
        float smp = (float) slot.engine.getSample();
        buf[i] = smp;
        float a = fabsf(smp);
        if (a > peak) peak = a;
    }

    if (p.drive > 0.0f && p.driveMix > 0.0f) {
        slot.drive.process(buf, nSamp, p.drive, p.driveMix);
    }

    // Post-drive audio-taper (quadratic) master volume so 0..100 feels progressive and
    // doesn't alter Drive saturation; 1.35x matches FM/909/FMini headroom cleanly.
    const float v = clamp01(p.volume);
    const float volCurve = v * v;
    const float gain = volumeGain * 1.35f * volCurve;
    if (df == 4) {
        float prev = slot.prevOut;
        for (int i = 0; i < nSamp; ++i) {
            float cur = buf[i] * gain;
            float d = (cur - prev) * 0.25f;
            float s1 = prev + d;
            float s2 = prev + d * 2.0f;
            float s3 = prev + d * 3.0f;
            *outStereo++ = s1;  *outStereo++ = s1;
            *outStereo++ = s2;  *outStereo++ = s2;
            *outStereo++ = s3;  *outStereo++ = s3;
            *outStereo++ = cur; *outStereo++ = cur;
            prev = cur;
        }
        slot.prevOut = prev;
    } else if (df == 2) {
        float prev = slot.prevOut;
        for (int i = 0; i < nSamp; ++i) {
            float cur = buf[i] * gain;
            float mid = 0.5f * (prev + cur);
            *outStereo++ = mid; *outStereo++ = mid;
            *outStereo++ = cur; *outStereo++ = cur;
            prev = cur;
        }
        slot.prevOut = prev;
    } else {
        for (int i = 0; i < BLOCK_SIZE; ++i) {
            float sOut = buf[i] * gain;
            *outStereo++ = sOut;
            *outStereo++ = sOut;
        }
    }

    if (slot.engine.isIdle() && peak <= 1e-5f) {
        slot.prevOut = 0.0f;
        slot.active = 0u;
        return 0u;
    }
    return (peak > 1e-5f) ? 1u : 0u;
}

float tb303GetParam(int timbre, int paramId) {
    if (!tb303Initialized) {
        tb303Init();
    }
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= TB303_PARAM_COUNT) {
        return 0.0f;
    }
    return tb303ParamValue(&tb303Params[timbre], paramId);
}

void tb303SetParam(int timbre, int paramId, float value) {
    if (!tb303Initialized) {
        tb303Init();
    }
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || paramId < 0 || paramId >= TB303_PARAM_COUNT) {
        return;
    }
    tb303SetParamValue(&tb303Params[timbre], paramId, value);
    int8_t s = tb303TimbreSlot[timbre];
    if (s >= 0 && s < kMaxTb303Slots && tb303Slots[s].ownerTimbre == timbre) {
        applyParamToSlot(tb303Slots[s], tb303Params[timbre], paramId);
    }
}

void tb303CopyParamsOut(int timbre, void *dst) {
    if (!tb303Initialized) tb303Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || dst == nullptr) return;
    memcpy(dst, &tb303Params[timbre], sizeof(Tb303Params));
}

void tb303CopyParamsIn(int timbre, const void *src) {
    if (!tb303Initialized) tb303Init();
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES || src == nullptr) return;
    memcpy(&tb303Params[timbre], src, sizeof(Tb303Params));
    int8_t s = tb303TimbreSlot[timbre];
    if (s >= 0 && s < kMaxTb303Slots && tb303Slots[s].ownerTimbre == timbre) {
        applyAllParamsToSlot(tb303Slots[s], tb303Params[timbre]);
    }
}

bool tb303HandleMidiCC(int timbre, uint8_t cc, uint8_t ccValue) {
    int paramId;
    switch (cc) {
    case TB303_CC_CUTOFF:    paramId = TB303_CUTOFF;    break;
    case TB303_CC_RESONANCE: paramId = TB303_RESONANCE; break;
    case TB303_CC_DECAY:     paramId = TB303_DECAY;     break;
    case TB303_CC_ENV_MOD:   paramId = TB303_ENV_MOD;   break;
    case TB303_CC_ACCENT:    paramId = TB303_ACCENT;    break;
    case TB303_CC_VOLUME:    paramId = TB303_VOLUME;    break;
    case TB303_CC_DRIVE:     paramId = TB303_DRIVE;     break;
    case TB303_CC_DRIVE_MIX: paramId = TB303_DRIVE_MIX; break;
    default:
        return false;
    }
    tb303SetParam(timbre, paramId, (float) ccValue * (1.0f / 127.0f));
    return true;
}
