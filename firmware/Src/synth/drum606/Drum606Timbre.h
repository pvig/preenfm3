/*
 * Drum606Timbre.h — Native 47.9 kHz analog-modeled TR-606 (Drumatix) engine for preenfm3-Evo.
 * 7 classic voices: BD, SD, LT, HT, CH, OH (with 6-osc metallic bank + choke), CY.
 * 0 bytes ROM samples, ~1.2 KB RAM in .ram_d2, 0 B DTCMRAM.
 */
#ifndef SYNTH_DRUM606_TIMBRE_H_
#define SYNTH_DRUM606_TIMBRE_H_

#include <stdint.h>

enum Drum606ParamId {
    D606_BD_LEVEL = 0,
    D606_BD_TUNE,
    D606_BD_DECAY,
    D606_BD_CLICK,

    D606_SD_LEVEL,
    D606_SD_TUNE,
    D606_SD_DECAY,
    D606_SD_SNAPPY,

    D606_LT_LEVEL,
    D606_LT_TUNE,
    D606_LT_DECAY,

    D606_HT_LEVEL,
    D606_HT_TUNE,
    D606_HT_DECAY,

    D606_CH_LEVEL,
    D606_CH_DECAY,
    D606_CH_TONE,
    D606_CH_RESO,
    D606_CH_NOISE,

    D606_OH_LEVEL,
    D606_OH_DECAY,
    D606_OH_TONE,
    D606_OH_RESO,
    D606_OH_NOISE,

    D606_CY_LEVEL,
    D606_CY_DECAY,
    D606_CY_TONE,
    D606_CY_RESO, // Repurposed as bipolar Impact (0=Spark/Ping, 64=DR-110, 127=Swell)
    D606_CY_MIX,
    D606_CY_NOISE,

    D606_KIT_ACCENT,
    D606_KIT_METAL,
    D606_KIT_DRIVE,
    D606_KIT_SPREAD,

    D606_CP_LEVEL,
    D606_CP_TONE,
    D606_CP_DECAY,
    D606_CP_SPREAD,

    D606_KIT_BALANCE,

    D606_PARAM_COUNT
};

struct Drum606Params {
    uint8_t val[D606_PARAM_COUNT]; // 0..127 per parameter (26 bytes)
};

void drum606Init();
void drum606Reset(int timbre);
void drum606NoteOn(int timbre, uint8_t note, uint8_t velocity);
void drum606NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz);

// Renders BLOCK_SIZE (32) stereo interleaved samples into outStereo (64 floats),
// scaled by volumeGain. Returns 1 if active, 0 if silent.
uint8_t drum606RenderBlock(int timbre, float *outStereo, float volumeGain);

uint8_t drum606GetParam(int timbre, int paramId);
void    drum606SetParam(int timbre, int paramId, uint8_t value);
void    drum606CopyParamsOut(int timbre, void *dst);
void    drum606CopyParamsIn(int timbre, const void *src);

enum Drum606Part {
    D606_PART_BD = 0,
    D606_PART_SD,
    D606_PART_LT,
    D606_PART_HT,
    D606_PART_CH,
    D606_PART_OH,
    D606_PART_CY,
    D606_PART_COUNT
};

bool drum606IsPartEnabled(int timbre, int part);
void drum606SetPartEnabled(int timbre, int part, bool enabled);
void drum606SetAllPartsEnabled(int timbre);

#endif /* SYNTH_DRUM606_TIMBRE_H_ */
