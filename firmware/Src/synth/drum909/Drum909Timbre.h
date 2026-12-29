/*
 * Drum909Timbre.h — Per-timbre 9W9 TR-909 drum machine adapter for preenfm3-Evo.
 * All kit DSP states & resampler rings live in .ram_d2 (0 bytes DTCMRAM).
 */
#ifndef SYNTH_DRUM909_TIMBRE_H_
#define SYNTH_DRUM909_TIMBRE_H_

#include <stdint.h>

#define DRUM909_DRUM_COUNT 11
#define DRUM909_MAX_PARAMS 11

struct Drum909Params {
    uint8_t pots[DRUM909_DRUM_COUNT + 1][DRUM909_MAX_PARAMS];
};

void drum909InitAll();
void drum909Reset(int timbre);
void drum909NoteOn(int timbre, uint8_t note, uint8_t velocity);
void drum909NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz);
// Renders BLOCK_SIZE stereo frames into outStereo scaled by gain. Returns 1 if sounding, 0 if silent.
uint8_t drum909RenderBlock(int timbre, float *outStereo, float gain);
bool    drum909HasRevBlock(int timbre);
float*  drum909GetRevBlock();

// Parameter accessors (for Phase 2 editor & preset persistence)
Drum909Params* drum909GetParams(int timbre);
void drum909ApplyParams(int timbre);
void drum909SetParam(int timbre, int voice, int paramIdx, int value);
int  drum909GetParam(int timbre, int voice, int paramIdx);

bool drum909IsPartEnabled(int timbre, int drum);
void drum909SetPartEnabled(int timbre, int drum, bool enabled);

#endif /* SYNTH_DRUM909_TIMBRE_H_ */
