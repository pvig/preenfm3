/*
 * Tb303Timbre.h — TB-303 (Open303 + Devilfish + ProCo RAT) adapter for preenfm3-Evo.
 * Pool of 4 live synth instances in .ram_d2 (0 bytes DTCMRAM), 6-timbre parameter storage.
 */
#ifndef SYNTH_TB303_TIMBRE_H_
#define SYNTH_TB303_TIMBRE_H_

#include <stdint.h>

void tb303Init();
void tb303Reset(int timbre);
void tb303AllNotesOff(int timbre);
void tb303NoteOn(int timbre, uint8_t note, uint8_t velocity);
void tb303NoteOnScale(int timbre, uint8_t note, uint8_t velocity, const float *scaleFreqs);
void tb303NoteOff(int timbre, uint8_t note);

// Renders BLOCK_SIZE (32) stereo interleaved samples into outStereo (64 floats),
// scaled by volumeGain. Returns 1 if active, 0 if silent.
uint8_t tb303RenderBlock(int timbre, float *outStereo, float volumeGain);

float tb303GetParam(int timbre, int paramId);
void  tb303SetParam(int timbre, int paramId, float value);
void  tb303CopyParamsOut(int timbre, void *dst);
void  tb303CopyParamsIn(int timbre, const void *src);

// Standard TB-303 MIDI CC map (CC74 Cutoff, CC71 Reso, CC70 EnvMod, CC75 Decay,
// CC16 Accent, CC7 Volume, CC12 Drive, CC13 DriveMix). Returns true if handled.
bool tb303HandleMidiCC(int timbre, uint8_t cc, uint8_t ccValue);

#endif /* SYNTH_TB303_TIMBRE_H_ */
