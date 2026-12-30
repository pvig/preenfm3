/*
 * Sh101Timbre.h — Roland SH-101 mono synthesizer engine for preenfm3-Evo.
 */
#ifndef SYNTH_SH101_SH101TIMBRE_H_
#define SYNTH_SH101_SH101TIMBRE_H_

#include <stdint.h>
#include "Sh101Params.h"

void    sh101Init();
void    sh101Reset(int timbre);
void    sh101AllNotesOff(int timbre);
void    sh101NoteOn(int timbre, uint8_t note, uint8_t velocity, uint8_t maxVoices = 1u);
void    sh101NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz, uint8_t maxVoices = 1u);
void    sh101NoteOff(int timbre, uint8_t note);
void    sh101SetModSource(int timbre, int source, float value);

// Renders BLOCK_SIZE (32) stereo interleaved frames (64 floats) into outStereo.
// Returns 1 if sounding, 0 if idle.
uint8_t sh101RenderBlock(int timbre, float *outStereo, float volumeGain);

uint8_t sh101GetParam(int timbre, int paramId);
void    sh101SetParam(int timbre, int paramId, uint8_t value);
void    sh101CopyParamsOut(int timbre, void *dst);
void    sh101CopyParamsIn(int timbre, const void *src);

bool    sh101HandleMidiCC(int timbre, uint8_t cc, uint8_t ccValue);

#endif /* SYNTH_SH101_SH101TIMBRE_H_ */
