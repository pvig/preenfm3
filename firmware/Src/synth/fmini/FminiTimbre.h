/*
 * FminiTimbre.h — Polyphonic FMini (Felucca-Engines Minimoog VA) adapter for preenfm3-Evo.
 */
#ifndef SYNTH_FMINI_TIMBRE_H_
#define SYNTH_FMINI_TIMBRE_H_

#include <stdint.h>

void fminiInit();
void fminiReset(int timbre);
void fminiAllNotesOff(int timbre);
void fminiNoteOn(int timbre, uint8_t note, uint8_t velocity, uint8_t maxVoices);
void fminiNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, uint8_t maxVoices, float freqHz);
void fminiNoteOff(int timbre, uint8_t note);
void fminiSetModSource(int timbre, int source, float value);

// Renders BLOCK_SIZE (32) stereo interleaved samples into outStereo (64 floats),
// scaled by volumeGain. Returns count of sounding voices.
uint8_t fminiRenderBlock(int timbre, float *outStereo, float volumeGain);

int16_t fminiGetParam(int timbre, int paramId);
void    fminiSetParam(int timbre, int paramId, int16_t value);
void    fminiCopyParamsOut(int timbre, void *dst);
void    fminiCopyParamsIn(int timbre, const void *src);

// Standard MIDI CC control (CC74 Cut, CC71 Res, CC73 Att, CC75 Dec, CC72 Rel, CC12 Drv, CC70 EnvA).
bool fminiHandleMidiCC(int timbre, uint8_t cc, uint8_t ccValue);

#endif /* SYNTH_FMINI_TIMBRE_H_ */
