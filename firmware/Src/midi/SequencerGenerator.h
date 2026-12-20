/*
 * SequencerGenerator.h — Musical Sequence Generator, Diatonic Mutator,
 * Scene Arc Builder (SEQ_SCENE_RECIPES), and Auto-Evolve (Drift / Orbit).
 *
 * 0 bytes DTCMRAM: all runtime state & Undo/Anchor snapshots live in .ram_d2c.
 * All heavy work runs in the main loop (never inside Audio ISR or SysTick).
 */
#ifndef MIDI_SEQUENCER_GENERATOR_H_
#define MIDI_SEQUENCER_GENERATOR_H_

#include <stdint.h>
#include "Common.h"

class Sequencer;

enum SeqGenTarget {
    SEQ_GEN_TARGET_TRK1 = 0,
    SEQ_GEN_TARGET_TRK2 = 1,
    SEQ_GEN_TARGET_TRK3 = 2,
    SEQ_GEN_TARGET_TRK4 = 3,
    SEQ_GEN_TARGET_TRK5 = 4,
    SEQ_GEN_TARGET_TRK6 = 5,
    SEQ_GEN_TARGET_ALL6 = 6,
    SEQ_GEN_TARGET_SCENES = 7,
    SEQ_GEN_TARGET_ALL_AND_SCENES = 8,
    SEQ_GEN_TARGET_COUNT = 9
};

enum SeqGenTrackStyle {
    SEQ_GEN_STYLE_BASS = 0,
    SEQ_GEN_STYLE_LEAD = 1,
    SEQ_GEN_STYLE_ARP = 2,
    SEQ_GEN_STYLE_CHORD = 3,
    SEQ_GEN_STYLE_AIRY = 4,
    SEQ_GEN_STYLE_ACID = 5,
    SEQ_GEN_STYLE_PERC = 6,
    SEQ_GEN_STYLE_MOTIF = 7,
    SEQ_GEN_STYLE_AUTO = 8,
    SEQ_GEN_TRACK_STYLE_COUNT = 9
};

enum SeqGenEvolveMode {
    SEQ_GEN_EVO_OFF = 0,
    SEQ_GEN_EVO_DRIFT_1B = 1,
    SEQ_GEN_EVO_DRIFT_2B = 2,
    SEQ_GEN_EVO_DRIFT_4B = 3,
    SEQ_GEN_EVO_DRIFT_8B = 4,
    SEQ_GEN_EVO_ORBIT_1B = 5,
    SEQ_GEN_EVO_ORBIT_2B = 6,
    SEQ_GEN_EVO_ORBIT_4B = 7,
    SEQ_GEN_EVO_ORBIT_8B = 8,
    SEQ_GEN_EVO_COUNT = 9
};

// Lifecycle & reset
void seqGenOnEnterMenu(Sequencer *seq, uint8_t currentTrack);
void seqGenResetAll();

// Encoder parameter editing (E1..E6) — returns true if value changed
bool seqGenChangeParam(Sequencer *seq, int encoder, int ticks);

// Button actions (B1..B5)
void seqGenActionGen(Sequencer *seq);
void seqGenActionMutate(Sequencer *seq);
void seqGenActionNotes(Sequencer *seq);
void seqGenActionRhythm(Sequencer *seq);
void seqGenActionUndo(Sequencer *seq);

// Auto-Evolve hooks (ISR-safe trigger -> main loop execution)
void seqGenNotifyTrackLoopWrap(uint8_t track);
bool seqGenProcessPendingEvolutions(Sequencer *seq);

// UI query helpers for FMDisplayMenu
uint8_t     seqGenGetTarget();
const char* seqGenGetTargetLabel(char *buf);
const char* seqGenGetStyleLabel();
uint8_t     seqGenGetDensity();
uint8_t     seqGenGetMutPct();
uint8_t     seqGenGetSpice();
const char* seqGenGetEvolveLabel();
bool        seqGenTargetHasData(Sequencer *seq);
bool        seqGenCanUndo();
bool        seqGenIsUndoSwapped();
bool        seqGenIsTargetSceneMode();
bool        seqGenIsTargetScenesOnly();
bool        seqGenIsAnyEvolveActive();
const char* seqGenGetStatusBadge(Sequencer *seq);
const char* seqGenGetLastActionMsg();
void        seqGenGetScaleLabel(Sequencer *seq, char *buf);
void        seqGenGetPreviewStep(Sequencer *seq, uint8_t stepIdx, uint8_t &velOut, bool &isChordOut);

#endif /* MIDI_SEQUENCER_GENERATOR_H_ */
