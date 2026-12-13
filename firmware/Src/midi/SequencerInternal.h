/*
 * Internal shared state for Sequencer modules (0 bytes DTCMRAM — all buffers live in .ram_d3).
 * Included only by Sequencer*.cpp translation units.
 */
#ifndef MIDI_SEQUENCER_INTERNAL_H_
#define MIDI_SEQUENCER_INTERNAL_H_

#include "Sequencer.h"

#define MOTION_MAX_REC_SLOTS   8
#define MOTION_MAX_PLAY_SLOTS 16
#define MOTION_HYSTERESIS      2
#define MOTION_ABRUPT_DELTA   24
#define MOTION_ABRUPT_TICKS   20
#define MOTION_PLATEAU_TICKS  64
#define MOTION_VOICE_DEBOUNCE_TICKS 32
#define MOTION_CC_SUSTAIN     64

struct MotionRecSlot {
    uint8_t  active;
    uint8_t  instrument;
    uint8_t  cc;
    uint8_t  startVal;
    uint8_t  lastVal;
    uint8_t  peakVal;
    int8_t   dir;        // -1 = falling, 0 = undetermined, +1 = rising
    uint16_t startWhen;
    uint16_t lastWhen;
    uint16_t peakWhen;
    uint16_t startActionIdx;
    float    sumArea;    // Trapezoidal integral of y(t) from startWhen to lastWhen
    float    peakArea;   // Trapezoidal integral of y(t) from startWhen to peakWhen
    uint32_t lastUpdateTick;
};

struct MotionPlaySegment {
    uint8_t  active;
    uint8_t  instrument;
    uint8_t  cc;
    uint8_t  lastSentInt;
    uint16_t startWhen;
    uint16_t duration;
    float    y0;
    float    y1;
    float    ctrl;       // Quadratic Bezier control point c in [0.0f .. 1.0f]
};

// Per-track extra state (grouped AoS for Cortex-M7 cache locality & clean resets)
struct SeqTrackExtra {
    uint8_t  motionSteps;          // 0 = Sync to NoteSteps, 1..64 = independent
    uint8_t  noteClockDiv;         // 1..32 (/1../32)
    uint8_t  motionClockDiv;       // 0 = Sync to noteClockDiv, 1..32 = independent
    uint8_t  keyTransposeEnabled;  // 0/1 per track
    uint8_t  harmFollow;           // 1 = follows global scale/harmony (default), 0 = bypass (drums/perc)
    uint8_t  motionSustainActive;
    uint8_t  motionCursorOutOfSync;
    uint8_t  activeSub;            // 0..5 or 0xFF (none)
    int8_t   activeSubTranspose;
    uint8_t  activeSubIndex;
    uint16_t motionLastTimer;
    uint16_t motionNextAction;
    uint16_t activeSubLastUnique;
    uint32_t activeSubStartTick;
    uint8_t  soundingNotes[5];     // Actually emitted MIDI pitches per track
};

// Per-Hyperstep sub-sequence settings (Sub 1..6 backed by stepNotes[6..11])
struct SeqSubExtra {
    uint8_t  steps;                // 1..64 sixteenth-note steps
    uint8_t  clockDiv;             // 1..32 clock divider
};

// Centralized extra sequencer state placed in .ram_d3 (0 bytes DTCMRAM)
struct SeqExtraState {
    uint32_t          absTick;
    uint32_t          motionTickClock;
    uint8_t           modWheelTargetCC;     // Active CC target for ModWheel capture on CC screen (default 1 = CC_MODWHEEL)
    uint16_t          actionFreeHead;       // Intrusive free-list head inside actions[] (0xFFFF = empty)
    uint16_t          activeActionCount;    // Exact count of live actions in actions[]
    uint8_t           freeListDirty;        // Set on .seq load; lazily rebuilt once actions[] is read from SD
    uint8_t           globalScale;          // 1 byte M8 nibble packing: high nibble = root 0..11, low nibble = scaleType 0..9
    SeqTrackExtra     tracks[NUMBER_OF_TIMBRES];
    SeqSubExtra       subs[SEQ_SUB_COUNT];
    MotionRecSlot     recSlots[MOTION_MAX_REC_SLOTS];
    MotionPlaySegment playSlots[MOTION_MAX_PLAY_SLOTS];
};

extern SeqMidiAction actions[SEQ_ACTION_SIZE];
extern StepSeqValue  stepNotes[NUMBER_OF_STEP_SEQUENCES][256];
extern SeqExtraState seqExtra;

#endif /* MIDI_SEQUENCER_INTERNAL_H_ */
