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
    uint8_t  harmFollow;           // SeqHarmMode: 0=Off, 1=Scale (default), 2=Chord-Follow live
    uint8_t  sceneFollow;          // 1 = controlled by Scenes S1..S4 (mute/role/arp, default), 0 = independent
    uint8_t  motionSustainActive;
    uint8_t  motionCursorOutOfSync;
    uint8_t  activeSub;            // 0..5 or 0xFF (none)
    int8_t   activeSubTranspose;
    uint8_t  activeSubIndex;
    uint16_t motionLastTimer;
    uint16_t motionNextAction;
    uint16_t activeSubLastUnique;
    uint32_t activeSubStartTick;
    uint32_t phaseOriginTick;      // Per-track phase origin for Track ReSync (0 = global aligned)
    uint8_t  soundingNotes[5];     // Actually emitted MIDI pitches per track
    SeqTrackProfile profile;       // Shared musical DNA (family, pitch range, subIdx) saved in V4
    uint8_t  evolveMode;           // SeqEvolveMode (0=Off, 1..4=Drift, 5..8=Orbit) saved in V4
    uint8_t  evolveMutPct;         // 5..60 (%) mutation intensity saved in V4
    uint8_t  evolveBarCounter;     // Loop-wrap counter (written in ISR)
    volatile uint8_t evolveReqCount; // SPSC lock-free: written ONLY by ISR
    uint8_t  evolveAckCount;       // SPSC lock-free: written ONLY by main loop
    uint8_t  anchorDirty;          // Set on manual Step edit so Orbit recaptures new anchor
    uint8_t  quantGrid;            // Non-destructive grid quantizer: 0=Off, 1=1/4, 2=1/8, 3=1/16, 4=1/32, 5=1/8T, 6=1/16T
    uint8_t  quantStrength;        // 0..100 (%)
    uint8_t  lastPlayedNotes[4];   // Cached last note pitches for beat-4 1-Bar Fill pickup rolls
    uint8_t  lastPlayedVel;
    uint16_t lastHorizonTick;      // 0xFFFF = fresh/resync
    uint16_t loopCount;            // Incremented on each track loop wrap (for 1ST, A:B)
    uint8_t  prevCondResult;       // Last non-ALWAYS condition result (for PRE / !PRE)
    uint8_t  tiedNotes[6];         // Pitches held via TIE/SLIDE awaiting next NoteOn
    uint16_t tiedExpireTicks[6];   // Safety auto-release countdown in absTicks
    uint32_t condRng;              // Fast per-track PRNG for probability conditions
};

// Per-Hyperstep sub-sequence settings (Sub 1..6 backed by seqHead[24..29])
struct SeqSubExtra {
    uint8_t  steps;                // 1..64 sixteenth-note steps
    uint8_t  clockDiv;             // 1..32 clock divider
};

#define SEQ_SCENE_ARP_PARAMS   7

// Global performance scene (56 bytes/scene in .ram_d3)
struct SeqScene {
    uint8_t scalePacked;           // M8 nibble packing: high = root 0..11, low = scaleType 0..9
    int8_t  transpose;             // -24..+24 semitones
    uint8_t swing;                 // 50..75 (%)
    uint8_t velPct;                // 25..150 (%) velocity multiplier
    uint8_t tempoRatio;            // 0=/8, 1=/4, 2=/2, 3=x1, 4=x2
    uint8_t muteMask;              // 6-bit track mute mask (bit t = 1 => track t muted)
    uint8_t roles[NUMBER_OF_TIMBRES]; // Voice Role (cptPart) snapshot for timbres 0..5
    uint8_t hasArp;                // 1 if arp[][] snapshot was captured (Arp in Preset == No)
    uint8_t arp[NUMBER_OF_TIMBRES][SEQ_SCENE_ARP_PARAMS]; // [clock, dir, oct, pat, div, dur, latch]
    uint8_t seqId[NUMBER_OF_TIMBRES]; // Referenced sequence IDs 0..23 (clip sharing across scenes)
    uint8_t valid;                 // 0 = empty, 1 = stored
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
    int8_t            globalTranspose;      // -24..+24 semitones (applied to harmFollow tracks)
    uint8_t           globalSwing;          // 50..75 (%)
    uint8_t           globalVelPct;         // 25..150 (%) global velocity multiplier
    uint8_t           globalTempoRatio;     // 0=/32, 1=/16, 2=/8, 3=/4, 4=/2, 5=x1, 6=x2
    uint8_t           tempoHalfRem;         // Fractional remainder accumulator (0..31) for /2../32
    uint8_t           activeScene;          // 0..SEQ_SCENE_COUNT-1 or 0xFF
    uint8_t           pendingScene;         // 0..SEQ_SCENE_COUNT-1 or 0xFF
    uint8_t           sceneSyncMode;        // 0=Imm, 1=Beat, 2=Bar
    volatile uint8_t  fillActive;           // 1 = 1-Bar Performance Fill armed (auto-clears on next bar)
    uint8_t           muteSyncBar;          // 0 = Immediate Mute, 1 = Bar-quantized Mute Queue
    volatile uint8_t  mutePendingMask;      // 6-bit mask of tracks queued to toggle mute on next bar
    volatile uint8_t  resyncPending;        // 0=none, 1=immediate, 2=bar-quantized (consumed in mainSequencerTic)
    volatile uint8_t  resyncTrackMask;      // 6-bit mask for per-track Track ReSync in mainSequencerTic()
    uint8_t           liveStepRec;          // 1 = Live Legato Step Rec armed on Step screen
    uint8_t           liveStepTrack;        // Track (0..5) armed for Live Step Rec
    uint8_t           liveStepHeldCount;    // Currently held MIDI notes (0..5)
    uint8_t           liveStepHeldNotes[5]; // Currently held MIDI pitches
    uint8_t           liveStepVel;          // Velocity of active held note/chord
    uint8_t           liveStepLastIdx;      // Last written sub-step index (0..255, 0xFF = none)
    uint8_t           liveStepDirty;        // Set when live step rec writes new data (for UI refresh)
    uint16_t          liveStepUid;          // Active unique ID for current legato hold
    uint32_t          liveStepChordTick;    // absTick of last chord-start NoteOn (for chord grouping)
    uint8_t           liveStepRecStep[5];   // Active live step per held note (0..63)
    int8_t            liveStepRecMicro[5];  // Captured microOffset (swing subtracted)
    uint32_t          liveStepRecStartTick[5]; // absTick of NoteOn for gate capture
    uint16_t          seqHead[NUMBER_OF_STEP_SEQUENCES]; // Linked-list head per sequence (0..29)
    uint16_t          seqFreeHead;          // Free-list head inside seqEvents[]
    uint16_t          seqActiveCount;       // Active (non-free) SeqEvent count
    volatile uint8_t  seqZombieDirty;       // Set when any event is flagged zombie for main-loop sweep
    uint8_t           seqPendingHead;       // Active SeqPending list head
    uint8_t           seqPendingFreeHead;   // Free-list head inside seqPending[]
    uint16_t          kitVoiceMute[NUMBER_OF_TIMBRES]; // Per-voice mute mask for kit engines
    int8_t            ctrlAllVelOff;        // Live Control All velocity offset (-64..+63)
    int8_t            ctrlAllGateOff;       // Live Control All gate code offset (-32..+32)
    int8_t            ctrlAllMicroOff;      // Live Control All micro-timing offset (-32..+32)
    int8_t            ctrlAllTrpOff;        // Live Control All transpose offset (-24..+24)
    uint8_t           liveChordActive;      // 1 = Live Chord Conductor latched chord overrides harmGrid
    uint8_t           liveChordHeldCount;   // Currently held notes on conductor track (0..6)
    uint8_t           liveChordHeldNotes[6];// MIDI pitches currently held on conductor track
    uint16_t          liveChordMask;        // 12-bit pitch-class mask of latched live chord (bit 0=C..11=B)
    uint32_t          liveChordLastAttackTick; // absTick of last NoteOn for legato chord grouping
    SeqHarmonicSlot   liveChordSlot;        // Latched live chord (rootMidi + up to 4 pitch tones)
    SeqHarmonicGrid   harmGrid;             // Shared real-time 4-chord progression (32 bytes, saved in V4)
    SeqScene          scenes[SEQ_SCENE_COUNT];
    SeqTrackExtra     tracks[NUMBER_OF_TIMBRES];
    SeqSubExtra       subs[SEQ_SUB_COUNT];
    MotionRecSlot     recSlots[MOTION_MAX_REC_SLOTS];
    MotionPlaySegment playSlots[MOTION_MAX_PLAY_SLOTS];
};

extern SeqMidiAction actions[SEQ_ACTION_SIZE];
extern SeqEvent      seqEvents[SEQ_EVENT_POOL_SIZE];
extern SeqPending    seqPending[SEQ_PENDING_POOL_SIZE];
extern SeqExtraState seqExtra;
extern const uint16_t seqScaleMasks[SEQ_SCALE_COUNT];

uint16_t seqGateCodeToTicks(uint8_t gateCode);
uint8_t  seqTicksToGateCode(uint32_t ticks);
void     seqResetGlobalAndScenes();
void     seqResetLiveStepRec();

#endif /* MIDI_SEQUENCER_INTERNAL_H_ */
