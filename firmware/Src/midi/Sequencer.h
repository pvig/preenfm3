/*
 * Copyright 2020 Xavier Hosxe
 *
 * Author: Xavier Hosxe (xavier <dot> hosxe (at) g m a i l <dot> com)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
#ifndef MIDI_SEQUENCER_H_
#define MIDI_SEQUENCER_H_


#include <stdint.h>
#include "Common.h"

class Synth;
class FMDisplaySequencer;

#define SEQ_ACTION_SIZE 2048
#define SEQ_TRACK_SEQ_COUNT      24
#define SEQ_SUB_COUNT            6
#define SEQ_SUB_SEQ_BASE         SEQ_TRACK_SEQ_COUNT
#define NUMBER_OF_STEP_SEQUENCES (SEQ_TRACK_SEQ_COUNT + SEQ_SUB_COUNT) // 30
#define LEGACY_V4_STEP_SEQUENCES 12

#define SEQ_EVENT_MAX            1638
#define SEQ_EVENT_POOL_SIZE      (SEQ_EVENT_MAX + 1) // index 0 = sentinel
#define SEQ_PENDING_MAX          95
#define SEQ_PENDING_POOL_SIZE    (SEQ_PENDING_MAX + 1) // index 0 = sentinel

#define SEQ_GATE_TIE             63u
#define SEQ_EVT_FLAG_MUTED       0x01u
#define SEQ_EVT_FLAG_ZOMBIE      0x02u

#define SEQ_ACTION_SIZE_INV (1.0f/(float)SEQ_ACTION_SIZE)
#define SEQ_LAST_ACTION_INDEX SEQ_LAST_ACTION_SIZE-1

#define BITS_PER_BEAT 8
#define MAX_PER_BEAT (0xff)
#define MAX_TIME (0xfff)

enum SEQ_VERSION {
    SEQ_VERSION1 = 1,
    SEQ_VERSION2,
    SEQ_VERSION3,
    SEQ_VERSION4,
    SEQ_VERSION5
};

#define SEQ_CURRENT_VERSION SEQ_VERSION5

enum SeqTrackFamily {
    SEQ_TRK_FAM_UNKNOWN = 0,
    SEQ_TRK_FAM_MELODIC = 1,
    SEQ_TRK_FAM_CHORD   = 2,
    SEQ_TRK_FAM_MOTIF   = 3,
    SEQ_TRK_FAM_PERC    = 4,
    SEQ_TRK_FAM_COUNT   = 5
};

enum SeqHarmMode {
    SEQ_HARM_OFF   = 0,
    SEQ_HARM_SCALE = 1,
    SEQ_HARM_CHORD = 2,
    SEQ_HARM_COUNT = 3
};

enum SeqKeyMode {
    SEQ_KEY_OFF      = 0,
    SEQ_KEY_TRP      = 1, // Silent per-track Key Transpose (C3 = 0)
    SEQ_KEY_CHD      = 2, // Silent Live Chord Conductor (drives all Harm=Chd tracks)
    SEQ_KEY_CHD_PLAY = 3, // Audible Live Chord Conductor (plays timbre + drives Harm=Chd tracks)
    SEQ_KEY_COUNT    = 4
};

enum SeqEvolveMode {
    SEQ_EVO_OFF      = 0,
    SEQ_EVO_DRIFT_1B = 1,
    SEQ_EVO_DRIFT_2B = 2,
    SEQ_EVO_DRIFT_4B = 3,
    SEQ_EVO_DRIFT_8B = 4,
    SEQ_EVO_ORBIT_1B = 5,
    SEQ_EVO_ORBIT_2B = 6,
    SEQ_EVO_ORBIT_4B = 7,
    SEQ_EVO_ORBIT_8B = 8,
    SEQ_EVO_COUNT    = 9
};

struct SeqHarmonicSlot {
    uint8_t rootMidi;     // Reference chord root MIDI pitch (C3..B3, 48..59)
    uint8_t scaleDeg;     // Diatonic degree 0..6
    uint8_t noteCount;    // 1..4 deduplicated voice-led chord notes
    uint8_t notes[4];     // Ascending deduplicated chord pitches (40..82)
};

struct SeqHarmonicGrid {
    uint8_t         numSlots;      // 4 (4-chord progression)
    uint8_t         valid;         // 1 once built or captured
    uint16_t        slotRealSteps; // Real-time 16th-note steps per chord slot (e.g. 16 = 1 bar)
    SeqHarmonicSlot slots[4];
};

struct SeqTrackProfile {
    uint8_t family;    // SeqTrackFamily
    uint8_t minPitch;  // Allowed pitch floor (0 = unspecified)
    uint8_t maxPitch;  // Allowed pitch ceiling (0 = unspecified)
    uint8_t subIdx;    // Associated Sub 0..5 (for MOTIF)
};

#define SEQ_SCENE_COUNT        4
#define SEQ_SPEED_COUNT        7   // 0=/32, 1=/16, 2=/8, 3=/4, 4=/2, 5=x1, 6=x2
#define SEQ_SPEED_NORMAL       5u  // x1
#define SEQ_STEP_SUB_BASE    128u  // values[3] = 128..133 encodes Hyperstep Sub1..Sub6 (values[2] = 64 + transpose)
#define SEQ_SUB_TRANSP_ZERO   64u
#define SEQ_SCALE_COUNT       10   // 0=Chrom, 1=Maj, 2=Min, 3=Dor, 4=Phr, 5=Lyd, 6=Mix, 7=HMin, 8=PMin, 9=PMaj
#define SEQ_CC_VOICE_ROLE    126u  // Internal discrete Motion CC for Voice Role (cptPart 0..CPT_PART_COUNT-1)
#define SEQ_CC_VOICE_RULE    127u  // Internal discrete Motion CC for Voice Rule (cptRule 0..CPT_RULE_COUNT-1)

enum SeqMidiActionType {
    SEQ_ACTION_NONE = 0,
    SEQ_ACTION_NOTE,
    SEQ_ACTION_CC,
    SEQ_ACTION_CLEAR
};


#define SEQ_MOTION_CURVE_HOLD ((int8_t)-128)

struct SeqMidiAction {
    uint16_t when; // 2 bits measure + 2 bits beat + 8 bits
    uint16_t nextIndex;
    uint8_t actionType;
    uint8_t param1;
    uint8_t param2;
    int8_t curve; // For SEQ_ACTION_CC: -128 = HOLD/STEP, 0 = linear, -127..-1 = log, +1..+127 = exp
};

/**
 * Legacy grid bridge representation (256 substeps/track, used only for
 * SequencerGenerator bridge and V1/V2 .seq migration in main loop).
 */
union StepSeqValue {
    uint64_t full;
    uint8_t values[8];
    uint16_t unique;
};

struct SeqEvent {
    uint16_t next;        // Next pool index (0 = end/sentinel)
    uint8_t  step;        // 0..63 (1/16th step)
    int8_t   microOffset; // -32..+32 ticks around step (1 step = 64 ticks)
    uint8_t  note;        // 0..127 MIDI pitch, or SEQ_STEP_SUB_BASE..+5 for Hyperstep Sub1..6
    uint8_t  vel;         // 1..127 velocity (or SEQ_SUB_TRANSP_ZERO + trp for Hyperstep)
    uint8_t  gateFlags;   // bits 0..5: gateCode (1..62, 63=TIE/SLIDE) | bits 6..7: ratchet (0..3 -> x1..x4)
    uint8_t  cond;        // 0=ALWAYS, 1..99=PROB%, 100=FILL, 101=!FILL, 102=1ST, 103=!1ST, 104=PRE, 105=!PRE, 106..121=A:B
    uint8_t  flags;       // bit 0: muted, bit 1: zombie
    uint8_t  reserved;
};
static_assert(sizeof(SeqEvent) == 10, "SeqEvent must be 10 bytes");

struct SeqDiskEvent {
    uint8_t seqId;
    uint8_t step;
    int8_t  microOffset;
    uint8_t note;
    uint8_t vel;
    uint8_t gateFlags;
    uint8_t cond;
    uint8_t flags;
};
static_assert(sizeof(SeqDiskEvent) == 8, "SeqDiskEvent must be 8 bytes");

struct SeqPending {
    uint16_t when; // Remaining absTicks until firing
    uint8_t  note; // Emitted MIDI pitch
    uint8_t  vel;  // 0 = NoteOff, 1..127 = NoteOn (ratchet)
    uint8_t  tag;  // Track index (0..5)
    uint8_t  next; // Next pool index (0 = end/sentinel)
};
static_assert(sizeof(SeqPending) == 6, "SeqPending must be 6 bytes");


struct SeqTrackExtra;

class Sequencer {
public:
    Sequencer();
    virtual ~Sequencer();
    void setSynth(Synth* synth);
    void setDisplaySequencer(FMDisplaySequencer* displaySequencer);

    void getFullState(uint8_t* buffer, uint32_t *size);
    void getFullDefaultState(uint8_t* buffer, uint32_t *size, uint8_t seqNumber);
    void setFullState(uint8_t* buffer);

    void setTempo(float newTempo);

    bool isRunning() { return running_; }
    void start();
    void stop();

    void setNewSeqValueFromMidi(uint8_t timbre, uint8_t seqValue, uint8_t newValue);

    void rewind();
    void requestResync();
    void requestBarResync();
    bool isBarResyncPending() const;
    void requestTrackResync(uint8_t instrument);

    void reset(bool synthNoteOff);
    void clear(uint8_t instrument);
    void ticMillis();

    void onMidiContinue(int songPosition);
    void onMidiStart();
    void onMidiStop();
    void onMidiClock();
    void midiClockSetSongPosition(int songPosition);

    void mainSequencerTic(uint16_t counter);
    void insertNote(uint8_t instrument, uint8_t note, uint8_t velocity);
    void insertCC(uint8_t instrument, uint8_t cc, uint8_t value);
    bool isMotionRecording(uint8_t instrument) const {
        return running_ && !stepMode_ && precount_ <= 0.0f && recording_[instrument];
    }
    bool hasMotion(uint8_t instrument, uint8_t ccFilter = 0xFF) const;
    bool isMotionCapturing(uint8_t instrument) const;
    void clearCC(uint8_t instrument, uint8_t ccFilter = 0xFF);
    void generateCCMotion(uint8_t instrument, uint8_t ccFilter, uint8_t shapeIdx);
    uint8_t getModWheelTargetCC() const;
    void setModWheelTargetCC(uint8_t cc);
    void changeCurrentNote(int instrument, int stepCursor, int stepSize, int ticks);
    void changeCurrentVelocity(int instrument, int stepCursor, int stepSize, int ticks);
    void changeStepNoteSlot(int instrument, int subIdx, int stepCursor, int stepSize, int noteSlot, int ticks);
    void changeStepVelocity(int instrument, int subIdx, int stepCursor, int stepSize, int ticks);
    uint64_t getStepData(int instrument, int stepCursor);

    bool isMuted(uint8_t instrument) const {
        return muted_[instrument];
    }
    void setMuted(uint8_t instrument, bool mute);

    void toggleMuted(uint8_t instrument);
    int8_t getTranspose(uint8_t instrument) const {
        return transpose_[instrument];
    }
    void setTranspose(uint8_t instrument, int16_t newValue);

    uint8_t getKeyMode(uint8_t instrument) const;
    void setKeyMode(uint8_t instrument, uint8_t mode);
    bool isKeyTranspose(uint8_t instrument) const;
    void setKeyTranspose(uint8_t instrument, bool enable);
    void toggleKeyTranspose(uint8_t instrument);
    bool handleKeyTransposeNote(uint8_t instrument, uint8_t note, bool isNoteOn);
    bool isLiveChordActive() const;
    uint16_t getLiveChordSignature() const;
    void getLiveChordLabel(char *buf) const;
    void clearLiveChord();

    bool isRecording(uint8_t instrument) {
        return recording_[instrument];
    }
    void setRecording(uint8_t instrument, bool record) {
        recording_[instrument] = record;
    }
    void toggleRecording(uint8_t instrument) {
        recording_[instrument] = !recording_[instrument];
    }
    bool setSeqActivated(uint8_t instrument);

    bool isSeqActivated(uint8_t instrument) {
        return seqActivated_[instrument];
    }

    bool isStepActivated(uint8_t instrument) {
    	int seqNumber = instrumentStepSeq_[instrument];
        return stepActivated_[seqNumber];
    }
    void setStepActivated(uint8_t instrument, bool active);
    bool isArpDetached() const;
    bool isTimbreActive(uint8_t timbre) const;
    bool isTimbreDrum909(uint8_t timbre) const;
    bool isTimbreTb303(uint8_t timbre) const;
    bool isTimbreDrum606(uint8_t timbre) const;
    bool isTimbreEfm(uint8_t timbre) const;
    bool isTimbreOrg(uint8_t timbre) const;
    bool isTimbreSyrinx(uint8_t timbre) const;
    bool isTimbreKitEngine(uint8_t timbre) const;
    int  getKitVoiceCount(uint8_t timbre) const;
    uint8_t getKitVoiceMidiNote(uint8_t timbre, uint8_t voiceIdx) const;
    const char* getKitVoiceLabel(uint8_t timbre, uint8_t voiceIdx) const;
    int  findKitVoiceByMidiNote(uint8_t timbre, uint8_t midiNote) const;
    void generateSyrinxMotion(uint8_t instrument, uint8_t spice);

    // SEQ V3 Unified Event Pool API (Phase 0/1)
    void     seqInitPool();
    void     seqClearSequence(uint8_t seqId);
    void     seqSweepZombies();
    uint16_t seqAddEvent(uint8_t seqId, uint8_t step, int8_t microOffset, uint8_t note, uint8_t vel,
                         uint8_t gateFlags, uint8_t cond, uint8_t flags = 0u);
    bool     seqRemoveEventAt(uint8_t seqId, uint8_t step, uint8_t noteFilter = 0xFFu);
    int      seqCollectStepEvents(uint8_t seqId, uint8_t step, SeqEvent *outEvents, uint16_t *outIndices, int maxOut) const;
    bool     seqSequenceHasEvents(uint8_t seqId) const;
    uint16_t seqCountSequenceEvents(uint8_t seqId) const;
    uint16_t seqGetActiveEventCount() const;
    bool     seqCopySequence(uint8_t srcSeqId, uint8_t dstSeqId);
    void     seqRotateSequence(uint8_t seqId, int deltaSteps, uint8_t loopSteps);
    uint16_t seqGetHead(uint8_t seqId) const;

    // Grid bridge for SequencerGenerator & V1/V2 migration (main loop only, .ram_d1)
    void          unpackSequenceToGrid(uint8_t seqId, StepSeqValue outGrid[256], uint16_t &uidGen) const;
    void          packGridToSequence(uint8_t seqId, const StepSeqValue inGrid[256], uint8_t maxSteps);
    StepSeqValue* getSharedGridBridgeBuf();

    // V3/Legacy SD file streaming (void* avoids pulling ff.h into Sequencer.h)
    bool saveEventsV3ToFile(void *filPtr, uint32_t *outBytesWritten = 0);
    bool loadEventsV3FromFile(void *filPtr);
    bool loadLegacyGridFromFile(void *filPtr, bool isV1);

    // Kit Voice Mute, Scene clip refs, & Control All
    uint16_t getKitVoiceMuteMask(uint8_t track) const;
    void     setKitVoiceMuteMask(uint8_t track, uint16_t mask);
    void     toggleKitVoiceMute(uint8_t track, uint8_t voiceIdx);
    uint8_t  getSceneSeqId(uint8_t sceneIdx, uint8_t track) const;
    void     setSceneSeqId(uint8_t sceneIdx, uint8_t track, uint8_t seqId);
    void     setControlAll(int8_t velOff, int8_t gateOff, int8_t microOff, int8_t trpOff);
    void     getControlAll(int8_t &velOff, int8_t &gateOff, int8_t &microOff, int8_t &trpOff) const;
    void     reloadControlAll();

    // Step Detail V3 editing helpers
    void stepSetMicroOffset(int seqId, int step, int noteFilter, int8_t micro);
    void stepSetGateFlags(int seqId, int step, int noteFilter, uint8_t gateFlags);
    void stepSetCond(int seqId, int step, int noteFilter, uint8_t cond);
    void stepSetEventVel(int seqId, int step, int noteFilter, uint8_t vel);
    void stepSetNoteAtSlot(int seqId, int step, int noteSlot, int ticks, uint8_t defaultGateCode);
    void kitToggleOrSetHit(int instrument, int step, uint8_t kitMidiNote, uint8_t vel, uint8_t defaultGateCode);
    void setStepActivatedById(uint8_t seqId, bool active);
    bool isStepActivatedById(uint8_t seqId) const;
    uint8_t getTimbreMidiChannel(uint8_t timbre) const;
    uint8_t getTimbreVoiceRole(uint8_t timbre) const;
    void setTimbreVoiceRole(uint8_t timbre, uint8_t role);
    SeqTrackProfile getTrackProfile(uint8_t instrument) const;
    void setTrackProfile(uint8_t instrument, const SeqTrackProfile &profile);
    uint8_t getTrackEvolveMode(uint8_t track) const;
    void setTrackEvolveMode(uint8_t track, uint8_t mode);
    uint8_t getTrackEvolveMutPct(uint8_t track) const;
    void setTrackEvolveMutPct(uint8_t track, uint8_t pct);
    bool isAnyEvolveActive() const;
    void applyGeneratedScene(uint8_t idx);
    bool processPendingEvolutions();
    bool isTrackSounding(uint8_t instrument) const;
    uint8_t getTrackPhaseWidth(uint8_t instrument, uint8_t maxWidth) const;

    float getPrecount() {
        return precount_;
    }
    uint8_t getMeasure() {
        return (current16bitTimer_ >> (BITS_PER_BEAT + 2));
    }
    uint8_t getBeat()  {
        return ((current16bitTimer_ >> BITS_PER_BEAT) & 0x3) + 1;
    }
    uint8_t getTempo() {
        return tempo_;
    }
    uint8_t getMemory();

    uint8_t getNoteSteps(int instrument) const {
        uint16_t steps = (uint16_t) ((instrumentTimerMask_[instrument] + 1u) >> 6);
        return (steps < 1u) ? 1u : ((steps > 64u) ? 64u : (uint8_t) steps);
    }
    void setNoteSteps(int instrument, uint8_t steps);

    // 0 = Sync (follows NoteSteps), 1..64 = independent 16th-note loop length for CC motion
    uint8_t getMotionSteps(int instrument) const;
    void setMotionSteps(int instrument, uint8_t steps);

    // Per-track clock dividers: NoteDiv = 1..32 (/1../32), MotionDiv = 0 (Sync to NoteDiv) or 1..32
    uint8_t getNoteClockDiv(int instrument) const;
    void setNoteClockDiv(int instrument, uint8_t div);
    uint8_t getMotionClockDiv(int instrument) const;
    void setMotionClockDiv(int instrument, uint8_t div);

    // Hypersteps (Sub 1..6 backed by stepNotes[6..11]) & Global Scale Quantizer
    uint8_t getSubSteps(int subIdx) const;
    void setSubSteps(int subIdx, uint8_t steps);
    uint8_t getSubClockDiv(int subIdx) const;
    void setSubClockDiv(int subIdx, uint8_t div);
    uint64_t getSubStepData(int subIdx, int stepCursor);
    bool subRecordNotes(int subIdx, int stepCursor, int stepSize);
    void subClearPart(int subIdx, int stepCursor, int stepSize);
    void subClearAll(int subIdx);
    bool subDuplicate(int subIdx);
    void subChangeCurrentNote(int subIdx, int stepCursor, int stepSize, int ticks);
    void subChangeCurrentVelocity(int subIdx, int stepCursor, int stepSize, int ticks);

    uint8_t getScaleRoot() const;
    void setScaleRoot(uint8_t root);
    uint8_t getScaleType() const;
    void setScaleType(uint8_t type);
    uint8_t getGlobalScalePacked() const;
    void setGlobalScalePacked(uint8_t packed);
    uint8_t getTrackHarmMode(uint8_t instrument) const;
    void setTrackHarmMode(uint8_t instrument, uint8_t mode);
    bool isTrackHarmFollow(uint8_t instrument) const;
    void setTrackHarmFollow(uint8_t instrument, bool enable);
    const SeqHarmonicGrid& getHarmonicGrid() const;
    void setHarmonicGrid(const SeqHarmonicGrid &grid);
    uint8_t getActiveHarmonicRoot() const;
    bool captureHarmonicGridFromTrack(uint8_t track);
    bool ensureHarmonicGridFromTracks();
    bool isTrackSceneFollow(uint8_t instrument) const;
    void setTrackSceneFollow(uint8_t instrument, bool enable);

    // Non-destructive Grid Quantizer & Step Tools (0 bytes DTCMRAM — .ram_d3 / .ram_d2b)
    uint8_t getTrackQuantGrid(uint8_t instrument) const;
    void    setTrackQuantGrid(uint8_t instrument, uint8_t gridMode);
    uint8_t getTrackQuantStrength(uint8_t instrument) const;
    void    setTrackQuantStrength(uint8_t instrument, uint8_t strengthPct);
    void    captureStepToolsUndo(int instrument, int subIdx);
    bool    hasStepToolsUndo(int instrument, int subIdx) const;
    bool    restoreStepToolsUndo(int instrument, int subIdx);
    void    commitGridQuantize(int instrument, int subIdx);
    void    rotateStepSequence(int instrument, int subIdx, int deltaSubSteps);
    void    transposeStepSequence(int instrument, int subIdx, int deltaSemitones);
    void    scaleQuantizeStepSequence(int instrument, int subIdx);
    void    humanizeStepSequenceVelocity(int instrument, int subIdx);

    // Global performance modifiers & scenes (0 bytes DTCMRAM — stored in .ram_d3)
    int8_t  getGlobalTranspose() const;
    void    setGlobalTranspose(int8_t trp);
    uint8_t getGlobalSwing() const;
    void    setGlobalSwing(uint8_t swingPct);
    uint8_t getGlobalVelPct() const;     // 25..150 (%)
    void    setGlobalVelPct(uint8_t velPct);
    uint8_t getGlobalTempoRatio() const; // 0=/8, 1=/4, 2=/2, 3=x1, 4=x2
    void    setGlobalTempoRatio(uint8_t ratio);

    uint8_t getActiveScene() const;      // 0..3 or 0xFF
    uint8_t getPendingScene() const;     // 0..3 or 0xFF
    uint8_t getSceneSyncMode() const;    // 0=Imm, 1=Beat, 2=Bar
    void    setSceneSyncMode(uint8_t mode);
    bool    isSceneValid(uint8_t idx) const;
    void    getSceneParams(uint8_t idx, uint8_t &scalePacked, int8_t &trp, uint8_t &swing, uint8_t &velPct, uint8_t &tempoRatio, uint8_t &muteMask) const;
    void    storeCurrentToScene(uint8_t idx);
    void    copyScene(uint8_t srcIdx, uint8_t dstIdx);
    void    recallScene(uint8_t idx, bool fromMidi = false);

    // 1-Bar Performance Fill & Bar-quantized Mute Queue (0 bytes DTCMRAM — .ram_d3)
    bool    isFillActive() const;
    void    toggleFill();
    void    clearFill();
    bool    isMuteSyncBar() const;
    void    toggleMuteSyncBar();
    uint8_t getMutePendingMask() const;
    bool    isMutePending(uint8_t track) const;
    void    toggleMuteOrQueue(uint8_t track);
    void    applyPendingMutesNow();

    bool isExternalClockEnabled() {
        return externalClock_;
    }

    void setExternalClock(bool enable);

    void setStepMode(bool stepMode) {
        cleanCurrentState();
        if (!stepMode) {
            setLiveStepRecording(0, false);
        }
        this->stepMode_ = stepMode;
    }
    bool isLiveStepRecording() const;
    void setLiveStepRecording(uint8_t instrument, bool enable);
    uint8_t getLivePlayheadIndex(uint8_t instrument) const;
    bool consumeLiveStepDirty();
    void stepClearAll(int instrument);
    bool stepDuplicate(int instrument);
    bool stepRecordNotes(int instrument, int stepCursor, int stepSize);
    void stepClearPart(int instrument, int stepCursor, int stepSize);
    void stepChangeGate(int instrument, int subIdx, int step, int delta);

    const char* getSequenceName() {
        return sequenceName_;
    }
    void setSequenceName(const char* newName);
    const char* getSequenceNameInBuffer(char* buffer);
    uint8_t getInstrumentStepSeq(int instrument) {
    	return instrumentStepSeq_[instrument];
    }
    void setInstrumentStepSeq(int instrument, int index);

    void cleanCurrentState() {
        // Clean possibly not null value
        tmpStepValue_.full = 0l;
        stepNumberOfNotesOn_ = 0;
    }


private:
    void processStepTrack(int instrument, uint16_t endTimer);
    void writeLiveStepCell(int instrument, uint8_t recIdx);
    void processSubTrack(int instrument);
    void emitTrackNoteOff(uint8_t instrument);
    void emitStepCellNotes(int instrument, const StepSeqValue &cell, int8_t extraTrp);
    void tickSeqPending(uint16_t deltaAbsTicks);
    void scheduleSeqPending(uint16_t whenTicks, uint8_t note, uint8_t vel, uint8_t tag);
    void cancelSeqPendingNoteOff(uint8_t tag, uint8_t note);
    void purgeSeqPendingTrack(uint8_t tag, bool emitOff);
    void fireSeqEvent(int instrument, const SeqEvent &ev, bool fillOn, uint16_t barPos);
    bool evalTrigCond(SeqTrackExtra &tr, const SeqEvent &ev, bool fillOn, uint8_t &lastStepCond, uint8_t &lastStepCondCode, uint8_t &lastStepCondRes);
    uint8_t applyTrackPitch(uint8_t instrument, uint8_t rawNote, int8_t extraTrp) const;
    void notifyTrackLoopWrap(uint8_t track);
    // Vector Motion Recording & Polymetric Loops (implemented in SequencerMotion.cpp, 0 bytes DTCMRAM)
    void initMotionState();
    void resetMotionState();
    void resetMotionInstrument(uint8_t instrument, bool releaseSustain);
    void onSequencerRewind();
    void markMotionCursorsOutOfSync();
    void advancePolymetricTick(uint16_t deltaTicks);
    uint16_t getNoteTimerNow(uint8_t instrument) const;
    uint16_t getMotionTimerLen(uint8_t instrument) const;
    uint16_t getMotionTimerNow(uint8_t instrument) const;
    void processMotionTrack(uint8_t instrument);
    void onMotionActionTriggered(uint8_t instrument, uint16_t actionIdx);
    void tickMotionPlayback();
    void flushMotionRecorders(bool forceAll);
    // Intrusive O(1) free-list action pool (implemented in SequencerMotion.cpp)
    void resetActionPool();
    void rebuildActionFreeList();
    uint16_t allocActionSlot();
    void freeActionSlot(uint16_t idx);
    uint16_t insertOrderedAction(uint8_t instrument, uint16_t when, uint8_t actionType, uint8_t param1, uint8_t param2, int8_t curve);
    void eraseCCInWindow(uint8_t instrument, uint8_t cc, uint16_t startWhen, uint16_t endWhen, uint16_t keepActionIdx);
    uint16_t getInstrumentTimerLen(int instrument) const {
        return (uint16_t) (instrumentTimerMask_[instrument] + 1u);
    }
    void loadStateVersion1(uint8_t* buffer);
    void loadStateVersion2(uint8_t* buffer);
    uint32_t loadStateVersion3(uint8_t* buffer);
    uint32_t loadStateVersion4(uint8_t* buffer);
    void loadStateVersion5(uint8_t* buffer);
    void applySceneNow(uint8_t idx, bool synthOnly = false);
    bool recordNotesToSlot(int seqSlot, int uidIdx, bool isSub, int stepCursor, int stepSize);
    void clearPartInSlot(int seqSlot, int uidIdx, int stepCursor, int stepSize);
    bool createNewNoteIfNeededInSlot(int seqSlot, int uidIdx, int stepCursor, int stepSize);
    bool createDefaultNoteIfEmptyInSlot(int seqSlot, int uidIdx, bool isSub, int stepCursor, int stepSize, uint8_t defaultNote);
    void shiftSlotNotes(int seqSlot, int uidIdx, int stepCursor, int stepSize, int ticks);
    void shiftSlotVelocity(int seqSlot, int uidIdx, int stepCursor, int stepSize, int ticks);
    bool createNewNoteIfNeeded(int instrument, int stepCursor, int stepSize);
    bool createNewNoteIfEmpty(int instrument, int stepCursor, int stepSize);
    char sequenceName_[13];
    uint16_t lastFreeAction_;
    Synth * synth_;
    FMDisplaySequencer* displaySequencer_;

    bool externalClock_;
    float tempo_;
    float millisInBits_;
    uint32_t millisTimer_;
    float midiClockTimer_;
    uint16_t current16bitTimer_;
    uint16_t previousCurrent16bitTimer_;
    uint32_t sequenceDuration_;
    bool running_;
    bool extMidiRunning_;
    float precount_;
    uint16_t lastBeat_;
    uint32_t ledTimer_;

    // Send midi tick and songPosition_ to synth
    // to allow LFO and arpeggiator sync
    float midiTickCounter_;
    int midiTickCounterLastSent_;
    float midiTickCounterInc_;
    int songPosition_;

    // Step sequencer
    bool stepMode_;
    int stepNumberOfNotesOn_;

    // Per instrument
    uint16_t stepUniqueValue_[NUMBER_OF_TIMBRES];
    bool seqActivated_[NUMBER_OF_TIMBRES];
    // Per sequence
    bool stepActivated_[NUMBER_OF_STEP_SEQUENCES];
    bool recording_[NUMBER_OF_TIMBRES];
    bool muted_[NUMBER_OF_TIMBRES];
    int8_t transpose_[NUMBER_OF_TIMBRES];
    //uint16_t nextLastActionTimer[NUMBER_OF_TIMBRES];;
    uint16_t instrumentTimerMask_[NUMBER_OF_TIMBRES];
    uint16_t lastInstrument16bitTimer_[NUMBER_OF_TIMBRES];
    uint8_t instrumentStepIndex_[NUMBER_OF_TIMBRES];
    uint8_t instrumentStepLastUnique_[NUMBER_OF_TIMBRES];
    // Each instrument points to its own step seq
    uint8_t instrumentStepSeq_[NUMBER_OF_TIMBRES];

    // Tmp step seq to store current pressed midi keys
    StepSeqValue tmpStepValue_;
};

#endif /* MIDI_SEQUENCER_H_ */
