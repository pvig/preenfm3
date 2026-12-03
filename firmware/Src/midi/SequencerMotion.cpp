/*
 * Copyright 2020 Xavier Hosxe
 *
 * Vector Motion Recording & Continuous Quadratic Bezier Playback for Sequencer.
 * All state lives in .ram_d3 (0 bytes DTCMRAM) and is explicitly initialized in initMotionState().
 */

#include <math.h>
#include "Sequencer.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"

extern SeqMidiAction actions[SEQ_ACTION_SIZE];

#define MOTION_MAX_REC_SLOTS   8
#define MOTION_MAX_PLAY_SLOTS 16
#define MOTION_HYSTERESIS      2
#define MOTION_ABRUPT_DELTA   24
#define MOTION_ABRUPT_TICKS   20
#define MOTION_PLATEAU_TICKS  64
#define MOTION_MAX_FIT_ERR    4.5f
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

static MotionRecSlot     motionRecSlots[MOTION_MAX_REC_SLOTS]   __attribute__((section(".ram_d3")));
static MotionPlaySegment motionPlaySlots[MOTION_MAX_PLAY_SLOTS] __attribute__((section(".ram_d3")));
static uint8_t           motionSustainActive[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d3")));
static uint32_t          motionTickClock                        __attribute__((section(".ram_d3")));
static uint32_t          seqAbsTick                             __attribute__((section(".ram_d3")));
static uint8_t           motionSteps[NUMBER_OF_TIMBRES]         __attribute__((section(".ram_d3")));
static uint16_t          motionLastTimer[NUMBER_OF_TIMBRES]     __attribute__((section(".ram_d3")));
static uint16_t          motionNextAction[NUMBER_OF_TIMBRES]    __attribute__((section(".ram_d3")));
static uint8_t           motionCursorOutOfSync[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d3")));
static uint8_t           keyTransposeEnabled[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d3")));
static uint8_t           noteClockDiv[NUMBER_OF_TIMBRES]        __attribute__((section(".ram_d3")));
static uint8_t           motionClockDiv[NUMBER_OF_TIMBRES]      __attribute__((section(".ram_d3")));

static inline bool isBlacklistedMotionCC(uint8_t cc) {
    // Never record Bank Select (0, 32), NRPN/RPN (98..101), or Channel Mode / All-Notes-Off (120..127)
    if (cc == 0 || cc == 32 || (cc >= 98 && cc <= 101) || cc >= 120) {
        return true;
    }
    return false;
}

static inline bool isDiscreteHoldCC(uint8_t cc) {
    // Sustain pedal (64) and discrete switches (Algo=16, PlayMode=43) always snap without ramping
    return (cc == MOTION_CC_SUSTAIN || cc == 16 || cc == 43);
}

static inline uint16_t forwardDeltaTicks(uint16_t fromWhen, uint16_t toWhen, uint16_t loopLen) {
    if (toWhen >= fromWhen) {
        return (uint16_t) (toWhen - fromWhen);
    }
    return (uint16_t) (loopLen - fromWhen + toWhen);
}

static inline float evalQuadBezier(float t, float c) {
    if (t <= 0.0f) return 0.0f;
    if (t >= 1.0f) return 1.0f;
    float omt = 1.0f - t;
    return 2.0f * omt * t * c + t * t;
}

static inline int8_t computeBezierCurveFromArea(
        uint8_t cc, uint16_t startWhen, uint8_t startVal,
        uint16_t endWhen, uint8_t endVal, float area, uint16_t loopLen) {
    if (isDiscreteHoldCC(cc)) {
        return SEQ_MOTION_CURVE_HOLD;
    }
    uint16_t dt = forwardDeltaTicks(startWhen, endWhen, loopLen);
    int dy = (int) endVal - (int) startVal;
    if (dt < 4 || dy == 0) {
        return SEQ_MOTION_CURVE_HOLD;
    }
    // Analytical O(1) Bezier fit via normalized trapezoidal area:
    // integral_0^1 (2*(1-t)*t*c + t^2) dt = (c + 1) / 3  =>  c = 3 * u_bar - 1
    float fDt = (float) dt;
    float meanY = area / fDt;
    float uBar = (meanY - (float) startVal) / (float) dy;
    float c = 3.0f * uBar - 1.0f;
    if (c < 0.0f) c = 0.0f;
    else if (c > 1.0f) c = 1.0f;
    int ci = (int) roundf((c - 0.5f) * 254.0f);
    if (ci < -127) ci = -127;
    else if (ci > 127) ci = 127;
    return (int8_t) ci;
}

static inline int8_t computeBezierCurveByte(const MotionRecSlot &slot, uint16_t loopLen) {
    return computeBezierCurveFromArea(
        slot.cc, slot.startWhen, slot.startVal, slot.lastWhen, slot.lastVal, slot.sumArea, loopLen);
}

static uint16_t insertOrderedAction(
        uint8_t instrument,
        uint16_t when,
        uint8_t actionType,
        uint8_t param1,
        uint8_t param2,
        int8_t curve,
        uint16_t &lastFreeAction,
        uint16_t *nextActionIndex,
        uint16_t *previousActionIndex) {
    if (lastFreeAction >= SEQ_ACTION_SIZE) {
        return 0xFFFFu;
    }
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);

    // Find sorted insertion position in the instrument's linked list
    uint16_t prev = head;
    uint16_t curr = actions[head].nextIndex;
    while (curr != tail && actions[curr].when <= when) {
        prev = curr;
        curr = actions[curr].nextIndex;
    }

    uint16_t newIdx = lastFreeAction++;
    SeqMidiAction *na = &actions[newIdx];
    na->when = when;
    na->actionType = actionType;
    na->param1 = param1;
    na->param2 = param2;
    na->curve = curve;
    na->nextIndex = curr;
    actions[prev].nextIndex = newIdx;

    if (previousActionIndex[instrument] == prev && nextActionIndex[instrument] == curr) {
        previousActionIndex[instrument] = newIdx;
    }
    return newIdx;
}

static void eraseCCInWindow(
        uint8_t instrument,
        uint8_t cc,
        uint16_t startWhen,
        uint16_t endWhen,
        uint16_t keepActionIdx,
        uint16_t *nextActionIndex,
        uint16_t *previousActionIndex) {
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    uint16_t prev = head;
    uint16_t curr = actions[head].nextIndex;
    bool wraps = (endWhen < startWhen);

    while (curr != tail) {
        uint16_t next = actions[curr].nextIndex;
        bool inRange = wraps
            ? (actions[curr].when >= startWhen || actions[curr].when <= endWhen)
            : (actions[curr].when >= startWhen && actions[curr].when <= endWhen);
        if (curr != keepActionIdx && actions[curr].actionType == SEQ_ACTION_CC
                && actions[curr].param1 == cc && inRange) {
            actions[prev].nextIndex = next;
            actions[curr].actionType = SEQ_ACTION_NONE;
            if (nextActionIndex[instrument] == curr) {
                nextActionIndex[instrument] = next;
            }
            if (previousActionIndex[instrument] == curr) {
                previousActionIndex[instrument] = prev;
            }
            curr = next;
        } else {
            prev = curr;
            curr = next;
        }
    }
}

void Sequencer::initMotionState() {
    motionTickClock = 0;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        motionRecSlots[i].active = 0;
        motionRecSlots[i].instrument = 0;
        motionRecSlots[i].cc = 0;
        motionRecSlots[i].startVal = 0;
        motionRecSlots[i].lastVal = 0;
        motionRecSlots[i].dir = 0;
        motionRecSlots[i].startWhen = 0;
        motionRecSlots[i].lastWhen = 0;
        motionRecSlots[i].startActionIdx = 0xFFFFu;
        motionRecSlots[i].sumArea = 0.0f;
        motionRecSlots[i].lastUpdateTick = 0;
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        motionPlaySlots[i].active = 0;
        motionPlaySlots[i].instrument = 0;
        motionPlaySlots[i].cc = 0;
        motionPlaySlots[i].lastSentInt = 255;
        motionPlaySlots[i].startWhen = 0;
        motionPlaySlots[i].duration = 0;
        motionPlaySlots[i].y0 = 0.0f;
        motionPlaySlots[i].y1 = 0.0f;
        motionPlaySlots[i].ctrl = 0.5f;
    }
    seqAbsTick = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        motionSustainActive[t] = 0;
        motionSteps[t] = 0; // Sync with NoteSteps by default
        motionLastTimer[t] = 0;
        motionNextAction[t] = (uint16_t) (t * 2 + 1);
        motionCursorOutOfSync[t] = 1;
        keyTransposeEnabled[t] = 0;
        noteClockDiv[t] = 1;   // /1 default
        motionClockDiv[t] = 0; // Sync to noteClockDiv by default
    }
}

void Sequencer::resetMotionState() {
    seqAbsTick = 0;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        motionRecSlots[i].active = 0;
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        motionPlaySlots[i].active = 0;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        motionSustainActive[t] = 0;
        motionLastTimer[t] = 0;
        motionNextAction[t] = (uint16_t) (t * 2 + 1);
        motionCursorOutOfSync[t] = 1;
        keyTransposeEnabled[t] = 0;
        noteClockDiv[t] = 1;
        motionClockDiv[t] = 0;
    }
}

bool Sequencer::isKeyTranspose(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return false;
    }
    return (keyTransposeEnabled[instrument] != 0);
}

void Sequencer::setKeyTranspose(uint8_t instrument, bool enable) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    keyTransposeEnabled[instrument] = enable ? 1u : 0u;
}

void Sequencer::toggleKeyTranspose(uint8_t instrument) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    keyTransposeEnabled[instrument] = keyTransposeEnabled[instrument] ? 0u : 1u;
}

bool Sequencer::handleKeyTransposeNote(uint8_t instrument, uint8_t note, bool isNoteOn) {
    if (instrument >= NUMBER_OF_TIMBRES || keyTransposeEnabled[instrument] == 0) {
        return false;
    }
    if (!running_ || stepMode_ || recording_[instrument] || precount_ > 0.0f) {
        return false;
    }
    if (isNoteOn) {
        int16_t trp = (int16_t) note - 48; // C3 = MIDI 48 = 0 semitones
        if (trp < -24) trp = -24;
        else if (trp > 24) trp = 24;
        if (trp != transpose_[instrument]) {
            setTranspose(instrument, trp);
            if (displaySequencer_ != 0) {
                displaySequencer_->refreshInstrument(instrument);
            }
        }
    }
    return true;
}

void Sequencer::onSequencerRewind() {
    seqAbsTick = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        motionLastTimer[t] = 0;
        motionCursorOutOfSync[t] = 1;
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        motionPlaySlots[i].active = 0;
    }
}

void Sequencer::markMotionCursorsOutOfSync() {
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        motionCursorOutOfSync[t] = 1;
    }
}

void Sequencer::advancePolymetricTick(uint16_t deltaTicks) {
    seqAbsTick += (uint32_t) deltaTicks;
}

uint8_t Sequencer::getMotionSteps(int instrument) const {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return 0;
    }
    return motionSteps[instrument];
}

void Sequencer::setMotionSteps(int instrument, uint8_t steps) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (steps > 64) {
        steps = 64;
    }
    motionSteps[instrument] = steps;
    motionCursorOutOfSync[instrument] = 1;
    // Cancel active playback ramps on this track so they cleanly resync to the new loop length
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (motionPlaySlots[i].active && motionPlaySlots[i].instrument == (uint8_t) instrument) {
            motionPlaySlots[i].active = 0;
        }
    }
}

uint8_t Sequencer::getNoteClockDiv(int instrument) const {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return 1;
    }
    uint8_t d = noteClockDiv[instrument];
    return (d < 1u) ? 1u : ((d > 8u) ? 8u : d);
}

void Sequencer::setNoteClockDiv(int instrument, uint8_t div) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (div < 1u) div = 1u;
    if (div > 8u) div = 8u;
    noteClockDiv[instrument] = div;
    nextActionTimerOutOfSync_[instrument] = true;
    if (motionClockDiv[instrument] == 0) {
        motionCursorOutOfSync[instrument] = 1;
        for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
            if (motionPlaySlots[i].active && motionPlaySlots[i].instrument == (uint8_t) instrument) {
                motionPlaySlots[i].active = 0;
            }
        }
    }
}

uint8_t Sequencer::getMotionClockDiv(int instrument) const {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return 0;
    }
    return motionClockDiv[instrument];
}

void Sequencer::setMotionClockDiv(int instrument, uint8_t div) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (div > 8u) div = 8u;
    motionClockDiv[instrument] = div;
    motionCursorOutOfSync[instrument] = 1;
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (motionPlaySlots[i].active && motionPlaySlots[i].instrument == (uint8_t) instrument) {
            motionPlaySlots[i].active = 0;
        }
    }
}

uint16_t Sequencer::getNoteTimerNow(uint8_t instrument) const {
    uint16_t noteLen = getInstrumentTimerLen(instrument);
    uint8_t div = getNoteClockDiv(instrument);
    uint32_t divTick = (div > 1u) ? (seqAbsTick / (uint32_t) div) : seqAbsTick;
    return (noteLen > 0) ? (uint16_t) (divTick % (uint32_t) noteLen) : 0;
}

uint16_t Sequencer::getMotionTimerLen(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return 1024;
    }
    uint8_t ms = motionSteps[instrument];
    if (ms == 0) {
        return getInstrumentTimerLen(instrument);
    }
    return (uint16_t) ((uint16_t) ms * 64u);
}

uint16_t Sequencer::getMotionTimerNow(uint8_t instrument) const {
    uint16_t mLen = getMotionTimerLen(instrument);
    uint8_t md = (instrument < NUMBER_OF_TIMBRES) ? motionClockDiv[instrument] : 0;
    uint8_t div = (md == 0) ? getNoteClockDiv(instrument) : md;
    if (div < 1u) div = 1u;
    uint32_t divTick = (div > 1u) ? (seqAbsTick / (uint32_t) div) : seqAbsTick;
    return (mLen > 0) ? (uint16_t) (divTick % (uint32_t) mLen) : 0;
}

static void resyncMotionCursor(uint8_t instrument, uint16_t nowWhen) {
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    uint16_t curr = actions[head].nextIndex;
    while (curr != tail && curr < SEQ_ACTION_SIZE && actions[curr].when < nowWhen) {
        curr = actions[curr].nextIndex;
    }
    motionNextAction[instrument] = curr;
    motionLastTimer[instrument] = nowWhen;
}

void Sequencer::processMotionTrack(uint8_t instrument) {
    if (instrument >= NUMBER_OF_TIMBRES || !seqActivated_[instrument]) {
        return;
    }
    uint16_t mLen = getMotionTimerLen(instrument);
    if (mLen == 0) {
        return;
    }
    uint16_t mMax = (uint16_t) (mLen - 1u);
    uint16_t nowWhen = getMotionTimerNow(instrument);
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);

    if (motionCursorOutOfSync[instrument]) {
        motionCursorOutOfSync[instrument] = 0;
        resyncMotionCursor(instrument, nowWhen);
    }

    // Handle loop wrap-around [lastTimer .. mMax] then [0 .. nowWhen]
    uint16_t startW = motionLastTimer[instrument];
    bool wrapped = false;
    if (unlikely(startW > nowWhen)) {
        uint16_t idx = motionNextAction[instrument];
        while (idx != tail && idx < SEQ_ACTION_SIZE && actions[idx].when <= mMax) {
            if (actions[idx].when >= startW && actions[idx].actionType == SEQ_ACTION_CC && !muted_[instrument]) {
                onMotionActionTriggered(instrument, idx);
            }
            idx = actions[idx].nextIndex;
        }
        // Loop back to start of list for [0 .. nowWhen]
        motionNextAction[instrument] = actions[head].nextIndex;
        startW = 0;
        wrapped = true;
    }

    uint16_t idx = motionNextAction[instrument];
    while (idx != tail && idx < SEQ_ACTION_SIZE && actions[idx].when <= nowWhen && actions[idx].when <= mMax) {
        bool inRange = wrapped ? (actions[idx].when >= startW) : (actions[idx].when > startW || (startW == 0 && actions[idx].when == 0));
        if (inRange && actions[idx].actionType == SEQ_ACTION_CC && !muted_[instrument]) {
            onMotionActionTriggered(instrument, idx);
        }
        idx = actions[idx].nextIndex;
    }
    motionNextAction[instrument] = idx;
    motionLastTimer[instrument] = nowWhen;
}

void Sequencer::resetMotionInstrument(uint8_t instrument, bool releaseSustain) {
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        if (motionRecSlots[i].active && motionRecSlots[i].instrument == instrument) {
            motionRecSlots[i].active = 0;
        }
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (motionPlaySlots[i].active && motionPlaySlots[i].instrument == instrument) {
            motionPlaySlots[i].active = 0;
        }
    }
    if (releaseSustain && motionSustainActive[instrument] != 0) {
        motionSustainActive[instrument] = 0;
        if (synth_ != 0) {
            synth_->ccFromSequencer(instrument, MOTION_CC_SUSTAIN, 0);
        }
    }
}

void Sequencer::insertCC(uint8_t instrument, uint8_t cc, uint8_t value) {
    if (instrument >= NUMBER_OF_TIMBRES || !isMotionRecording(instrument)) {
        return;
    }
    if (isBlacklistedMotionCC(cc)) {
        return;
    }
    if (value > 127) {
        value = 127;
    }

    uint16_t loopLen = getMotionTimerLen(instrument);
    uint16_t nowWhen = getMotionTimerNow(instrument);

    // Cancel any currently playing segment for this (instrument, cc) during live punch-in
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (motionPlaySlots[i].active && motionPlaySlots[i].instrument == instrument && motionPlaySlots[i].cc == cc) {
            motionPlaySlots[i].active = 0;
        }
    }

    // Find existing recording slot for (instrument, cc)
    int slotIdx = -1;
    int freeIdx = -1;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        if (motionRecSlots[i].active) {
            if (motionRecSlots[i].instrument == instrument && motionRecSlots[i].cc == cc) {
                slotIdx = i;
                break;
            }
        } else if (freeIdx < 0) {
            freeIdx = i;
        }
    }

    if (slotIdx < 0) {
        slotIdx = (freeIdx >= 0) ? freeIdx : 0;
        MotionRecSlot &s = motionRecSlots[slotIdx];
        uint16_t idx = insertOrderedAction(
            instrument, nowWhen, SEQ_ACTION_CC, cc, value,
            isDiscreteHoldCC(cc) ? SEQ_MOTION_CURVE_HOLD : 0,
            lastFreeAction_, nextActionIndex_, previousActionIndex_);
        if (idx == 0xFFFFu) {
            return;
        }
        s.active = 1;
        s.instrument = instrument;
        s.cc = cc;
        s.startVal = value;
        s.lastVal = value;
        s.peakVal = value;
        s.dir = 0;
        s.startWhen = nowWhen;
        s.lastWhen = nowWhen;
        s.peakWhen = nowWhen;
        s.startActionIdx = idx;
        s.sumArea = 0.0f;
        s.peakArea = 0.0f;
        s.lastUpdateTick = motionTickClock;

        if (unlikely(setSeqActivated(instrument))) {
            displaySequencer_->refreshActivated();
        } else if (unlikely((lastFreeAction_ & 0xF) == 0)) {
            displaySequencer_->refreshMemory();
        }
        return;
    }

    MotionRecSlot &s = motionRecSlots[slotIdx];
    uint16_t dtStep = forwardDeltaTicks(s.lastWhen, nowWhen, loopLen);
    int dvStep = (int) value - (int) s.lastVal;
    int absDvStep = (dvStep < 0) ? -dvStep : dvStep;

    // Punch-in overdub: clear previously recorded points of this same CC crossed by the playhead
    if (dtStep > 0 && dtStep < (loopLen >> 1)) {
        eraseCCInWindow(instrument, cc, s.lastWhen, nowWhen, s.startActionIdx, nextActionIndex_, previousActionIndex_);
        motionCursorOutOfSync[instrument] = 1;
    }

    if (absDvStep == 0 && dtStep == 0) {
        return;
    }

    bool isAbruptJump = (absDvStep >= MOTION_ABRUPT_DELTA && dtStep <= MOTION_ABRUPT_TICKS) || isDiscreteHoldCC(cc);

    // Track true extremum (peakVal / peakWhen) so smooth +-1 MIDI steps past a peak always trigger a flip
    bool isDirectionFlip = false;
    if (s.dir > 0 && (int) value <= (int) s.peakVal - MOTION_HYSTERESIS) {
        isDirectionFlip = true;
    } else if (s.dir < 0 && (int) value >= (int) s.peakVal + MOTION_HYSTERESIS) {
        isDirectionFlip = true;
    }

    // Check S-curve / fit deviation against current Bezier estimate
    bool isFitDeviation = false;
    uint16_t totalDt = forwardDeltaTicks(s.startWhen, nowWhen, loopLen);
    if (!isAbruptJump && !isDirectionFlip && totalDt >= 32 && dtStep > 0) {
        int dyTotal = (int) value - (int) s.startVal;
        if (dyTotal != 0) {
            float predArea = s.sumArea + 0.5f * ((float) s.lastVal + (float) value) * (float) dtStep;
            float uBar = (predArea / (float) totalDt - (float) s.startVal) / (float) dyTotal;
            float cEst = 3.0f * uBar - 1.0f;
            if (cEst < -0.25f || cEst > 1.25f) {
                // Curvature inflection (S-curve): split segment cleanly
                isFitDeviation = true;
            }
        }
    }

    bool isLoopWrap = (totalDt >= (uint16_t) (loopLen - 32u));

    if (isAbruptJump) {
        // Close previous plateau/segment as HOLD and immediately commit the jump target
        if (s.startActionIdx < SEQ_ACTION_SIZE) {
            actions[s.startActionIdx].curve = SEQ_MOTION_CURVE_HOLD;
        }
        uint16_t newIdx = insertOrderedAction(
            instrument, nowWhen, SEQ_ACTION_CC, cc, value, SEQ_MOTION_CURVE_HOLD,
            lastFreeAction_, nextActionIndex_, previousActionIndex_);
        if (newIdx != 0xFFFFu) {
            s.startVal = value;
            s.lastVal = value;
            s.peakVal = value;
            s.dir = 0;
            s.startWhen = nowWhen;
            s.lastWhen = nowWhen;
            s.peakWhen = nowWhen;
            s.startActionIdx = newIdx;
            s.sumArea = 0.0f;
            s.peakArea = 0.0f;
            s.lastUpdateTick = motionTickClock;
        }
    } else if (isDirectionFlip) {
        // Commit the TRUE extremum (peakWhen, peakVal) with its exact accumulated area
        if (s.startActionIdx < SEQ_ACTION_SIZE) {
            actions[s.startActionIdx].curve = computeBezierCurveFromArea(
                s.cc, s.startWhen, s.startVal, s.peakWhen, s.peakVal, s.peakArea, loopLen);
        }
        uint16_t inflIdx = insertOrderedAction(
            instrument, s.peakWhen, SEQ_ACTION_CC, cc, s.peakVal, 0,
            lastFreeAction_, nextActionIndex_, previousActionIndex_);
        if (inflIdx != 0xFFFFu) {
            uint16_t dtFromPeak = forwardDeltaTicks(s.peakWhen, nowWhen, loopLen);
            int dyNew = (int) value - (int) s.peakVal;
            s.startVal = s.peakVal;
            s.startWhen = s.peakWhen;
            s.startActionIdx = inflIdx;
            s.sumArea = 0.5f * ((float) s.peakVal + (float) value) * (float) dtFromPeak;
            s.lastVal = value;
            s.lastWhen = nowWhen;
            s.peakVal = value;
            s.peakWhen = nowWhen;
            s.peakArea = s.sumArea;
            s.dir = (dyNew > 0) ? 1 : ((dyNew < 0) ? -1 : 0);
            s.lastUpdateTick = motionTickClock;
        }
    } else if (isFitDeviation || isLoopWrap) {
        // Commit inflection point at (s.lastWhen, s.lastVal) with O(1) Bezier curve on startActionIdx
        if (s.startActionIdx < SEQ_ACTION_SIZE) {
            actions[s.startActionIdx].curve = computeBezierCurveByte(s, loopLen);
        }
        uint16_t inflIdx = insertOrderedAction(
            instrument, s.lastWhen, SEQ_ACTION_CC, cc, s.lastVal, 0,
            lastFreeAction_, nextActionIndex_, previousActionIndex_);
        if (inflIdx != 0xFFFFu) {
            s.startVal = s.lastVal;
            s.startWhen = s.lastWhen;
            s.startActionIdx = inflIdx;
            s.sumArea = 0.5f * ((float) s.lastVal + (float) value) * (float) dtStep;
            s.lastVal = value;
            s.lastWhen = nowWhen;
            s.peakVal = value;
            s.peakWhen = nowWhen;
            s.peakArea = s.sumArea;
            s.dir = (dvStep >= MOTION_HYSTERESIS) ? 1 : ((dvStep <= -MOTION_HYSTERESIS) ? -1 : 0);
            s.lastUpdateTick = motionTickClock;
        }
    } else {
        // Accumulate trapezoidal area in O(1)
        if (dtStep > 0) {
            s.sumArea += 0.5f * ((float) s.lastVal + (float) value) * (float) dtStep;
        }
        if (s.dir == 0) {
            int dyFromStart = (int) value - (int) s.startVal;
            if (dyFromStart >= MOTION_HYSTERESIS) {
                s.dir = 1;
                s.peakVal = value;
                s.peakWhen = nowWhen;
                s.peakArea = s.sumArea;
            } else if (dyFromStart <= -MOTION_HYSTERESIS) {
                s.dir = -1;
                s.peakVal = value;
                s.peakWhen = nowWhen;
                s.peakArea = s.sumArea;
            }
        } else if (s.dir > 0 && value >= s.peakVal) {
            s.peakVal = value;
            s.peakWhen = nowWhen;
            s.peakArea = s.sumArea;
        } else if (s.dir < 0 && value <= s.peakVal) {
            s.peakVal = value;
            s.peakWhen = nowWhen;
            s.peakArea = s.sumArea;
        }
        s.lastVal = value;
        s.lastWhen = nowWhen;
        s.lastUpdateTick = motionTickClock;
    }

    if (unlikely((lastFreeAction_ & 0xF) == 0)) {
        displaySequencer_->refreshMemory();
    }
}

void Sequencer::flushMotionRecorders(bool forceAll) {
    motionTickClock++;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        MotionRecSlot &s = motionRecSlots[i];
        if (!s.active) {
            continue;
        }
        uint16_t loopLen = getMotionTimerLen(s.instrument);
        uint16_t nowWhen = getMotionTimerNow(s.instrument);
        uint16_t idleTicks = forwardDeltaTicks(s.lastWhen, nowWhen, loopLen);
        bool stopRec = forceAll || !isMotionRecording(s.instrument);

        if (stopRec || idleTicks >= MOTION_PLATEAU_TICKS) {
            // Finalize the in-progress ramp and mark the endpoint as HOLD (plateau)
            if (s.lastWhen != s.startWhen || s.lastVal != s.startVal) {
                if (s.startActionIdx < SEQ_ACTION_SIZE) {
                    actions[s.startActionIdx].curve = computeBezierCurveByte(s, loopLen);
                }
                insertOrderedAction(
                    s.instrument, s.lastWhen, SEQ_ACTION_CC, s.cc, s.lastVal, SEQ_MOTION_CURVE_HOLD,
                    lastFreeAction_, nextActionIndex_, previousActionIndex_);
            } else if (s.startActionIdx < SEQ_ACTION_SIZE) {
                actions[s.startActionIdx].curve = SEQ_MOTION_CURVE_HOLD;
            }
            s.active = 0;
        }
    }
}

void Sequencer::onMotionActionTriggered(uint8_t instrument, uint16_t actionIdx) {
    if (synth_ == 0 || actionIdx >= SEQ_ACTION_SIZE) {
        return;
    }
    const SeqMidiAction &act = actions[actionIdx];
    uint8_t cc = act.param1;
    uint8_t val = act.param2;

    if (cc == MOTION_CC_SUSTAIN) {
        motionSustainActive[instrument] = (val >= 64) ? 1u : 0u;
    }

    // Immediate value dispatch at breakpoint
    if (!synth_->ccFloatFromSequencer(instrument, cc, (float) val * (1.0f / 127.0f))) {
        synth_->ccFromSequencer(instrument, cc, val);
    }

    // Find or allocate playback segment slot for (instrument, cc)
    int slotIdx = -1;
    int freeIdx = -1;
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (motionPlaySlots[i].active) {
            if (motionPlaySlots[i].instrument == instrument && motionPlaySlots[i].cc == cc) {
                slotIdx = i;
                break;
            }
        } else if (freeIdx < 0) {
            freeIdx = i;
        }
    }

    if (act.curve == SEQ_MOTION_CURVE_HOLD || isDiscreteHoldCC(cc)) {
        if (slotIdx >= 0) {
            motionPlaySlots[slotIdx].active = 0;
        }
        return;
    }

    // Look ahead in the instrument's linked list for the next SEQ_ACTION_CC of the same cc (with loop wrap-around)
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    uint16_t loopLen = getMotionTimerLen(instrument);
    uint16_t nextCCIdx = 0xFFFFu;

    uint16_t scan = actions[actionIdx].nextIndex;
    while (scan != tail) {
        if (actions[scan].actionType == SEQ_ACTION_CC && actions[scan].param1 == cc
                && actions[scan].when < loopLen) {
            nextCCIdx = scan;
            break;
        }
        scan = actions[scan].nextIndex;
    }
    if (nextCCIdx == 0xFFFFu) {
        // Wrap around to the first CC point of this cc in bar 1
        scan = actions[head].nextIndex;
        while (scan != tail && scan != actionIdx) {
            if (actions[scan].actionType == SEQ_ACTION_CC && actions[scan].param1 == cc
                    && actions[scan].when < loopLen) {
                nextCCIdx = scan;
                break;
            }
            scan = actions[scan].nextIndex;
        }
    }

    if (nextCCIdx == 0xFFFFu) {
        if (slotIdx >= 0) {
            motionPlaySlots[slotIdx].active = 0;
        }
        return;
    }

    uint16_t dt = forwardDeltaTicks(act.when, actions[nextCCIdx].when, loopLen);
    if (dt == 0 || actions[nextCCIdx].param2 == val) {
        if (slotIdx >= 0) {
            motionPlaySlots[slotIdx].active = 0;
        }
        return;
    }

    if (slotIdx < 0) {
        slotIdx = (freeIdx >= 0) ? freeIdx : 0;
    }
    MotionPlaySegment &seg = motionPlaySlots[slotIdx];
    seg.active = 1;
    seg.instrument = instrument;
    seg.cc = cc;
    seg.lastSentInt = val;
    seg.startWhen = act.when;
    seg.duration = dt;
    seg.y0 = (float) val;
    seg.y1 = (float) actions[nextCCIdx].param2;
    seg.ctrl = 0.5f + ((float) act.curve / 254.0f);
    if (seg.ctrl < 0.0f) seg.ctrl = 0.0f;
    else if (seg.ctrl > 1.0f) seg.ctrl = 1.0f;
}

void Sequencer::tickMotionPlayback() {
    if (synth_ == 0) {
        return;
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        MotionPlaySegment &seg = motionPlaySlots[i];
        if (!seg.active) {
            continue;
        }
        if (muted_[seg.instrument] || !seqActivated_[seg.instrument]) {
            seg.active = 0;
            continue;
        }
        uint16_t loopLen = getMotionTimerLen(seg.instrument);
        uint16_t nowWhen = getMotionTimerNow(seg.instrument);
        uint16_t elapsed = forwardDeltaTicks(seg.startWhen, nowWhen, loopLen);
        if (elapsed >= seg.duration) {
            seg.active = 0;
            continue;
        }
        float t = (float) elapsed / (float) seg.duration;
        float u = evalQuadBezier(t, seg.ctrl);
        float y = seg.y0 + (seg.y1 - seg.y0) * u;
        if (y < 0.0f) y = 0.0f;
        else if (y > 127.0f) y = 127.0f;

        if (!synth_->ccFloatFromSequencer(seg.instrument, seg.cc, y * (1.0f / 127.0f))) {
            uint8_t yInt = (uint8_t) roundf(y);
            if (yInt != seg.lastSentInt) {
                seg.lastSentInt = yInt;
                synth_->ccFromSequencer(seg.instrument, seg.cc, yInt);
            }
        }
    }
}

void Sequencer::clearCC(uint8_t instrument, uint8_t ccFilter) {
    if (instrument >= NUMBER_OF_TIMBRES || !isSeqActivated(instrument)) {
        return;
    }
    resetMotionInstrument(instrument, (ccFilter == 0xFF || ccFilter == MOTION_CC_SUSTAIN));
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    uint16_t prev = head;
    uint16_t curr = actions[head].nextIndex;
    while (curr != tail) {
        uint16_t next = actions[curr].nextIndex;
        if (actions[curr].actionType == SEQ_ACTION_CC
                && (ccFilter == 0xFF || actions[curr].param1 == ccFilter)) {
            actions[prev].nextIndex = next;
            actions[curr].actionType = SEQ_ACTION_NONE;
            if (nextActionIndex_[instrument] == curr) {
                nextActionIndex_[instrument] = next;
            }
            if (previousActionIndex_[instrument] == curr) {
                previousActionIndex_[instrument] = prev;
            }
            curr = next;
        } else {
            prev = curr;
            curr = next;
        }
    }
    motionCursorOutOfSync[instrument] = 1;
    setSeqActivated(instrument);
}

bool Sequencer::hasMotion(uint8_t instrument, uint8_t ccFilter) const {
    if (instrument >= NUMBER_OF_TIMBRES || !seqActivated_[instrument]) {
        return false;
    }
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    uint16_t curr = actions[head].nextIndex;
    while (curr != tail && curr < SEQ_ACTION_SIZE) {
        if (actions[curr].actionType == SEQ_ACTION_CC
                && (ccFilter == 0xFF || actions[curr].param1 == ccFilter)) {
            return true;
        }
        curr = actions[curr].nextIndex;
    }
    return false;
}

bool Sequencer::isMotionCapturing(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return false;
    }
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        if (motionRecSlots[i].active && motionRecSlots[i].instrument == instrument) {
            return true;
        }
    }
    return false;
}

