/*
 * SequencerMotion.cpp — Vector Motion Recording & Continuous Quadratic Bezier Playback
 * Uses centralized seqExtra in .ram_d3 (0 bytes DTCMRAM).
 */

#include <math.h>
#include "SequencerInternal.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"
#include "stm32h7xx_hal.h"

extern RNG_HandleTypeDef hrng;

static inline bool isBlacklistedMotionCC(uint8_t cc) {
    if (cc == SEQ_CC_VOICE_ROLE || cc == SEQ_CC_VOICE_RULE) {
        return false;
    }
    if (cc == 0 || cc == 32 || (cc >= 98 && cc <= 101) || cc >= 120) {
        return true;
    }
    return false;
}

static inline bool isVoiceSelectCC(uint8_t cc) {
    return (cc == SEQ_CC_VOICE_ROLE || cc == SEQ_CC_VOICE_RULE);
}

static inline bool isDiscreteHoldCC(uint8_t cc) {
    return (cc == MOTION_CC_SUSTAIN || cc == 16 || cc == 43 || isVoiceSelectCC(cc));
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

// ---------------------------------------------------------------------------
// Intrusive O(1) Free-List Action Pool (0 bytes DTCMRAM, .seq V1..V6 compatible)
// ---------------------------------------------------------------------------

void Sequencer::resetActionPool() {
    seqExtra.actionFreeHead = 0xFFFFu;
    seqExtra.activeActionCount = 0;
    seqExtra.freeListDirty = 0;
}

void Sequencer::rebuildActionFreeList() {
    uint16_t minSlot = (uint16_t) (NUMBER_OF_TIMBRES * 2);
    if (lastFreeAction_ < minSlot) {
        lastFreeAction_ = minSlot;
    } else if (lastFreeAction_ > SEQ_ACTION_SIZE) {
        lastFreeAction_ = SEQ_ACTION_SIZE;
    }

    seqExtra.actionFreeHead = 0xFFFFu;
    seqExtra.activeActionCount = 0;
    for (uint16_t i = minSlot; i < lastFreeAction_; ++i) {
        if (actions[i].actionType == SEQ_ACTION_NONE) {
            actions[i].nextIndex = seqExtra.actionFreeHead;
            seqExtra.actionFreeHead = i;
        } else {
            seqExtra.activeActionCount++;
        }
    }
    seqExtra.freeListDirty = 0;
}

uint16_t Sequencer::allocActionSlot() {
    if (unlikely(seqExtra.freeListDirty != 0)) {
        rebuildActionFreeList();
    }
    if (seqExtra.actionFreeHead != 0xFFFFu) {
        uint16_t idx = seqExtra.actionFreeHead;
        seqExtra.actionFreeHead = actions[idx].nextIndex;
        seqExtra.activeActionCount++;
        return idx;
    }
    if (lastFreeAction_ < SEQ_ACTION_SIZE) {
        seqExtra.activeActionCount++;
        return lastFreeAction_++;
    }
    return 0xFFFFu;
}

void Sequencer::freeActionSlot(uint16_t idx) {
    uint16_t minSlot = (uint16_t) (NUMBER_OF_TIMBRES * 2);
    if (idx < minSlot || idx >= SEQ_ACTION_SIZE) {
        return;
    }
    if (unlikely(seqExtra.freeListDirty != 0)) {
        rebuildActionFreeList();
    }
    if (actions[idx].actionType == SEQ_ACTION_NONE) {
        return;
    }
    actions[idx].actionType = SEQ_ACTION_NONE;
    actions[idx].nextIndex = seqExtra.actionFreeHead;
    seqExtra.actionFreeHead = idx;
    if (seqExtra.activeActionCount > 0) {
        seqExtra.activeActionCount--;
    }
}

uint8_t Sequencer::getMemory() {
    if (unlikely(seqExtra.freeListDirty != 0)) {
        rebuildActionFreeList();
    }
    uint8_t actPct = (uint8_t) (100.0f * (float) seqExtra.activeActionCount * SEQ_ACTION_SIZE_INV);
    uint8_t evtPct = (uint8_t) ((100u * (uint32_t) seqExtra.seqActiveCount) / SEQ_EVENT_MAX);
    return (evtPct > actPct) ? evtPct : actPct;
}

uint16_t Sequencer::insertOrderedAction(
        uint8_t instrument,
        uint16_t when,
        uint8_t actionType,
        uint8_t param1,
        uint8_t param2,
        int8_t curve) {
    uint16_t newIdx = allocActionSlot();
    if (newIdx == 0xFFFFu) {
        return 0xFFFFu;
    }
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);

    uint16_t prev = head;
    uint16_t curr = actions[head].nextIndex;
    while (curr != tail && actions[curr].when <= when) {
        prev = curr;
        curr = actions[curr].nextIndex;
    }

    SeqMidiAction *na = &actions[newIdx];
    na->when = when;
    na->actionType = actionType;
    na->param1 = param1;
    na->param2 = param2;
    na->curve = curve;
    na->nextIndex = curr;
    actions[prev].nextIndex = newIdx;
    return newIdx;
}

void Sequencer::eraseCCInWindow(
        uint8_t instrument,
        uint8_t cc,
        uint16_t startWhen,
        uint16_t endWhen,
        uint16_t keepActionIdx) {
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
            freeActionSlot(curr);
            curr = next;
        } else {
            prev = curr;
            curr = next;
        }
    }
}

static void resetTrackExtra(SeqTrackExtra &tr, int t, bool resetSettings) {
    tr.motionSustainActive = 0;
    tr.motionLastTimer = 0;
    tr.motionNextAction = (uint16_t) (t * 2 + 1);
    tr.motionCursorOutOfSync = 1;
    tr.keyTransposeEnabled = 0;
    tr.noteClockDiv = 1;
    tr.motionClockDiv = 0;
    for (int n = 0; n < 5; ++n) {
        tr.soundingNotes[n] = 0;
    }
    tr.activeSub = 0xFFu;
    tr.activeSubTranspose = 0;
    tr.activeSubStartTick = 0;
    tr.activeSubIndex = 255;
    tr.activeSubLastUnique = 0;
    tr.lastHorizonTick = 0xFFFFu;
    tr.loopCount = 0u;
    tr.prevCondResult = 0u;
    for (int n = 0; n < 6; ++n) {
        tr.tiedNotes[n] = 0u;
        tr.tiedExpireTicks[n] = 0u;
    }
    tr.condRng = 0x51F3A2B1u + (uint32_t) t * 2654435761u;
    if (resetSettings) {
        tr.motionSteps = 0;
        tr.harmFollow = 1;
        tr.sceneFollow = 1;
        tr.quantGrid = 0;
        tr.quantStrength = 100;
    }
}

void seqResetGlobalAndScenes() {
    seqExtra.globalScale = 0;
    seqExtra.globalTranspose = 0;
    seqExtra.globalSwing = 50;
    seqExtra.globalVelPct = 100;
    seqExtra.globalTempoRatio = SEQ_SPEED_NORMAL;
    seqExtra.tempoHalfRem = 0;
    seqExtra.activeScene = 0xFFu;
    seqExtra.pendingScene = 0xFFu;
    seqExtra.harmGrid.numSlots = 4u;
    seqExtra.harmGrid.valid = 0u;
    seqExtra.harmGrid.slotRealSteps = 16u;
    seqExtra.sceneSyncMode = 0;
    seqExtra.fillActive = 0;
    seqExtra.muteSyncBar = 0;
    seqExtra.mutePendingMask = 0;
    seqExtra.liveChordActive = 0;
    seqExtra.liveChordHeldCount = 0;
    seqExtra.liveChordMask = 0;
    seqExtra.liveChordLastAttackTick = 0;
    seqExtra.liveChordSlot.rootMidi = 60u;
    seqExtra.liveChordSlot.noteCount = 0u;
    seqExtra.ctrlAllVelOff = 0;
    seqExtra.ctrlAllGateOff = 0;
    seqExtra.ctrlAllMicroOff = 0;
    seqExtra.ctrlAllTrpOff = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        seqExtra.kitVoiceMute[t] = 0u;
    }
    for (int sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
        SeqScene &s = seqExtra.scenes[sc];
        s.scalePacked = 0;
        s.transpose = 0;
        s.swing = 50;
        s.velPct = 100;
        s.tempoRatio = SEQ_SPEED_NORMAL;
        s.muteMask = 0;
        for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            s.roles[t] = 0;
            s.seqId[t] = (uint8_t) (sc * NUMBER_OF_TIMBRES + t);
            for (int p = 0; p < SEQ_SCENE_ARP_PARAMS; ++p) {
                s.arp[t][p] = 0;
            }
        }
        s.hasArp = 0;
        s.valid = 0;
    }
}

void seqResetLiveStepRec() {
    seqExtra.liveStepRec = 0;
    seqExtra.liveStepTrack = 0;
    seqExtra.liveStepHeldCount = 0;
    for (int n = 0; n < 5; ++n) {
        seqExtra.liveStepHeldNotes[n] = 0;
        seqExtra.liveStepRecStep[n] = 0;
        seqExtra.liveStepRecMicro[n] = 0;
        seqExtra.liveStepRecStartTick[n] = 0;
    }
    seqExtra.liveStepVel = 100;
    seqExtra.liveStepLastIdx = 0xFFu;
    seqExtra.liveStepDirty = 0;
    seqExtra.liveStepUid = 0;
    seqExtra.liveStepChordTick = 0;
}

void Sequencer::initMotionState() {
    seqExtra.absTick = 0;
    seqExtra.motionTickClock = 0;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        seqExtra.recSlots[i].active = 0;
        seqExtra.recSlots[i].instrument = 0;
        seqExtra.recSlots[i].cc = 0;
        seqExtra.recSlots[i].startVal = 0;
        seqExtra.recSlots[i].lastVal = 0;
        seqExtra.recSlots[i].peakVal = 0;
        seqExtra.recSlots[i].dir = 0;
        seqExtra.recSlots[i].startWhen = 0;
        seqExtra.recSlots[i].lastWhen = 0;
        seqExtra.recSlots[i].peakWhen = 0;
        seqExtra.recSlots[i].startActionIdx = 0xFFFFu;
        seqExtra.recSlots[i].sumArea = 0.0f;
        seqExtra.recSlots[i].peakArea = 0.0f;
        seqExtra.recSlots[i].lastUpdateTick = 0;
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        seqExtra.playSlots[i].active = 0;
        seqExtra.playSlots[i].instrument = 0;
        seqExtra.playSlots[i].cc = 0;
        seqExtra.playSlots[i].lastSentInt = 255;
        seqExtra.playSlots[i].startWhen = 0;
        seqExtra.playSlots[i].duration = 0;
        seqExtra.playSlots[i].y0 = 0.0f;
        seqExtra.playSlots[i].y1 = 0.0f;
        seqExtra.playSlots[i].ctrl = 0.5f;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        resetTrackExtra(seqExtra.tracks[t], t, true);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; ++s) {
        seqExtra.subs[s].steps = 16;
        seqExtra.subs[s].clockDiv = 1;
    }
    seqExtra.modWheelTargetCC = 1; // CC_MODWHEEL
    seqResetGlobalAndScenes();
    seqResetLiveStepRec();
    resetActionPool();
}

uint8_t Sequencer::getModWheelTargetCC() const {
    return (seqExtra.modWheelTargetCC == 0) ? 1u : seqExtra.modWheelTargetCC;
}

void Sequencer::setModWheelTargetCC(uint8_t cc) {
    seqExtra.modWheelTargetCC = (cc == 0) ? 1u : cc;
}

void Sequencer::resetMotionState() {
    seqExtra.absTick = 0;
    seqExtra.tempoHalfRem = 0;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        seqExtra.recSlots[i].active = 0;
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        seqExtra.playSlots[i].active = 0;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        resetTrackExtra(seqExtra.tracks[t], t, false);
    }
}

void Sequencer::onSequencerRewind() {
    seqExtra.absTick = 0;
    seqExtra.tempoHalfRem = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        seqExtra.tracks[t].motionLastTimer = 0;
        seqExtra.tracks[t].motionCursorOutOfSync = 1;
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        seqExtra.playSlots[i].active = 0;
    }
}

void Sequencer::markMotionCursorsOutOfSync() {
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        seqExtra.tracks[t].motionCursorOutOfSync = 1;
    }
}

static void resyncMotionCursor(uint8_t instrument, uint16_t nowWhen) {
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    uint16_t curr = actions[head].nextIndex;
    while (curr != tail && curr < SEQ_ACTION_SIZE && actions[curr].when < nowWhen) {
        curr = actions[curr].nextIndex;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    tr.motionNextAction = curr;
    tr.motionLastTimer = nowWhen;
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
    SeqTrackExtra &tr = seqExtra.tracks[instrument];

    if (tr.motionCursorOutOfSync) {
        tr.motionCursorOutOfSync = 0;
        resyncMotionCursor(instrument, nowWhen);
    }

    uint16_t startW = tr.motionLastTimer;
    if (startW == nowWhen && nowWhen != 0) {
        // Divided CC clock (CCDiv > 1) hasn't advanced on this tick
        return;
    }
    bool wrapped = false;
    if (unlikely(startW > nowWhen)) {
        uint16_t idx = tr.motionNextAction;
        while (idx != tail && idx < SEQ_ACTION_SIZE && actions[idx].when <= mMax) {
            if (actions[idx].when >= startW && actions[idx].actionType == SEQ_ACTION_CC && !muted_[instrument]) {
                onMotionActionTriggered(instrument, idx);
            }
            idx = actions[idx].nextIndex;
        }
        tr.motionNextAction = actions[head].nextIndex;
        startW = 0;
        wrapped = true;
    }

    uint16_t idx = tr.motionNextAction;
    while (idx != tail && idx < SEQ_ACTION_SIZE && actions[idx].when <= nowWhen && actions[idx].when <= mMax) {
        bool inRange = wrapped ? (actions[idx].when >= startW) : (actions[idx].when > startW || (startW == 0 && actions[idx].when == 0));
        if (inRange && actions[idx].actionType == SEQ_ACTION_CC && !muted_[instrument]) {
            onMotionActionTriggered(instrument, idx);
        }
        idx = actions[idx].nextIndex;
    }
    tr.motionNextAction = idx;
    tr.motionLastTimer = nowWhen;
}

void Sequencer::resetMotionInstrument(uint8_t instrument, bool releaseSustain) {
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        if (seqExtra.recSlots[i].active && seqExtra.recSlots[i].instrument == instrument) {
            seqExtra.recSlots[i].active = 0;
        }
    }
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (seqExtra.playSlots[i].active && seqExtra.playSlots[i].instrument == instrument) {
            seqExtra.playSlots[i].active = 0;
        }
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    if (releaseSustain && tr.motionSustainActive != 0) {
        tr.motionSustainActive = 0;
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

    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (seqExtra.playSlots[i].active && seqExtra.playSlots[i].instrument == instrument && seqExtra.playSlots[i].cc == cc) {
            seqExtra.playSlots[i].active = 0;
        }
    }

    int slotIdx = -1;
    int freeIdx = -1;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        if (seqExtra.recSlots[i].active) {
            if (seqExtra.recSlots[i].instrument == instrument && seqExtra.recSlots[i].cc == cc) {
                slotIdx = i;
                break;
            }
        } else if (freeIdx < 0) {
            freeIdx = i;
        }
    }

    if (slotIdx < 0) {
        slotIdx = (freeIdx >= 0) ? freeIdx : 0;
        MotionRecSlot &s = seqExtra.recSlots[slotIdx];
        uint16_t idx = insertOrderedAction(
            instrument, nowWhen, SEQ_ACTION_CC, cc, value,
            isDiscreteHoldCC(cc) ? SEQ_MOTION_CURVE_HOLD : 0);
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
        s.lastUpdateTick = seqExtra.motionTickClock;

        if (unlikely(setSeqActivated(instrument))) {
            displaySequencer_->refreshActivated();
        } else if (unlikely((lastFreeAction_ & 0xF) == 0)) {
            displaySequencer_->refreshMemory();
        }
        return;
    }

    MotionRecSlot &s = seqExtra.recSlots[slotIdx];
    uint16_t dtStep = forwardDeltaTicks(s.lastWhen, nowWhen, loopLen);
    int dvStep = (int) value - (int) s.lastVal;
    int absDvStep = (dvStep < 0) ? -dvStep : dvStep;

    if (dtStep > 0 && dtStep < (loopLen >> 1)) {
        eraseCCInWindow(instrument, cc, s.lastWhen, nowWhen, s.startActionIdx);
        seqExtra.tracks[instrument].motionCursorOutOfSync = 1;
    }

    if (absDvStep == 0 && (dtStep == 0 || isDiscreteHoldCC(cc))) {
        s.lastWhen = nowWhen;
        s.lastUpdateTick = seqExtra.motionTickClock;
        return;
    }

    bool isAbruptJump = (absDvStep >= MOTION_ABRUPT_DELTA && dtStep <= MOTION_ABRUPT_TICKS) || isDiscreteHoldCC(cc);
    bool isDirectionFlip = false;
    if (s.dir > 0 && (int) value <= (int) s.peakVal - MOTION_HYSTERESIS) {
        isDirectionFlip = true;
    } else if (s.dir < 0 && (int) value >= (int) s.peakVal + MOTION_HYSTERESIS) {
        isDirectionFlip = true;
    }

    bool isFitDeviation = false;
    uint16_t totalDt = forwardDeltaTicks(s.startWhen, nowWhen, loopLen);
    if (!isAbruptJump && !isDirectionFlip && totalDt >= 32 && dtStep > 0) {
        int dyTotal = (int) value - (int) s.startVal;
        if (dyTotal != 0) {
            float predArea = s.sumArea + 0.5f * ((float) s.lastVal + (float) value) * (float) dtStep;
            float uBar = (predArea / (float) totalDt - (float) s.startVal) / (float) dyTotal;
            float cEst = 3.0f * uBar - 1.0f;
            if (cEst < -0.25f || cEst > 1.25f) {
                isFitDeviation = true;
            }
        }
    }

    bool isLoopWrap = (totalDt >= (uint16_t) (loopLen - 32u));

    if (isVoiceSelectCC(cc) && dtStep <= MOTION_VOICE_DEBOUNCE_TICKS && s.startActionIdx < SEQ_ACTION_SIZE) {
        // Coalesce rapid ModWheel/encoder sweeps into a single clean keyframe in place
        actions[s.startActionIdx].param2 = value;
        actions[s.startActionIdx].curve = SEQ_MOTION_CURVE_HOLD;
        s.startVal = value;
        s.lastVal = value;
        s.peakVal = value;
        s.lastWhen = nowWhen;
        s.peakWhen = nowWhen;
        s.lastUpdateTick = seqExtra.motionTickClock;
        return;
    }

    if (isAbruptJump) {
        if (s.startActionIdx < SEQ_ACTION_SIZE) {
            actions[s.startActionIdx].curve = SEQ_MOTION_CURVE_HOLD;
        }
        uint16_t newIdx = insertOrderedAction(
            instrument, nowWhen, SEQ_ACTION_CC, cc, value, SEQ_MOTION_CURVE_HOLD);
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
            s.lastUpdateTick = seqExtra.motionTickClock;
        }
    } else if (isDirectionFlip) {
        if (s.startActionIdx < SEQ_ACTION_SIZE) {
            actions[s.startActionIdx].curve = computeBezierCurveFromArea(
                s.cc, s.startWhen, s.startVal, s.peakWhen, s.peakVal, s.peakArea, loopLen);
        }
        uint16_t inflIdx = insertOrderedAction(
            instrument, s.peakWhen, SEQ_ACTION_CC, cc, s.peakVal, 0);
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
            s.lastUpdateTick = seqExtra.motionTickClock;
        }
    } else if (isFitDeviation || isLoopWrap) {
        if (s.startActionIdx < SEQ_ACTION_SIZE) {
            actions[s.startActionIdx].curve = computeBezierCurveByte(s, loopLen);
        }
        uint16_t inflIdx = insertOrderedAction(
            instrument, s.lastWhen, SEQ_ACTION_CC, cc, s.lastVal, 0);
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
            s.lastUpdateTick = seqExtra.motionTickClock;
        }
    } else {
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
        s.lastUpdateTick = seqExtra.motionTickClock;
    }

    if (unlikely((lastFreeAction_ & 0xF) == 0)) {
        displaySequencer_->refreshMemory();
    }
}

void Sequencer::flushMotionRecorders(bool forceAll) {
    seqExtra.motionTickClock++;
    for (int i = 0; i < MOTION_MAX_REC_SLOTS; ++i) {
        MotionRecSlot &s = seqExtra.recSlots[i];
        if (!s.active) {
            continue;
        }
        uint16_t loopLen = getMotionTimerLen(s.instrument);
        uint16_t nowWhen = getMotionTimerNow(s.instrument);
        uint16_t idleTicks = forwardDeltaTicks(s.lastWhen, nowWhen, loopLen);
        bool stopRec = forceAll || !isMotionRecording(s.instrument);

        if (stopRec || idleTicks >= MOTION_PLATEAU_TICKS) {
            if (!isDiscreteHoldCC(s.cc) && (s.lastWhen != s.startWhen || s.lastVal != s.startVal)) {
                if (s.startActionIdx < SEQ_ACTION_SIZE) {
                    actions[s.startActionIdx].curve = computeBezierCurveByte(s, loopLen);
                }
                insertOrderedAction(
                    s.instrument, s.lastWhen, SEQ_ACTION_CC, s.cc, s.lastVal, SEQ_MOTION_CURVE_HOLD);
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
        seqExtra.tracks[instrument].motionSustainActive = (val >= 64) ? 1u : 0u;
    }

    if (!synth_->ccFloatFromSequencer(instrument, cc, (float) val * (1.0f / 127.0f))) {
        synth_->ccFromSequencer(instrument, cc, val);
    }

    int slotIdx = -1;
    int freeIdx = -1;
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (seqExtra.playSlots[i].active) {
            if (seqExtra.playSlots[i].instrument == instrument && seqExtra.playSlots[i].cc == cc) {
                slotIdx = i;
                break;
            }
        } else if (freeIdx < 0) {
            freeIdx = i;
        }
    }

    if (act.curve == SEQ_MOTION_CURVE_HOLD || isDiscreteHoldCC(cc)) {
        if (slotIdx >= 0) {
            seqExtra.playSlots[slotIdx].active = 0;
        }
        return;
    }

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
            seqExtra.playSlots[slotIdx].active = 0;
        }
        return;
    }

    uint16_t dt = forwardDeltaTicks(act.when, actions[nextCCIdx].when, loopLen);
    if (dt == 0 || actions[nextCCIdx].param2 == val) {
        if (slotIdx >= 0) {
            seqExtra.playSlots[slotIdx].active = 0;
        }
        return;
    }

    if (slotIdx < 0) {
        slotIdx = (freeIdx >= 0) ? freeIdx : 0;
    }
    MotionPlaySegment &seg = seqExtra.playSlots[slotIdx];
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
        MotionPlaySegment &seg = seqExtra.playSlots[i];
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
            freeActionSlot(curr);
            curr = next;
        } else {
            prev = curr;
            curr = next;
        }
    }
    seqExtra.tracks[instrument].motionCursorOutOfSync = 1;
    setSeqActivated(instrument);
    if (displaySequencer_ != 0) {
        displaySequencer_->refreshMemory();
    }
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
        if (seqExtra.recSlots[i].active && seqExtra.recSlots[i].instrument == instrument) {
            return true;
        }
    }
    return false;
}

static uint8_t ccGenRandByte(uint32_t salt) {
    if ((hrng.Instance->SR & RNG_SR_DRDY) != 0u) {
        return (uint8_t) (hrng.Instance->DR & 0xFFu);
    }
    uint32_t x = seqExtra.absTick ^ (salt * 2654435761u);
    x ^= (x >> 13);
    return (uint8_t) (x & 0xFFu);
}

void Sequencer::generateCCMotion(uint8_t instrument, uint8_t ccFilter, uint8_t shapeIdx) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    uint8_t cc = (ccFilter == 0xFFu) ? 1u : ccFilter;
    clearCC(instrument, cc);

    uint16_t loopLen = getMotionTimerLen(instrument);
    if (loopLen < 64u) {
        loopLen = 64u;
    }

    if (cc == SEQ_CC_VOICE_ROLE || cc == SEQ_CC_VOICE_RULE) {
        uint8_t maxVal = (cc == SEQ_CC_VOICE_ROLE) ? (uint8_t) CPT_PART_COUNT : (uint8_t) CPT_RULE_COUNT;
        static const uint8_t rolePatterns[4][4] = {
            { CPT_PART_ALL,   CPT_PART_LOWER, CPT_PART_UPPER,   CPT_PART_ALL },
            { CPT_PART_EVEN,  CPT_PART_ODD,   CPT_PART_RISE,    CPT_PART_FALL },
            { CPT_PART_BASS,  CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_OUTER },
            { CPT_PART_ALL,   CPT_PART_RISE,  CPT_PART_DIVISI,  CPT_PART_FALL }
        };
        uint8_t pat = shapeIdx & 3u;
        for (uint8_t q = 0; q < 4u; ++q) {
            uint16_t when = (uint16_t) (((uint32_t) q * (uint32_t) loopLen) / 4u);
            uint8_t val = (cc == SEQ_CC_VOICE_ROLE)
                ? rolePatterns[pat][q]
                : (uint8_t) (ccGenRandByte((uint32_t) q + (uint32_t) shapeIdx * 7u) % maxVal);
            if (val >= maxVal) val = 0u;
            insertOrderedAction(instrument, when, SEQ_ACTION_CC, cc, val, SEQ_MOTION_CURVE_HOLD);
        }
    } else {
        uint8_t fam = seqExtra.tracks[instrument].profile.family;
        // Tailor shape cycle order & modulation depth to the track's shared TrackProfile
        // CHORD: favors lush breathing waves & slow swells first
        // PERC:  favors punchy rhythmic decays & stepped S&H groove first
        static const uint8_t shapeOrderChord[4] = { 0u, 1u, 0u, 2u };
        static const uint8_t shapeOrderPerc[4]  = { 2u, 3u, 2u, 1u };
        uint8_t sh = (fam == SEQ_TRK_FAM_CHORD) ? shapeOrderChord[shapeIdx & 3u]
                   : ((fam == SEQ_TRK_FAM_PERC) ? shapeOrderPerc[shapeIdx & 3u] : (shapeIdx & 3u));
        bool gentle = (fam == SEQ_TRK_FAM_CHORD);

        if (sh == 0u) {
            // 0: Smooth Wave (4 Bezier nodes breathing across loop)
            static const uint8_t waveStd[4]    = { 16u, 114u, 24u, 118u };
            static const uint8_t waveGentle[4] = { 32u,  98u, 42u, 106u };
            const uint8_t *w = gentle ? waveGentle : waveStd;
            for (uint8_t k = 0; k < 4u; ++k) {
                uint16_t when = (uint16_t) (((uint32_t) k * (uint32_t) loopLen) / 4u);
                insertOrderedAction(instrument, when, SEQ_ACTION_CC, cc, w[k], 0);
            }
        } else if (sh == 1u) {
            // 1: Exponential Rising Ramp (build-up sweep)
            insertOrderedAction(instrument, 0u, SEQ_ACTION_CC, cc, gentle ? 28u : 12u, gentle ? 25 : 45);
            insertOrderedAction(instrument, (uint16_t) (loopLen - 16u), SEQ_ACTION_CC, cc, gentle ? 108u : 122u, SEQ_MOTION_CURVE_HOLD);
        } else if (sh == 2u) {
            // 2: Rhythmic Falling Pluck / Decay (4 exponential decays per loop)
            uint16_t seg = (uint16_t) (loopLen / 4u);
            if (seg < 16u) seg = 16u;
            for (uint8_t k = 0; k < 4u; ++k) {
                uint16_t t0 = (uint16_t) (k * seg);
                uint16_t t1 = (uint16_t) (t0 + seg - 8u);
                if (t1 >= loopLen) t1 = (uint16_t) (loopLen - 1u);
                insertOrderedAction(instrument, t0, SEQ_ACTION_CC, cc, (k & 1u) ? 98u : 122u, (fam == SEQ_TRK_FAM_PERC) ? -70 : -55);
                insertOrderedAction(instrument, t1, SEQ_ACTION_CC, cc, 18u, SEQ_MOTION_CURVE_HOLD);
            }
        } else {
            // 3: Stepped S&H Random (8 quantized steps across loop)
            for (uint8_t k = 0; k < 8u; ++k) {
                uint16_t when = (uint16_t) (((uint32_t) k * (uint32_t) loopLen) / 8u);
                uint8_t val = (uint8_t) (16u + (ccGenRandByte((uint32_t) k + 17u) % 106u));
                insertOrderedAction(instrument, when, SEQ_ACTION_CC, cc, val, SEQ_MOTION_CURVE_HOLD);
            }
        }
    }

    setSeqActivated(instrument);
    seqExtra.tracks[instrument].motionCursorOutOfSync = 1;
}

void Sequencer::generateSyrinxMotion(uint8_t instrument, uint8_t spice) {
    if (instrument >= NUMBER_OF_TIMBRES || synth_ == 0) {
        return;
    }
    uint16_t loopLen = getMotionTimerLen(instrument);
    if (loopLen < 64u) {
        loopLen = 64u;
    }

    const uint8_t cc1 = synth_->getUserCC(0u); // Pitch Contour
    const uint8_t cc2 = synth_->getUserCC(1u); // Trill Rate
    const uint8_t cc3 = synth_->getUserCC(2u); // Syrinx Roughness
    const uint8_t cc4 = synth_->getUserCC(3u); // Phrase / Gap

    // UserCC1: Pitch Contour (alternating falling / flat / rising arches)
    if (!isBlacklistedMotionCC(cc1)) {
        clearCC(instrument, cc1);
        static const uint8_t kContourNodes[4] = { 26u, 64u, 98u, 52u };
        for (uint8_t k = 0; k < 4u; ++k) {
            uint16_t when = (uint16_t) (((uint32_t) k * (uint32_t) loopLen) / 4u);
            uint8_t jitter = (uint8_t) (ccGenRandByte((uint32_t) k + 11u) % 21u);
            int val = (int) kContourNodes[k] + (int) jitter - 10;
            if (val < 8) val = 8;
            if (val > 120) val = 120;
            insertOrderedAction(instrument, when, SEQ_ACTION_CC, cc1, (uint8_t) val, 0);
        }
    }

    // UserCC2: Trill Rate (breathing smooth Bezier wave)
    if (!isBlacklistedMotionCC(cc2)) {
        clearCC(instrument, cc2);
        uint8_t peak = (uint8_t) (74u + (spice * 44u) / 100u);
        uint8_t vals[4] = { 18u, peak, 32u, (uint8_t) (peak > 16u ? peak - 14u : peak) };
        for (uint8_t k = 0; k < 4u; ++k) {
            uint16_t when = (uint16_t) (((uint32_t) k * (uint32_t) loopLen) / 4u);
            insertOrderedAction(instrument, when, SEQ_ACTION_CC, cc2, vals[k], 0);
        }
    }

    // UserCC3: Syrinx Roughness (stepped pulses driving pure <-> clicks/rasp on STR)
    if (!isBlacklistedMotionCC(cc3)) {
        clearCC(instrument, cc3);
        uint8_t maxRough = (uint8_t) (48u + (spice * 74u) / 100u);
        for (uint8_t k = 0; k < 6u; ++k) {
            uint16_t when = (uint16_t) (((uint32_t) k * (uint32_t) loopLen) / 6u);
            uint8_t r = ccGenRandByte((uint32_t) k * 5u + 29u);
            uint8_t val = (uint8_t) (10u + (r % (maxRough > 10u ? maxRough : 11u)));
            insertOrderedAction(instrument, when, SEQ_ACTION_CC, cc3, val, SEQ_MOTION_CURVE_HOLD);
        }
    }

    // UserCC4: Throat (Formant Morph across Deep -> Cavernous -> Nasal -> High Cry)
    if (!isBlacklistedMotionCC(cc4)) {
        clearCC(instrument, cc4);
        static const uint8_t kThroatNodes[4] = { 12u, 48u, 88u, 120u };
        for (uint8_t k = 0; k < 4u; ++k) {
            uint16_t when = (uint16_t) (((uint32_t) k * (uint32_t) loopLen) / 4u);
            uint8_t shift = (uint8_t) ((ccGenRandByte((uint32_t) k * 3u + 41u) + spice) & 3u);
            insertOrderedAction(instrument, when, SEQ_ACTION_CC, cc4, kThroatNodes[shift], 0);
        }
    }

    setSeqActivated(instrument);
    seqExtra.tracks[instrument].motionCursorOutOfSync = 1;
}
