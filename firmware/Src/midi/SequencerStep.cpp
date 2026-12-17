/*
 * SequencerStep.cpp — Step Sequencer, Hypersteps (Sub 1..6), & Scale Quantizer
 */

#include "SequencerInternal.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"

// 12-bit pitch-class masks relative to scaleRoot (bit 0 = root, bit 1 = m2, ..., bit 11 = M7)
static const uint16_t seqScaleMasks[SEQ_SCALE_COUNT] = {
    0x0FFFu, // 0: Chromatic (Off)
    0x0AB5u, // 1: Major          (0,2,4,5,7,9,11)
    0x05ADu, // 2: Natural Minor  (0,2,3,5,7,8,10)
    0x06ADu, // 3: Dorian         (0,2,3,5,7,9,10)
    0x05ABu, // 4: Phrygian       (0,1,3,5,7,8,10)
    0x0AC5u, // 5: Lydian         (0,2,4,6,7,9,11)
    0x06B5u, // 6: Mixolydian     (0,2,4,5,7,9,10)
    0x09ADu, // 7: Harmonic Minor (0,2,3,5,7,8,11)
    0x04A9u, // 8: Pentatonic Min (0,3,5,7,10)
    0x0295u  // 9: Pentatonic Maj (0,2,4,7,9)
};

static inline uint8_t quantizeNoteToScale(uint8_t instrument, int16_t pitch) {
    if (pitch < 1) pitch = 1;
    if (pitch > 126) pitch = 126;
    if (instrument >= NUMBER_OF_TIMBRES || seqExtra.tracks[instrument].harmFollow == 0) {
        return (uint8_t) pitch;
    }
    uint8_t packed = seqExtra.globalScale;
    uint8_t st = packed & 0x0Fu;
    if (st == 0 || st >= SEQ_SCALE_COUNT) {
        return (uint8_t) pitch;
    }
    uint16_t mask = seqScaleMasks[st];
    uint8_t root = ((packed >> 4) & 0x0Fu) % 12u;
    int pc = ((int) pitch - (int) root) % 12;
    if (pc < 0) pc += 12;
    if (mask & (1u << pc)) {
        return (uint8_t) pitch;
    }
    // Snap to closest scale degree (preferring downward on ties for stable voice-leading)
    for (int d = 1; d <= 6; ++d) {
        int downPc = (pc - d + 12) % 12;
        if ((mask & (1u << downPc)) && (pitch - d >= 1)) {
            return (uint8_t) (pitch - d);
        }
        int upPc = (pc + d) % 12;
        if ((mask & (1u << upPc)) && (pitch + d <= 126)) {
            return (uint8_t) (pitch + d);
        }
    }
    return (uint8_t) pitch;
}

uint8_t Sequencer::applyTrackPitch(uint8_t instrument, uint8_t rawNote, int8_t extraTrp) const {
    int16_t sceneTrp = (instrument < NUMBER_OF_TIMBRES && seqExtra.tracks[instrument].harmFollow != 0)
        ? (int16_t) seqExtra.globalTranspose
        : 0;
    int16_t pitch = (int16_t) rawNote + (int16_t) transpose_[instrument] + sceneTrp + (int16_t) extraTrp;
    return quantizeNoteToScale(instrument, pitch);
}

static inline uint16_t applySwingToTimer(uint16_t timer) {
    uint8_t swing = seqExtra.globalSwing;
    if (swing <= 50u) {
        return timer;
    }
    if (swing > 75u) {
        swing = 75u;
    }
    uint16_t split = (uint16_t) ((128u * (uint16_t) swing) / 100u);
    uint16_t posInPair = timer & 127u;
    uint16_t warpedPos;
    if (posInPair < split) {
        warpedPos = (uint16_t) (((uint32_t) posInPair * 64u) / (uint32_t) split);
    } else {
        uint16_t rem = (uint16_t) (128u - split);
        warpedPos = (uint16_t) (64u + (((uint32_t) (posInPair - split) * 64u) / (uint32_t) rem));
        if (warpedPos > 127u) {
            warpedPos = 127u;
        }
    }
    return (uint16_t) ((timer & ~127u) | warpedPos);
}

static inline uint8_t applyGlobalVel(uint8_t vel) {
    if (vel == 0) return 0;
    uint8_t pct = seqExtra.globalVelPct;
    if (pct == 100u) return vel;
    int scaled = ((int) vel * (int) pct + 50) / 100;
    if (scaled < 1) scaled = 1;
    else if (scaled > 127) scaled = 127;
    return (uint8_t) scaled;
}

void Sequencer::emitTrackNoteOff(uint8_t instrument) {
    if (instrument >= NUMBER_OF_TIMBRES || synth_ == 0) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    for (int n = 0; n < 5; ++n) {
        uint8_t pitch = tr.soundingNotes[n];
        if (pitch != 0) {
            tr.soundingNotes[n] = 0;
            synth_->noteOffFromSequencer(instrument, (int16_t) pitch);
        }
    }
}

void Sequencer::emitStepCellNotes(int instrument, const StepSeqValue &cell, int8_t extraTrp) {
    uint8_t vel = applyGlobalVel(cell.values[2]);
    if (vel == 0 || instrument < 0 || instrument >= NUMBER_OF_TIMBRES || synth_ == 0) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    int emitted = 0;
    for (int n = 0; n < 5; ++n) {
        uint8_t raw = cell.values[3 + n];
        if (raw == 0 || raw >= SEQ_STEP_SUB_BASE) {
            continue;
        }
        uint8_t pitch = applyTrackPitch((uint8_t) instrument, raw, extraTrp);
        bool dup = false;
        for (int k = 0; k < emitted; ++k) {
            if (tr.soundingNotes[k] == pitch) {
                dup = true;
                break;
            }
        }
        if (dup) {
            continue;
        }
        tr.soundingNotes[emitted++] = pitch;
        synth_->noteOnFromSequencer((uint8_t) instrument, (int16_t) pitch, vel);
    }
}

void Sequencer::writeLiveStepCell(int instrument, uint8_t recIdx) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES || seqExtra.liveStepHeldCount == 0u) {
        return;
    }
    int seqNumber = instrumentStepSeq_[instrument];
    StepSeqValue cell;
    cell.full = 0;
    cell.unique = seqExtra.liveStepUid;
    cell.values[2] = seqExtra.liveStepVel;
    for (int n = 0; n < seqExtra.liveStepHeldCount && n < 5; ++n) {
        cell.values[3 + n] = seqExtra.liveStepHeldNotes[n];
    }
    stepNotes[seqNumber][recIdx] = cell;
    if (unlikely(!stepActivated_[seqNumber])) {
        stepActivated_[seqNumber] = true;
    }
    // Prevent double-triggering the note we just played live on the keyboard
    if (instrumentStepIndex_[instrument] != recIdx) {
        emitTrackNoteOff((uint8_t) instrument);
        instrumentStepIndex_[instrument] = recIdx;
    }
    instrumentStepLastUnique_[instrument] = seqExtra.liveStepUid;
    seqExtra.liveStepLastIdx = recIdx;
    seqExtra.liveStepDirty = 1;
}

void Sequencer::processStepTrack(int instrument, uint16_t endTimer) {
    if (seqExtra.liveStepRec != 0 && instrument == (int) seqExtra.liveStepTrack && seqExtra.liveStepHeldCount > 0u) {
        uint8_t recIdx = (uint8_t) (endTimer >> 4);
        if (recIdx != seqExtra.liveStepLastIdx) {
            writeLiveStepCell(instrument, recIdx);
        }
        return;
    }
    if (!stepActivated_[instrumentStepSeq_[instrument]] || muted_[instrument]) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    uint16_t warpedTimer = applySwingToTimer(endTimer);
    uint8_t currentIndex = (uint8_t) (warpedTimer >> 4);
    if (instrumentStepIndex_[instrument] == currentIndex) {
        return;
    }
    int seqNumber = instrumentStepSeq_[instrument];
    instrumentStepIndex_[instrument] = currentIndex;
    uint16_t newUnique = stepNotes[seqNumber][currentIndex].unique;

    if (instrumentStepLastUnique_[instrument] == newUnique && currentIndex != 0) {
        return;
    }
    instrumentStepLastUnique_[instrument] = newUnique;

    // Release exactly the notes previously emitted by this track
    emitTrackNoteOff((uint8_t) instrument);

    uint8_t v3 = stepNotes[seqNumber][currentIndex].values[3];
    if (v3 >= SEQ_STEP_SUB_BASE && v3 < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT)) {
        // Hyperstep: trigger Sub 1..6 looping over this parent step's duration
        uint8_t subIdx = (uint8_t) (v3 - SEQ_STEP_SUB_BASE);
        int16_t trp = (int16_t) stepNotes[seqNumber][currentIndex].values[2] - (int16_t) SEQ_SUB_TRANSP_ZERO;
        if (trp < -24) trp = -24;
        else if (trp > 24) trp = 24;
        tr.activeSub = subIdx;
        tr.activeSubTranspose = (int8_t) trp;
        tr.activeSubStartTick = seqExtra.absTick;
        tr.activeSubIndex = 255;
        tr.activeSubLastUnique = 0;
        return;
    }

    // Normal note(s) or empty step: stop any active Hyperstep on this track
    tr.activeSub = 0xFFu;
    emitStepCellNotes(instrument, stepNotes[seqNumber][currentIndex], 0);
}

void Sequencer::processSubTrack(int instrument) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    uint8_t subIdx = tr.activeSub;
    if (subIdx >= SEQ_SUB_COUNT || muted_[instrument]) {
        return;
    }
    uint8_t subLenSteps = getSubSteps(subIdx);
    uint16_t subLoopTicks = (uint16_t) ((uint16_t) subLenSteps * 64u);
    if (subLoopTicks == 0) {
        return;
    }
    uint8_t div = getSubClockDiv(subIdx);
    uint32_t elapsed = seqExtra.absTick - tr.activeSubStartTick;
    uint32_t divElapsed = (div > 1u) ? (elapsed / (uint32_t) div) : elapsed;
    uint16_t subTimer = (uint16_t) (divElapsed % (uint32_t) subLoopTicks);
    uint8_t curIdx = (uint8_t) (subTimer >> 4);

    if (tr.activeSubIndex == curIdx) {
        return;
    }
    tr.activeSubIndex = curIdx;

    int subSeqSlot = NUMBER_OF_TIMBRES + subIdx; // stepNotes[6..11]
    uint16_t newUnique = stepNotes[subSeqSlot][curIdx].unique;
    if (tr.activeSubLastUnique == newUnique && curIdx != 0) {
        return;
    }
    tr.activeSubLastUnique = newUnique;

    emitTrackNoteOff((uint8_t) instrument);
    emitStepCellNotes(instrument, stepNotes[subSeqSlot][curIdx], tr.activeSubTranspose);
}

// ---------------------------------------------------------------------------
// Scale & Sub-sequence accessors
// ---------------------------------------------------------------------------

uint8_t Sequencer::getSubSteps(int subIdx) const {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return 16;
    uint8_t s = seqExtra.subs[subIdx].steps;
    return (s < 1u) ? 1u : ((s > 64u) ? 64u : s);
}

void Sequencer::setSubSteps(int subIdx, uint8_t steps) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    if (steps < 1u) steps = 1u;
    if (steps > 64u) steps = 64u;
    seqExtra.subs[subIdx].steps = steps;
}

uint8_t Sequencer::getSubClockDiv(int subIdx) const {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return 1;
    uint8_t d = seqExtra.subs[subIdx].clockDiv;
    return (d < 1u) ? 1u : ((d > 32u) ? 32u : d);
}

void Sequencer::setSubClockDiv(int subIdx, uint8_t div) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    if (div < 1u) div = 1u;
    if (div > 32u) div = 32u;
    seqExtra.subs[subIdx].clockDiv = div;
}

uint8_t Sequencer::getScaleRoot() const {
    return ((seqExtra.globalScale >> 4) & 0x0Fu) % 12u;
}

void Sequencer::setScaleRoot(uint8_t root) {
    uint8_t st = seqExtra.globalScale & 0x0Fu;
    seqExtra.globalScale = (uint8_t) (((root % 12u) << 4) | st);
}

uint8_t Sequencer::getScaleType() const {
    uint8_t st = seqExtra.globalScale & 0x0Fu;
    return (st < SEQ_SCALE_COUNT) ? st : 0;
}

void Sequencer::setScaleType(uint8_t type) {
    uint8_t root = ((seqExtra.globalScale >> 4) & 0x0Fu) % 12u;
    uint8_t st = (type < SEQ_SCALE_COUNT) ? type : 0;
    seqExtra.globalScale = (uint8_t) ((root << 4) | st);
}

uint8_t Sequencer::getGlobalScalePacked() const {
    return seqExtra.globalScale;
}

void Sequencer::setGlobalScalePacked(uint8_t packed) {
    uint8_t root = ((packed >> 4) & 0x0Fu) % 12u;
    uint8_t st = packed & 0x0Fu;
    if (st >= SEQ_SCALE_COUNT) st = 0;
    seqExtra.globalScale = (uint8_t) ((root << 4) | st);
}

bool Sequencer::isTrackHarmFollow(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return true;
    return seqExtra.tracks[instrument].harmFollow != 0;
}

void Sequencer::setTrackHarmFollow(uint8_t instrument, bool enable) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    seqExtra.tracks[instrument].harmFollow = enable ? 1u : 0u;
}

bool Sequencer::isTrackSceneFollow(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return true;
    return seqExtra.tracks[instrument].sceneFollow != 0;
}

void Sequencer::setTrackSceneFollow(uint8_t instrument, bool enable) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    seqExtra.tracks[instrument].sceneFollow = enable ? 1u : 0u;
}

// ---------------------------------------------------------------------------
// Global Performance Modifiers & Scenes (0 bytes DTCMRAM — .ram_d3)
// ---------------------------------------------------------------------------

int8_t Sequencer::getGlobalTranspose() const {
    return seqExtra.globalTranspose;
}

void Sequencer::setGlobalTranspose(int8_t trp) {
    if (trp < -24) trp = -24;
    else if (trp > 24) trp = 24;
    seqExtra.globalTranspose = trp;
}

uint8_t Sequencer::getGlobalSwing() const {
    uint8_t s = seqExtra.globalSwing;
    return (s < 50u) ? 50u : ((s > 75u) ? 75u : s);
}

void Sequencer::setGlobalSwing(uint8_t swingPct) {
    if (swingPct < 50u) swingPct = 50u;
    else if (swingPct > 75u) swingPct = 75u;
    seqExtra.globalSwing = swingPct;
}

uint8_t Sequencer::getGlobalVelPct() const {
    uint8_t v = seqExtra.globalVelPct;
    return (v < 25u) ? 25u : ((v > 150u) ? 150u : v);
}

void Sequencer::setGlobalVelPct(uint8_t velPct) {
    if (velPct < 25u) velPct = 25u;
    else if (velPct > 150u) velPct = 150u;
    seqExtra.globalVelPct = velPct;
}

uint8_t Sequencer::getGlobalTempoRatio() const {
    return (seqExtra.globalTempoRatio < SEQ_SPEED_COUNT) ? seqExtra.globalTempoRatio : SEQ_SPEED_NORMAL;
}

void Sequencer::setGlobalTempoRatio(uint8_t ratio) {
    if (ratio >= SEQ_SPEED_COUNT) ratio = SEQ_SPEED_NORMAL;
    seqExtra.globalTempoRatio = ratio;
    seqExtra.tempoHalfRem = 0;
}

uint8_t Sequencer::getActiveScene() const {
    return seqExtra.activeScene;
}

uint8_t Sequencer::getPendingScene() const {
    return seqExtra.pendingScene;
}

uint8_t Sequencer::getSceneSyncMode() const {
    return (seqExtra.sceneSyncMode <= 2u) ? seqExtra.sceneSyncMode : 0u;
}

void Sequencer::setSceneSyncMode(uint8_t mode) {
    seqExtra.sceneSyncMode = (mode <= 2u) ? mode : 0u;
}

bool Sequencer::isSceneValid(uint8_t idx) const {
    if (idx >= SEQ_SCENE_COUNT) return false;
    return seqExtra.scenes[idx].valid != 0;
}

void Sequencer::getSceneParams(uint8_t idx, uint8_t &scalePacked, int8_t &trp, uint8_t &swing, uint8_t &velPct, uint8_t &tempoRatio, uint8_t &muteMask) const {
    if (idx >= SEQ_SCENE_COUNT) {
        scalePacked = 0;
        trp = 0;
        swing = 50;
        velPct = 100;
        tempoRatio = SEQ_SPEED_NORMAL;
        muteMask = 0;
        return;
    }
    const SeqScene &sc = seqExtra.scenes[idx];
    scalePacked = sc.scalePacked;
    trp = sc.transpose;
    swing = (sc.swing < 50u) ? 50u : ((sc.swing > 75u) ? 75u : sc.swing);
    velPct = (sc.velPct < 25u) ? 25u : ((sc.velPct > 150u) ? 150u : sc.velPct);
    tempoRatio = (sc.tempoRatio < SEQ_SPEED_COUNT) ? sc.tempoRatio : SEQ_SPEED_NORMAL;
    muteMask = sc.muteMask;
}

void Sequencer::storeCurrentToScene(uint8_t idx) {
    if (idx >= SEQ_SCENE_COUNT) return;
    SeqScene &sc = seqExtra.scenes[idx];
    sc.scalePacked = getGlobalScalePacked();
    sc.transpose = getGlobalTranspose();
    sc.swing = getGlobalSwing();
    sc.velPct = getGlobalVelPct();
    sc.tempoRatio = getGlobalTempoRatio();
    uint8_t mMask = 0;
    bool captureArp = (synth_ != 0 && synth_->isArpDetached());
    sc.hasArp = captureArp ? 1u : 0u;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (!isTrackSceneFollow((uint8_t) t) || (synth_ != 0 && !synth_->isTimbreActive((uint8_t) t))) {
            mMask |= (uint8_t) (1u << t);
            sc.roles[t] = 0u;
            for (int p = 0; p < SEQ_SCENE_ARP_PARAMS; ++p) {
                sc.arp[t][p] = 0u;
            }
            continue;
        }
        if (muted_[t]) {
            mMask |= (uint8_t) (1u << t);
        }
        sc.roles[t] = (synth_ != 0) ? synth_->getTimbre(t)->getCptPartMode() : 0u;
        if (captureArp) {
            synth_->getTimbreArpState((uint8_t) t, sc.arp[t]);
        }
    }
    sc.muteMask = mMask;
    sc.valid = 1;
    seqExtra.activeScene = idx;
    seqExtra.pendingScene = 0xFFu;
}

bool Sequencer::isLiveStepRecording() const {
    return seqExtra.liveStepRec != 0;
}

void Sequencer::setLiveStepRecording(uint8_t instrument, bool enable) {
    seqExtra.liveStepRec = (enable && instrument < NUMBER_OF_TIMBRES) ? 1u : 0u;
    seqExtra.liveStepTrack = (instrument < NUMBER_OF_TIMBRES) ? instrument : 0u;
    seqExtra.liveStepHeldCount = 0;
    for (int n = 0; n < 5; ++n) {
        seqExtra.liveStepHeldNotes[n] = 0;
    }
    seqExtra.liveStepLastIdx = 0xFFu;
    seqExtra.liveStepUid = 0;
}

uint8_t Sequencer::getLivePlayheadIndex(uint8_t instrument) const {
    if (!running_ || instrument >= NUMBER_OF_TIMBRES) {
        return 0xFFu;
    }
    return (uint8_t) (getNoteTimerNow(instrument) >> 4);
}

bool Sequencer::consumeLiveStepDirty() {
    if (seqExtra.liveStepDirty != 0) {
        seqExtra.liveStepDirty = 0;
        return true;
    }
    return false;
}

void Sequencer::copyScene(uint8_t srcIdx, uint8_t dstIdx) {
    if (srcIdx >= SEQ_SCENE_COUNT || dstIdx >= SEQ_SCENE_COUNT || srcIdx == dstIdx) {
        return;
    }
    if (seqExtra.scenes[srcIdx].valid == 0) {
        return;
    }
    seqExtra.scenes[dstIdx] = seqExtra.scenes[srcIdx];
}

void Sequencer::applySceneNow(uint8_t idx, bool synthOnly) {
    if (idx >= SEQ_SCENE_COUNT) return;
    const SeqScene &sc = seqExtra.scenes[idx];
    if (sc.valid != 0) {
        if (!synthOnly) {
            setGlobalScalePacked(sc.scalePacked);
            setGlobalTranspose(sc.transpose);
            setGlobalSwing(sc.swing);
            setGlobalVelPct(sc.velPct);
            setGlobalTempoRatio(sc.tempoRatio);
        }
        bool applyArp = (sc.hasArp != 0 && synth_ != 0 && synth_->isArpDetached());
        for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if (!isTrackSceneFollow((uint8_t) t) || (synth_ != 0 && !synth_->isTimbreActive((uint8_t) t))) {
                continue;
            }
            if (!synthOnly) {
                bool targetMute = ((sc.muteMask & (1u << t)) != 0);
                if (muted_[t] != targetMute) {
                    setMuted((uint8_t) t, targetMute);
                }
            }
            if (synth_ != 0) {
                synth_->ccFromSequencer((uint8_t) t, SEQ_CC_VOICE_ROLE, sc.roles[t]);
            }
            if (applyArp) {
                synth_->setTimbreArpState((uint8_t) t, sc.arp[t]);
            }
        }
    }
    seqExtra.activeScene = idx;
    seqExtra.pendingScene = 0xFFu;
}

void Sequencer::recallScene(uint8_t idx, bool fromMidi) {
    if (idx >= SEQ_SCENE_COUNT) return;
    if (seqExtra.scenes[idx].valid == 0) {
        if (fromMidi) {
            return;
        }
        // Recalling an empty scene from UI snapshots current live state into it
        storeCurrentToScene(idx);
        if (synth_ != 0) {
            synth_->sendMidiCCOut(114u, idx);
        }
        return;
    }
    if (fromMidi && seqExtra.activeScene == idx && seqExtra.pendingScene == 0xFFu) {
        return;
    }
    if (!running_ || seqExtra.sceneSyncMode == 0u) {
        applySceneNow(idx);
    } else {
        seqExtra.pendingScene = idx;
    }
    if (!fromMidi && synth_ != 0) {
        synth_->sendMidiCCOut(114u, idx);
    }
}

// ---------------------------------------------------------------------------
// Unified Step / Sub-sequence Helpers (stepNotes[0..5] & stepNotes[6..11])
// ---------------------------------------------------------------------------

static bool stepTrackHasAnyNote(int seqSlot) {
    for (int s = 0; s < 256; s++) {
        for (int n = 3; n <= 7; n++) {
            if (stepNotes[seqSlot][s].values[n] != 0) {
                return true;
            }
        }
    }
    return false;
}

static bool stepCellHasAnyNote(const StepSeqValue &cell) {
    for (int n = 3; n <= 7; n++) {
        if (cell.values[n] != 0) {
            return true;
        }
    }
    return false;
}

bool Sequencer::recordNotesToSlot(int seqSlot, int uidIdx, bool isSub, int stepCursor, int stepSize) {
    uint16_t uid = stepUniqueValue_[uidIdx]++;
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqSlot][s].full = tmpStepValue_.full;
        stepNotes[seqSlot][s].unique = uid;
    }
    bool moreThanOneNote = (tmpStepValue_.values[4] > 0);
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
    if (!isSub && unlikely(!stepActivated_[seqSlot])) {
        stepActivated_[seqSlot] = true;
    }
    return moreThanOneNote;
}

void Sequencer::clearPartInSlot(int seqSlot, int uidIdx, int stepCursor, int stepSize) {
    uint16_t uid = stepUniqueValue_[uidIdx]++;
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqSlot][s].full = 0l;
        stepNotes[seqSlot][s].unique = uid;
    }
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
}

bool Sequencer::createNewNoteIfNeededInSlot(int seqSlot, int uidIdx, int stepCursor, int stepSize) {
    uint16_t startUniqueId = stepNotes[seqSlot][stepCursor].unique;
    bool splitNeeded = (stepCursor > 0 && stepNotes[seqSlot][stepCursor - 1].unique == startUniqueId)
        || ((stepCursor + stepSize) <= 255 && stepNotes[seqSlot][stepCursor + stepSize].unique == startUniqueId);
    if (!splitNeeded) {
        return false;
    }
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (stepNotes[seqSlot][s].unique != startUniqueId) {
            return false;
        }
    }
    uint16_t uid = stepUniqueValue_[uidIdx]++;
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqSlot][s].unique = uid;
    }
    displaySequencer_->refreshStepSeq();
    return true;
}

bool Sequencer::createDefaultNoteIfEmptyInSlot(
        int seqSlot, int uidIdx, bool isSub, int stepCursor, int stepSize, uint8_t defaultNote) {
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (stepCellHasAnyNote(stepNotes[seqSlot][s])) {
            return false;
        }
    }
    StepSeqValue newNote;
    newNote.full = 0;
    newNote.unique = stepUniqueValue_[uidIdx]++;
    newNote.values[2] = 100;
    newNote.values[3] = defaultNote;
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqSlot][s] = newNote;
    }
    if (!isSub && unlikely(!stepActivated_[seqSlot])) {
        stepActivated_[seqSlot] = true;
    }
    displaySequencer_->refreshStepSeq();
    return true;
}

void Sequencer::shiftSlotNotes(int seqSlot, int uidIdx, int stepCursor, int stepSize, int ticks) {
    for (int n = 3; n <= 7; n++) {
        if (stepNotes[seqSlot][stepCursor].values[n] == 0) {
            continue;
        }
        int note = stepNotes[seqSlot][stepCursor].values[n] + ticks;
        if (note <= 0 || note > 127) {
            return;
        }
    }
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        for (int n = 3; n <= 7; n++) {
            if (stepNotes[seqSlot][s].values[n] != 0) {
                stepNotes[seqSlot][s].values[n] = (uint8_t) (stepNotes[seqSlot][s].values[n] + ticks);
            }
        }
    }
    if (!createNewNoteIfNeededInSlot(seqSlot, uidIdx, stepCursor, stepSize)) {
        displaySequencer_->updateCurrentData();
        displaySequencer_->refresh(12, 12);
    }
}

void Sequencer::shiftSlotVelocity(int seqSlot, int uidIdx, int stepCursor, int stepSize, int ticks) {
    if (!stepCellHasAnyNote(stepNotes[seqSlot][stepCursor])) {
        return;
    }
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (stepNotes[seqSlot][s].values[2] != 0) {
            int newValue = stepNotes[seqSlot][s].values[2] + ticks;
            if (newValue > 127) newValue = 127;
            else if (newValue < 1) newValue = 1;
            stepNotes[seqSlot][s].values[2] = (uint8_t) newValue;
        }
    }
    if (!createNewNoteIfNeededInSlot(seqSlot, uidIdx, stepCursor, stepSize)) {
        displaySequencer_->updateCurrentData();
        displaySequencer_->refresh(11, 11);
    }
}

// ---------------------------------------------------------------------------
// Track Step Editing (stepNotes[instrumentStepSeq_[instrument]])
// ---------------------------------------------------------------------------

void Sequencer::setInstrumentStepSeq(int instrument, int index) {
    seqExtra.tracks[instrument].activeSub = 0xFFu;
    emitTrackNoteOff((uint8_t) instrument);
    instrumentStepSeq_[instrument] = (uint8_t) index;
}

bool Sequencer::stepRecordNotes(int instrument, int stepCursor, int stepSize) {
    return recordNotesToSlot(instrumentStepSeq_[instrument], instrument, false, stepCursor, stepSize);
}

void Sequencer::stepClearPart(int instrument, int stepCursor, int stepSize) {
    int seqNumber = instrumentStepSeq_[instrument];
    clearPartInSlot(seqNumber, instrument, stepCursor, stepSize);
    if (!stepTrackHasAnyNote(seqNumber)) {
        stepActivated_[seqNumber] = false;
        seqExtra.tracks[instrument].activeSub = 0xFFu;
        emitTrackNoteOff((uint8_t) instrument);
    }
}

StepSeqValue* Sequencer::stepGetSequence(int instrument) {
    return stepNotes[instrumentStepSeq_[instrument]];
}

void Sequencer::stepClearAll(int instrument) {
    int seqNumber = instrumentStepSeq_[instrument];
    seqExtra.tracks[instrument].activeSub = 0xFFu;
    emitTrackNoteOff((uint8_t) instrument);
    for (int s = 0; s < 256; s++) {
        stepNotes[seqNumber][s].full = 0;
    }
    stepUniqueValue_[instrument] = 1;
    instrumentStepLastUnique_[instrument] = 0;
    stepNumberOfNotesOn_ = 0;
    stepActivated_[seqNumber] = false;
}

uint64_t Sequencer::getStepData(int instrument, int stepCursor) {
    return stepNotes[instrumentStepSeq_[instrument]][stepCursor].full;
}

void Sequencer::changeCurrentNote(int instrument, int stepCursor, int stepSize, int ticks) {
    int seqNumber = instrumentStepSeq_[instrument];
    uint8_t curV3 = stepNotes[seqNumber][stepCursor].values[3];

    if (!stepCellHasAnyNote(stepNotes[seqNumber][stepCursor])) {
        // Turning left on an empty step creates Hyperstep Sub1; turning right creates normal note E4 (64)
        if (ticks < 0) {
            for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
                if (stepCellHasAnyNote(stepNotes[seqNumber][s])) {
                    return;
                }
            }
            StepSeqValue subStep;
            subStep.full = 0;
            subStep.unique = stepUniqueValue_[instrument]++;
            subStep.values[2] = (uint8_t) SEQ_SUB_TRANSP_ZERO; // Trp = 0
            subStep.values[3] = (uint8_t) SEQ_STEP_SUB_BASE;   // Sub1
            for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
                stepNotes[seqNumber][s] = subStep;
            }
            if (unlikely(!stepActivated_[seqNumber])) {
                stepActivated_[seqNumber] = true;
            }
            displaySequencer_->refreshStepSeq();
            return;
        }
        createNewNoteIfEmpty(instrument, stepCursor, stepSize);
        return;
    }

    // Currently a Hyperstep (Sub1..Sub6): turning left increments Sub1->Sub6, turning right returns to MIDI notes
    if (curV3 >= SEQ_STEP_SUB_BASE) {
        int subIdx = (int) curV3 - (int) SEQ_STEP_SUB_BASE;
        int newSub = subIdx - (ticks > 0 ? 1 : -1);
        if (newSub < 0) {
            for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
                stepNotes[seqNumber][s].values[2] = 100;
                stepNotes[seqNumber][s].values[3] = 1;
                stepNotes[seqNumber][s].values[4] = 0;
                stepNotes[seqNumber][s].values[5] = 0;
                stepNotes[seqNumber][s].values[6] = 0;
                stepNotes[seqNumber][s].values[7] = 0;
            }
            displaySequencer_->refreshStepSeq();
            return;
        }
        if (newSub >= SEQ_SUB_COUNT) {
            newSub = SEQ_SUB_COUNT - 1;
        }
        uint8_t newV3 = (uint8_t) (SEQ_STEP_SUB_BASE + newSub);
        if (newV3 != curV3) {
            for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
                stepNotes[seqNumber][s].values[3] = newV3;
            }
            if (!createNewNoteIfNeeded(instrument, stepCursor, stepSize)) {
                displaySequencer_->updateCurrentData();
                displaySequencer_->refresh(12, 11);
            }
        }
        return;
    }

    // Normal MIDI note(s): turning below note 1 converts the step to Hyperstep Sub1
    if (curV3 > 0 && (int) curV3 + ticks <= 0) {
        for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
            stepNotes[seqNumber][s].values[2] = (uint8_t) SEQ_SUB_TRANSP_ZERO;
            stepNotes[seqNumber][s].values[3] = (uint8_t) SEQ_STEP_SUB_BASE;
            stepNotes[seqNumber][s].values[4] = 0;
            stepNotes[seqNumber][s].values[5] = 0;
            stepNotes[seqNumber][s].values[6] = 0;
            stepNotes[seqNumber][s].values[7] = 0;
        }
        createNewNoteIfNeeded(instrument, stepCursor, stepSize);
        displaySequencer_->refreshStepSeq();
        return;
    }

    shiftSlotNotes(seqNumber, instrument, stepCursor, stepSize, ticks);
}

void Sequencer::changeCurrentVelocity(int instrument, int stepCursor, int stepSize, int ticks) {
    int seqNumber = instrumentStepSeq_[instrument];
    uint8_t curV3 = stepNotes[seqNumber][stepCursor].values[3];

    // On a Hyperstep (Sub1..Sub6), Enc 5 adjusts per-step transposition (-24..+24, stored as 64 + trp)
    if (curV3 >= SEQ_STEP_SUB_BASE) {
        int trp = (int) stepNotes[seqNumber][stepCursor].values[2] - (int) SEQ_SUB_TRANSP_ZERO + ticks;
        if (trp < -24) trp = -24;
        if (trp > 24) trp = 24;
        uint8_t encoded = (uint8_t) (trp + (int) SEQ_SUB_TRANSP_ZERO);
        for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
            stepNotes[seqNumber][s].values[2] = encoded;
        }
        if (!createNewNoteIfNeeded(instrument, stepCursor, stepSize)) {
            displaySequencer_->updateCurrentData();
            displaySequencer_->refresh(11, 11);
        }
        return;
    }

    shiftSlotVelocity(seqNumber, instrument, stepCursor, stepSize, ticks);
}

bool Sequencer::createNewNoteIfNeeded(int instrument, int stepCursor, int stepSize) {
    return createNewNoteIfNeededInSlot(instrumentStepSeq_[instrument], instrument, stepCursor, stepSize);
}

bool Sequencer::createNewNoteIfEmpty(int instrument, int stepCursor, int stepSize) {
    return createDefaultNoteIfEmptyInSlot(instrumentStepSeq_[instrument], instrument, false, stepCursor, stepSize, 64);
}

// ---------------------------------------------------------------------------
// Sub-sequence Editing (stepNotes[6..11] — normal MIDI notes 1..127 only)
// ---------------------------------------------------------------------------

StepSeqValue* Sequencer::subGetSequence(int subIdx) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) subIdx = 0;
    return stepNotes[NUMBER_OF_TIMBRES + subIdx];
}

uint64_t Sequencer::getSubStepData(int subIdx, int stepCursor) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT || stepCursor < 0 || stepCursor >= 256) return 0;
    return stepNotes[NUMBER_OF_TIMBRES + subIdx][stepCursor].full;
}

bool Sequencer::subRecordNotes(int subIdx, int stepCursor, int stepSize) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return false;
    return recordNotesToSlot(NUMBER_OF_TIMBRES + subIdx, subIdx, true, stepCursor, stepSize);
}

void Sequencer::subClearPart(int subIdx, int stepCursor, int stepSize) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    clearPartInSlot(NUMBER_OF_TIMBRES + subIdx, subIdx, stepCursor, stepSize);
}

void Sequencer::subClearAll(int subIdx) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    int slot = NUMBER_OF_TIMBRES + subIdx;
    for (int s = 0; s < 256; s++) {
        stepNotes[slot][s].full = 0;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        if (seqExtra.tracks[t].activeSub == (uint8_t) subIdx) {
            emitTrackNoteOff((uint8_t) t);
        }
    }
}

void Sequencer::subChangeCurrentNote(int subIdx, int stepCursor, int stepSize, int ticks) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    int slot = NUMBER_OF_TIMBRES + subIdx;
    if (!stepCellHasAnyNote(stepNotes[slot][stepCursor])) {
        createDefaultNoteIfEmptyInSlot(slot, subIdx, true, stepCursor, stepSize, 60);
        return;
    }
    shiftSlotNotes(slot, subIdx, stepCursor, stepSize, ticks);
}

void Sequencer::subChangeCurrentVelocity(int subIdx, int stepCursor, int stepSize, int ticks) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    shiftSlotVelocity(NUMBER_OF_TIMBRES + subIdx, subIdx, stepCursor, stepSize, ticks);
}

void Sequencer::changeStepNoteSlot(int instrument, int subIdx, int stepCursor, int stepSize, int noteSlot, int ticks) {
    if (noteSlot < 0 || noteSlot >= 5 || stepCursor < 0 || stepCursor >= 256) {
        return;
    }
    bool isSub = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT);
    int seqSlot = isSub ? (NUMBER_OF_TIMBRES + subIdx) : instrumentStepSeq_[instrument];

    uint8_t cur = stepNotes[seqSlot][stepCursor].values[3 + noteSlot];
    if (cur >= SEQ_STEP_SUB_BASE) {
        // Convert Hyperstep cell to empty before editing as a normal note
        cur = 0;
    }

    int newNote;
    if (cur == 0) {
        if (ticks <= 0) {
            return;
        }
        // Start from a musical chord interval above the highest existing note on this step, or C4 (60)
        int ref = 0;
        for (int n = 0; n < 5; n++) {
            uint8_t v = stepNotes[seqSlot][stepCursor].values[3 + n];
            if (v > 0 && v < SEQ_STEP_SUB_BASE && (int) v > ref) {
                ref = (int) v;
            }
        }
        newNote = (ref > 0) ? (ref + 3) : 60;
        if (newNote > 127) newNote = 127;
    } else {
        newNote = (int) cur + ticks;
        if (newNote <= 0) newNote = 0;
        else if (newNote > 127) newNote = 127;
    }

    // Ensure a valid unique id and velocity when activating a step
    uint16_t uid = stepNotes[seqSlot][stepCursor].unique;
    bool needNewUid = (uid == 0);
    if (!needNewUid && stepCursor > 0 && stepNotes[seqSlot][stepCursor - 1].unique == uid) {
        needNewUid = true;
    }
    if (!needNewUid && (stepCursor + stepSize) <= 255 && stepNotes[seqSlot][stepCursor + stepSize].unique == uid) {
        needNewUid = true;
    }
    if (needNewUid) {
        int uidIdx = isSub ? subIdx : instrument;
        uid = stepUniqueValue_[uidIdx]++;
        if (uid == 0) uid = stepUniqueValue_[uidIdx]++;
    }

    uint8_t vel = stepNotes[seqSlot][stepCursor].values[2];
    if (vel == 0 && newNote > 0) {
        vel = 100;
    }

    bool anyNoteLeft = false;
    for (int n = 0; n < 5; n++) {
        uint8_t v = (n == noteSlot) ? (uint8_t) newNote : stepNotes[seqSlot][stepCursor].values[3 + n];
        if (v > 0 && v < SEQ_STEP_SUB_BASE) {
            anyNoteLeft = true;
        }
    }

    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (!anyNoteLeft) {
            stepNotes[seqSlot][s].full = 0l;
            stepNotes[seqSlot][s].unique = uid;
        } else {
            if (stepNotes[seqSlot][s].values[3] >= SEQ_STEP_SUB_BASE) {
                stepNotes[seqSlot][s].full = 0l;
            }
            stepNotes[seqSlot][s].unique = uid;
            stepNotes[seqSlot][s].values[2] = vel;
            stepNotes[seqSlot][s].values[3 + noteSlot] = (uint8_t) newNote;
        }
    }

    if (!isSub) {
        if (anyNoteLeft && unlikely(!stepActivated_[seqSlot])) {
            stepActivated_[seqSlot] = true;
        } else if (!anyNoteLeft && !stepTrackHasAnyNote(seqSlot)) {
            stepActivated_[seqSlot] = false;
            seqExtra.tracks[instrument].activeSub = 0xFFu;
            emitTrackNoteOff((uint8_t) instrument);
        }
    }
    displaySequencer_->updateCurrentData();
}

void Sequencer::changeStepVelocity(int instrument, int subIdx, int stepCursor, int stepSize, int ticks) {
    if (stepCursor < 0 || stepCursor >= 256) {
        return;
    }
    bool isSub = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT);
    int seqSlot = isSub ? (NUMBER_OF_TIMBRES + subIdx) : instrumentStepSeq_[instrument];

    bool anyNote = false;
    for (int n = 0; n < 5; n++) {
        uint8_t v = stepNotes[seqSlot][stepCursor].values[3 + n];
        if (v > 0 && v < SEQ_STEP_SUB_BASE) {
            anyNote = true;
            break;
        }
    }
    if (!anyNote) {
        return;
    }

    int newVel = (int) stepNotes[seqSlot][stepCursor].values[2] + ticks;
    if (newVel < 1) newVel = 1;
    else if (newVel > 127) newVel = 127;

    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqSlot][s].values[2] = (uint8_t) newVel;
    }
    displaySequencer_->updateCurrentData();
}
