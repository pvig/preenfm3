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
    if (instrument >= NUMBER_OF_TIMBRES) {
        return (uint8_t) pitch;
    }
    uint8_t packed = seqExtra.trackScale[instrument];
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
    int16_t pitch = (int16_t) rawNote + (int16_t) transpose_[instrument] + (int16_t) extraTrp;
    return quantizeNoteToScale(instrument, pitch);
}

void Sequencer::emitTrackNoteOff(uint8_t instrument) {
    if (instrument >= NUMBER_OF_TIMBRES || synth_ == 0) {
        return;
    }
    for (int n = 0; n < 5; ++n) {
        uint8_t pitch = seqExtra.soundingNotes[instrument][n];
        if (pitch != 0) {
            seqExtra.soundingNotes[instrument][n] = 0;
            synth_->noteOffFromSequencer(instrument, (int16_t) pitch);
        }
    }
}

void Sequencer::processStepTrack(int instrument, uint16_t endTimer) {
    if (!stepActivated_[instrumentStepSeq_[instrument]] || muted_[instrument]) {
        return;
    }
    uint8_t currentIndex = (uint8_t) (endTimer >> 4);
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
        seqExtra.activeSub[instrument] = subIdx;
        seqExtra.activeSubTranspose[instrument] = (int8_t) trp;
        seqExtra.activeSubStartTick[instrument] = seqExtra.absTick;
        seqExtra.activeSubIndex[instrument] = 255;
        seqExtra.activeSubLastUnique[instrument] = 0;
        return;
    }

    // Normal note(s) or empty step: stop any active Hyperstep on this track
    seqExtra.activeSub[instrument] = 0xFFu;

    uint8_t vel = stepNotes[seqNumber][currentIndex].values[2];
    if (vel > 0) {
        int emitted = 0;
        for (int n = 0; n < 5; n++) {
            uint8_t raw = stepNotes[seqNumber][currentIndex].values[3 + n];
            if (raw == 0 || raw >= SEQ_STEP_SUB_BASE) {
                continue;
            }
            uint8_t pitch = applyTrackPitch((uint8_t) instrument, raw, 0);
            bool dup = false;
            for (int k = 0; k < emitted; k++) {
                if (seqExtra.soundingNotes[instrument][k] == pitch) {
                    dup = true;
                    break;
                }
            }
            if (dup) {
                continue;
            }
            seqExtra.soundingNotes[instrument][emitted++] = pitch;
            synth_->noteOnFromSequencer((uint8_t) instrument, (int16_t) pitch, vel);
        }
    }
}

void Sequencer::processSubTrack(int instrument) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    uint8_t subIdx = seqExtra.activeSub[instrument];
    if (subIdx >= SEQ_SUB_COUNT || muted_[instrument]) {
        return;
    }
    uint8_t subLenSteps = getSubSteps(subIdx);
    uint16_t subLoopTicks = (uint16_t) ((uint16_t) subLenSteps * 64u);
    if (subLoopTicks == 0) {
        return;
    }
    uint8_t div = getSubClockDiv(subIdx);
    uint32_t elapsed = seqExtra.absTick - seqExtra.activeSubStartTick[instrument];
    uint32_t divElapsed = (div > 1u) ? (elapsed / (uint32_t) div) : elapsed;
    uint16_t subTimer = (uint16_t) (divElapsed % (uint32_t) subLoopTicks);
    uint8_t curIdx = (uint8_t) (subTimer >> 4);

    if (seqExtra.activeSubIndex[instrument] == curIdx) {
        return;
    }
    seqExtra.activeSubIndex[instrument] = curIdx;

    int subSeqSlot = NUMBER_OF_TIMBRES + subIdx; // stepNotes[6..11]
    uint16_t newUnique = stepNotes[subSeqSlot][curIdx].unique;
    if (seqExtra.activeSubLastUnique[instrument] == newUnique && curIdx != 0) {
        return;
    }
    seqExtra.activeSubLastUnique[instrument] = newUnique;

    emitTrackNoteOff((uint8_t) instrument);

    uint8_t vel = stepNotes[subSeqSlot][curIdx].values[2];
    if (vel > 0) {
        int8_t subTrp = seqExtra.activeSubTranspose[instrument];
        int emitted = 0;
        for (int n = 0; n < 5; n++) {
            uint8_t raw = stepNotes[subSeqSlot][curIdx].values[3 + n];
            if (raw == 0 || raw >= SEQ_STEP_SUB_BASE) {
                continue;
            }
            uint8_t pitch = applyTrackPitch((uint8_t) instrument, raw, subTrp);
            bool dup = false;
            for (int k = 0; k < emitted; k++) {
                if (seqExtra.soundingNotes[instrument][k] == pitch) {
                    dup = true;
                    break;
                }
            }
            if (dup) {
                continue;
            }
            seqExtra.soundingNotes[instrument][emitted++] = pitch;
            synth_->noteOnFromSequencer((uint8_t) instrument, (int16_t) pitch, vel);
        }
    }
}

// ---------------------------------------------------------------------------
// Scale & Sub-sequence accessors
// ---------------------------------------------------------------------------

uint8_t Sequencer::getSubSteps(int subIdx) const {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return 16;
    uint8_t s = seqExtra.subSteps[subIdx];
    return (s < 1u) ? 1u : ((s > 64u) ? 64u : s);
}

void Sequencer::setSubSteps(int subIdx, uint8_t steps) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    if (steps < 1u) steps = 1u;
    if (steps > 64u) steps = 64u;
    seqExtra.subSteps[subIdx] = steps;
}

uint8_t Sequencer::getSubClockDiv(int subIdx) const {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return 1;
    uint8_t d = seqExtra.subClockDiv[subIdx];
    return (d < 1u) ? 1u : ((d > 32u) ? 32u : d);
}

void Sequencer::setSubClockDiv(int subIdx, uint8_t div) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    if (div < 1u) div = 1u;
    if (div > 32u) div = 32u;
    seqExtra.subClockDiv[subIdx] = div;
}

uint8_t Sequencer::getScaleRoot(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return 0;
    return ((seqExtra.trackScale[instrument] >> 4) & 0x0Fu) % 12u;
}

void Sequencer::setScaleRoot(uint8_t instrument, uint8_t root) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    uint8_t st = seqExtra.trackScale[instrument] & 0x0Fu;
    uint8_t next = (uint8_t) (((root % 12u) << 4) | st);
    if (seqExtra.trackScale[instrument] != next) {
        emitTrackNoteOff(instrument);
        seqExtra.trackScale[instrument] = next;
    }
}

uint8_t Sequencer::getScaleType(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return 0;
    uint8_t st = seqExtra.trackScale[instrument] & 0x0Fu;
    return (st < SEQ_SCALE_COUNT) ? st : 0;
}

void Sequencer::setScaleType(uint8_t instrument, uint8_t type) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    uint8_t root = ((seqExtra.trackScale[instrument] >> 4) & 0x0Fu) % 12u;
    uint8_t st = (type < SEQ_SCALE_COUNT) ? type : 0;
    uint8_t next = (uint8_t) ((root << 4) | st);
    if (seqExtra.trackScale[instrument] != next) {
        emitTrackNoteOff(instrument);
        seqExtra.trackScale[instrument] = next;
    }
}

uint8_t Sequencer::getTrackScalePacked(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return 0;
    return seqExtra.trackScale[instrument];
}

void Sequencer::setTrackScalePacked(uint8_t instrument, uint8_t packed) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    uint8_t root = ((packed >> 4) & 0x0Fu) % 12u;
    uint8_t st = packed & 0x0Fu;
    if (st >= SEQ_SCALE_COUNT) st = 0;
    seqExtra.trackScale[instrument] = (uint8_t) ((root << 4) | st);
}

// ---------------------------------------------------------------------------
// Track Step Editing (stepNotes[instrumentStepSeq_[instrument]])
// ---------------------------------------------------------------------------

void Sequencer::setInstrumentStepSeq(int instrument, int index) {
    seqExtra.activeSub[instrument] = 0xFFu;
    emitTrackNoteOff((uint8_t) instrument);
    instrumentStepSeq_[instrument] = (uint8_t) index;
}

bool Sequencer::stepRecordNotes(int instrument, int stepCursor, int stepSize) {
    bool moreThanOneNote;
    int seqNumber = instrumentStepSeq_[instrument];

    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqNumber][s].full = tmpStepValue_.full;
        stepNotes[seqNumber][s].unique = stepUniqueValue_[instrument];
    }
    stepUniqueValue_[instrument]++;
    moreThanOneNote = (tmpStepValue_.values[4] > 0);
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;

    if (unlikely(!stepActivated_[seqNumber])) {
        stepActivated_[seqNumber] = true;
    }
    return moreThanOneNote;
}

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

void Sequencer::stepClearPart(int instrument, int stepCursor, int stepSize) {
    int seqNumber = instrumentStepSeq_[instrument];
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqNumber][s].full = 0l;
        stepNotes[seqNumber][s].unique = stepUniqueValue_[instrument];
    }
    stepUniqueValue_[instrument]++;
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;

    if (!stepTrackHasAnyNote(seqNumber)) {
        stepActivated_[seqNumber] = false;
        seqExtra.activeSub[instrument] = 0xFFu;
        emitTrackNoteOff((uint8_t) instrument);
    }
}

StepSeqValue* Sequencer::stepGetSequence(int instrument) {
    int seqNumber = instrumentStepSeq_[instrument];
    return stepNotes[seqNumber];
}

void Sequencer::stepClearAll(int instrument) {
    int seqNumber = instrumentStepSeq_[instrument];
    seqExtra.activeSub[instrument] = 0xFFu;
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
    int seqNumber = instrumentStepSeq_[instrument];
    return stepNotes[seqNumber][stepCursor].full;
}

void Sequencer::changeCurrentNote(int instrument, int stepCursor, int stepSize, int ticks) {
    int seqNumber = instrumentStepSeq_[instrument];
    uint8_t curV3 = stepNotes[seqNumber][stepCursor].values[3];

    if (curV3 == 0) {
        // Turning left on an empty step creates Hyperstep Sub1; turning right creates normal note E4 (64)
        if (ticks < 0) {
            for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
                if (stepNotes[seqNumber][s].values[3] != 0) {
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
            // Transition smoothly back into MIDI note C-1 (1)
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

    // Normal MIDI note(s): turning below note 1 (even quickly or on a chord) converts the step to Hyperstep Sub1
    if ((int) curV3 + ticks <= 0) {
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

    for (int n = 3; n <= 7; n++) {
        if (stepNotes[seqNumber][stepCursor].values[n] == 0) {
            continue;
        }
        int note = stepNotes[seqNumber][stepCursor].values[n] + ticks;
        if (note <= 0 || note > 127) {
            return;
        }
    }
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        for (int n = 3; n <= 7; n++) {
            if (stepNotes[seqNumber][s].values[n] != 0) {
                stepNotes[seqNumber][s].values[n] = (uint8_t) (stepNotes[seqNumber][s].values[n] + ticks);
            }
        }
    }
    if (!createNewNoteIfNeeded(instrument, stepCursor, stepSize)) {
        displaySequencer_->updateCurrentData();
        displaySequencer_->refresh(12, 12);
    }
}

void Sequencer::changeCurrentVelocity(int instrument, int stepCursor, int stepSize, int ticks) {
    int seqNumber = instrumentStepSeq_[instrument];
    uint8_t curV3 = stepNotes[seqNumber][stepCursor].values[3];

    if (curV3 == 0) {
        return;
    }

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

    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (stepNotes[seqNumber][s].values[2] != 0) {
            int newValue = stepNotes[seqNumber][s].values[2] + ticks;
            if (newValue > 127) newValue = 127;
            else if (newValue < 1) newValue = 1;
            stepNotes[seqNumber][s].values[2] = (uint8_t) newValue;
        }
    }
    if (!createNewNoteIfNeeded(instrument, stepCursor, stepSize)) {
        displaySequencer_->updateCurrentData();
        displaySequencer_->refresh(11, 11);
    }
}

bool Sequencer::createNewNoteIfNeeded(int instrument, int stepCursor, int stepSize) {
    bool createNewNote = false;
    int seqNumber = instrumentStepSeq_[instrument];
    uint16_t startUniqueId = stepNotes[seqNumber][stepCursor].unique;

    if (stepCursor > 0 && stepNotes[seqNumber][stepCursor - 1].unique == startUniqueId) {
        createNewNote = true;
    }
    if ((stepCursor + stepSize) <= 255 && stepNotes[seqNumber][stepCursor + stepSize].unique == startUniqueId) {
        createNewNote = true;
    }

    if (createNewNote) {
        for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
            if (stepNotes[seqNumber][s].unique != startUniqueId) {
                return false;
            }
        }
        int uniqueId = stepUniqueValue_[instrument];
        for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
            stepNotes[seqNumber][s].unique = (uint16_t) uniqueId;
        }
        stepUniqueValue_[instrument]++;
        displaySequencer_->refreshStepSeq();
    }
    return createNewNote;
}

bool Sequencer::createNewNoteIfEmpty(int instrument, int stepCursor, int stepSize) {
    int seqNumber = instrumentStepSeq_[instrument];

    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (stepNotes[seqNumber][s].values[3] != 0) {
            return false;
        }
    }

    StepSeqValue newNote;
    newNote.full = 0;
    newNote.unique = stepUniqueValue_[instrument];
    newNote.values[2] = 100;
    newNote.values[3] = 64;
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqNumber][s] = newNote;
    }
    stepUniqueValue_[instrument]++;
    if (unlikely(!stepActivated_[seqNumber])) {
        stepActivated_[seqNumber] = true;
    }
    displaySequencer_->refreshStepSeq();
    return true;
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
    int slot = NUMBER_OF_TIMBRES + subIdx;
    uint16_t uid = stepUniqueValue_[subIdx]++;
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[slot][s].full = tmpStepValue_.full;
        stepNotes[slot][s].unique = uid;
    }
    bool moreThanOneNote = (tmpStepValue_.values[4] > 0);
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
    return moreThanOneNote;
}

void Sequencer::subClearPart(int subIdx, int stepCursor, int stepSize) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    int slot = NUMBER_OF_TIMBRES + subIdx;
    uint16_t uid = stepUniqueValue_[subIdx]++;
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[slot][s].full = 0l;
        stepNotes[slot][s].unique = uid;
    }
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
}

void Sequencer::subClearAll(int subIdx) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    int slot = NUMBER_OF_TIMBRES + subIdx;
    for (int s = 0; s < 256; s++) {
        stepNotes[slot][s].full = 0;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        if (seqExtra.activeSub[t] == (uint8_t) subIdx) {
            emitTrackNoteOff((uint8_t) t);
        }
    }
}

void Sequencer::subChangeCurrentNote(int subIdx, int stepCursor, int stepSize, int ticks) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    int slot = NUMBER_OF_TIMBRES + subIdx;
    if (stepNotes[slot][stepCursor].values[3] == 0) {
        for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
            if (stepNotes[slot][s].values[3] != 0) return;
        }
        StepSeqValue newNote;
        newNote.full = 0;
        newNote.unique = stepUniqueValue_[subIdx]++;
        newNote.values[2] = 100;
        newNote.values[3] = 60; // C4 default inside Sub
        for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
            stepNotes[slot][s] = newNote;
        }
        displaySequencer_->refreshStepSeq();
        return;
    }

    for (int n = 3; n <= 7; n++) {
        if (stepNotes[slot][stepCursor].values[n] == 0) continue;
        int note = stepNotes[slot][stepCursor].values[n] + ticks;
        if (note <= 0 || note > 127) return;
    }
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        for (int n = 3; n <= 7; n++) {
            if (stepNotes[slot][s].values[n] != 0) {
                stepNotes[slot][s].values[n] = (uint8_t) (stepNotes[slot][s].values[n] + ticks);
            }
        }
    }
    displaySequencer_->updateCurrentData();
    displaySequencer_->refresh(12, 12);
}

void Sequencer::subChangeCurrentVelocity(int subIdx, int stepCursor, int stepSize, int ticks) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    int slot = NUMBER_OF_TIMBRES + subIdx;
    if (stepNotes[slot][stepCursor].values[3] == 0) return;

    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (stepNotes[slot][s].values[2] != 0) {
            int newValue = stepNotes[slot][s].values[2] + ticks;
            if (newValue > 127) newValue = 127;
            else if (newValue < 1) newValue = 1;
            stepNotes[slot][s].values[2] = (uint8_t) newValue;
        }
    }
    displaySequencer_->updateCurrentData();
    displaySequencer_->refresh(11, 11);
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
            seqExtra.activeSub[instrument] = 0xFFu;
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
