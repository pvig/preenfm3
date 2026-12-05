/*
 * SequencerStep.cpp — Step Sequencer playback, recording, and step editing
 */

#include "SequencerInternal.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"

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

    // Release exactly the notes previously emitted by this track (stuck-free under transpose/shared channel)
    emitTrackNoteOff((uint8_t) instrument);

    if (stepNotes[seqNumber][currentIndex].values[3] != 0) {
        uint8_t vel = stepNotes[seqNumber][currentIndex].values[2];
        int emitted = 0;
        for (int n = 0; n < 5 && stepNotes[seqNumber][currentIndex].values[3 + n] != 0; n++) {
            int16_t pitch = (int16_t) stepNotes[seqNumber][currentIndex].values[3 + n] + transpose_[instrument];
            if (pitch > 0 && pitch < 127) {
                seqExtra.soundingNotes[instrument][emitted++] = (uint8_t) pitch;
                synth_->noteOnFromSequencer((uint8_t) instrument, pitch, vel);
            }
        }
    }
}

void Sequencer::setInstrumentStepSeq(int instrument, int index) {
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

void Sequencer::stepClearPart(int instrument, int stepCursor, int stepSize) {
    int seqNumber = instrumentStepSeq_[instrument];
    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        stepNotes[seqNumber][s].full = 0l;
        stepNotes[seqNumber][s].unique = stepUniqueValue_[instrument];
    }
    stepUniqueValue_[instrument]++;
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;

    bool anyNoteLeft = false;
    for (int s = 0; s < 256; s++) {
        if (stepNotes[seqNumber][s].values[3] != 0) {
            anyNoteLeft = true;
            break;
        }
    }
    if (!anyNoteLeft) {
        stepActivated_[seqNumber] = false;
        emitTrackNoteOff((uint8_t) instrument);
    }
}

StepSeqValue* Sequencer::stepGetSequence(int instrument) {
    int seqNumber = instrumentStepSeq_[instrument];
    return stepNotes[seqNumber];
}

void Sequencer::stepClearAll(int instrument) {
    int seqNumber = instrumentStepSeq_[instrument];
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

    if (stepNotes[seqNumber][stepCursor].values[3] == 0) {
        createNewNoteIfEmpty(instrument, stepCursor, stepSize);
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
                stepNotes[seqNumber][s].values[n] += ticks;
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

    if (stepNotes[seqNumber][stepCursor].values[3] == 0) {
        return;
    }

    for (int s = stepCursor; (s < (stepCursor + stepSize)) && (s < 256); s++) {
        if (stepNotes[seqNumber][s].values[2] != 0) {
            int newValue = stepNotes[seqNumber][s].values[2] + ticks;
            if (newValue > 127) {
                newValue = 127;
            } else if (newValue < 1) {
                newValue = 1;
            }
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
            stepNotes[seqNumber][s].unique = uniqueId;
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
