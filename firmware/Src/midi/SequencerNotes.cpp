/*
 * SequencerNotes.cpp — Realtime linked-list note playback, capture, clear & defrag
 */

#include "SequencerInternal.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"

void Sequencer::resyncNextAction(int instrument, uint16_t newInstrumentTimer) {
    uint16_t instLen = getInstrumentTimerLen(instrument);
    if (instLen == 0) {
        instLen = 64;
    }
    int32_t stepTicks = externalClock_ ? (int32_t) (256.0f / 24.0f) : (int32_t) millisInBits_;
    int32_t prev = (int32_t) newInstrumentTimer - stepTicks;
    while (prev < 0) {
        prev += (int32_t) instLen;
    }
    while (prev >= (int32_t) instLen) {
        prev -= (int32_t) instLen;
    }
    lastInstrument16bitTimer_[instrument] = (uint16_t) prev;

    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    uint16_t prevIdx = head;
    uint16_t currIdx = actions[head].nextIndex;
    while (currIdx != tail && actions[currIdx].when < lastInstrument16bitTimer_[instrument]) {
        prevIdx = currIdx;
        currIdx = actions[currIdx].nextIndex;
    }
    if (currIdx == tail || actions[currIdx].when > instrumentTimerMask_[instrument]) {
        previousActionIndex_[instrument] = head;
        nextActionIndex_[instrument] = actions[head].nextIndex;
    } else {
        previousActionIndex_[instrument] = prevIdx;
        nextActionIndex_[instrument] = currIdx;
    }
}

void Sequencer::processActionBetwen(int instrument, uint16_t startTimer, uint16_t endTimer) {
    processStepTrack(instrument, endTimer);
    processNotesTrack(instrument, startTimer, endTimer);
}

void Sequencer::processNotesTrack(int instrument, uint16_t startTimer, uint16_t endTimer) {
    if (!seqActivated_[instrument]) {
        return;
    }
    uint16_t head = (uint16_t) (instrument * 2);
    uint16_t tail = (uint16_t) (instrument * 2 + 1);
    if (startTimer == 0 && (nextActionIndex_[instrument] == tail
            || actions[nextActionIndex_[instrument]].when > instrumentTimerMask_[instrument])) {
        previousActionIndex_[instrument] = head;
        nextActionIndex_[instrument] = actions[head].nextIndex;
    }

    while (nextActionIndex_[instrument] != tail
            && actions[nextActionIndex_[instrument]].when >= startTimer
            && actions[nextActionIndex_[instrument]].when <= endTimer
            && seqActivated_[instrument]) {
        if (!muted_[instrument] && actions[nextActionIndex_[instrument]].actionType == SEQ_ACTION_NOTE) {
            if (actions[nextActionIndex_[instrument]].param2 > 0) {
                synth_->noteOnFromSequencer(
                    instrument,
                    actions[nextActionIndex_[instrument]].param1 + transpose_[instrument],
                    actions[nextActionIndex_[instrument]].param2);
            } else {
                synth_->noteOffFromSequencer(
                    instrument,
                    actions[nextActionIndex_[instrument]].param1 + transpose_[instrument]);
            }
        }

        previousActionIndex_[instrument] = nextActionIndex_[instrument];
        nextActionIndex_[instrument] = actions[nextActionIndex_[instrument]].nextIndex;

        if (nextActionIndex_[instrument] == tail
                || actions[nextActionIndex_[instrument]].when > instrumentTimerMask_[instrument]) {
            previousActionIndex_[instrument] = head;
            nextActionIndex_[instrument] = actions[head].nextIndex;
            break;
        }
    }
}

void Sequencer::clear(uint8_t instrument) {
    if (!isSeqActivated(instrument)) {
        return;
    }

    resetMotionInstrument(instrument, true);
    synth_->allNoteOff(instrument);
    seqActivated_[instrument] = false;

    uint16_t index = actions[instrument * 2].nextIndex;
    uint16_t end = (uint16_t) (instrument * 2 + 1);

    nextActionIndex_[instrument] = end;
    previousActionIndex_[instrument] = (uint16_t) (instrument * 2);
    actions[instrument * 2].nextIndex = end;

    bool allInactive = true;
    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        if (isSeqActivated(i)) {
            allInactive = false;
        }
    }
    if (allInactive) {
        lastFreeAction_ = NUMBER_OF_TIMBRES * 2;
        markMotionCursorsOutOfSync();
        return;
    }

    while (index != end) {
        actions[index].actionType = SEQ_ACTION_NONE;
        index = actions[index].nextIndex;
    }

    for (int i = (NUMBER_OF_TIMBRES * 2); i < lastFreeAction_; i++) {
        if (actions[i].actionType == SEQ_ACTION_NONE) {
            int movedFromIndex = 0;
            for (int j = lastFreeAction_ - 1; j > i; j--) {
                if (actions[j].actionType != SEQ_ACTION_NONE) {
                    actions[i] = actions[j];
                    movedFromIndex = j;
                    actions[j].actionType = SEQ_ACTION_NONE;
                    break;
                }
            }
            if (movedFromIndex == 0) {
                break;
            }
            for (int inst = 0; inst < NUMBER_OF_TIMBRES; inst++) {
                if (nextActionIndex_[inst] == movedFromIndex) {
                    nextActionIndex_[inst] = (uint16_t) i;
                    break;
                }
            }
            for (int j = 0; j < lastFreeAction_; j++) {
                if (actions[j].nextIndex == movedFromIndex) {
                    actions[j].nextIndex = (uint16_t) i;
                    break;
                }
            }
        }
    }

    for (int i = (NUMBER_OF_TIMBRES * 2); i < lastFreeAction_; i++) {
        if (actions[i].actionType == SEQ_ACTION_NONE) {
            lastFreeAction_ = (uint16_t) i;
            break;
        }
    }

    markMotionCursorsOutOfSync();
    synth_->allNoteOff(instrument);
}

void Sequencer::insertNote(uint8_t instrument, uint8_t note, uint8_t velocity) {
    if (stepMode_) {
        if (velocity > 0) {
            if (stepNumberOfNotesOn_ < 5) {
                if (stepNumberOfNotesOn_ == 0) {
                    tmpStepValue_.values[2] = velocity;
                }
                tmpStepValue_.values[3 + stepNumberOfNotesOn_] = note;
            }
            stepNumberOfNotesOn_++;
        } else {
            stepNumberOfNotesOn_--;
            if (stepNumberOfNotesOn_ == 0) {
                displaySequencer_->newNoteEntered(instrument);
            }
            if (stepNumberOfNotesOn_ < 0) {
                stepNumberOfNotesOn_ = 0;
            }
        }
        return;
    }

    if (!isRunning() || precount_ > 0 || !isRecording(instrument)) {
        return;
    }

    if (likely(lastFreeAction_ < SEQ_ACTION_SIZE)) {
        uint16_t when = getNoteTimerNow(instrument);
        uint16_t head = (uint16_t) (instrument * 2);
        uint16_t tail = (uint16_t) (instrument * 2 + 1);
        uint16_t prev = head;
        uint16_t curr = actions[head].nextIndex;
        while (curr != tail && actions[curr].when <= when) {
            prev = curr;
            curr = actions[curr].nextIndex;
        }
        uint16_t idx = lastFreeAction_++;
        SeqMidiAction* newAction = &actions[idx];
        newAction->when = when;
        newAction->actionType = SEQ_ACTION_NOTE;
        newAction->param1 = note;
        newAction->param2 = velocity;
        newAction->curve = 0;
        newAction->nextIndex = curr;
        actions[prev].nextIndex = idx;

        previousActionIndex_[instrument] = idx;
        if (nextActionIndex_[instrument] == curr && actions[curr].when > when) {
            nextActionIndex_[instrument] = curr;
        }

        if (unlikely(setSeqActivated(instrument))) {
            displaySequencer_->refreshActivated();
        } else if (unlikely((lastFreeAction_ & 0xF) == 0)) {
            displaySequencer_->refreshMemory();
        }
    }
}
