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
    while (index != end) {
        uint16_t next = actions[index].nextIndex;
        freeActionSlot(index);
        index = next;
    }

    if (allInactive) {
        lastFreeAction_ = NUMBER_OF_TIMBRES * 2;
        resetActionPool();
    }
    markMotionCursorsOutOfSync();
    synth_->allNoteOff(instrument);
    if (displaySequencer_ != 0) {
        displaySequencer_->refreshMemory();
    }
}

void Sequencer::insertNote(uint8_t instrument, uint8_t note, uint8_t velocity) {
    // Only capture MIDI notes in Step mode (visible & editable grid);
    // outside Step mode, Rec (B5) is dedicated to Motion CC so live playing never records hidden notes.
    if (!stepMode_) {
        return;
    }

    // While running on Step screen: Live Legato Rec if armed, otherwise free live play
    if (running_) {
        if (seqExtra.liveStepRec == 0) {
            return;
        }
        uint8_t recTrack = seqExtra.liveStepTrack;
        if (recTrack >= NUMBER_OF_TIMBRES) {
            return;
        }
        if (velocity > 0) {
            bool alreadyHeld = false;
            for (int n = 0; n < seqExtra.liveStepHeldCount; ++n) {
                if (seqExtra.liveStepHeldNotes[n] == note) {
                    alreadyHeld = true;
                    break;
                }
            }
            if (!alreadyHeld && seqExtra.liveStepHeldCount < 5u) {
                seqExtra.liveStepHeldNotes[seqExtra.liveStepHeldCount++] = note;
            }
            seqExtra.liveStepVel = velocity;
            // New attack starts a fresh unique ID; notes landing within ~20 ticks (~35ms) group as one chord
            bool isFreshChord = (seqExtra.liveStepHeldCount == 1u)
                || ((seqExtra.absTick - seqExtra.liveStepChordTick) > 20u);
            if (isFreshChord || seqExtra.liveStepUid == 0u) {
                seqExtra.liveStepUid = stepUniqueValue_[recTrack]++;
                if (seqExtra.liveStepUid == 0u) {
                    seqExtra.liveStepUid = stepUniqueValue_[recTrack]++;
                }
                seqExtra.liveStepChordTick = seqExtra.absTick;
                seqExtra.liveStepLastIdx = 0xFFu;
            }
            uint8_t recIdx = (uint8_t) (getNoteTimerNow(recTrack) >> 4);
            writeLiveStepCell((int) recTrack, recIdx);
        } else {
            for (int n = 0; n < seqExtra.liveStepHeldCount; ++n) {
                if (seqExtra.liveStepHeldNotes[n] == note) {
                    for (int k = n; k + 1 < seqExtra.liveStepHeldCount; ++k) {
                        seqExtra.liveStepHeldNotes[k] = seqExtra.liveStepHeldNotes[k + 1];
                    }
                    seqExtra.liveStepHeldCount--;
                    seqExtra.liveStepHeldNotes[seqExtra.liveStepHeldCount] = 0;
                    break;
                }
            }
            if (seqExtra.liveStepHeldCount == 0u) {
                seqExtra.liveStepLastIdx = 0xFFu;
            }
        }
        return;
    }

    if (velocity > 0) {
        if (stepNumberOfNotesOn_ == 0) {
            tmpStepValue_.full = 0l;
            tmpStepValue_.values[2] = velocity;
        }
        // Avoid duplicating a pitch already captured in this step
        bool alreadyPresent = false;
        int freeSlot = -1;
        for (int n = 0; n < 5; n++) {
            uint8_t v = tmpStepValue_.values[3 + n];
            if (v == note) {
                alreadyPresent = true;
                break;
            }
            if (v == 0 && freeSlot < 0) {
                freeSlot = n;
            }
        }
        if (!alreadyPresent && freeSlot >= 0) {
            tmpStepValue_.values[3 + freeSlot] = note;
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
}
