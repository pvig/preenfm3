/*
 * SequencerNotes.cpp — Track clear & Step / Live Legato MIDI note capture
 */

#include "SequencerInternal.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"

void Sequencer::clear(uint8_t instrument) {
    if (!isSeqActivated(instrument)) {
        return;
    }

    resetMotionInstrument(instrument, true);
    synth_->allNoteOff(instrument);
    seqActivated_[instrument] = false;

    uint16_t index = actions[instrument * 2].nextIndex;
    uint16_t end = (uint16_t) (instrument * 2 + 1);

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
