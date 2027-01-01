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
    // Only capture MIDI notes in Step / Sub mode when Rec (B4) is armed —
    // prevents accidental step overwrites when playing live (running or stopped).
    if (!stepMode_ || seqExtra.liveStepRec == 0) {
        return;
    }

    // While running on Step screen: Live Legato Rec
    if (running_) {
        uint8_t recTrack = seqExtra.liveStepTrack;
        if (recTrack >= NUMBER_OF_TIMBRES) {
            return;
        }
        if (velocity > 0) {
            bool alreadyHeld = false;
            int slotIdx = -1;
            for (int n = 0; n < seqExtra.liveStepHeldCount; ++n) {
                if (seqExtra.liveStepHeldNotes[n] == note) {
                    alreadyHeld = true;
                    slotIdx = n;
                    break;
                }
            }
            if (!alreadyHeld && seqExtra.liveStepHeldCount < 5u) {
                slotIdx = seqExtra.liveStepHeldCount;
                seqExtra.liveStepHeldNotes[seqExtra.liveStepHeldCount++] = note;
            }
            seqExtra.liveStepVel = velocity;
            // Capture nearest 1/16th step and subtract active swing on odd steps (no double swing!)
            uint8_t steps = getNoteSteps(recTrack);
            uint16_t loopTicks = (uint16_t) ((uint16_t) steps * 64u);
            uint16_t timerNow = getNoteTimerNow(recTrack);
            uint8_t s = (uint8_t) (((timerNow + 32u) / 64u) % steps);
            int32_t swingTicks = ((int32_t) getGlobalSwing() - 50) * 64 / 50;
            int32_t swOff = (s & 1u) ? swingTicks : 0;
            int32_t rawOff = (int32_t) timerNow - (int32_t) s * 64;
            int32_t halfLoop = (int32_t) loopTicks / 2;
            if (rawOff > halfLoop) rawOff -= (int32_t) loopTicks;
            else if (rawOff < -halfLoop) rawOff += (int32_t) loopTicks;
            int32_t micro = rawOff - swOff;
            if (micro < -32) micro = -32;
            else if (micro > 32) micro = 32;

            uint8_t seqId = instrumentStepSeq_[recTrack];
            seqAddEvent(seqId, s, (int8_t) micro, note, velocity, 4u, 0u, 0u);
            stepActivated_[seqId] = true;
            if (slotIdx >= 0 && slotIdx < 5) {
                seqExtra.liveStepRecStep[slotIdx] = s;
                seqExtra.liveStepRecMicro[slotIdx] = (int8_t) micro;
                seqExtra.liveStepRecStartTick[slotIdx] = seqExtra.absTick;
            }
            seqExtra.liveStepDirty = 1u;
            seqExtra.tracks[recTrack].anchorDirty = 1u;
        } else {
            for (int n = 0; n < seqExtra.liveStepHeldCount; ++n) {
                if (seqExtra.liveStepHeldNotes[n] == note) {
                    // Measure actual held duration and update gate code in the pool
                    uint8_t div = getNoteClockDiv(recTrack);
                    if (div < 1u) div = 1u;
                    uint32_t heldAbs = seqExtra.absTick - seqExtra.liveStepRecStartTick[n];
                    uint32_t heldPatternTicks = heldAbs / (uint32_t) div;
                    if (heldPatternTicks < 16u) heldPatternTicks = 16u;
                    uint8_t gateCode = seqTicksToGateCode(heldPatternTicks);
                    uint8_t seqId = instrumentStepSeq_[recTrack];
                    SeqEvent evs[8];
                    uint16_t idxs[8];
                    int nEv = seqCollectStepEvents(seqId, seqExtra.liveStepRecStep[n], evs, idxs, 8);
                    for (int e = 0; e < nEv; ++e) {
                        if (evs[e].note == note) {
                            seqEvents[idxs[e]].gateFlags = (uint8_t) ((seqEvents[idxs[e]].gateFlags & 0xC0u) | (gateCode & 0x3Fu));
                            break;
                        }
                    }
                    for (int k = n; k + 1 < seqExtra.liveStepHeldCount; ++k) {
                        seqExtra.liveStepHeldNotes[k] = seqExtra.liveStepHeldNotes[k + 1];
                        seqExtra.liveStepRecStep[k] = seqExtra.liveStepRecStep[k + 1];
                        seqExtra.liveStepRecMicro[k] = seqExtra.liveStepRecMicro[k + 1];
                        seqExtra.liveStepRecStartTick[k] = seqExtra.liveStepRecStartTick[k + 1];
                    }
                    seqExtra.liveStepHeldCount--;
                    if (seqExtra.liveStepHeldCount < 5u) {
                        seqExtra.liveStepHeldNotes[seqExtra.liveStepHeldCount] = 0;
                    }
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
