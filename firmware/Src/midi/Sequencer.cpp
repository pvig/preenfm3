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
 *
 * Sequencer.cpp — Transport, master & polymetric clocks, track control, KeyTranspose.
 * Specialized subsystems live in:
 *   - SequencerNotes.cpp   (realtime linked-list note events)
 *   - SequencerStep.cpp    (step sequencer grid & editing)
 *   - SequencerMotion.cpp  (vector Bezier CC motion recording & playback)
 *   - SequencerStorage.cpp (.seq V1..V4 serialization)
 */

#include "SequencerInternal.h"
#include "SequencerGenerator.h"
#include <RingBuffer.h>
#include "Synth.h"
#include "FMDisplaySequencer.h"

__attribute__((section(".ram_d3"))) SeqMidiAction actions[SEQ_ACTION_SIZE];
__attribute__((section(".ram_d3"))) SeqEvent      seqEvents[SEQ_EVENT_POOL_SIZE];
__attribute__((section(".ram_d3"))) SeqPending    seqPending[SEQ_PENDING_POOL_SIZE];
__attribute__((section(".ram_d3"))) SeqExtraState seqExtra;

Sequencer::Sequencer() {
    uint32_t stateSize;
    uint8_t* actionBuffer = (uint8_t*) actions;
    getFullDefaultState(actionBuffer, &stateSize, 0);
    setFullState((uint8_t*) actions);

    for (uint32_t i = 0; i < sizeof(actions); i++) {
        actionBuffer[i] = 0;
    }
    seqInitPool();

    initMotionState();
    reset(false);
    running_ = false;
    extMidiRunning_ = false;
    stepMode_ = false;
    precount_ = 0;
}

Sequencer::~Sequencer() {
}

void Sequencer::setSynth(Synth* synth) {
    this->synth_ = synth;
}

void Sequencer::setDisplaySequencer(FMDisplaySequencer* displaySequencer) {
    this->displaySequencer_ = displaySequencer;
}

void Sequencer::rewind() {
    millisTimer_ = 0;
    current16bitTimer_ = 0;
    midiClockTimer_ = 0;
    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        seqExtra.tracks[i].activeSub = 0xFFu;
        seqExtra.tracks[i].phaseOriginTick = 0u;
        seqExtra.tracks[i].evolveBarCounter = 0u;
        seqExtra.tracks[i].evolveAckCount = seqExtra.tracks[i].evolveReqCount;
        seqExtra.tracks[i].lastPlayedVel = 0u;
        seqExtra.tracks[i].lastHorizonTick = 0xFFFFu;
        seqExtra.tracks[i].loopCount = 0u;
        seqExtra.tracks[i].prevCondResult = 0u;
        purgeSeqPendingTrack((uint8_t) i, true);
        lastInstrument16bitTimer_[i] = 0;
        instrumentStepIndex_[i] = 255;
        instrumentStepLastUnique_[i] = 0;
    }
    seqExtra.resyncTrackMask = 0u;
    seqExtra.fillActive = 0u;
    seqExtra.mutePendingMask = 0u;
    clearLiveChord();
    onSequencerRewind();
}

void Sequencer::requestResync() {
    if (running_) {
        seqExtra.resyncPending = 1u;
    } else {
        rewind();
    }
}

void Sequencer::requestBarResync() {
    if (running_) {
        seqExtra.resyncPending = (seqExtra.resyncPending == 2u) ? 0u : 2u;
    } else {
        rewind();
    }
}

bool Sequencer::isBarResyncPending() const {
    return seqExtra.resyncPending == 2u;
}

void Sequencer::requestTrackResync(uint8_t instrument) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (running_) {
        seqExtra.resyncTrackMask |= (uint8_t) (1u << instrument);
    } else {
        seqExtra.tracks[instrument].phaseOriginTick = 0u;
        seqExtra.tracks[instrument].activeSub = 0xFFu;
        seqExtra.tracks[instrument].lastHorizonTick = 0xFFFFu;
        seqExtra.tracks[instrument].loopCount = 0u;
        purgeSeqPendingTrack(instrument, true);
        lastInstrument16bitTimer_[instrument] = 0;
        instrumentStepIndex_[instrument] = 255;
        instrumentStepLastUnique_[instrument] = 0;
        seqExtra.tracks[instrument].motionLastTimer = 0;
        seqExtra.tracks[instrument].motionCursorOutOfSync = 1;
    }
}

void Sequencer::reset(bool synthNoteOff) {
    millisTimer_ = 0;
    current16bitTimer_ = 0;
    previousCurrent16bitTimer_ = MAX_TIME;
    stepNumberOfNotesOn_ = 0;

    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        if (synthNoteOff) {
            synth_->stopArpegiator(i);
            synth_->allNoteOff(i);
        }

        seqActivated_[i] = false;
        lastInstrument16bitTimer_[i] = 0;
        instrumentStepIndex_[i] = 255;
        instrumentStepLastUnique_[i] = 0;

        actions[i * 2].when = 0;
        actions[i * 2].actionType = SEQ_ACTION_NONE;
        actions[i * 2].nextIndex = (uint16_t) (i * 2 + 1);

        actions[i * 2 + 1].when = MAX_TIME;
        actions[i * 2 + 1].actionType = SEQ_ACTION_NONE;
        actions[i * 2 + 1].nextIndex = (uint16_t) (i * 2);
    }

    if (synthNoteOff) {
        seqInitPool();
        for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; s++) {
            stepActivated_[s] = false;
        }
        seqResetGlobalAndScenes();
        for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
            stepUniqueValue_[i] = 1;
            transpose_[i] = 0;
            instrumentStepSeq_[i] = (uint8_t) i;
            seqExtra.tracks[i].keyTransposeEnabled = 0;
            seqExtra.tracks[i].harmFollow = SEQ_HARM_SCALE;
            seqExtra.tracks[i].sceneFollow = 1;
            seqExtra.tracks[i].profile.family = SEQ_TRK_FAM_UNKNOWN;
            seqExtra.tracks[i].profile.minPitch = 0u;
            seqExtra.tracks[i].profile.maxPitch = 0u;
            seqExtra.tracks[i].profile.subIdx = 0u;
            seqExtra.tracks[i].evolveMode = SEQ_EVO_OFF;
            seqExtra.tracks[i].evolveMutPct = 20u;
            seqExtra.tracks[i].evolveBarCounter = 0u;
            seqExtra.tracks[i].evolveAckCount = seqExtra.tracks[i].evolveReqCount;
            seqExtra.tracks[i].lastHorizonTick = 0xFFFFu;
            seqExtra.tracks[i].loopCount = 0u;
            seqExtra.tracks[i].prevCondResult = 0u;
            seqExtra.tracks[i].condRng = 0x51F3A2B1u + (uint32_t) i * 2654435761u;
        }
    }

    lastFreeAction_ = NUMBER_OF_TIMBRES * 2;
    resetActionPool();
    setLiveStepRecording(0, false);
    seqGenResetAll();
    midiTickCounterLastSent_ = 0;
    resetMotionState();
}

void Sequencer::setStepActivated(uint8_t instrument, bool active) {
    if (instrument < NUMBER_OF_TIMBRES) {
        stepActivated_[instrumentStepSeq_[instrument]] = active;
    }
}

static const uint8_t seqEvolveCadenceBars[SEQ_EVO_COUNT] = {
    0u, 1u, 2u, 4u, 8u, 1u, 2u, 4u, 8u
};

uint8_t Sequencer::getTrackEvolveMode(uint8_t track) const {
    if (track >= NUMBER_OF_TIMBRES) {
        return SEQ_EVO_OFF;
    }
    uint8_t m = seqExtra.tracks[track].evolveMode;
    return (m < SEQ_EVO_COUNT) ? m : (uint8_t) SEQ_EVO_OFF;
}

void Sequencer::setTrackEvolveMode(uint8_t track, uint8_t mode) {
    if (track >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (mode >= SEQ_EVO_COUNT) {
        mode = SEQ_EVO_OFF;
    }
    SeqTrackExtra &tr = seqExtra.tracks[track];
    tr.evolveMode = mode;
    tr.evolveBarCounter = 0u;
    tr.anchorDirty = 0u;
    if (mode >= SEQ_EVO_ORBIT_1B) {
        seqGenCaptureAnchor(this, track);
    }
}

uint8_t Sequencer::getTrackEvolveMutPct(uint8_t track) const {
    if (track >= NUMBER_OF_TIMBRES) {
        return 20u;
    }
    uint8_t p = seqExtra.tracks[track].evolveMutPct;
    return (p < 5u) ? 20u : ((p > 60u) ? 60u : p);
}

void Sequencer::setTrackEvolveMutPct(uint8_t track, uint8_t pct) {
    if (track >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (pct < 5u) pct = 5u;
    if (pct > 60u) pct = 60u;
    seqExtra.tracks[track].evolveMutPct = pct;
}

bool Sequencer::isAnyEvolveActive() const {
    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
        if (seqExtra.tracks[t].evolveMode != SEQ_EVO_OFF) {
            return true;
        }
    }
    return false;
}

void Sequencer::notifyTrackLoopWrap(uint8_t track) {
    if (track >= NUMBER_OF_TIMBRES) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[track];
    uint8_t mode = tr.evolveMode;
    if (mode == SEQ_EVO_OFF || mode >= SEQ_EVO_COUNT) {
        return;
    }
    uint8_t cadence = seqEvolveCadenceBars[mode];
    if (cadence == 0u) {
        return;
    }
    tr.evolveBarCounter++;
    if (tr.evolveBarCounter >= cadence) {
        tr.evolveBarCounter = 0u;
        tr.evolveReqCount = (uint8_t) (tr.evolveReqCount + 1u);
    }
}

bool Sequencer::processPendingEvolutions() {
    bool mutatedAny = false;
    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
        SeqTrackExtra &tr = seqExtra.tracks[t];
        uint8_t req = tr.evolveReqCount;
        uint8_t ack = tr.evolveAckCount;
        if ((uint8_t) (req - ack) == 0u) {
            continue;
        }
        tr.evolveAckCount = req;

        uint8_t mode = tr.evolveMode;
        if (mode == SEQ_EVO_OFF || mode >= SEQ_EVO_COUNT) {
            continue;
        }
        if (tr.anchorDirty != 0u) {
            tr.anchorDirty = 0u;
            seqGenInvalidateAnchor(t);
        }
        if (seqGenEvolveTrack(this, t, mode, getTrackEvolveMutPct(t))) {
            mutatedAny = true;
        }
    }
    return mutatedAny;
}

// ---------------------------------------------------------------------------
// Polymetric lengths, clock dividers & per-track controls
// ---------------------------------------------------------------------------

void Sequencer::setNoteSteps(int instrument, uint8_t steps) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (steps < 1) steps = 1;
    if (steps > 64) steps = 64;
    uint8_t oldSteps = getNoteSteps(instrument);
    // 1 sixteenth-note step = 64 ticks (16 steps = 1024 ticks = 1 bar)
    instrumentTimerMask_[instrument] = (uint16_t) ((uint16_t) steps * 64u - 1u);
    // Keep tail sentinel at MAX_TIME (4095) so shortening is 100% non-destructive
    actions[instrument * 2 + 1].when = MAX_TIME;

    if (steps < oldSteps) {
        // Release only notes held by this track so other tracks sharing its MIDI channel are unaffected
        purgeSeqPendingTrack((uint8_t) instrument, true);
        seqExtra.tracks[instrument].lastHorizonTick = 0xFFFFu;
    }

    if (getMotionSteps(instrument) == 0) {
        markMotionCursorsOutOfSync();
    }
}

uint8_t Sequencer::getMotionSteps(int instrument) const {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return 0;
    }
    return seqExtra.tracks[instrument].motionSteps;
}

void Sequencer::setMotionSteps(int instrument, uint8_t steps) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (steps > 64) steps = 64;
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    tr.motionSteps = steps;
    tr.motionCursorOutOfSync = 1;
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (seqExtra.playSlots[i].active && seqExtra.playSlots[i].instrument == (uint8_t) instrument) {
            seqExtra.playSlots[i].active = 0;
        }
    }
}

uint8_t Sequencer::getNoteClockDiv(int instrument) const {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return 1;
    }
    uint8_t d = seqExtra.tracks[instrument].noteClockDiv;
    return (d < 1u) ? 1u : ((d > 32u) ? 32u : d);
}

void Sequencer::setNoteClockDiv(int instrument, uint8_t div) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (div < 1u) div = 1u;
    if (div > 32u) div = 32u;
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    if (tr.noteClockDiv == div) {
        return;
    }
    uint32_t savedTick = SysTick->CTRL & SysTick_CTRL_TICKINT_Msk;
    SysTick->CTRL &= ~SysTick_CTRL_TICKINT_Msk;
    uint16_t curPos = getNoteTimerNow((uint8_t) instrument);
    tr.noteClockDiv = div;
    uint32_t targetRel = (uint32_t) curPos * (uint32_t) div;
    if (seqExtra.absTick >= targetRel) {
        tr.phaseOriginTick = seqExtra.absTick - targetRel;
    } else {
        tr.phaseOriginTick = 0u;
    }
    if (running_) {
        tr.lastHorizonTick = getNoteTimerNow((uint8_t) instrument);
    }
    if (savedTick != 0u) {
        SysTick->CTRL |= SysTick_CTRL_TICKINT_Msk;
    }
    if (tr.motionClockDiv == 0) {
        tr.motionCursorOutOfSync = 1;
        for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
            if (seqExtra.playSlots[i].active && seqExtra.playSlots[i].instrument == (uint8_t) instrument) {
                seqExtra.playSlots[i].active = 0;
            }
        }
    }
}

uint8_t Sequencer::getMotionClockDiv(int instrument) const {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return 0;
    }
    return seqExtra.tracks[instrument].motionClockDiv;
}

void Sequencer::setMotionClockDiv(int instrument, uint8_t div) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (div > 32u) div = 32u;
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    tr.motionClockDiv = div;
    tr.motionCursorOutOfSync = 1;
    for (int i = 0; i < MOTION_MAX_PLAY_SLOTS; ++i) {
        if (seqExtra.playSlots[i].active && seqExtra.playSlots[i].instrument == (uint8_t) instrument) {
            seqExtra.playSlots[i].active = 0;
        }
    }
}

void Sequencer::advancePolymetricTick(uint16_t deltaTicks) {
    uint8_t ratio = seqExtra.globalTempoRatio;
    if (ratio < SEQ_SPEED_NORMAL) {
        // Divided speed: 0=/32 (shift 5) .. 4=/2 (shift 1) with exact remainder
        uint8_t shift = (uint8_t) (SEQ_SPEED_NORMAL - ratio);
        uint32_t acc = (uint32_t) deltaTicks + (uint32_t) seqExtra.tempoHalfRem;
        seqExtra.absTick += (acc >> shift);
        seqExtra.tempoHalfRem = (uint8_t) (acc & ((1u << shift) - 1u));
    } else if (ratio == (SEQ_SPEED_NORMAL + 1u)) {
        // Double-time (x2)
        seqExtra.absTick += ((uint32_t) deltaTicks << 1);
    } else {
        seqExtra.absTick += (uint32_t) deltaTicks;
    }
}

uint16_t Sequencer::getNoteTimerNow(uint8_t instrument) const {
    uint16_t noteLen = getInstrumentTimerLen(instrument);
    uint8_t div = getNoteClockDiv(instrument);
    uint32_t relTick = (instrument < NUMBER_OF_TIMBRES)
        ? (seqExtra.absTick - seqExtra.tracks[instrument].phaseOriginTick) : seqExtra.absTick;
    uint32_t divTick = (div > 1u) ? (relTick / (uint32_t) div) : relTick;
    return (noteLen > 0) ? (uint16_t) (divTick % (uint32_t) noteLen) : 0;
}

uint16_t Sequencer::getMotionTimerLen(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return 1024;
    }
    uint8_t ms = seqExtra.tracks[instrument].motionSteps;
    return (ms == 0) ? getInstrumentTimerLen(instrument) : (uint16_t) ((uint16_t) ms * 64u);
}

uint16_t Sequencer::getMotionTimerNow(uint8_t instrument) const {
    uint16_t mLen = getMotionTimerLen(instrument);
    uint8_t md = (instrument < NUMBER_OF_TIMBRES) ? seqExtra.tracks[instrument].motionClockDiv : 0;
    uint8_t div = (md == 0) ? getNoteClockDiv(instrument) : md;
    if (div < 1u) div = 1u;
    uint32_t relTick = (instrument < NUMBER_OF_TIMBRES)
        ? (seqExtra.absTick - seqExtra.tracks[instrument].phaseOriginTick) : seqExtra.absTick;
    uint32_t divTick = (div > 1u) ? (relTick / (uint32_t) div) : relTick;
    return (mLen > 0) ? (uint16_t) (divTick % (uint32_t) mLen) : 0;
}

bool Sequencer::isTrackSounding(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return false;
    }
    const SeqTrackExtra &tr = seqExtra.tracks[instrument];
    return (tr.soundingNotes[0] | tr.soundingNotes[1] | tr.soundingNotes[2]
          | tr.soundingNotes[3] | tr.soundingNotes[4]) != 0u;
}

uint8_t Sequencer::getTrackPhaseWidth(uint8_t instrument, uint8_t maxWidth) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return 0u;
    }
    uint16_t len = getInstrumentTimerLen((int) instrument);
    if (len == 0u) {
        return 0u;
    }
    uint32_t w = ((uint32_t) getNoteTimerNow(instrument) * (uint32_t) maxWidth) / (uint32_t) len;
    return (w > maxWidth) ? maxWidth : (uint8_t) w;
}

bool Sequencer::setSeqActivated(uint8_t instrument) {
    bool newActivated = (actions[instrument * 2].nextIndex != instrument * 2 + 1);
    if (unlikely(newActivated != seqActivated_[instrument])) {
        seqActivated_[instrument] = newActivated;
        return true;
    }
    return false;
}

void Sequencer::setMuted(uint8_t instrument, bool mute) {
    muted_[instrument] = mute;
    if (mute) {
        seqExtra.tracks[instrument].activeSub = 0xFFu;
        resetMotionInstrument(instrument, true);
        purgeSeqPendingTrack(instrument, true);
    }
}

void Sequencer::toggleMuted(uint8_t instrument) {
    if (!muted_[instrument]) {
        seqExtra.tracks[instrument].activeSub = 0xFFu;
        resetMotionInstrument(instrument, true);
        purgeSeqPendingTrack(instrument, true);
    }
    muted_[instrument] = !muted_[instrument];
}

void Sequencer::setTranspose(uint8_t instrument, int16_t newValue) {
    if (likely(newValue > -48 && newValue < 48 && transpose_[instrument] != newValue)) {
        emitTrackNoteOff(instrument);
        transpose_[instrument] = (int8_t) newValue;
    }
}

SeqTrackProfile Sequencer::getTrackProfile(uint8_t instrument) const {
    SeqTrackProfile empty = { SEQ_TRK_FAM_UNKNOWN, 0u, 0u, 0u };
    if (instrument >= NUMBER_OF_TIMBRES) {
        return empty;
    }
    return seqExtra.tracks[instrument].profile;
}

void Sequencer::setTrackProfile(uint8_t instrument, const SeqTrackProfile &profile) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    uint8_t prevFamily = seqExtra.tracks[instrument].profile.family;
    seqExtra.tracks[instrument].profile = profile;
    if (profile.family == SEQ_TRK_FAM_PERC) {
        // Percussion tracks stay tuned across Scenes and Keyboard Transpose
        seqExtra.tracks[instrument].harmFollow = SEQ_HARM_OFF;
        seqExtra.tracks[instrument].keyTransposeEnabled = 0u;
    } else if (prevFamily == SEQ_TRK_FAM_PERC && seqExtra.tracks[instrument].harmFollow == SEQ_HARM_OFF) {
        // Leaving PERC back to a harmonic/unknown track restores Scale follow
        seqExtra.tracks[instrument].harmFollow = SEQ_HARM_SCALE;
    }
}

uint8_t Sequencer::getKeyMode(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return SEQ_KEY_OFF;
    }
    uint8_t m = seqExtra.tracks[instrument].keyTransposeEnabled;
    return (m < SEQ_KEY_COUNT) ? m : (uint8_t) SEQ_KEY_OFF;
}

void Sequencer::setKeyMode(uint8_t instrument, uint8_t mode) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (mode >= SEQ_KEY_COUNT) {
        mode = SEQ_KEY_OFF;
    }
    seqExtra.tracks[instrument].keyTransposeEnabled = mode;
    if (mode < SEQ_KEY_CHD) {
        bool anyConductor = false;
        for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if (seqExtra.tracks[t].keyTransposeEnabled >= SEQ_KEY_CHD) {
                anyConductor = true;
                break;
            }
        }
        if (!anyConductor) {
            clearLiveChord();
        }
    }
}

bool Sequencer::isKeyTranspose(uint8_t instrument) const {
    return (getKeyMode(instrument) == SEQ_KEY_TRP);
}

void Sequencer::setKeyTranspose(uint8_t instrument, bool enable) {
    setKeyMode(instrument, enable ? (uint8_t) SEQ_KEY_TRP : (uint8_t) SEQ_KEY_OFF);
}

void Sequencer::toggleKeyTranspose(uint8_t instrument) {
    if (instrument < NUMBER_OF_TIMBRES) {
        uint8_t cur = getKeyMode(instrument);
        setKeyMode(instrument, (cur == SEQ_KEY_OFF) ? (uint8_t) SEQ_KEY_TRP : (uint8_t) SEQ_KEY_OFF);
    }
}

bool Sequencer::isLiveChordActive() const {
    return (seqExtra.liveChordActive != 0u && seqExtra.liveChordMask != 0u);
}

uint16_t Sequencer::getLiveChordSignature() const {
    if (!isLiveChordActive()) {
        return 0u;
    }
    uint16_t rootPc = (uint16_t) (seqExtra.liveChordSlot.rootMidi % 12u);
    return (uint16_t) (((rootPc + 1u) << 12) | (seqExtra.liveChordMask & 0x0FFFu));
}

void Sequencer::getLiveChordLabel(char *buf) const {
    static const char * const noteNames[12] = {
        "C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"
    };
    if (!isLiveChordActive()) {
        buf[0] = '\0';
        return;
    }
    uint8_t rootPc = (uint8_t) (seqExtra.liveChordSlot.rootMidi % 12u);
    const char *rn = noteNames[rootPc];
    int pos = 0;
    while (rn[pos] != '\0') {
        buf[pos] = rn[pos];
        pos++;
    }
    // Rotate 12-bit mask to intervals relative to rootPc (bit 0=root, 3=m3, 4=M3, 6=b5, 7=P5, 8=#5, 10=b7, 11=M7)
    uint16_t m = seqExtra.liveChordMask & 0x0FFFu;
    uint16_t rel = (uint16_t) (((m >> rootPc) | (m << (12u - rootPc))) & 0x0FFFu);
    const char *qual = "";
    if (seqExtra.liveChordSlot.noteCount >= 2u) {
        bool hasM3 = (rel & (1u << 4)) != 0u;
        bool hasm3 = (rel & (1u << 3)) != 0u;
        bool hasb5 = (rel & (1u << 6)) != 0u;
        bool hasP5 = (rel & (1u << 7)) != 0u;
        bool hasA5 = (rel & (1u << 8)) != 0u;
        bool hasb7 = (rel & (1u << 10)) != 0u;
        bool hasM7 = (rel & (1u << 11)) != 0u;
        bool has4  = (rel & (1u << 5)) != 0u;
        bool has2  = (rel & (1u << 2)) != 0u;
        if (hasm3 && !hasM3) {
            if (hasb5 && !hasP5) {
                qual = hasb7 ? "m7b5" : "dim";
            } else if (hasM7) {
                qual = "mM7";
            } else if (hasb7) {
                qual = "m7";
            } else {
                qual = "m";
            }
        } else if (hasM3 && !hasm3) {
            if (hasA5 && !hasP5) {
                qual = "aug";
            } else if (hasM7) {
                qual = "M7";
            } else if (hasb7) {
                qual = "7";
            }
        } else if (!hasM3 && !hasm3) {
            if (has4) {
                qual = hasb7 ? "7sus4" : "sus4";
            } else if (has2) {
                qual = "sus2";
            } else if (hasP5) {
                qual = "5";
            }
        }
    }
    while (*qual != '\0' && pos < 7) {
        buf[pos++] = *qual++;
    }
    buf[pos] = '\0';
}

void Sequencer::clearLiveChord() {
    seqExtra.liveChordActive = 0u;
    seqExtra.liveChordHeldCount = 0u;
    seqExtra.liveChordMask = 0u;
    seqExtra.liveChordSlot.noteCount = 0u;
}

bool Sequencer::handleKeyTransposeNote(uint8_t instrument, uint8_t note, bool isNoteOn) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return false;
    }
    uint8_t mode = getKeyMode(instrument);
    if (mode == SEQ_KEY_OFF) {
        return false;
    }
    if (!running_ || stepMode_ || recording_[instrument] || precount_ > 0.0f) {
        return false;
    }
    if (mode == SEQ_KEY_TRP) {
        if (seqExtra.tracks[instrument].profile.family == SEQ_TRK_FAM_PERC) {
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

    // Live Chord Conductor (SEQ_KEY_CHD = silent, SEQ_KEY_CHD_PLAY = audible)
    // Legato-aware grouping: a new NoteOn arriving > 72 absTicks (~90ms @120BPM) after the
    // previous attack starts a fresh chord even if a finger from the previous chord lingers.
    if (isNoteOn) {
        uint32_t dt = seqExtra.absTick - seqExtra.liveChordLastAttackTick;
        bool freshChord = (seqExtra.liveChordHeldCount == 0u) || (dt > 72u);
        seqExtra.liveChordLastAttackTick = seqExtra.absTick;

        bool alreadyHeld = false;
        for (uint8_t i = 0u; i < seqExtra.liveChordHeldCount; ++i) {
            if (seqExtra.liveChordHeldNotes[i] == note) {
                alreadyHeld = true;
                break;
            }
        }
        if (!alreadyHeld) {
            if (seqExtra.liveChordHeldCount < 6u) {
                seqExtra.liveChordHeldNotes[seqExtra.liveChordHeldCount++] = note;
            } else {
                // Shift oldest held note out so a 7th key is never silently dropped
                for (uint8_t k = 0u; k < 5u; ++k) {
                    seqExtra.liveChordHeldNotes[k] = seqExtra.liveChordHeldNotes[k + 1u];
                }
                seqExtra.liveChordHeldNotes[5] = note;
            }
        }

        if (freshChord) {
            seqExtra.liveChordMask = (uint16_t) (1u << (note % 12u));
            seqExtra.liveChordSlot.rootMidi = note;
            seqExtra.liveChordSlot.notes[0] = note;
            seqExtra.liveChordSlot.notes[1] = 0u;
            seqExtra.liveChordSlot.notes[2] = 0u;
            seqExtra.liveChordSlot.notes[3] = 0u;
            seqExtra.liveChordSlot.noteCount = 1u;
        } else {
            seqExtra.liveChordMask |= (uint16_t) (1u << (note % 12u));
            if (note < seqExtra.liveChordSlot.rootMidi) {
                seqExtra.liveChordSlot.rootMidi = note;
            }
            bool dupInSlot = false;
            for (uint8_t i = 0u; i < seqExtra.liveChordSlot.noteCount; ++i) {
                if ((seqExtra.liveChordSlot.notes[i] % 12u) == (note % 12u)) {
                    dupInSlot = true;
                    break;
                }
            }
            if (!dupInSlot && seqExtra.liveChordSlot.noteCount < 4u) {
                seqExtra.liveChordSlot.notes[seqExtra.liveChordSlot.noteCount++] = note;
            }
        }
        seqExtra.liveChordActive = 1u;
    } else {
        for (uint8_t i = 0u; i < seqExtra.liveChordHeldCount; ++i) {
            if (seqExtra.liveChordHeldNotes[i] == note) {
                for (uint8_t k = i; (uint8_t) (k + 1u) < seqExtra.liveChordHeldCount; ++k) {
                    seqExtra.liveChordHeldNotes[k] = seqExtra.liveChordHeldNotes[k + 1u];
                }
                seqExtra.liveChordHeldCount--;
                break;
            }
        }
        // Keep liveChordSlot & liveChordMask latched until next chord, Scene recall, or Stop/Rewind
    }
    return (mode == SEQ_KEY_CHD);
}

// ---------------------------------------------------------------------------
// Transport, MIDI Clock & Main Tick Loop
// ---------------------------------------------------------------------------

void Sequencer::setExternalClock(bool enable) {
    externalClock_ = enable;
}

void Sequencer::setTempo(float newTempo) {
    tempo_ = newTempo;
    float oneBitInMillis = 60.0f * 1000.0f / newTempo / (MAX_PER_BEAT + 1);
    millisInBits_ = 1.0f / oneBitInMillis;
    sequenceDuration_ = (uint32_t) (60.0f * 16.0f * 1000.0f / tempo_);
    midiTickCounterInc_ = 384.0f / sequenceDuration_;
}

void Sequencer::start() {
    if (current16bitTimer_ == 0 && millisTimer_ == 0) {
        for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
            seqExtra.tracks[i].evolveBarCounter = 0u;
            seqExtra.tracks[i].evolveAckCount = seqExtra.tracks[i].evolveReqCount;
        }
    }
    running_ = true;
    if (!externalClock_ && current16bitTimer_ == 0 && millisTimer_ == 0) {
        precount_ = 1023;
    } else if (!externalClock_) {
        synth_->midiClockContinue(songPosition_, false);
    }
}

void Sequencer::stop() {
    flushMotionRecorders(true);
    setLiveStepRecording(0, false);
    running_ = false;
    seqExtra.resyncPending = 0u;
    seqExtra.resyncTrackMask = 0u;
    seqExtra.fillActive = 0u;
    seqExtra.mutePendingMask = 0u;
    clearLiveChord();
    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        seqExtra.tracks[i].activeSub = 0xFFu;
        seqExtra.tracks[i].lastPlayedVel = 0u;
        seqExtra.tracks[i].lastHorizonTick = 0xFFFFu;
        purgeSeqPendingTrack((uint8_t) i, true);
        resetMotionInstrument((uint8_t) i, true);
        synth_->stopArpegiator(i);
        synth_->allNoteOff(i);
    }
    if (!externalClock_) {
        synth_->midiClockStop(false);
    }
}

void Sequencer::onMidiContinue(int songPosition) {
    (void) songPosition;
    if (externalClock_ && !extMidiRunning_) {
        extMidiRunning_ = true;
        displaySequencer_->refresh(17, 17);
    }
}

void Sequencer::onMidiStart() {
    if (externalClock_ && !extMidiRunning_) {
        rewind();
        extMidiRunning_ = true;
        displaySequencer_->refresh(17, 17);
    }
}

void Sequencer::onMidiStop() {
    if (externalClock_ && extMidiRunning_) {
        extMidiRunning_ = false;
        for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
            seqExtra.tracks[i].activeSub = 0xFFu;
            emitTrackNoteOff((uint8_t) i);
            synth_->stopArpegiator(i);
            synth_->allNoteOff(i);
        }
        displaySequencer_->refresh(17, 17);
    }
}

void Sequencer::onMidiClock() {
    if (externalClock_ && running_) {
        midiClockTimer_ += (256.0f / 24.0f);
        if (midiClockTimer_ > 4096.0f) {
            midiClockTimer_ -= 4096.0f;
        }
        mainSequencerTic((uint16_t) midiClockTimer_);
    }
}

void Sequencer::ticMillis() {
    if (externalClock_) {
        return;
    }

    uint16_t counter = (uint16_t) (millisTimer_ * millisInBits_);
    mainSequencerTic(counter);

    if (likely(running_)) {
        millisTimer_++;
        midiTickCounter_ += midiTickCounterInc_;

        if (unlikely(millisTimer_ >= sequenceDuration_)) {
            millisTimer_ = 0;
            songPosition_ = 0;
            midiTickCounter_ = 0.0f;
        }

        int midiTickCounterInt = (int) midiTickCounter_;
        if (unlikely(midiTickCounterInt != midiTickCounterLastSent_)) {
            midiTickCounterLastSent_ = midiTickCounterInt;
            synth_->midiTick(false);
            if (unlikely((midiTickCounterInt % 6) == 0)) {
                songPosition_++;
                synth_->midiClockSongPositionStep(songPosition_);
            }
        }
    }
}

void Sequencer::midiClockSetSongPosition(int songPosition) {
    midiClockTimer_ = (float) ((songPosition * 4) % 4096);
}

void Sequencer::mainSequencerTic(uint16_t counter) {
    if (!running_) {
        return;
    }

    if (unlikely(precount_ > 0)) {
        precount_ -= millisInBits_;
        current16bitTimer_ = (uint16_t) precount_;
        if ((current16bitTimer_ & 0x300) != lastBeat_) {
            lastBeat_ = current16bitTimer_ & 0x300;
            displaySequencer_->displayBeat();
        }
        if (likely(precount_ > 0)) {
            return;
        }
        rewind();
        counter = 0;
        previousCurrent16bitTimer_ = 1;
        lastBeat_ = 1;
        if (!externalClock_) {
            songPosition_ = 0;
            synth_->midiClockStart(false);
        }
        for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
            lastInstrument16bitTimer_[i] = 0;
        }
    }

    if (unlikely(seqExtra.resyncPending == 1u)) {
        seqExtra.resyncPending = 0u;
        rewind();
        counter = 0;
        previousCurrent16bitTimer_ = 1;
        lastBeat_ = 1;
        songPosition_ = 0;
        midiTickCounter_ = 0.0f;
    }

    uint8_t trMask = seqExtra.resyncTrackMask;
    if (unlikely(trMask != 0u)) {
        seqExtra.resyncTrackMask &= (uint8_t) ~trMask;
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if ((trMask & (1u << t)) == 0u) {
                continue;
            }
            seqExtra.tracks[t].phaseOriginTick = seqExtra.absTick;
            seqExtra.tracks[t].activeSub = 0xFFu;
            seqExtra.tracks[t].lastHorizonTick = 0xFFFFu;
            seqExtra.tracks[t].loopCount = 0u;
            purgeSeqPendingTrack(t, true);
            lastInstrument16bitTimer_[t] = 0;
            instrumentStepIndex_[t] = 255;
            instrumentStepLastUnique_[t] = 0;
            seqExtra.tracks[t].motionLastTimer = 0;
            seqExtra.tracks[t].motionCursorOutOfSync = 1;
            for (int p = 0; p < MOTION_MAX_PLAY_SLOTS; ++p) {
                if (seqExtra.playSlots[p].active && seqExtra.playSlots[p].instrument == t) {
                    seqExtra.playSlots[p].active = 0;
                }
            }
        }
    }

    current16bitTimer_ = counter;

    uint32_t prevAbsTick = seqExtra.absTick;
    if (likely(previousCurrent16bitTimer_ == current16bitTimer_)) {
        return;
    } else {
        uint16_t deltaTicks = 0;
        if (previousCurrent16bitTimer_ <= MAX_TIME) {
            deltaTicks = (uint16_t) ((current16bitTimer_ - previousCurrent16bitTimer_) & 0x0FFFu);
            if (deltaTicks > 512u) {
                deltaTicks = 0;
            }
        }
        previousCurrent16bitTimer_ = current16bitTimer_;
        advancePolymetricTick(deltaTicks);
    }

    // Scene quantized sync follows the speed-divided musical clock (absTick: 256=beat, 1024=bar)
    const bool barWrapped = ((seqExtra.absTick >> 10) != (prevAbsTick >> 10));
    if (unlikely(seqExtra.pendingScene < SEQ_SCENE_COUNT)) {
        if ((seqExtra.sceneSyncMode == 1u && (seqExtra.absTick >> 8) != (prevAbsTick >> 8))
                || (seqExtra.sceneSyncMode == 2u && barWrapped)) {
            applySceneNow(seqExtra.pendingScene);
        }
    }
    if (unlikely(barWrapped)) {
        if (seqExtra.fillActive != 0u) {
            seqExtra.fillActive = 0u;
        }
        if (seqExtra.mutePendingMask != 0u) {
            applyPendingMutesNow();
        }
    }

    if ((current16bitTimer_ & 0x300) != lastBeat_) {
        lastBeat_ = current16bitTimer_ & 0x300;
        if (unlikely(seqExtra.resyncPending == 2u && lastBeat_ == 0u)) {
            seqExtra.resyncPending = 0u;
            rewind();
            previousCurrent16bitTimer_ = 1;
            lastBeat_ = 1;
            songPosition_ = 0;
            midiTickCounter_ = 0.0f;
            current16bitTimer_ = 0;
        }
        displaySequencer_->displayBeat();
        HAL_GPIO_WritePin(LED_CONTROL_GPIO_Port, LED_CONTROL_Pin, GPIO_PIN_SET);
        ledTimer_ = HAL_GetTick();
    } else if (unlikely(HAL_GetTick() - ledTimer_ > 100)) {
        HAL_GPIO_WritePin(LED_CONTROL_GPIO_Port, LED_CONTROL_Pin, GPIO_PIN_RESET);
        ledTimer_ = 0xFFFFFFFFu;
    }

    uint16_t deltaAbsTicks = (uint16_t) (seqExtra.absTick - prevAbsTick);
    if (deltaAbsTicks > 0u) {
        tickSeqPending(deltaAbsTicks);
    }

    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        bool liveRecTrack = (seqExtra.liveStepRec != 0 && i == (int) seqExtra.liveStepTrack);
        if (!seqActivated_[i] && !stepActivated_[instrumentStepSeq_[i]] && !liveRecTrack) {
            continue;
        }

        if (stepActivated_[instrumentStepSeq_[i]] || liveRecTrack) {
            uint16_t instrument16bitTimer = getNoteTimerNow((uint8_t) i);
            // Skip step dispatch when a divided clock (NDiv > 1) hasn't advanced this tick
            if (instrument16bitTimer != lastInstrument16bitTimer_[i] || seqExtra.tracks[i].lastHorizonTick == 0xFFFFu) {
                processStepTrack(i, instrument16bitTimer);
                lastInstrument16bitTimer_[i] = instrument16bitTimer;
            }
        }

        // Process active Hyperstep (Sub 1..6) on its own independent clock divider
        if (seqExtra.tracks[i].activeSub < SEQ_SUB_COUNT) {
            processSubTrack(i);
        }

        if (seqActivated_[i]) {
            processMotionTrack((uint8_t) i);
        }
    }

    flushMotionRecorders(false);
    tickMotionPlayback();
}

void Sequencer::setNewSeqValueFromMidi(uint8_t timbre, uint8_t seqValue, uint8_t newValue) {
    switch (seqValue) {
    case SEQ_VALUE_PLAY_ALL:
        if (newValue > 0) start();
        else stop();
        break;
    case SEQ_VALUE_PLAY_INST:
        setMuted(timbre, newValue == 0);
        break;
    case SEQ_VALUE_RECORD_INST:
        setRecording(timbre, newValue > 0);
        break;
    case SEQ_VALUE_SEQUENCE_NUMBER:
        setInstrumentStepSeq(timbre, newValue % SEQ_TRACK_SEQ_COUNT);
        break;
    case SEQ_VALUE_TRANSPOSE:
        setTranspose(timbre, newValue - 64);
        break;
    case SEQ_VALUE_SCENE: {
        uint8_t idx = (newValue < SEQ_SCENE_COUNT) ? newValue : (uint8_t) ((newValue * SEQ_SCENE_COUNT) / 128u);
        if (idx >= SEQ_SCENE_COUNT) idx = (uint8_t) (SEQ_SCENE_COUNT - 1u);
        recallScene(idx, true);
        break;
    }
    }
    displaySequencer_->sequencerWasUpdated(timbre, seqValue, newValue);
}
