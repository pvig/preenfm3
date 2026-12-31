/*
 * SequencerStep.cpp — Step Sequencer, Hypersteps (Sub 1..6), & Scale Quantizer
 */

#include "SequencerInternal.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"

// 12-bit pitch-class masks relative to scaleRoot (bit 0 = root, bit 1 = m2, ..., bit 11 = M7)
const uint16_t seqScaleMasks[SEQ_SCALE_COUNT] = {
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

static inline const SeqHarmonicSlot* getActiveLiveHarmonicSlot() {
    if (seqExtra.liveChordActive != 0u && seqExtra.liveChordSlot.noteCount > 0u) {
        return &seqExtra.liveChordSlot;
    }
    if (seqExtra.harmGrid.valid == 0u) {
        return 0;
    }
    uint16_t slotSteps = (seqExtra.harmGrid.slotRealSteps >= 4u) ? seqExtra.harmGrid.slotRealSteps : 16u;
    uint32_t realStep = seqExtra.absTick >> 6; // 64 absTicks = 1 sixteenth-note step
    uint8_t slotIdx = (uint8_t) ((realStep / (uint32_t) slotSteps) & 3u);
    return &seqExtra.harmGrid.slots[slotIdx];
}

static inline uint8_t quantizeNoteToScale(uint8_t instrument, int16_t pitch) {
    if (pitch < 1) pitch = 1;
    if (pitch > 126) pitch = 126;
    if (instrument >= NUMBER_OF_TIMBRES || seqExtra.tracks[instrument].harmFollow == SEQ_HARM_OFF) {
        return (uint8_t) pitch;
    }
    uint8_t hMode = seqExtra.tracks[instrument].harmFollow;
    uint8_t overrideRoot = 0xFFu;
    uint16_t overrideMask = 0u;

    if (seqExtra.liveChordActive != 0u && seqExtra.liveChordMask != 0u) {
        uint8_t rootPc = (uint8_t) (seqExtra.liveChordSlot.rootMidi % 12u);
        uint16_t absMask = seqExtra.liveChordMask & 0x0FFFu;
        uint16_t relChord = (uint16_t) (((absMask >> rootPc) | (absMask << (12u - rootPc))) & 0x0FFFu);

        if (hMode == SEQ_HARM_CHORD && seqExtra.liveChordSlot.noteCount >= 2u) {
            // Harm=Chd: lock strictly to exact played chord pitch classes
            int pPc = (int) pitch % 12;
            if (absMask & (1u << pPc)) {
                return (uint8_t) pitch;
            }
            for (int d = 1; d <= 6; ++d) {
                int downPc = (pPc - d + 12) % 12;
                if ((absMask & (1u << downPc)) && (pitch - d >= 1)) {
                    return (uint8_t) (pitch - d);
                }
                int upPc = (pPc + d) % 12;
                if ((absMask & (1u << upPc)) && (pitch + d <= 126)) {
                    return (uint8_t) (pitch + d);
                }
            }
            return (uint8_t) pitch;
        }

        // Harm=Scl (or single-note conductor): follow root + adapt scale to chord quality + preserve passing tones
        overrideRoot = rootPc;
        uint8_t st = seqExtra.globalScale & 0x0Fu;
        uint16_t baseScale = (st > 0u && st < SEQ_SCALE_COUNT) ? seqScaleMasks[st] : seqScaleMasks[1];
        if (seqExtra.liveChordSlot.noteCount >= 2u) {
            bool hasm3 = (relChord & (1u << 3)) != 0u;
            bool hasM3 = (relChord & (1u << 4)) != 0u;
            if (hasm3 && !hasM3 && (baseScale & (1u << 4))) {
                baseScale = seqScaleMasks[2]; // Adapt to Natural Minor for minor chords
            } else if (hasM3 && !hasm3 && (baseScale & (1u << 3))) {
                baseScale = seqScaleMasks[1]; // Adapt to Major for major chords
            }
            overrideMask = (uint16_t) ((baseScale | relChord) & 0x0FFFu);
        } else {
            overrideMask = baseScale;
        }
    } else if (hMode == SEQ_HARM_CHORD) {
        // Auto HarmonicGrid: preserve exact chord tones (including chromatic Tonnetz mediants)
        const SeqHarmonicSlot *sl = getActiveLiveHarmonicSlot();
        if (sl != 0 && sl->noteCount > 0u) {
            int pPc = (int) pitch % 12;
            for (uint8_t i = 0u; i < sl->noteCount; ++i) {
                if (((int) sl->notes[i] % 12) == pPc) {
                    return (uint8_t) pitch;
                }
            }
        }
    }

    uint16_t mask = overrideMask;
    uint8_t root = overrideRoot;
    if (mask == 0u) {
        uint8_t packed = seqExtra.globalScale;
        uint8_t st = packed & 0x0Fu;
        if (st == 0 || st >= SEQ_SCALE_COUNT) {
            return (uint8_t) pitch;
        }
        mask = seqScaleMasks[st];
        root = (uint8_t) (((packed >> 4) & 0x0Fu) % 12u);
    }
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
    uint8_t hMode = (instrument < NUMBER_OF_TIMBRES) ? seqExtra.tracks[instrument].harmFollow : (uint8_t) SEQ_HARM_OFF;
    int16_t sceneTrp = (hMode != SEQ_HARM_OFF) ? (int16_t) seqExtra.globalTranspose : 0;
    int16_t chordTrp = 0;
    bool followLive = (seqExtra.liveChordActive != 0u && seqExtra.liveChordMask != 0u && hMode != SEQ_HARM_OFF);
    if (hMode == SEQ_HARM_CHORD || followLive) {
        const SeqHarmonicSlot *sl = getActiveLiveHarmonicSlot();
        if (sl != 0) {
            int16_t refRoot = (seqExtra.harmGrid.valid != 0u && hMode == SEQ_HARM_CHORD)
                ? (int16_t) seqExtra.harmGrid.slots[0].rootMidi
                : (int16_t) (60u + (((seqExtra.globalScale >> 4) & 0x0Fu) % 12u));
            chordTrp = (int16_t) sl->rootMidi - refRoot;
            // Shortest voice-leading interval (-6..+6 semitones) for smooth melodic/bass motion
            while (chordTrp > 6) chordTrp -= 12;
            while (chordTrp < -6) chordTrp += 12;
        }
    }
    int16_t pitch = (int16_t) rawNote + (int16_t) transpose_[instrument] + sceneTrp + chordTrp + (int16_t) extraTrp;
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

static inline void markTrackAnchorDirty(int instrument) {
    if (instrument >= 0 && instrument < NUMBER_OF_TIMBRES) {
        seqExtra.tracks[instrument].anchorDirty = 1u;
    }
}

void Sequencer::writeLiveStepCell(int instrument, uint8_t recIdx) {
    markTrackAnchorDirty(instrument);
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
    if (!stepActivated_[instrumentStepSeq_[instrument]]) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    uint16_t warpedTimer = applySwingToTimer(endTimer);
    uint8_t currentIndex = (uint8_t) (warpedTimer >> 4);
    if (muted_[instrument]) {
        // Keep step index locked to the transport clock while muted so unmuting
        // mid-step never fires an off-grid note immediately.
        instrumentStepIndex_[instrument] = currentIndex;
        return;
    }
    if (instrumentStepIndex_[instrument] == currentIndex) {
        return;
    }
    int seqNumber = instrumentStepSeq_[instrument];
    uint8_t prevIndex = instrumentStepIndex_[instrument];
    instrumentStepIndex_[instrument] = currentIndex;
    if (currentIndex == 0u && prevIndex > 0u && prevIndex < 255u) {
        notifyTrackLoopWrap((uint8_t) instrument);
    }
    const bool fillOn = (seqExtra.fillActive != 0u && isTrackSceneFollow((uint8_t) instrument));
    const uint16_t barPos = (uint16_t) (seqExtra.absTick & 1023u);
    const uint8_t sub = (uint8_t) (currentIndex & 3u);

    StepSeqValue effCell;
    uint16_t newUnique;
    if (tr.quantGrid != 0u && tr.quantStrength > 0u) {
        int maxSub = (int) getNoteSteps(instrument) * 4;
        if (maxSub < 1) maxSub = 1;
        if (maxSub > 256) maxSub = 256;
        int srcIdx = -1;
        // Resolve quantized event index in [-8..+8] window around currentIndex
        int bestAbs = 999;
        for (int delta = -8; delta <= 8; ++delta) {
            int cand = ((int) currentIndex + delta) % maxSub;
            if (cand < 0) cand += maxSub;
            const StepSeqValue &c = stepNotes[seqNumber][cand];
            if (c.values[2] == 0u && !(c.values[3] >= SEQ_STEP_SUB_BASE && c.values[3] < SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT)) {
                continue;
            }
            // Find run start (up to 16 substeps back) so note gate shifts with attack
            int runStart = cand;
            uint16_t u = c.unique;
            for (int b = 0; b < 16; ++b) {
                int prev = runStart - 1;
                if (prev < 0) break;
                if (stepNotes[seqNumber][prev].unique != u) break;
                runStart = prev;
            }
            // Compute target grid position for runStart
            int q = runStart;
            switch (tr.quantGrid) {
                case 1: q = ((runStart + 8) / 16) * 16; break;
                case 2: q = ((runStart + 4) / 8) * 8; break;
                case 3: q = ((runStart + 2) / 4) * 4; break;
                case 4: q = ((runStart + 1) / 2) * 2; break;
                case 5: { // 1/8T
                    static const uint8_t t8[4] = {0, 5, 11, 16};
                    int beat = runStart & ~15;
                    int inB = runStart & 15;
                    int bestD = 99, bestP = 0;
                    for (int k = 0; k < 4; ++k) {
                        int d = inB - (int) t8[k];
                        if (d < 0) d = -d;
                        if (d < bestD) { bestD = d; bestP = (int) t8[k]; }
                    }
                    q = beat + bestP;
                    break;
                }
                case 6: { // 1/16T
                    static const uint8_t t16[7] = {0, 3, 5, 8, 11, 13, 16};
                    int beat = runStart & ~15;
                    int inB = runStart & 15;
                    int bestD = 99, bestP = 0;
                    for (int k = 0; k < 7; ++k) {
                        int d = inB - (int) t16[k];
                        if (d < 0) d = -d;
                        if (d < bestD) { bestD = d; bestP = (int) t16[k]; }
                    }
                    q = beat + bestP;
                    break;
                }
                default: break;
            }
            if (q >= maxSub) q %= maxSub;
            int sd = q - runStart;
            if (sd > maxSub / 2) sd -= maxSub;
            else if (sd < -maxSub / 2) sd += maxSub;
            int shift = (sd * (int) tr.quantStrength + (sd >= 0 ? 50 : -50)) / 100;
            int eff = (cand + shift) % maxSub;
            if (eff < 0) eff += maxSub;
            if (eff == (int) currentIndex) {
                int ad = delta < 0 ? -delta : delta;
                if (ad < bestAbs) {
                    bestAbs = ad;
                    srcIdx = cand;
                }
            }
        }
        if (srcIdx >= 0) {
            effCell = stepNotes[seqNumber][srcIdx];
            newUnique = effCell.unique;
        } else {
            effCell.full = 0;
            newUnique = 0;
        }
    } else {
        effCell = stepNotes[seqNumber][currentIndex];
        newUnique = effCell.unique;
    }

    if (instrumentStepLastUnique_[instrument] == newUnique && currentIndex != 0) {
        if (unlikely(fillOn)) {
            const StepSeqValue &curCell = effCell;
            if (curCell.values[2] > 0u && curCell.values[3] < SEQ_STEP_SUB_BASE) {
                bool retrigger = false;
                int8_t fillTrp = 0;
                if (barPos >= 768u) {
                    // Beat 4: 4x stutter on last two 16ths, 2x on first two 16ths
                    retrigger = (barPos >= 896u) ? (sub >= 1u) : (sub == 2u);
                    if (barPos >= 960u && tr.profile.family != SEQ_TRK_FAM_PERC && curCell.values[3] >= 54u) {
                        fillTrp = 12;
                    }
                } else if (barPos >= 512u) {
                    // Beat 3: 32nd-note 2x ratchet
                    retrigger = (sub == 2u);
                }
                if (retrigger) {
                    StepSeqValue fillCell = curCell;
                    int boost = (barPos >= 896u) ? 115 : ((barPos >= 768u) ? 105 : 88);
                    int v = ((int) fillCell.values[2] * boost + 50) / 100;
                    if (v < 1) v = 1;
                    else if (v > 127) v = 127;
                    fillCell.values[2] = (uint8_t) v;
                    emitTrackNoteOff((uint8_t) instrument);
                    emitStepCellNotes(instrument, fillCell, fillTrp);
                }
            } else if (barPos >= 768u && tr.lastPlayedCell.values[2] > 0u) {
                // Empty step during Beat 4: crescendo ghost-roll pickup from last played note
                bool pickup = (barPos >= 896u) ? (sub == 0u || sub == 2u) : (sub == 0u);
                if (pickup) {
                    StepSeqValue ghost = tr.lastPlayedCell;
                    int pct = 55 + (((int) (barPos - 768u) * 40) >> 8);
                    int v = ((int) ghost.values[2] * pct + 50) / 100;
                    if (v < 1) v = 1;
                    else if (v > 127) v = 127;
                    ghost.values[2] = (uint8_t) v;
                    emitTrackNoteOff((uint8_t) instrument);
                    emitStepCellNotes(instrument, ghost, 0);
                }
            }
        }
        return;
    }
    instrumentStepLastUnique_[instrument] = newUnique;

    // Release exactly the notes previously emitted by this track
    emitTrackNoteOff((uint8_t) instrument);

    const StepSeqValue &cell = effCell;
    uint8_t v3 = cell.values[3];
    if (v3 >= SEQ_STEP_SUB_BASE && v3 < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT)) {
        // Hyperstep: trigger Sub 1..6 looping over this parent step's duration
        uint8_t subIdx = (uint8_t) (v3 - SEQ_STEP_SUB_BASE);
        int16_t trp = (int16_t) cell.values[2] - (int16_t) SEQ_SUB_TRANSP_ZERO;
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
    if (cell.values[2] > 0u) {
        tr.lastPlayedCell = cell;
        if (unlikely(fillOn && barPos >= 512u)) {
            StepSeqValue boosted = cell;
            int v = ((int) boosted.values[2] * 112 + 50) / 100;
            boosted.values[2] = (uint8_t) (v > 127 ? 127 : v);
            emitStepCellNotes(instrument, boosted, 0);
            return;
        }
    }
    emitStepCellNotes(instrument, cell, 0);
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

bool Sequencer::isLiveStepRecording() const {
    return seqExtra.liveStepRec != 0;
}

void Sequencer::setLiveStepRecording(uint8_t instrument, bool enable) {
    seqResetLiveStepRec();
    if (enable && instrument < NUMBER_OF_TIMBRES) {
        seqExtra.liveStepRec = 1u;
        seqExtra.liveStepTrack = instrument;
    }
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
    markTrackAnchorDirty(instrument);
    return recordNotesToSlot(instrumentStepSeq_[instrument], instrument, false, stepCursor, stepSize);
}

void Sequencer::stepClearPart(int instrument, int stepCursor, int stepSize) {
    markTrackAnchorDirty(instrument);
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
    markTrackAnchorDirty(instrument);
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
    if (instrument >= 0 && instrument < NUMBER_OF_TIMBRES) {
        SeqTrackProfile empty = { SEQ_TRK_FAM_UNKNOWN, 0u, 0u, 0u };
        setTrackProfile((uint8_t) instrument, empty);
        setTrackEvolveMode((uint8_t) instrument, SEQ_EVO_OFF);
    }
}

static void duplicateStepBuffer(StepSeqValue *buf, uint16_t &uidGen, uint16_t lenSub) {
    uint16_t prevSrcUid = 0u;
    uint16_t mappedUid = 0u;
    for (uint16_t i = 0u; i < lenSub && (uint16_t) (lenSub + i) < 256u; ++i) {
        StepSeqValue cell = buf[i];
        if (cell.unique != 0u) {
            if (cell.unique != prevSrcUid) {
                prevSrcUid = cell.unique;
                mappedUid = uidGen++;
                if (mappedUid == 0u) mappedUid = uidGen++;
            }
            cell.unique = mappedUid;
        } else {
            prevSrcUid = 0u;
            mappedUid = 0u;
        }
        buf[lenSub + i] = cell;
    }
}

bool Sequencer::stepDuplicate(int instrument) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) {
        return false;
    }
    uint8_t curSteps = getNoteSteps(instrument);
    if (curSteps < 1u || curSteps > 32u) {
        return false;
    }
    int seqNumber = instrumentStepSeq_[instrument];
    duplicateStepBuffer(stepNotes[seqNumber], stepUniqueValue_[instrument], (uint16_t) curSteps * 4u);
    setNoteSteps(instrument, (uint8_t) (curSteps * 2u));
    markTrackAnchorDirty(instrument);
    return true;
}

uint64_t Sequencer::getStepData(int instrument, int stepCursor) {
    return stepNotes[instrumentStepSeq_[instrument]][stepCursor].full;
}

void Sequencer::changeCurrentNote(int instrument, int stepCursor, int stepSize, int ticks) {
    markTrackAnchorDirty(instrument);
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
    markTrackAnchorDirty(instrument);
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

bool Sequencer::subDuplicate(int subIdx) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) {
        return false;
    }
    uint8_t curSteps = getSubSteps(subIdx);
    if (curSteps < 1u || curSteps > 32u) {
        return false;
    }
    duplicateStepBuffer(stepNotes[NUMBER_OF_TIMBRES + subIdx], stepUniqueValue_[subIdx], (uint16_t) curSteps * 4u);
    setSubSteps(subIdx, (uint8_t) (curSteps * 2u));
    return true;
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
    if (!isSub) {
        markTrackAnchorDirty(instrument);
    }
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
    if (!isSub) {
        markTrackAnchorDirty(instrument);
    }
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

// =============================================================================
// Non-destructive Grid Quantizer & Step Tools (0 bytes DTCMRAM)
// =============================================================================

static StepSeqValue seqToolsUndoBuf[256]    __attribute__((section(".ram_d1")));
static StepSeqValue seqToolsScratchBuf[256] __attribute__((section(".ram_d1")));
static uint8_t      seqToolsUndoSlot = 0xFFu;
static uint16_t     seqToolsUndoLen  = 0u;
static uint8_t      seqToolsUndoQuantGrid = 0u;
static uint8_t      seqToolsUndoQuantStr  = 100u;

static inline int getToolsSeqSlotAndLen(const Sequencer *seq, int instrument, int subIdx, int &outMaxSub) {
    if (subIdx >= 0 && subIdx < SEQ_SUB_COUNT) {
        outMaxSub = (int) seq->getSubSteps(subIdx) * 4;
        if (outMaxSub < 1) outMaxSub = 1;
        if (outMaxSub > 256) outMaxSub = 256;
        return NUMBER_OF_TIMBRES + subIdx;
    }
    outMaxSub = (int) seq->getNoteSteps(instrument) * 4;
    if (outMaxSub < 1) outMaxSub = 1;
    if (outMaxSub > 256) outMaxSub = 256;
    return -1; // caller uses instrumentStepSeq_[instrument]
}

static inline int quantTargetSubIndex(int rawIdx, uint8_t gridMode, int maxSub) {
    int q = rawIdx;
    switch (gridMode) {
        case 1: q = ((rawIdx + 8) / 16) * 16; break;
        case 2: q = ((rawIdx + 4) / 8) * 8; break;
        case 3: q = ((rawIdx + 2) / 4) * 4; break;
        case 4: q = ((rawIdx + 1) / 2) * 2; break;
        case 5: {
            static const uint8_t t8[4] = {0, 5, 11, 16};
            int beat = rawIdx & ~15;
            int inB = rawIdx & 15;
            int bestD = 99, bestP = 0;
            for (int k = 0; k < 4; ++k) {
                int d = inB - (int) t8[k];
                if (d < 0) d = -d;
                if (d < bestD) { bestD = d; bestP = (int) t8[k]; }
            }
            q = beat + bestP;
            break;
        }
        case 6: {
            static const uint8_t t16[7] = {0, 3, 5, 8, 11, 13, 16};
            int beat = rawIdx & ~15;
            int inB = rawIdx & 15;
            int bestD = 99, bestP = 0;
            for (int k = 0; k < 7; ++k) {
                int d = inB - (int) t16[k];
                if (d < 0) d = -d;
                if (d < bestD) { bestD = d; bestP = (int) t16[k]; }
            }
            q = beat + bestP;
            break;
        }
        default: break;
    }
    if (q >= maxSub) q %= maxSub;
    return q;
}

uint8_t Sequencer::getTrackQuantGrid(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return 0u;
    return seqExtra.tracks[instrument].quantGrid;
}

void Sequencer::setTrackQuantGrid(uint8_t instrument, uint8_t gridMode) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    if (gridMode > 6u) gridMode = 6u;
    seqExtra.tracks[instrument].quantGrid = gridMode;
}

uint8_t Sequencer::getTrackQuantStrength(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return 100u;
    return seqExtra.tracks[instrument].quantStrength;
}

void Sequencer::setTrackQuantStrength(uint8_t instrument, uint8_t strengthPct) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    if (strengthPct > 100u) strengthPct = 100u;
    seqExtra.tracks[instrument].quantStrength = strengthPct;
}

void Sequencer::captureStepToolsUndo(int instrument, int subIdx) {
    int maxSub = 0;
    int slot = getToolsSeqSlotAndLen(this, instrument, subIdx, maxSub);
    if (slot < 0) slot = instrumentStepSeq_[instrument];
    for (int i = 0; i < maxSub; ++i) {
        seqToolsUndoBuf[i] = stepNotes[slot][i];
    }
    seqToolsUndoSlot = (uint8_t) slot;
    seqToolsUndoLen  = (uint16_t) maxSub;
    if (instrument >= 0 && instrument < NUMBER_OF_TIMBRES) {
        seqToolsUndoQuantGrid = seqExtra.tracks[instrument].quantGrid;
        seqToolsUndoQuantStr  = seqExtra.tracks[instrument].quantStrength;
    }
}

bool Sequencer::hasStepToolsUndo(int instrument, int subIdx) const {
    int maxSub = 0;
    int slot = getToolsSeqSlotAndLen(this, instrument, subIdx, maxSub);
    if (slot < 0) slot = instrumentStepSeq_[instrument];
    return (seqToolsUndoSlot == (uint8_t) slot && seqToolsUndoLen == (uint16_t) maxSub);
}

bool Sequencer::restoreStepToolsUndo(int instrument, int subIdx) {
    if (!hasStepToolsUndo(instrument, subIdx)) {
        return false;
    }
    int slot = (int) seqToolsUndoSlot;
    for (int i = 0; i < (int) seqToolsUndoLen; ++i) {
        stepNotes[slot][i] = seqToolsUndoBuf[i];
    }
    if (instrument >= 0 && instrument < NUMBER_OF_TIMBRES) {
        seqExtra.tracks[instrument].quantGrid     = seqToolsUndoQuantGrid;
        seqExtra.tracks[instrument].quantStrength = seqToolsUndoQuantStr;
        markTrackAnchorDirty(instrument);
    }
    displaySequencer_->updateCurrentData();
    return true;
}

void Sequencer::commitGridQuantize(int instrument, int subIdx) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    uint8_t grid = seqExtra.tracks[instrument].quantGrid;
    uint8_t str  = seqExtra.tracks[instrument].quantStrength;
    if (grid == 0u || str == 0u) return;

    int maxSub = 0;
    int slot = getToolsSeqSlotAndLen(this, instrument, subIdx, maxSub);
    if (slot < 0) slot = instrumentStepSeq_[instrument];

    // Snapshot into shared scratch before committing
    for (int i = 0; i < maxSub; ++i) {
        seqToolsScratchBuf[i].full = 0;
    }

    int i = 0;
    while (i < maxSub) {
        const StepSeqValue &c = stepNotes[slot][i];
        bool isEvt = (c.values[2] > 0u) || (c.values[3] >= SEQ_STEP_SUB_BASE && c.values[3] < SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT);
        if (!isEvt) {
            i++;
            continue;
        }
        uint16_t u = c.unique;
        int runEnd = i + 1;
        while (runEnd < maxSub && stepNotes[slot][runEnd].unique == u) {
            runEnd++;
        }
        int runLen = runEnd - i;
        int q = quantTargetSubIndex(i, grid, maxSub);
        int sd = q - i;
        if (sd > maxSub / 2) sd -= maxSub;
        else if (sd < -maxSub / 2) sd += maxSub;
        int shift = (sd * (int) str + (sd >= 0 ? 50 : -50)) / 100;
        int uidIdx = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT) ? subIdx : instrument;
        uint16_t newU = stepUniqueValue_[uidIdx]++;
        if (newU == 0u) newU = stepUniqueValue_[uidIdx]++;
        for (int k = 0; k < runLen; ++k) {
            int dst = (i + shift + k) % maxSub;
            if (dst < 0) dst += maxSub;
            seqToolsScratchBuf[dst] = stepNotes[slot][i + k];
            seqToolsScratchBuf[dst].unique = newU;
        }
        i = runEnd;
    }
    for (int k = 0; k < maxSub; ++k) {
        stepNotes[slot][k] = seqToolsScratchBuf[k];
    }
    seqExtra.tracks[instrument].quantGrid = 0u;
    if (subIdx < 0) markTrackAnchorDirty(instrument);
    displaySequencer_->updateCurrentData();
}

void Sequencer::rotateStepSequence(int instrument, int subIdx, int deltaSubSteps) {
    if (deltaSubSteps == 0) return;
    int maxSub = 0;
    int slot = getToolsSeqSlotAndLen(this, instrument, subIdx, maxSub);
    if (slot < 0) slot = instrumentStepSeq_[instrument];

    for (int i = 0; i < maxSub; ++i) {
        int dst = (i + deltaSubSteps) % maxSub;
        if (dst < 0) dst += maxSub;
        seqToolsScratchBuf[dst] = stepNotes[slot][i];
    }
    for (int i = 0; i < maxSub; ++i) {
        stepNotes[slot][i] = seqToolsScratchBuf[i];
    }
    if (subIdx < 0) markTrackAnchorDirty(instrument);
    displaySequencer_->updateCurrentData();
}

void Sequencer::transposeStepSequence(int instrument, int subIdx, int deltaSemitones) {
    if (deltaSemitones == 0) return;
    int maxSub = 0;
    int slot = getToolsSeqSlotAndLen(this, instrument, subIdx, maxSub);
    if (slot < 0) slot = instrumentStepSeq_[instrument];

    for (int i = 0; i < maxSub; ++i) {
        StepSeqValue &c = stepNotes[slot][i];
        if (c.values[2] == 0u) continue;
        for (int n = 0; n < 5; ++n) {
            uint8_t p = c.values[3 + n];
            if (p > 0u && p < SEQ_STEP_SUB_BASE) {
                int np = (int) p + deltaSemitones;
                if (np < 1) np = 1;
                else if (np > 120) np = 120;
                c.values[3 + n] = (uint8_t) np;
            }
        }
    }
    if (subIdx < 0) markTrackAnchorDirty(instrument);
    displaySequencer_->updateCurrentData();
}

void Sequencer::scaleQuantizeStepSequence(int instrument, int subIdx) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    int maxSub = 0;
    int slot = getToolsSeqSlotAndLen(this, instrument, subIdx, maxSub);
    if (slot < 0) slot = instrumentStepSeq_[instrument];

    for (int i = 0; i < maxSub; ++i) {
        StepSeqValue &c = stepNotes[slot][i];
        if (c.values[2] == 0u) continue;
        for (int n = 0; n < 5; ++n) {
            uint8_t p = c.values[3 + n];
            if (p > 0u && p < SEQ_STEP_SUB_BASE) {
                c.values[3 + n] = quantizeNoteToScale((uint8_t) instrument, (int16_t) p);
            }
        }
    }
    if (subIdx < 0) markTrackAnchorDirty(instrument);
    displaySequencer_->updateCurrentData();
}

void Sequencer::humanizeStepSequenceVelocity(int instrument, int subIdx) {
    int maxSub = 0;
    int slot = getToolsSeqSlotAndLen(this, instrument, subIdx, maxSub);
    if (slot < 0) slot = instrumentStepSeq_[instrument];

    static uint32_t humRng = 0x9E3779B9u;
    int i = 0;
    while (i < maxSub) {
        StepSeqValue &c = stepNotes[slot][i];
        bool hasNote = (c.values[2] > 0u) && (c.values[3] > 0u && c.values[3] < SEQ_STEP_SUB_BASE);
        uint16_t u = c.unique;
        int runEnd = i + 1;
        while (runEnd < maxSub && stepNotes[slot][runEnd].unique == u) {
            runEnd++;
        }
        if (hasNote) {
            humRng = 1664525u * humRng + 1013904223u;
            int delta = (int) ((humRng >> 24) % 21u) - 10; // -10 .. +10
            int nv = (int) c.values[2] + delta;
            if (nv < 12) nv = 12;
            else if (nv > 127) nv = 127;
            for (int k = i; k < runEnd; ++k) {
                stepNotes[slot][k].values[2] = (uint8_t) nv;
            }
        }
        i = runEnd;
    }
    if (subIdx < 0) markTrackAnchorDirty(instrument);
    displaySequencer_->updateCurrentData();
}
