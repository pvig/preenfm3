/*
 * Copyright 2013 Xavier Hosxe
 *
 * Author: Xavier Hosxe (xavier <.> hosxe < a t > gmail.com)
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
 */

#include <math.h>
#include "Timbre.h"
#include "Voice.h"

extern float noise[32];

struct CounterpointTimbreState {
    float    ticksEveryNCalls;
    float    arpegiatorStep;
    uint16_t chanPitchClassMask;
    uint16_t idleBlocks;
    uint16_t blocksSinceLastNoteOn;
    uint16_t chanNoteCount;
    uint8_t  chanIsMonoStream;
    uint8_t  chanRawNotes[12];
    uint8_t  chanRawHead;
    uint8_t  chanRawCount;
    uint8_t  chanLastNote;
    uint8_t  chanPrevNote;
    uint8_t  activeNote;
    uint8_t  prevNote;
    uint8_t  clockMode;
    uint8_t  running;
    uint8_t  tickedThisBlock;
    uint8_t  stepTriggeredThisTick;
    uint8_t  curPatternStep;
    uint8_t  reconcileDebounceBlocks;
    uint8_t  reconcileIsAttack;
    uint8_t  aboveAnchorTop;
    uint8_t  histNotes[8];
    uint8_t  histVels[8];
    uint8_t  histHead;
    uint8_t  histCount;
    uint8_t  lastInputNote;
    uint8_t  prevInputNote;
    uint8_t  lastOutputNote;
    uint8_t  mirrorAxis;
    uint8_t  retroIndex;
};

static CounterpointTimbreState cptTimbreBus[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d1")));

// 12 major/natural-minor diatonic key masks (pitch classes 0..11, bit p = 1 if in key)
static const uint16_t kDiatonicKeyMasks[12] = {
    0x0AB5, // C  / Am (0 sharps/flats)
    0x056B, // Db / Bbm
    0x0AD6, // D  / Bm
    0x05AD, // Eb / Cm
    0x0B5A, // E  / C#m
    0x06B5, // F  / Dm
    0x0D6A, // F# / D#m
    0x0AD5, // G  / Em
    0x05AB, // Ab / Fm
    0x0B56, // A  / F#m
    0x06AD, // Bb / Gm
    0x0D5A  // B  / G#m
};

static inline int popcount16(uint16_t x) {
    int c = 0;
    while (x) {
        x &= (uint16_t) (x - 1u);
        c++;
    }
    return c;
}

static void pushChannelRawNote(CounterpointTimbreState &masterCpt, uint8_t note) {
    // Notes arriving within ~16 ms (24 blocks at 1500 Hz) belong to the same chord attack;
    // spaced notes (including legato mono arpeggios) advance the rhythmic event counter once.
    bool isSameChord = (masterCpt.blocksSinceLastNoteOn <= 24u);
    masterCpt.blocksSinceLastNoteOn = 0;
    if (!isSameChord) {
        masterCpt.chanIsMonoStream = 1;
        if (masterCpt.chanLastNote > 0) {
            masterCpt.chanPrevNote = masterCpt.chanLastNote;
        }
        masterCpt.chanNoteCount++;
    } else {
        masterCpt.chanIsMonoStream = 0;
    }
    masterCpt.chanLastNote = note;
    masterCpt.chanRawNotes[masterCpt.chanRawHead] = note;
    masterCpt.chanRawHead = (uint8_t) ((masterCpt.chanRawHead + 1u) % 12u);
    if (masterCpt.chanRawCount < 12) {
        masterCpt.chanRawCount++;
    }
    uint16_t mask = 0;
    for (uint8_t k = 0; k < masterCpt.chanRawCount; ++k) {
        uint8_t idx = (uint8_t) ((masterCpt.chanRawHead + 12u - 1u - k) % 12u);
        mask |= (uint16_t) (1u << (masterCpt.chanRawNotes[idx] % 12u));
    }
    masterCpt.chanPitchClassMask = mask;
}

static uint16_t buildStackPitchClassMask(const NoteStack &stack) {
    uint16_t mask = 0;
    uint8_t n = stack.size();
    for (uint8_t i = 0; i < n; ++i) {
        mask |= (uint16_t) (1u << (stack.sorted_note(i).note % 12u));
    }
    return mask;
}

static uint8_t computeDiatonicMirrorNote(
        CounterpointTimbreState &cpt,
        const CounterpointTimbreState &masterCpt,
        uint16_t heldMask,
        int rawN) {
    int bestKey = 0;
    uint16_t playedMask = (uint16_t) (masterCpt.chanPitchClassMask | heldMask);
    if (playedMask != 0) {
        int bestScore = -1;
        int lastPc = (int) ((masterCpt.chanLastNote > 0 ? masterCpt.chanLastNote : (uint8_t) rawN) % 12u);
        for (int k = 0; k < 12; ++k) {
            uint16_t km = kDiatonicKeyMasks[k];
            // Channel-wide raw note history + extra weight for currently held chord notes (fast modulation response)
            int score = popcount16(playedMask & km) * 4 + popcount16(heldMask & km) * 4;
            // Tie-breaker: favor the key whose major tonic (k) or relative minor tonic ((k + 9) % 12) matches last raw note
            if (k == lastPc || ((k + 9) % 12) == lastPc) {
                score += 1;
            }
            if (score > bestScore) {
                bestScore = score;
                bestKey = k;
            }
        }
    }

    // Every diatonic scale is 100% palindromic around its 2nd degree (Dorian axis: (bestKey + 2) % 12):
    // Tonic I <-> Major 3rd III, II <-> II, IV <-> VII, V <-> VI (bijective, zero collisions, consonant I<->III).
    int axisPc = (bestKey + 2) % 12;
    if (cpt.mirrorAxis == 0 || ((int) cpt.mirrorAxis % 12) != axisPc
            || rawN > (int) cpt.mirrorAxis + 11 || rawN < (int) cpt.mirrorAxis - 11) {
        int baseAxis = (rawN / 12) * 12 + axisPc;
        if (baseAxis - rawN > 6) baseAxis -= 12;
        else if (rawN - baseAxis > 6) baseAxis += 12;
        if (baseAxis < 14) baseAxis += 12;
        if (baseAxis > 113) baseAxis -= 12;
        cpt.mirrorAxis = (uint8_t) baseAxis;
    }

    int inv = 2 * (int) cpt.mirrorAxis - rawN;
    while (inv < 12) inv += 12;
    while (inv > 115) inv -= 12;

    if (playedMask != 0) {
        uint16_t keyMask = kDiatonicKeyMasks[bestKey];
        int pc = inv % 12;
        if ((keyMask & (1u << pc)) == 0) {
            // Fallback snap for chromatic passing notes played outside bestKey
            int dir = (inv >= rawN) ? -1 : 1;
            int cand1 = inv + dir;
            int cand2 = inv - dir;
            if (cand1 >= 12 && cand1 <= 115 && (keyMask & (1u << (cand1 % 12))) != 0) {
                inv = cand1;
            } else if (cand2 >= 12 && cand2 <= 115 && (keyMask & (1u << (cand2 % 12))) != 0) {
                inv = cand2;
            }
        }
    }
    return (uint8_t) inv;
}

static bool isFirstChannelTimbreForRawNote(const MixerState *mixerState, int myTimbre, uint8_t shiftedNote, uint8_t *outRawKey) {
    if (unlikely(mixerState == 0)) {
        *outRawKey = shiftedNote;
        return true;
    }
    const MixerInstrumentState &me = mixerState->instrumentState_[myTimbre];
    int rawNote = (int) shiftedNote - (int) me.shiftNote;
    if (rawNote < 0) rawNote = 0;
    else if (rawNote > 127) rawNote = 127;
    *outRawKey = (uint8_t) rawNote;
    uint8_t myChan = me.midiChannel;
    for (int t = 0; t < myTimbre; ++t) {
        const MixerInstrumentState &other = mixerState->instrumentState_[t];
        if (other.numberOfVoices == 0) {
            continue;
        }
        uint8_t tChan = other.midiChannel;
        if (tChan == myChan || tChan == 0 || myChan == 0) {
            if (rawNote >= (int) other.firstNote && rawNote <= (int) other.lastNote) {
                return false;
            }
        }
    }
    return true;
}

static bool isNoteCoveredByOtherTimbre(const MixerState *mixerState, int myTimbre, uint8_t shiftedNote) {
    if (unlikely(mixerState == 0)) {
        return false;
    }
    const MixerInstrumentState &me = mixerState->instrumentState_[myTimbre];
    int rawNote = (int) shiftedNote - (int) me.shiftNote;
    if (rawNote < 0) rawNote = 0;
    else if (rawNote > 127) rawNote = 127;
    uint8_t myChan = me.midiChannel;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (t == myTimbre) {
            continue;
        }
        const MixerInstrumentState &other = mixerState->instrumentState_[t];
        if (other.numberOfVoices == 0 || other.volume <= 0.001f) {
            continue;
        }
        uint8_t tChan = other.midiChannel;
        if (tChan == myChan || tChan == 0 || myChan == 0) {
            if (rawNote >= (int) other.firstNote && rawNote <= (int) other.lastNote) {
                return true;
            }
        }
    }
    return false;
}

static bool hasPartnerCptPartOnChannel(const MixerState *mixerState, int myTimbre, uint8_t partnerPart) {
    if (unlikely(mixerState == 0)) {
        return false;
    }
    uint8_t myChan = mixerState->instrumentState_[myTimbre].midiChannel;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (t == myTimbre) {
            continue;
        }
        const MixerInstrumentState &other = mixerState->instrumentState_[t];
        if (other.numberOfVoices == 0 || other.volume <= 0.001f) {
            continue;
        }
        uint8_t tChan = other.midiChannel;
        if ((tChan == myChan || tChan == 0 || myChan == 0) && other.cptPart == partnerPart) {
            return true;
        }
    }
    return false;
}

static void getNoteHocketInfo(
        const MixerState *mixerState,
        int myTimbre,
        uint8_t shiftedNote,
        int *outRank,
        int *outTotal) {
    *outRank = 0;
    *outTotal = 1;
    if (unlikely(mixerState == 0)) {
        return;
    }
    const MixerInstrumentState &me = mixerState->instrumentState_[myTimbre];
    int rawNote = (int) shiftedNote - (int) me.shiftNote;
    if (rawNote < 0) rawNote = 0;
    else if (rawNote > 127) rawNote = 127;
    uint8_t myChan = me.midiChannel;

    int rank = 0;
    int total = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        const MixerInstrumentState &other = mixerState->instrumentState_[t];
        if (other.numberOfVoices == 0 || (t != myTimbre && other.volume <= 0.001f)) {
            continue;
        }
        uint8_t tChan = other.midiChannel;
        if (tChan == myChan || tChan == 0 || myChan == 0) {
            if (rawNote >= (int) other.firstNote && rawNote <= (int) other.lastNote) {
                if (t == myTimbre) {
                    rank = total;
                }
                total++;
            }
        }
    }
    *outRank = rank;
    *outTotal = (total > 0) ? total : 1;
}

static uint8_t findMostRecentValidIndex(const NoteStack &stack, const uint8_t *validIndices, int n) {
    int rawN = (int) stack.size();
    for (int r = 0; r < rawN; ++r) {
        uint8_t recentNote = stack.recent_note(r).note;
        for (int i = 0; i < n; ++i) {
            if (stack.sorted_note(validIndices[i]).note == recentNote) {
                return validIndices[i];
            }
        }
    }
    return validIndices[0];
}

void Timbre::initVoicingState() {
    CounterpointTimbreState &cpt = cptTimbreBus[timbreNumber_];
    cpt.ticksEveryNCalls = 31.25f;
    cpt.arpegiatorStep = 0.0f;
    cpt.chanPitchClassMask = 0;
    cpt.idleBlocks = 0;
    cpt.blocksSinceLastNoteOn = 60000;
    cpt.chanNoteCount = 0;
    cpt.chanIsMonoStream = 1;
    for (int k = 0; k < 12; k++) {
        cpt.chanRawNotes[k] = 0;
    }
    cpt.chanRawHead = 0;
    cpt.chanRawCount = 0;
    cpt.chanLastNote = 0;
    cpt.chanPrevNote = 0;
    cpt.activeNote = 0;
    cpt.prevNote = 0;
    cpt.clockMode = 0;
    cpt.running = 0;
    cpt.tickedThisBlock = 0;
    cpt.stepTriggeredThisTick = 0;
    cpt.curPatternStep = 0;
    cpt.reconcileDebounceBlocks = 0;
    cpt.reconcileIsAttack = 0;
    cpt.aboveAnchorTop = 0;
    for (int k = 0; k < 8; k++) {
        cpt.histNotes[k] = 0;
        cpt.histVels[k] = 0;
    }
    cpt.histHead = 0;
    cpt.histCount = 0;
    cpt.lastInputNote = 0;
    cpt.prevInputNote = 0;
    cpt.lastOutputNote = 0;
    cpt.mirrorAxis = 0;
    cpt.retroIndex = 0;
}

void Timbre::resetVoicingState() {
    CounterpointTimbreState &cpt = cptTimbreBus[timbreNumber_];
    cpt.reconcileDebounceBlocks = 0;
    cpt.reconcileIsAttack = 0;
    cpt.aboveAnchorTop = 0;
    cpt.histHead = 0;
    cpt.histCount = 0;
    cpt.lastInputNote = 0;
    cpt.prevInputNote = 0;
    cpt.lastOutputNote = 0;
    cpt.mirrorAxis = 0;
    cpt.retroIndex = 0;
    cpt.chanPitchClassMask = 0;
    cpt.chanRawHead = 0;
    cpt.chanRawCount = 0;
    cpt.chanLastNote = 0;
    cpt.chanPrevNote = 0;
    cpt.chanNoteCount = 0;
    cpt.chanIsMonoStream = 1;
    cpt.blocksSinceLastNoteOn = 60000;
    cpt.idleBlocks = 0;
}

void Timbre::resetArpVoicingState() {
    CounterpointTimbreState &cpt = cptTimbreBus[timbreNumber_];
    cpt.curPatternStep = 0;
    cpt.lastOutputNote = 0;
    cpt.mirrorAxis = 0;
    cpt.aboveAnchorTop = 0;
}

void Timbre::onVoicingRawNoteOn(uint8_t note, uint8_t velocity) {
    if (velocity > 0 && note < 128 && numberOfVoices_ > 0) {
        cptTimbreBus[timbreNumber_].idleBlocks = 0;
        int chanMaster = getChannelMasterTimbre();
        uint8_t rawKey = note;
        if (isFirstChannelTimbreForRawNote(mixerState_, timbreNumber_, note, &rawKey)) {
            cptTimbreBus[chanMaster].idleBlocks = 0;
            pushChannelRawNote(cptTimbreBus[chanMaster], rawKey);
        }
    }
}

bool Timbre::onVoicingDirectNoteOn(char note, char velocity) {
    uint8_t midiNote = (uint8_t) note;
    uint8_t effPart = getEffectiveCptPart();
    uint8_t cptRule = getCptRuleMode();
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    if (effPart != CPT_PART_ALL || cptRule != CPT_RULE_ALL) {
        uint8_t uVel = (uint8_t) velocity & 0x7f;
        if ((cptRule == CPT_RULE_SOFT && uVel >= 64)
                || (cptRule == CPT_RULE_ACCENT && uVel < 80)) {
            // Non-qualifying velocity for Soft / Acnt: do not disturb currently active voices
            return true;
        }
        myCpt.reconcileIsAttack = 1;
        if (effPart == CPT_PART_ABOVE) {
            uint8_t uMidi = midiNote & 0x7f;
            if (myCpt.aboveAnchorTop > 0 && uMidi > myCpt.aboveAnchorTop) {
                // Instant 0 ms solo response above the held chord anchor
                myCpt.reconcileDebounceBlocks = 0;
                reconcileCounterpointDirectNotes();
            } else {
                // ~8 ms (12 blocks at 1500 Hz) capture window for the left-hand chord anchor
                myCpt.reconcileDebounceBlocks = 12;
            }
        } else {
            int chanMaster = getChannelMasterTimbre();
            uint8_t rawPart = getCptPartMode();
            bool isTightMonoRole = (cptTimbreBus[chanMaster].chanIsMonoStream != 0)
                && (rawPart == CPT_PART_DIVISI || rawPart == CPT_PART_EVEN || rawPart == CPT_PART_ODD
                    || rawPart == CPT_PART_RISE || rawPart == CPT_PART_FALL);
            if (isTightMonoRole) {
                // Tight flat ~8 ms chord-detection window without per-rank delay or jitter for crisp mono arps
                myCpt.reconcileDebounceBlocks = 12;
            } else {
                // Ensemble micro-humanization: ~8 ms capture + subtle +2 ms (3 blocks) per channel rank
                int rank = 0, total = 1, master = timbreNumber_;
                getChannelStackInfo(&rank, &total, &master);
                int jitter = (total > 1) ? ((int) (fabsf(noise[0]) * 1.99f)) : 0;
                myCpt.reconcileDebounceBlocks = (uint8_t) (12 + rank * 3 + jitter);
            }
        }
        return true;
    }
    if (velocity > 0 && midiNote < 128) {
        pushCptRuleHistory(midiNote & 0x7f, (uint8_t) velocity);
        myCpt.lastOutputNote = midiNote & 0x7f;
    }
    return false;
}

bool Timbre::onVoicingDirectNoteOff(char note) {
    uint8_t effPart = getEffectiveCptPart();
    uint8_t cptRule = getCptRuleMode();
    if (effPart == CPT_PART_ALL && cptRule == CPT_RULE_ALL) {
        return false;
    }
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    bool ruleRemapsPitch = (cptRule >= CPT_RULE_CASCADE && cptRule <= CPT_RULE_SMOOTH);
    if (!ruleRemapsPitch || cptRule == CPT_RULE_SMOOTH) {
        // Immediately release the lifted key if currently sounding on this timbre
        // (for Smooth, match by pitch class since notes may be octave-folded)
        uint8_t midiNote = (uint8_t) note & 0x7f;
        uint8_t midiPc = (uint8_t) (midiNote % 12u);
        for (int k = 0; k < numberOfVoices_; k++) {
            int v = voiceNumber_[k];
            if (v >= 0 && voices_[v]->isPlaying() && !voices_[v]->isReleased() && !voices_[v]->isHoldedByPedal()) {
                uint8_t soundingNote = (uint8_t) voices_[v]->getNote() & 0x7f;
                if (soundingNote == midiNote || (cptRule == CPT_RULE_SMOOTH && (soundingNote % 12u) == midiPc)) {
                    preenNoteOff((char) soundingNote, false);
                }
            }
        }
    }
    if (held_note_stack_.size() == 0) {
        if (myCpt.reconcileIsAttack != 0 && myCpt.reconcileDebounceBlocks > 0) {
            // Short staccato tap (< 8 ms): fire the pending attack before releasing
            myCpt.reconcileDebounceBlocks = 0;
            reconcileCounterpointDirectNotes();
        }
        myCpt.reconcileDebounceBlocks = 0;
        myCpt.reconcileIsAttack = 0;
        myCpt.aboveAnchorTop = 0;
        reconcileCounterpointDirectNotes();
    } else if ((!ruleRemapsPitch || cptRule == CPT_RULE_SMOOTH || cptRule == CPT_RULE_MIRROR || effPart == CPT_PART_ABOVE)
            && myCpt.reconcileIsAttack == 0) {
        // ~16 ms (24 blocks at 1500 Hz) release window so lifting a full chord never snaps back to remaining notes
        myCpt.reconcileDebounceBlocks = 24;
    }
    return true;
}

void Timbre::onVoicingVoiceNoteOn(uint8_t note) {
    uint8_t uNote = note & 0x7f;
    uint8_t prev = cptTimbreBus[timbreNumber_].activeNote;
    if (prev > 0 && uNote != prev) {
        cptTimbreBus[timbreNumber_].prevNote = prev;
    }
    cptTimbreBus[timbreNumber_].activeNote = uNote;
}

void Timbre::onVoicingVoiceNoteOff(uint8_t note) {
    if (cptTimbreBus[timbreNumber_].activeNote == (uint8_t) (note & 0x7f)) {
        cptTimbreBus[timbreNumber_].prevNote = cptTimbreBus[timbreNumber_].activeNote;
        cptTimbreBus[timbreNumber_].activeNote = 0;
    }
}

uint8_t Timbre::getVoicingActiveNote() const {
    return cptTimbreBus[timbreNumber_].activeNote;
}

void Timbre::setVoicingLastOutputNote(uint8_t note) {
    cptTimbreBus[timbreNumber_].lastOutputNote = note;
}

bool Timbre::syncArpInternalClockFromMaster() {
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    myCpt.tickedThisBlock = 0;
    myCpt.stepTriggeredThisTick = 0;
    myCpt.clockMode = (uint8_t) params_.engineArp1.clock;
    myCpt.running = running_;

    if (params_.engineArp1.clock != CLOCK_INTERNAL) {
        return false;
    }
    bool syncToChannelMaster = (getCptPartMode() != CPT_PART_ALL || getCptRuleMode() != CPT_RULE_ALL);
    if (!syncToChannelMaster) {
        return false;
    }
    int masterTimbre = getChannelMasterTimbre();
    if (masterTimbre >= 0 && masterTimbre < timbreNumber_
            && cptTimbreBus[masterTimbre].clockMode == CLOCK_INTERNAL
            && cptTimbreBus[masterTimbre].running != 0) {
        ticksEveryNCalls_ = cptTimbreBus[masterTimbre].ticksEveryNCalls;
        arpegiatorStep_ = cptTimbreBus[masterTimbre].arpegiatorStep;
        if (unlikely(cptTimbreBus[masterTimbre].tickedThisBlock != 0)) {
            if (cptTimbreBus[masterTimbre].stepTriggeredThisTick != 0
                    && cptTimbreBus[masterTimbre].curPatternStep == 0) {
                int stepTicks = getArpStepTicks();
                if (stepTicks > 0) {
                    tick_ = (uint8_t) (stepTicks - 1);
                }
            }
            myCpt.tickedThisBlock = 1;
            Tick();
        }
        myCpt.ticksEveryNCalls = ticksEveryNCalls_;
        myCpt.arpegiatorStep = arpegiatorStep_;
        return true;
    }
    return false;
}

void Timbre::publishArpInternalClockState(bool ticked) {
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    if (ticked) {
        myCpt.tickedThisBlock = 1;
    }
    myCpt.ticksEveryNCalls = ticksEveryNCalls_;
    myCpt.arpegiatorStep = arpegiatorStep_;
}

void Timbre::onArpStepTriggered(uint8_t curPatternStep) {
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    myCpt.stepTriggeredThisTick = 1;
    myCpt.curPatternStep = curPatternStep;
}

void Timbre::updateArpAboveAnchor() {
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    if (getEffectiveCptPart() == CPT_PART_ABOVE && myCpt.aboveAnchorTop == 0 && note_stack_.size() > 0) {
        uint8_t highestCovered = 0;
        int ns = (int) note_stack_.size();
        for (int i = 0; i < ns; ++i) {
            uint8_t hn = note_stack_.sorted_note(i).note;
            if (isNoteCoveredByOtherTimbre(mixerState_, timbreNumber_, hn)) {
                highestCovered = hn;
            }
        }
        if (highestCovered > 0) {
            myCpt.aboveAnchorTop = highestCovered;
        } else if (ns >= 2) {
            // Solo Above: anchor on the second-highest note so the top note sounds from 2+ notes
            myCpt.aboveAnchorTop = note_stack_.sorted_note(ns - 2).note;
        }
    }
}

uint8_t Timbre::computeArpMirrorSingleNote(uint8_t rawNote) const {
    CounterpointTimbreState &mCpt = cptTimbreBus[timbreNumber_];
    int chanMaster = getChannelMasterTimbre();
    uint16_t heldMask = buildStackPitchClassMask(note_stack_);
    return computeDiatonicMirrorNote(mCpt, cptTimbreBus[chanMaster], heldMask, (int) rawNote);
}

void Timbre::tickVoicingBlock() {
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    if (myCpt.blocksSinceLastNoteOn < 60000u) {
        myCpt.blocksSinceLastNoteOn++;
    }
    if (unlikely(myCpt.reconcileDebounceBlocks > 0)) {
        myCpt.reconcileDebounceBlocks--;
        if (myCpt.reconcileDebounceBlocks == 0 && params_.engineArp1.clock == 0.0f) {
            reconcileCounterpointDirectNotes();
        }
    }
    if (held_note_stack_.size() == 0 && note_stack_.size() == 0 && !holdPedal_) {
        if (myCpt.idleBlocks < 9000) {
            myCpt.idleBlocks++;
            if (myCpt.idleBlocks == 4500) {
                // ~3 s of complete silence: clear phrase memory for a clean next phrase (preserves staccato play < 3 s)
                myCpt.histHead = 0;
                myCpt.histCount = 0;
                myCpt.retroIndex = 0;
                myCpt.mirrorAxis = 0;
                myCpt.lastOutputNote = 0;
                myCpt.chanPrevNote = 0;
                myCpt.chanNoteCount = 0;
                myCpt.chanIsMonoStream = 1;
            } else if (myCpt.idleBlocks == 9000) {
                // ~6 s of complete silence: clear channel key detector for a fresh tonality on next piece
                myCpt.chanPitchClassMask = 0;
                myCpt.chanRawHead = 0;
                myCpt.chanRawCount = 0;
                myCpt.chanLastNote = 0;
            }
        }
    } else {
        myCpt.idleBlocks = 0;
    }
}

int Timbre::getChannelMasterTimbre() const {
    if (unlikely(mixerState_ == 0)) {
        return timbreNumber_;
    }
    uint8_t myChan = mixerState_->instrumentState_[timbreNumber_].midiChannel;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        if (mixerState_->instrumentState_[t].numberOfVoices == 0) {
            continue;
        }
        uint8_t tChan = mixerState_->instrumentState_[t].midiChannel;
        if (tChan == myChan || tChan == 0 || myChan == 0) {
            return t;
        }
    }
    return timbreNumber_;
}

void Timbre::getChannelStackInfo(int *outRank, int *outTotal, int *outMasterTimbre) const {
    *outRank = 0;
    *outTotal = 1;
    *outMasterTimbre = timbreNumber_;
    if (unlikely(mixerState_ == 0)) {
        return;
    }
    uint8_t myChan = mixerState_->instrumentState_[timbreNumber_].midiChannel;
    uint8_t myFirst = mixerState_->instrumentState_[timbreNumber_].firstNote;
    uint8_t myLast = mixerState_->instrumentState_[timbreNumber_].lastNote;
    int rank = 0;
    int total = 0;
    int master = -1;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        if (mixerState_->instrumentState_[t].numberOfVoices == 0
                || (t != timbreNumber_ && mixerState_->instrumentState_[t].volume <= 0.001f)) {
            continue;
        }
        uint8_t tChan = mixerState_->instrumentState_[t].midiChannel;
        if (tChan == myChan || tChan == 0 || myChan == 0) {
            uint8_t tFirst = mixerState_->instrumentState_[t].firstNote;
            uint8_t tLast = mixerState_->instrumentState_[t].lastNote;
            if (tFirst <= myLast && myFirst <= tLast) {
                if (master < 0) {
                    master = t;
                }
                if (t == timbreNumber_) {
                    rank = total;
                }
                total++;
            }
        }
    }
    *outRank = rank;
    *outTotal = (total > 0) ? total : 1;
    *outMasterTimbre = (master >= 0) ? master : timbreNumber_;
}

uint8_t Timbre::getEffectiveCptPart() const {
    uint8_t part = getCptPartMode();
    if (part != CPT_PART_DIVISI) {
        return part;
    }
    int rank = 0, total = 1, master = timbreNumber_;
    getChannelStackInfo(&rank, &total, &master);
    if (total <= 1) {
        return CPT_PART_ALL;
    }
    if (total == 2) {
        return (rank == 0) ? CPT_PART_BASS : CPT_PART_INNER;
    }
    if (total == 3) {
        return (rank == 0) ? CPT_PART_BASS : ((rank == 1) ? CPT_PART_INNER : CPT_PART_SOPRANO);
    }
    if (rank == 0) {
        return CPT_PART_BASS;
    }
    if (rank == 1) {
        return CPT_PART_CANTUS;
    }
    if (rank == 2) {
        return CPT_PART_ALTO;
    }
    return CPT_PART_SOPRANO;
}

int Timbre::buildCounterpointPool(const NoteStack &stack, uint8_t *outIndices) const {
    int rawN = (int) stack.size();
    if (rawN <= 0) {
        return 0;
    }
    uint8_t rawPart = getCptPartMode();
    uint8_t cptRule = getCptRuleMode();
    bool arpOn = params_.engineArp1.clock > 0.0f;
    uint8_t validIndices[16];
    int n = 0;
    for (int i = 0; i < rawN && n < 16; ++i) {
        if (!arpOn) {
            uint8_t v = stack.sorted_note(i).velocity;
            if (cptRule == CPT_RULE_SOFT && v >= 64) {
                continue;
            }
            if (cptRule == CPT_RULE_ACCENT && v < 80) {
                continue;
            }
        }
        validIndices[n++] = (uint8_t) i;
    }
    if (n <= 0) {
        return 0;
    }
    int count = 0;

    int chanMaster = getChannelMasterTimbre();
    bool monoStream = (!arpOn && cptTimbreBus[chanMaster].chanIsMonoStream != 0);

    if (rawPart == CPT_PART_DIVISI) {
        int rank = 0, total = 1, master = timbreNumber_;
        getChannelStackInfo(&rank, &total, &master);
        if (total <= 1) {
            for (int i = 0; i < n && count < 16; ++i) {
                outIndices[count++] = validIndices[i];
            }
            return count;
        }
        // Hybrid mono Hocket: in a mono stream (even with legato overlap), distribute successive notes
        // round-robin ONLY across timbres covering this note's key range (no silent holes on splits).
        if (monoStream) {
            uint8_t latestIdx = findMostRecentValidIndex(stack, validIndices, n);
            uint8_t latestNote = stack.sorted_note(latestIdx).note;
            int hRank = 0, hTotal = 1;
            getNoteHocketInfo(mixerState_, timbreNumber_, latestNote, &hRank, &hTotal);
            uint16_t seqIdx = cptTimbreBus[chanMaster].chanNoteCount;
            int turn = (seqIdx > 0) ? (int) ((seqIdx - 1u) % (uint16_t) hTotal) : 0;
            if (turn == hRank) {
                outIndices[count++] = latestIdx;
            }
            return count;
        }
        // Polyphonic strict Divisi: timbre of rank r enters when at least (r + 1) notes are held.
        if (n <= rank) {
            return 0;
        }
        if (rank < total - 1) {
            outIndices[count++] = validIndices[rank];
        } else {
            for (int i = rank; i < n && count < 16; ++i) {
                outIndices[count++] = validIndices[i];
            }
        }
        return count;
    }

    switch (rawPart) {
    case CPT_PART_BASS:
        outIndices[count++] = validIndices[0];
        break;
    case CPT_PART_CANTUS:
        // Strict Divisi: Tenor enters from the 2nd held note.
        if (n < 2) {
            return 0;
        }
        if (n <= 3) {
            outIndices[count++] = validIndices[1];
        } else if (arpOn) {
            outIndices[count++] = validIndices[1];
            outIndices[count++] = validIndices[2];
        } else {
            uint8_t prev = cptTimbreBus[timbreNumber_].activeNote;
            if (prev == 0) {
                prev = cptTimbreBus[timbreNumber_].prevNote;
            }
            if (prev > 0) {
                int d1 = (int) stack.sorted_note(validIndices[1]).note - (int) prev;
                int d2 = (int) stack.sorted_note(validIndices[2]).note - (int) prev;
                if (d1 < 0) d1 = -d1;
                if (d2 < 0) d2 = -d2;
                outIndices[count++] = (d2 < d1) ? validIndices[2] : validIndices[1];
            } else {
                outIndices[count++] = validIndices[1];
            }
        }
        break;
    case CPT_PART_ALTO:
        // Strict Divisi: Alto enters from the 3rd held note.
        if (n < 3) {
            return 0;
        }
        if (n == 3 || !arpOn) {
            outIndices[count++] = validIndices[n - 2];
        } else {
            outIndices[count++] = validIndices[n - 3];
            outIndices[count++] = validIndices[n - 2];
        }
        break;
    case CPT_PART_SOPRANO: {
        // Strict Divisi: do not double a single note if another timbre on this channel covers its key range.
        if (n < 2 && isNoteCoveredByOtherTimbre(mixerState_, timbreNumber_, stack.sorted_note(validIndices[0]).note)) {
            return 0;
        }
        outIndices[count++] = validIndices[n - 1];
        break;
    }
    case CPT_PART_INNER: {
        // Strict Divisi: Inner voices only exist when at least 3 notes are held (between Bass and Soprano).
        if (n < 3) {
            return 0;
        }
        uint8_t anchor = cptTimbreBus[timbreNumber_].aboveAnchorTop;
        if (!arpOn && anchor > 0) {
            for (int i = 1; i < n && count < 16; ++i) {
                if (stack.sorted_note(validIndices[i]).note <= anchor) {
                    outIndices[count++] = validIndices[i];
                }
            }
            return count;
        }
        for (int i = 1; i <= n - 2 && count < 16; ++i) {
            outIndices[count++] = validIndices[i];
        }
        break;
    }
    case CPT_PART_OUTER:
        outIndices[count++] = validIndices[0];
        if (n >= 2) {
            outIndices[count++] = validIndices[n - 1];
        }
        break;
    case CPT_PART_UPPER:
        // Strict Divisi: everything except the lowest note (Bass).
        if (n < 2) {
            return 0;
        }
        for (int i = 1; i < n && count < 16; ++i) {
            outIndices[count++] = validIndices[i];
        }
        break;
    case CPT_PART_LOWER: {
        // Everything except the highest note (Soprano) when >= 2 notes are held.
        // In direct play, locks a ceiling anchor on the initial chord so right-hand notes
        // added above (even legato or right-hand chords) never bleed into Lower.
        uint8_t anchor = cptTimbreBus[timbreNumber_].aboveAnchorTop;
        if (!arpOn && anchor > 0) {
            for (int i = 0; i < n && count < 16; ++i) {
                if (stack.sorted_note(validIndices[i]).note <= anchor) {
                    outIndices[count++] = validIndices[i];
                }
            }
            return count;
        }
        if (n == 1) {
            outIndices[count++] = validIndices[0];
        } else {
            for (int i = 0; i <= n - 2 && count < 16; ++i) {
                outIndices[count++] = validIndices[i];
            }
        }
        break;
    }
    case CPT_PART_EVEN:
        if (monoStream && hasPartnerCptPartOnChannel(mixerState_, timbreNumber_, CPT_PART_ODD)) {
            uint16_t seqIdx = cptTimbreBus[chanMaster].chanNoteCount;
            if (seqIdx == 0 || ((seqIdx - 1u) & 1u) == 0u) {
                outIndices[count++] = findMostRecentValidIndex(stack, validIndices, n);
            }
            break;
        }
        for (int i = 0; i < n && count < 16; i += 2) {
            outIndices[count++] = validIndices[i];
        }
        break;
    case CPT_PART_ODD:
        if (monoStream && hasPartnerCptPartOnChannel(mixerState_, timbreNumber_, CPT_PART_EVEN)) {
            uint16_t seqIdx = cptTimbreBus[chanMaster].chanNoteCount;
            if (seqIdx > 0 && ((seqIdx - 1u) & 1u) == 1u) {
                outIndices[count++] = findMostRecentValidIndex(stack, validIndices, n);
            }
            break;
        }
        // Strict Divisi: interleaved odd indices enter from the 2nd held note.
        if (n < 2) {
            return 0;
        }
        for (int i = 1; i < n && count < 16; i += 2) {
            outIndices[count++] = validIndices[i];
        }
        break;
    case CPT_PART_RISE: {
        uint8_t prev = cptTimbreBus[chanMaster].chanPrevNote;
        if (monoStream) {
            uint8_t latestIdx = findMostRecentValidIndex(stack, validIndices, n);
            uint8_t cur = stack.sorted_note(latestIdx).note;
            // Convention >= so repeated notes are played cleanly by Rise rather than dropped
            if (prev == 0 || cur >= prev) {
                outIndices[count++] = latestIdx;
            }
            break;
        }
        for (int i = 0; i < n && count < 16; ++i) {
            uint8_t cur = stack.sorted_note(validIndices[i]).note;
            if (prev == 0 || cur >= prev) {
                outIndices[count++] = validIndices[i];
            }
        }
        break;
    }
    case CPT_PART_FALL: {
        uint8_t prev = cptTimbreBus[chanMaster].chanPrevNote;
        if (monoStream) {
            uint8_t latestIdx = findMostRecentValidIndex(stack, validIndices, n);
            uint8_t cur = stack.sorted_note(latestIdx).note;
            if (prev > 0 && cur < prev) {
                outIndices[count++] = latestIdx;
            }
            break;
        }
        for (int i = 0; i < n && count < 16; ++i) {
            uint8_t cur = stack.sorted_note(validIndices[i]).note;
            if (prev > 0 && cur < prev) {
                outIndices[count++] = validIndices[i];
            }
        }
        break;
    }
    case CPT_PART_ABOVE: {
        uint8_t anchor = cptTimbreBus[timbreNumber_].aboveAnchorTop;
        if (anchor == 0) {
            int rank = 0, total = 1, master = timbreNumber_;
            getChannelStackInfo(&rank, &total, &master);
            if (total == 1 && n == 1) {
                outIndices[count++] = validIndices[0];
                return count;
            }
            // If no other timbre on the channel covers this key range (e.g. above Timbre 1's Last Note),
            // play immediately from the 1st note instead of swallowing it as a silent anchor.
            for (int r = 0; r < rawN; ++r) {
                uint8_t candidate = stack.recent_note(r).note;
                if (!isNoteCoveredByOtherTimbre(mixerState_, timbreNumber_, candidate)) {
                    for (int i = 0; i < n; ++i) {
                        if (stack.sorted_note(validIndices[i]).note == candidate) {
                            outIndices[count++] = validIndices[i];
                            return count;
                        }
                    }
                }
            }
            return 0;
        }
        if (arpOn) {
            for (int i = 0; i < n && count < 16; ++i) {
                if (stack.sorted_note(validIndices[i]).note > anchor) {
                    outIndices[count++] = validIndices[i];
                }
            }
            return count;
        }
        // Direct play: pick most recently pressed note strictly above the held chord anchor
        for (int r = 0; r < rawN; ++r) {
            uint8_t candidate = stack.recent_note(r).note;
            if (candidate > anchor) {
                for (int i = 0; i < n; ++i) {
                    if (stack.sorted_note(validIndices[i]).note == candidate) {
                        outIndices[count++] = validIndices[i];
                        return count;
                    }
                }
            }
        }
        return 0;
    }
    default:
        for (int i = 0; i < n && count < 16; ++i) {
            outIndices[count++] = validIndices[i];
        }
        break;
    }
    return count;
}

void Timbre::pushCptRuleHistory(uint8_t note, uint8_t velocity) {
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    if (myCpt.lastInputNote > 0) {
        myCpt.prevInputNote = myCpt.lastInputNote;
    }
    myCpt.lastInputNote = note;

    myCpt.histNotes[myCpt.histHead] = note;
    myCpt.histVels[myCpt.histHead] = velocity;
    myCpt.histHead = (uint8_t) ((myCpt.histHead + 1u) & 7u);
    if (myCpt.histCount < 8) {
        myCpt.histCount++;
    }
}

bool Timbre::applyCptRuleDirect(uint8_t rule, uint8_t *inOutNote, uint8_t *inOutVel) {
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    int rank = 0, total = 1, master = timbreNumber_;
    getChannelStackInfo(&rank, &total, &master);

    switch (rule) {
    case CPT_RULE_CASCADE: {
        // CPT_RULE_CASCADE ("Cascd"): Harmonic Shift Register.
        // In a multi-timbre channel stack (total > 1), timbre of rank r plays the note from r attacks ago.
        // (Single-timbre polyphonic cascade is handled in reconcileCounterpointDirectNotes by layering the last N notes.)
        uint8_t lag = (total > 1) ? (uint8_t) (rank & 7) : 1u;
        if (myCpt.histCount <= lag) {
            return false;
        }
        uint8_t idx = (uint8_t) ((myCpt.histHead - 1u - lag) & 7u);
        *inOutNote = myCpt.histNotes[idx];
        if (myCpt.histVels[idx] > 0) {
            *inOutVel = myCpt.histVels[idx];
        }
        return (*inOutNote > 0);
    }
    case CPT_RULE_CANON1:
    case CPT_RULE_CANON2: {
        // CPT_RULE_CANON1 ("Canon1") / CPT_RULE_CANON2 ("Canon2"): Imitative Canon.
        // Replays the note recorded 1 or 2 attacks ago in histNotes[] (combine with Mixer Note Shift for fifth/octave fugue answers).
        uint8_t lag = (rule == CPT_RULE_CANON1) ? 1u : 2u;
        if (myCpt.histCount <= lag) {
            return false;
        }
        uint8_t idx = (uint8_t) ((myCpt.histHead - 1u - lag) & 7u);
        *inOutNote = myCpt.histNotes[idx];
        if (myCpt.histVels[idx] > 0) {
            *inOutVel = myCpt.histVels[idx];
        }
        return (*inOutNote > 0);
    }
    case CPT_RULE_MIRROR: {
        // CPT_RULE_MIRROR ("Mirror"): Diatonic Contrapuntal Contrary Motion.
        // Reflects pitch around the detected key's 2nd degree (Dorian axis) using the channel-wide key bus.
        int chanMaster = getChannelMasterTimbre();
        uint16_t heldMask = buildStackPitchClassMask(held_note_stack_);
        *inOutNote = computeDiatonicMirrorNote(myCpt, cptTimbreBus[chanMaster], heldMask, (int) *inOutNote);
        return true;
    }
    case CPT_RULE_RETRO: {
        // CPT_RULE_RETRO ("Retro"): Retrograde Memory Reader.
        // Walks backwards through the circular history buffer (histNotes[0..histCount-1]) on each new attack.
        if (myCpt.histCount == 0) {
            return false;
        }
        myCpt.retroIndex = (myCpt.retroIndex == 0 || myCpt.retroIndex >= myCpt.histCount)
            ? (uint8_t) (myCpt.histCount - 1u)
            : (uint8_t) (myCpt.retroIndex - 1u);
        uint8_t idx = myCpt.retroIndex & 7u;
        *inOutNote = myCpt.histNotes[idx];
        if (myCpt.histVels[idx] > 0) {
            *inOutVel = myCpt.histVels[idx];
        }
        return (*inOutNote > 0);
    }
    case CPT_RULE_SMOOTH: {
        // CPT_RULE_SMOOTH ("Smooth"): Minimal Voice-Leading.
        // Folds leaps within +-17 semitones into [lastOutputNote - 6 .. lastOutputNote + 6] (closest inversion),
        // while allowing deliberate register jumps (>= 18 semitones) so Smooth never traps you in the bass/treble.
        if (myCpt.lastOutputNote > 0) {
            int last = (int) myCpt.lastOutputNote;
            int cand = (int) *inOutNote;
            int dist = (cand > last) ? (cand - last) : (last - cand);
            if (dist < 18) {
                while (cand - last > 6 && cand >= 24) cand -= 12;
                while (last - cand > 6 && cand <= 103) cand += 12;
                *inOutNote = (uint8_t) cand;
            }
        }
        return true;
    }
    case CPT_RULE_SOFT:
        // CPT_RULE_SOFT ("Soft"): Piano Dynamic Layer (only triggers when velocity < 64).
        return (*inOutVel < 64);
    case CPT_RULE_ACCENT: {
        // CPT_RULE_ACCENT ("Acnt"): Forte / Accent Dynamic Layer.
        // Deterministic threshold: triggers when velocity >= 80 and boosts velocity by +24 (up to 127).
        if (*inOutVel < 80) {
            return false;
        }
        int boosted = (int) *inOutVel + 24;
        *inOutVel = (uint8_t) ((boosted > 127) ? 127 : boosted);
        return true;
    }
    default:
        // CPT_RULE_ALL ("All"): Standard pass-through.
        return true;
    }
}

bool Timbre::applyCptRuleArp(uint8_t rule, int poolStep, int poolSize, uint8_t *inOutNote, uint8_t *inOutVel) {
    (void) poolStep;
    (void) poolSize;
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    int rank = 0, total = 1, master = timbreNumber_;
    getChannelStackInfo(&rank, &total, &master);

    switch (rule) {
    case CPT_RULE_CASCADE: {
        // CPT_RULE_CASCADE ("Cascd"): Arpeggiator Shift Register (delays by channel rank r, or 1 step if solo).
        uint8_t lag = (total > 1) ? (uint8_t) (rank & 7) : 1u;
        if (myCpt.histCount <= lag) {
            return false;
        }
        uint8_t idx = (uint8_t) ((myCpt.histHead - 1u - lag) & 7u);
        *inOutNote = myCpt.histNotes[idx];
        if (myCpt.histVels[idx] > 0) {
            *inOutVel = myCpt.histVels[idx];
        }
        return (*inOutNote > 0);
    }
    case CPT_RULE_CANON1:
    case CPT_RULE_CANON2: {
        // CPT_RULE_CANON1 ("Canon1") / CPT_RULE_CANON2 ("Canon2"): Arpeggiator Canon (1 or 2 steps behind).
        uint8_t lag = (rule == CPT_RULE_CANON1) ? 1u : 2u;
        if (myCpt.histCount <= lag) {
            return false;
        }
        uint8_t idx = (uint8_t) ((myCpt.histHead - 1u - lag) & 7u);
        *inOutNote = myCpt.histNotes[idx];
        if (myCpt.histVels[idx] > 0) {
            *inOutVel = myCpt.histVels[idx];
        }
        return (*inOutNote > 0);
    }
    case CPT_RULE_MIRROR:
        // CPT_RULE_MIRROR ("Mirror"): Pool index & octave inversion already applied in Tick().
        return true;
    case CPT_RULE_RETRO: {
        // CPT_RULE_RETRO ("Retro"): Steps backwards through the last recorded arpeggiator notes.
        if (myCpt.histCount == 0) {
            return false;
        }
        myCpt.retroIndex = (myCpt.retroIndex == 0 || myCpt.retroIndex >= myCpt.histCount)
            ? (uint8_t) (myCpt.histCount - 1u)
            : (uint8_t) (myCpt.retroIndex - 1u);
        uint8_t idx = myCpt.retroIndex & 7u;
        *inOutNote = myCpt.histNotes[idx];
        if (myCpt.histVels[idx] > 0) {
            *inOutVel = myCpt.histVels[idx];
        }
        return (*inOutNote > 0);
    }
    case CPT_RULE_SOFT:
        // CPT_RULE_SOFT ("Soft"): Non-accented / soft step filter (also checked with has_accent in Tick()).
        return (*inOutVel < 64);
    case CPT_RULE_ACCENT: {
        // CPT_RULE_ACCENT ("Acnt"): Accented step filter & +24 velocity boost (also checked with has_accent in Tick()).
        if (*inOutVel < 80) {
            return false;
        }
        int boosted = (int) *inOutVel + 24;
        *inOutVel = (uint8_t) ((boosted > 127) ? 127 : boosted);
        return true;
    }
    case CPT_RULE_SMOOTH: {
        // CPT_RULE_SMOOTH ("Smooth"): Folds octave leaps so the arpeggiator step stays within +-6 semitones
        // of lastOutputNote, while allowing deliberate register jumps (>= 18 semitones).
        if (myCpt.lastOutputNote > 0) {
            int last = (int) myCpt.lastOutputNote;
            int cand = (int) *inOutNote;
            int dist = (cand > last) ? (cand - last) : (last - cand);
            if (dist < 18) {
                while (cand - last > 6 && cand >= 24) cand -= 12;
                while (last - cand > 6 && cand <= 103) cand += 12;
                *inOutNote = (uint8_t) cand;
            }
        }
        return true;
    }
    default:
        // CPT_RULE_ALL ("All"): Standard pass-through.
        return true;
    }
}

void Timbre::reconcileCounterpointDirectNotes() {
    if (unlikely(numberOfVoices_ == 0)) {
        return;
    }
    CounterpointTimbreState &myCpt = cptTimbreBus[timbreNumber_];
    bool isAttack = (myCpt.reconcileIsAttack != 0);
    myCpt.reconcileIsAttack = 0;

    int heldCount = (int) held_note_stack_.size();
    uint8_t cptRule = getCptRuleMode();
    if (heldCount == 0) {
        myCpt.aboveAnchorTop = 0;
        myCpt.mirrorAxis = 0;
    } else if (myCpt.aboveAnchorTop == 0) {
        uint8_t effPart = getEffectiveCptPart();
        if (effPart == CPT_PART_ABOVE) {
            int rank = 0, total = 1, master = timbreNumber_;
            getChannelStackInfo(&rank, &total, &master);
            // Only lock a silent chord anchor from notes that another timbre covers (or solo >= 2 notes),
            // so solo melodies played above another timbre's Last Note sound immediately on the 1st key.
            uint8_t highestCovered = 0;
            for (int i = 0; i < heldCount; ++i) {
                uint8_t hn = held_note_stack_.sorted_note(i).note;
                if (isNoteCoveredByOtherTimbre(mixerState_, timbreNumber_, hn)) {
                    highestCovered = hn;
                }
            }
            if (highestCovered > 0) {
                myCpt.aboveAnchorTop = highestCovered;
            } else if (total == 1 && heldCount >= 2) {
                // Solo Above: anchor on the second-highest note so the top note sounds from 2+ notes
                myCpt.aboveAnchorTop = held_note_stack_.sorted_note(heldCount - 2).note;
            }
        } else if (effPart == CPT_PART_LOWER) {
            myCpt.aboveAnchorTop = (heldCount >= 2)
                ? held_note_stack_.sorted_note(heldCount - 2).note
                : held_note_stack_.sorted_note(0).note;
        } else if (effPart == CPT_PART_INNER && heldCount >= 3) {
            myCpt.aboveAnchorTop = held_note_stack_.sorted_note(heldCount - 2).note;
        }
    }
    uint8_t poolIndices[16];
    int poolSize = (heldCount > 0) ? buildCounterpointPool(held_note_stack_, poolIndices) : 0;
    if (poolSize <= 0) {
        for (int k = 0; k < numberOfVoices_; k++) {
            int v = voiceNumber_[k];
            if (v >= 0 && voices_[v]->isPlaying() && !voices_[v]->isReleased() && !voices_[v]->isHoldedByPedal()) {
                preenNoteOff(voices_[v]->getNote(), false);
            }
        }
        return;
    }

    bool forceSingleLineRule = (cptRule == CPT_RULE_CASCADE || cptRule == CPT_RULE_CANON1
        || cptRule == CPT_RULE_CANON2 || cptRule == CPT_RULE_RETRO
        || (cptRule == CPT_RULE_SMOOTH && poolSize == 1)
        || (cptRule == CPT_RULE_MIRROR && poolSize == 1));
    if (!isAttack && forceSingleLineRule) {
        return;
    }

    int rank = 0, total = 1, master = timbreNumber_;
    getChannelStackInfo(&rank, &total, &master);
    auto humanizeVel = [&](uint8_t rawVel, int voiceSlot) -> uint8_t {
        if (total <= 1) {
            return rawVel;
        }
        int delta = (int) roundf(noise[(timbreNumber_ * 5 + voiceSlot) & 31] * 3.0f);
        int v = (int) rawVel + delta;
        if (v < 1) v = 1;
        else if (v > 127) v = 127;
        return (uint8_t) v;
    };

    if (params_.engine1.playMode != PLAY_MODE_POLY || numberOfVoices_ == 1 || forceSingleLineRule) {
        if (!isAttack && (cptRule == CPT_RULE_MIRROR || cptRule == CPT_RULE_SMOOTH)) {
            return;
        }
        int chosenPoolIdx = 0;
        if (cptRule == CPT_RULE_SMOOTH && poolSize >= 2 && myCpt.lastOutputNote > 0) {
            uint8_t last = myCpt.lastOutputNote;
            int bestDist = 999;
            for (int p = 0; p < poolSize; ++p) {
                uint8_t cand = held_note_stack_.sorted_note(poolIndices[p]).note;
                int d = (cand > last) ? (cand - last) : (last - cand);
                if (d < bestDist) {
                    bestDist = d;
                    chosenPoolIdx = p;
                }
            }
        } else if (poolSize >= 2) {
            // Pick the most recently struck note inside this timbre's active pool
            chosenPoolIdx = poolSize - 1;
            bool foundRecent = false;
            for (int r = 0; r < heldCount && !foundRecent; ++r) {
                uint8_t recNote = held_note_stack_.recent_note(r).note;
                for (int p = 0; p < poolSize; ++p) {
                    if (held_note_stack_.sorted_note(poolIndices[p]).note == recNote) {
                        chosenPoolIdx = p;
                        foundRecent = true;
                        break;
                    }
                }
            }
        }
        const NoteEntry &entry = held_note_stack_.sorted_note(poolIndices[chosenPoolIdx]);
        uint8_t rawNote = entry.note;
        uint8_t rawVel = entry.velocity;
        if (isAttack) {
            pushCptRuleHistory(rawNote, rawVel);
        }
        if (cptRule == CPT_RULE_MIRROR && poolSize >= 2) {
            // When >= 2 chord notes are held in Mono/Unison, pick the mirror degree inside the held chord pool
            const NoteEntry &mirEntry = held_note_stack_.sorted_note(poolIndices[poolSize - 1 - chosenPoolIdx]);
            uint8_t targetNote = mirEntry.note;
            uint8_t targetVel = mirEntry.velocity;
            myCpt.lastOutputNote = targetNote;
            int v0 = voiceNumber_[0];
            if (v0 >= 0 && voices_[v0]->isPlaying() && !voices_[v0]->isReleased()
                    && ((uint8_t) voices_[v0]->getNote() & 0x7f) == targetNote) {
                return;
            }
            preenNoteOn((char) targetNote, (char) humanizeVel(targetVel, 0), true);
            return;
        }

        // Single-timbre polyphonic Cascade (total == 1, Poly, >= 2 voices):
        // layers the last N played notes from histNotes[] as a shifting polyphonic chord.
        if (total == 1 && params_.engine1.playMode == PLAY_MODE_POLY && numberOfVoices_ >= 2
                && cptRule == CPT_RULE_CASCADE) {
            uint8_t polyNotes[4];
            uint8_t polyVels[4];
            int polyCount = 0;
            int maxV = (numberOfVoices_ < 4) ? (int) numberOfVoices_ : 4;
            for (int lag = 0; lag < (int) myCpt.histCount && polyCount < maxV; ++lag) {
                uint8_t idx = (uint8_t) ((myCpt.histHead - 1u - (uint8_t) lag) & 7u);
                uint8_t n = myCpt.histNotes[idx];
                bool dup = false;
                for (int j = 0; j < polyCount; ++j) {
                    if (polyNotes[j] == n) { dup = true; break; }
                }
                if (!dup && n > 0) {
                    polyNotes[polyCount] = n;
                    polyVels[polyCount] = (myCpt.histVels[idx] > 0) ? myCpt.histVels[idx] : rawVel;
                    polyCount++;
                }
            }
            for (int k = 0; k < numberOfVoices_; k++) {
                int v = voiceNumber_[k];
                if (v < 0 || !voices_[v]->isPlaying() || voices_[v]->isReleased() || voices_[v]->isHoldedByPedal()) {
                    continue;
                }
                uint8_t playingNote = (uint8_t) voices_[v]->getNote() & 0x7f;
                bool keep = false;
                for (int i = 0; i < polyCount; ++i) {
                    if (polyNotes[i] == playingNote) { keep = true; break; }
                }
                if (!keep) {
                    preenNoteOff((char) playingNote, false);
                }
            }
            for (int i = 0; i < polyCount; ++i) {
                if (voice_allocator_.FindActive(polyNotes[i]) == 0xff) {
                    preenNoteOn((char) polyNotes[i], (char) polyVels[i], true);
                }
            }
            myCpt.lastOutputNote = rawNote;
            return;
        }

        if (!isAttack && (cptRule == CPT_RULE_SOFT || cptRule == CPT_RULE_ACCENT)) {
            return;
        }
        uint8_t targetNote = rawNote;
        uint8_t targetVel = rawVel;
        if (!applyCptRuleDirect(cptRule, &targetNote, &targetVel)) {
            for (int k = 0; k < numberOfVoices_; k++) {
                int v = voiceNumber_[k];
                if (v >= 0 && voices_[v]->isPlaying() && !voices_[v]->isReleased() && !voices_[v]->isHoldedByPedal()) {
                    preenNoteOff(voices_[v]->getNote(), false);
                }
            }
            return;
        }
        myCpt.lastOutputNote = targetNote;
        if (params_.engine1.playMode != PLAY_MODE_POLY || numberOfVoices_ == 1) {
            int v0 = voiceNumber_[0];
            if (v0 >= 0 && voices_[v0]->isPlaying() && !voices_[v0]->isReleased()
                    && ((uint8_t) voices_[v0]->getNote() & 0x7f) == targetNote) {
                return;
            }
            preenNoteOn((char) targetNote, (char) humanizeVel(targetVel, 0), true);
            return;
        }
        for (int k = 0; k < numberOfVoices_; k++) {
            int v = voiceNumber_[k];
            if (v >= 0 && voices_[v]->isPlaying() && !voices_[v]->isReleased() && !voices_[v]->isHoldedByPedal()
                    && ((uint8_t) voices_[v]->getNote() & 0x7f) != targetNote) {
                preenNoteOff(voices_[v]->getNote(), false);
            }
        }
        if (voice_allocator_.FindActive(targetNote) == 0xff) {
            preenNoteOn((char) targetNote, (char) humanizeVel(targetVel, 0), true);
        }
        return;
    }

    uint8_t targetNotes[16];
    uint8_t targetVels[16];
    int outCount = 0;
    if (isAttack && poolSize > 0) {
        const NoteEntry &latest = held_note_stack_.most_recent_note();
        pushCptRuleHistory(latest.note, latest.velocity);
    }
    bool skipSmoothChordFold = false;
    if (cptRule == CPT_RULE_SMOOTH && poolSize >= 2 && myCpt.lastOutputNote > 0) {
        int lowN = (int) held_note_stack_.sorted_note(poolIndices[0]).note;
        int highN = (int) held_note_stack_.sorted_note(poolIndices[poolSize - 1]).note;
        int chordMid = (lowN + highN) >> 1;
        int dist = (chordMid > (int) myCpt.lastOutputNote)
            ? (chordMid - (int) myCpt.lastOutputNote)
            : ((int) myCpt.lastOutputNote - chordMid);
        if (dist >= 18) {
            // Deliberate register jump (>= 1.5 octaves): follow the new register instead of dragging it back
            skipSmoothChordFold = true;
        }
    }
    for (int i = 0; i < poolSize; ++i) {
        const NoteEntry &e = held_note_stack_.sorted_note(poolIndices[i]);
        uint8_t n = e.note;
        uint8_t v = e.velocity;
        if (cptRule == CPT_RULE_SOFT && v >= 64) continue;
        if (cptRule == CPT_RULE_ACCENT) {
            if (v < 80) continue;
            int boosted = (int) v + 24;
            v = (uint8_t) ((boosted > 127) ? 127 : boosted);
        }
        if (cptRule == CPT_RULE_MIRROR && poolSize >= 2) {
            // Chord permutation inversion: swap chord degrees (Bass <-> Soprano, Tenor <-> Alto)
            // so all sounding pitches remain 100% inside the played chord's tonality!
            n = held_note_stack_.sorted_note(poolIndices[poolSize - 1 - i]).note;
        } else if (cptRule == CPT_RULE_MIRROR || (cptRule == CPT_RULE_SMOOTH && !skipSmoothChordFold)) {
            applyCptRuleDirect(cptRule, &n, &v);
        }
        targetNotes[outCount] = n;
        targetVels[outCount] = humanizeVel(v, outCount);
        outCount++;
    }
    if (outCount > 0 && cptRule == CPT_RULE_SMOOTH) {
        int sum = 0;
        for (int i = 0; i < outCount; ++i) sum += (int) targetNotes[i];
        myCpt.lastOutputNote = (uint8_t) (sum / outCount);
    }
    poolSize = outCount;

    for (int k = 0; k < numberOfVoices_; k++) {
        int v = voiceNumber_[k];
        if (v < 0 || !voices_[v]->isPlaying() || voices_[v]->isReleased() || voices_[v]->isHoldedByPedal()) {
            continue;
        }
        uint8_t playingNote = (uint8_t) voices_[v]->getNote() & 0x7f;
        bool inTarget = false;
        for (int i = 0; i < poolSize; ++i) {
            if (targetNotes[i] == playingNote) {
                inTarget = true;
                break;
            }
        }
        if (!inTarget) {
            preenNoteOff((char) playingNote, false);
        }
    }

    if (!isAttack && (cptRule == CPT_RULE_SOFT || cptRule == CPT_RULE_ACCENT
            || cptRule == CPT_RULE_MIRROR || cptRule == CPT_RULE_SMOOTH)) {
        return;
    }

    for (int i = 0; i < poolSize; ++i) {
        if (voice_allocator_.FindActive(targetNotes[i]) == 0xff) {
            preenNoteOn((char) targetNotes[i], (char) targetVels[i], true);
        }
    }
}

void Timbre::updateCounterpointMode(uint8_t debounceBlocks) {
    CounterpointTimbreState &cpt = cptTimbreBus[timbreNumber_];
    cpt.reconcileDebounceBlocks = 0;
    cpt.reconcileIsAttack = 0;
    cpt.aboveAnchorTop = 0;
    cpt.mirrorAxis = 0;
    cpt.retroIndex = 0;
    cpt.lastOutputNote = 0;
    if (params_.engineArp1.clock == 0.0f && held_note_stack_.size() > 0) {
        cpt.reconcileIsAttack = 1;
        if (debounceBlocks > 0) {
            cpt.reconcileDebounceBlocks = debounceBlocks;
        } else {
            reconcileCounterpointDirectNotes();
        }
    }
}
