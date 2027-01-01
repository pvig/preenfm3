/*
 * SequencerScene.cpp — Global Scale, Performance Modifiers & 4 Scenes (S1..S4)
 * All state lives in seqExtra (.ram_d3 — 0 bytes DTCMRAM).
 */

#include "SequencerInternal.h"
#include "Synth.h"

// ---------------------------------------------------------------------------
// Global Scale & Per-Track Follow Flags
// ---------------------------------------------------------------------------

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

uint8_t Sequencer::getTrackHarmMode(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return SEQ_HARM_OFF;
    }
    uint8_t m = seqExtra.tracks[instrument].harmFollow;
    return (m < SEQ_HARM_COUNT) ? m : (uint8_t) SEQ_HARM_SCALE;
}

void Sequencer::setTrackHarmMode(uint8_t instrument, uint8_t mode) {
    if (instrument >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (mode >= SEQ_HARM_COUNT) {
        mode = SEQ_HARM_SCALE;
    }
    if (seqExtra.tracks[instrument].profile.family == SEQ_TRK_FAM_PERC) {
        mode = SEQ_HARM_OFF;
    }
    seqExtra.tracks[instrument].harmFollow = mode;
}

bool Sequencer::isTrackHarmFollow(uint8_t instrument) const {
    return (getTrackHarmMode(instrument) != SEQ_HARM_OFF);
}

void Sequencer::setTrackHarmFollow(uint8_t instrument, bool enable) {
    setTrackHarmMode(instrument, enable ? (uint8_t) SEQ_HARM_SCALE : (uint8_t) SEQ_HARM_OFF);
}

const SeqHarmonicGrid& Sequencer::getHarmonicGrid() const {
    return seqExtra.harmGrid;
}

void Sequencer::setHarmonicGrid(const SeqHarmonicGrid &grid) {
    seqExtra.harmGrid = grid;
}

uint8_t Sequencer::getActiveHarmonicRoot() const {
    if (seqExtra.liveChordActive != 0u && seqExtra.liveChordSlot.noteCount > 0u) {
        return (uint8_t) (seqExtra.liveChordSlot.rootMidi % 12u);
    }
    if (seqExtra.harmGrid.valid == 0u) {
        return 0xFFu;
    }
    uint16_t slotSteps = (seqExtra.harmGrid.slotRealSteps >= 4u) ? seqExtra.harmGrid.slotRealSteps : 16u;
    uint32_t realStep = seqExtra.absTick >> 6;
    uint8_t slotIdx = (uint8_t) ((realStep / (uint32_t) slotSteps) & 3u);
    return (uint8_t) (seqExtra.harmGrid.slots[slotIdx].rootMidi % 12u);
}

bool Sequencer::captureHarmonicGridFromTrack(uint8_t track) {
    if (track >= NUMBER_OF_TIMBRES) {
        return false;
    }
    uint8_t seqId = instrumentStepSeq_[track];
    uint8_t steps = getNoteSteps(track);
    uint8_t div = getNoteClockDiv(track);
    if (div < 1u) div = 1u;

    SeqHarmonicGrid grid;
    grid.numSlots = 4u;
    grid.valid = 0u;
    uint16_t cycleReal = (uint16_t) steps * (uint16_t) div;
    grid.slotRealSteps = (cycleReal >= 16u) ? (uint16_t) (cycleReal / 4u) : 4u;
    if (grid.slotRealSteps < 4u) grid.slotRealSteps = 4u;

    // Sample 1 chord per quarter of the loop from the SeqEvent pool
    uint8_t slotFound[4] = { 0u, 0u, 0u, 0u };
    uint8_t anyFound = 0u;
    uint8_t quarterSteps = (steps >= 4u) ? (uint8_t) (steps / 4u) : steps;
    if (quarterSteps < 1u) quarterSteps = 1u;

    for (uint8_t q = 0u; q < 4u; ++q) {
        uint8_t qStart = (uint8_t) (q * quarterSteps);
        uint8_t qEnd = (q == 3u) ? steps : (uint8_t) ((q + 1u) * quarterSteps);
        if (qStart >= steps) break;
        if (qEnd > steps) qEnd = steps;

        for (uint8_t s = qStart; s < qEnd; ++s) {
            SeqEvent evs[6];
            int nEv = seqCollectStepEvents(seqId, s, evs, 0, 6);
            if (nEv <= 0) continue;
            SeqHarmonicSlot &sl = grid.slots[q];
            sl.noteCount = 0u;
            uint8_t lowest = 127u;
            for (int e = 0; e < nEv && sl.noteCount < 4u; ++e) {
                uint8_t p = evs[e].note;
                if (evs[e].vel > 0u && p > 0u && p < SEQ_STEP_SUB_BASE) {
                    sl.notes[sl.noteCount++] = p;
                    if (p < lowest) lowest = p;
                }
            }
            if (sl.noteCount == 0u) continue;
            for (uint8_t a = 1u; a < sl.noteCount; ++a) {
                uint8_t key = sl.notes[a];
                int b = (int) a - 1;
                while (b >= 0 && sl.notes[b] > key) {
                    sl.notes[b + 1] = sl.notes[b];
                    --b;
                }
                sl.notes[b + 1] = key;
            }
            int r = (int) lowest;
            while (r < 48) r += 12;
            while (r > 59) r -= 12;
            sl.rootMidi = (uint8_t) r;
            int semiOff = (r - (48 + (int) (getScaleRoot() % 12u)) + 12) % 12;
            sl.scaleDeg = (uint8_t) ((semiOff * 7 + 6) / 12) % 7u;
            slotFound[q] = 1u;
            anyFound = 1u;
            break;
        }
    }
    if (anyFound == 0u) {
        return false;
    }
    uint8_t fallback = 0u;
    for (uint8_t q = 0u; q < 4u; ++q) {
        if (slotFound[q] != 0u) { fallback = q; break; }
    }
    for (uint8_t q = 0u; q < 4u; ++q) {
        if (slotFound[q] != 0u) {
            fallback = q;
        } else {
            grid.slots[q] = grid.slots[fallback];
        }
    }
    grid.valid = 1u;
    seqExtra.harmGrid = grid;
    return true;
}

bool Sequencer::ensureHarmonicGridFromTracks() {
    if (seqExtra.harmGrid.valid != 0u) {
        return true;
    }
    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
        if (seqExtra.tracks[t].profile.family == SEQ_TRK_FAM_CHORD && captureHarmonicGridFromTrack(t)) {
            return true;
        }
    }
    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
        uint8_t seqId = instrumentStepSeq_[t];
        uint8_t steps = getNoteSteps(t);
        for (uint8_t s = 0u; s < steps; ++s) {
            SeqEvent evs[4];
            if (seqCollectStepEvents(seqId, s, evs, 0, 4) >= 2 && evs[0].note < SEQ_STEP_SUB_BASE) {
                if (captureHarmonicGridFromTrack(t)) {
                    return true;
                }
                break;
            }
        }
    }
    return false;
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
// Global Performance Modifiers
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

// ---------------------------------------------------------------------------
// Performance Scenes (S1..S4)
// ---------------------------------------------------------------------------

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
        sc.seqId[t] = instrumentStepSeq_[t];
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
    clearLiveChord();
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
                // Preserve live track mute states when switching scenes
                seqExtra.tracks[t].evolveBarCounter = 0u;
                seqExtra.tracks[t].evolveAckCount = seqExtra.tracks[t].evolveReqCount;
                uint8_t targetSeq = (sc.seqId[t] < SEQ_TRACK_SEQ_COUNT) ? sc.seqId[t] : (uint8_t) t;
                if (instrumentStepSeq_[t] != targetSeq) {
                    purgeSeqPendingTrack((uint8_t) t, true);
                    seqExtra.tracks[t].activeSub = 0xFFu;
                    instrumentStepSeq_[t] = targetSeq;
                    seqExtra.tracks[t].lastHorizonTick = running_ ? getNoteTimerNow((uint8_t) t) : 0xFFFFu;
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

bool Sequencer::isArpDetached() const {
    return (synth_ != 0 && synth_->isArpDetached());
}

bool Sequencer::isTimbreActive(uint8_t timbre) const {
    return (synth_ != 0 && synth_->isTimbreActive(timbre));
}

bool Sequencer::isTimbreDrum909(uint8_t timbre) const {
    return (synth_ != 0 && synth_->isTimbreDrum909(timbre));
}

bool Sequencer::isTimbreTb303(uint8_t timbre) const {
    return (synth_ != 0 && synth_->isTimbreTb303(timbre));
}

bool Sequencer::isTimbreDrum606(uint8_t timbre) const {
    return (synth_ != 0 && synth_->isTimbreDrum606(timbre));
}

bool Sequencer::isTimbreEfm(uint8_t timbre) const {
    return (synth_ != 0 && synth_->isTimbreEfm(timbre));
}

bool Sequencer::isTimbreOrg(uint8_t timbre) const {
    return (synth_ != 0 && synth_->isTimbreOrg(timbre));
}

bool Sequencer::isTimbreSyrinx(uint8_t timbre) const {
    return (synth_ != 0 && synth_->isTimbreSyrinx(timbre));
}

bool Sequencer::isTimbreKitEngine(uint8_t timbre) const {
    return isTimbreDrum909(timbre) || isTimbreDrum606(timbre) || isTimbreEfm(timbre) || isTimbreOrg(timbre);
}

static const uint8_t kKit606Midi[8]  = { 36, 38, 39, 41, 48, 42, 46, 49 };
static const char* const kKit606Lbl[8] = { "BD", "SD", "CP", "LT", "HT", "CH", "OH", "CY" };

static const uint8_t kKit909Midi[11] = { 36, 38, 37, 39, 41, 45, 48, 42, 46, 49, 51 };
static const char* const kKit909Lbl[11] = { "BD", "SD", "RS", "CP", "LT", "MT", "HT", "CH", "OH", "CR", "RD" };

static const uint8_t kKitEfmMidi[8]  = { 36, 38, 37, 43, 48, 42, 46, 49 };
static const char* const kKitEfmLbl[8] = { "BD", "SD", "RS", "LT", "HT", "CH", "OH", "CY" };

static const uint8_t kKitOrgMidi[8]  = { 36, 38, 37, 41, 48, 42, 46, 49 };
static const char* const kKitOrgLbl[8] = { "KK", "WD", "TB", "LG", "BG", "SH", "TM", "BL" };

int Sequencer::getKitVoiceCount(uint8_t timbre) const {
    if (isTimbreDrum909(timbre)) return 11;
    if (isTimbreDrum606(timbre) || isTimbreEfm(timbre) || isTimbreOrg(timbre)) return 8;
    return 0;
}

uint8_t Sequencer::getKitVoiceMidiNote(uint8_t timbre, uint8_t voiceIdx) const {
    if (isTimbreDrum909(timbre)) return (voiceIdx < 11u) ? kKit909Midi[voiceIdx] : kKit909Midi[0];
    if (isTimbreDrum606(timbre)) return (voiceIdx < 8u)  ? kKit606Midi[voiceIdx] : kKit606Midi[0];
    if (isTimbreEfm(timbre))     return (voiceIdx < 8u)  ? kKitEfmMidi[voiceIdx] : kKitEfmMidi[0];
    if (isTimbreOrg(timbre))     return (voiceIdx < 8u)  ? kKitOrgMidi[voiceIdx] : kKitOrgMidi[0];
    return 36u;
}

const char* Sequencer::getKitVoiceLabel(uint8_t timbre, uint8_t voiceIdx) const {
    if (isTimbreDrum909(timbre)) return (voiceIdx < 11u) ? kKit909Lbl[voiceIdx] : "--";
    if (isTimbreDrum606(timbre)) return (voiceIdx < 8u)  ? kKit606Lbl[voiceIdx] : "--";
    if (isTimbreEfm(timbre))     return (voiceIdx < 8u)  ? kKitEfmLbl[voiceIdx] : "--";
    if (isTimbreOrg(timbre))     return (voiceIdx < 8u)  ? kKitOrgLbl[voiceIdx] : "--";
    return "--";
}

int Sequencer::findKitVoiceByMidiNote(uint8_t timbre, uint8_t midiNote) const {
    if (isTimbreDrum909(timbre)) {
        switch (midiNote) {
            case 35: case 36: return 0;
            case 38: case 40: return 1;
            case 37: return 2;
            case 39: return 3;
            case 41: case 43: return 4;
            case 45: case 47: return 5;
            case 48: case 50: return 6;
            case 42: case 44: return 7;
            case 46: return 8;
            case 49: case 57: return 9;
            case 51: case 59: return 10;
            default: return -1;
        }
    }
    if (isTimbreDrum606(timbre)) {
        switch (midiNote) {
            case 35: case 36: return 0;
            case 38: case 40: return 1;
            case 37: case 39: return 2;
            case 41: case 43: case 45: return 3;
            case 47: case 48: case 50: return 4;
            case 42: case 44: return 5;
            case 46: return 6;
            case 49: case 51: case 57: case 59: return 7;
            default: return -1;
        }
    }
    if (isTimbreEfm(timbre) || isTimbreOrg(timbre)) {
        switch (midiNote) {
            case 35: case 36: return 0;
            case 38: case 39: case 40: return 1;
            case 37: return 2;
            case 41: case 43: case 45: return 3;
            case 47: case 48: case 50: return 4;
            case 42: case 44: return 5;
            case 46: return 6;
            case 49: case 51: case 57: case 59: return 7;
            default: return -1;
        }
    }
    return -1;
}

uint8_t Sequencer::getSceneSeqId(uint8_t sceneIdx, uint8_t track) const {
    if (sceneIdx >= SEQ_SCENE_COUNT || track >= NUMBER_OF_TIMBRES) {
        return track;
    }
    uint8_t sid = seqExtra.scenes[sceneIdx].seqId[track];
    return (sid < SEQ_TRACK_SEQ_COUNT) ? sid : track;
}

void Sequencer::setSceneSeqId(uint8_t sceneIdx, uint8_t track, uint8_t seqId) {
    if (sceneIdx >= SEQ_SCENE_COUNT || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (seqId >= SEQ_TRACK_SEQ_COUNT) {
        seqId = (uint8_t) (seqId % SEQ_TRACK_SEQ_COUNT);
    }
    seqExtra.scenes[sceneIdx].seqId[track] = seqId;
}

uint8_t Sequencer::getTimbreMidiChannel(uint8_t timbre) const {
    return (synth_ != 0) ? synth_->getTimbreMidiChannel(timbre) : 0u;
}

uint8_t Sequencer::getTimbreVoiceRole(uint8_t timbre) const {
    return (synth_ != 0 && timbre < NUMBER_OF_TIMBRES) ? synth_->getTimbre(timbre)->getCptPartMode() : 0u;
}

void Sequencer::setTimbreVoiceRole(uint8_t timbre, uint8_t role) {
    if (synth_ != 0 && timbre < NUMBER_OF_TIMBRES) {
        synth_->ccFromSequencer(timbre, SEQ_CC_VOICE_ROLE, role);
    }
}

void Sequencer::applyGeneratedScene(uint8_t idx) {
    if (idx < SEQ_SCENE_COUNT) {
        applySceneNow(idx);
    }
}

// ---------------------------------------------------------------------------
// 1-Bar Performance Fill & Bar-Quantized Mute Queue
// ---------------------------------------------------------------------------

bool Sequencer::isFillActive() const {
    return (seqExtra.fillActive != 0u);
}

void Sequencer::toggleFill() {
    seqExtra.fillActive = seqExtra.fillActive ? 0u : 1u;
}

void Sequencer::clearFill() {
    seqExtra.fillActive = 0u;
}

bool Sequencer::isMuteSyncBar() const {
    return (seqExtra.muteSyncBar != 0u);
}

void Sequencer::toggleMuteSyncBar() {
    seqExtra.muteSyncBar = seqExtra.muteSyncBar ? 0u : 1u;
    if (!seqExtra.muteSyncBar) {
        seqExtra.mutePendingMask = 0u;
    }
}

uint8_t Sequencer::getMutePendingMask() const {
    return seqExtra.mutePendingMask;
}

bool Sequencer::isMutePending(uint8_t track) const {
    if (track >= NUMBER_OF_TIMBRES) return false;
    return (seqExtra.mutePendingMask & (uint8_t) (1u << track)) != 0u;
}

void Sequencer::toggleMuteOrQueue(uint8_t track) {
    if (track >= NUMBER_OF_TIMBRES) return;
    if (seqExtra.muteSyncBar && running_) {
        seqExtra.mutePendingMask ^= (uint8_t) (1u << track);
    } else {
        toggleMuted(track);
    }
}

void Sequencer::applyPendingMutesNow() {
    uint8_t mask = seqExtra.mutePendingMask;
    if (mask == 0u) return;
    seqExtra.mutePendingMask = 0u;
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((mask & (uint8_t) (1u << t)) != 0u) {
            toggleMuted(t);
        }
    }
}
