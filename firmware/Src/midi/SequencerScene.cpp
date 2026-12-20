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

bool Sequencer::isTrackHarmFollow(uint8_t instrument) const {
    if (instrument >= NUMBER_OF_TIMBRES) return true;
    return seqExtra.tracks[instrument].harmFollow != 0;
}

void Sequencer::setTrackHarmFollow(uint8_t instrument, bool enable) {
    if (instrument >= NUMBER_OF_TIMBRES) return;
    seqExtra.tracks[instrument].harmFollow = enable ? 1u : 0u;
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
                bool targetMute = ((sc.muteMask & (1u << t)) != 0);
                if (muted_[t] != targetMute) {
                    setMuted((uint8_t) t, targetMute);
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
