/*
 * SequencerStorage.cpp — .seq bank serialization (V1/V2 legacy + V3 current)
 */

#include "SequencerInternal.h"
#include "SequencerGenerator.h"

static void writeSceneToBuffer(const SeqScene &s, uint8_t *buffer, int &index) {
    buffer[index++] = s.scalePacked;
    buffer[index++] = (uint8_t) s.transpose;
    buffer[index++] = s.swing;
    buffer[index++] = s.velPct;
    buffer[index++] = s.tempoRatio;
    buffer[index++] = s.muteMask;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = s.roles[t];
    }
    buffer[index++] = s.hasArp ? 1 : 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        for (int p = 0; p < SEQ_SCENE_ARP_PARAMS; p++) {
            buffer[index++] = s.arp[t][p];
        }
    }
    buffer[index++] = s.valid ? 1 : 0;
}

static void readSceneFromBuffer(SeqScene &s, const uint8_t *buffer, uint32_t &index) {
    uint8_t packed = buffer[index++];
    uint8_t root = ((packed >> 4) & 0x0Fu) % 12u;
    uint8_t st = packed & 0x0Fu;
    if (st >= SEQ_SCALE_COUNT) st = 0;
    s.scalePacked = (uint8_t) ((root << 4) | st);
    int8_t trp = (int8_t) buffer[index++];
    if (trp < -24) trp = -24;
    else if (trp > 24) trp = 24;
    s.transpose = trp;
    uint8_t swg = buffer[index++];
    s.swing = (swg < 50u) ? 50u : ((swg > 75u) ? 75u : swg);
    uint8_t vp = buffer[index++];
    s.velPct = (vp < 25u) ? 25u : ((vp > 150u) ? 150u : vp);
    uint8_t rat = buffer[index++];
    s.tempoRatio = (rat < SEQ_SPEED_COUNT) ? rat : SEQ_SPEED_NORMAL;
    s.muteMask = buffer[index++];
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        s.roles[t] = buffer[index++];
    }
    s.hasArp = (buffer[index++] != 0) ? 1u : 0u;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        for (int p = 0; p < SEQ_SCENE_ARP_PARAMS; p++) {
            s.arp[t][p] = buffer[index++];
        }
    }
    s.valid = (buffer[index++] != 0) ? 1u : 0u;
}

void Sequencer::getFullDefaultState(uint8_t* buffer, uint32_t *size, uint8_t seqNumber) {
    int index = 0;
    buffer[index++] = (uint8_t) SEQ_CURRENT_VERSION;
    char defautSequenceName[13] = "Seq \0\0\0\0\0\0\0";
    uint8_t dizaine = seqNumber / 10;
    defautSequenceName[4] = (char) ('0' + dizaine);
    defautSequenceName[5] = (char) ('0' + (seqNumber - dizaine * 10));

    for (int s = 0; s < 12; s++) {
        buffer[index++] = defautSequenceName[s];
    }
    buffer[index++] = (uint8_t) 1; // isExternalClockEnabled
    *((float*) &buffer[index]) = 90.0f;
    index += sizeof(float);
    *((uint16_t*) &buffer[index]) = 12;
    index += sizeof(uint16_t);

    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        *((uint16_t*) &buffer[index]) = 1;
        index += sizeof(uint16_t);
        *((uint16_t*) &buffer[index]) = 4095;
        index += sizeof(uint16_t);
        buffer[index++] = 0; // seqActivated
        buffer[index++] = 0; // recording
        buffer[index++] = 0; // muted
        buffer[index++] = t; // instrumentStepSeq
    }

    for (int t = 0; t < LEGACY_V4_STEP_SEQUENCES; t++) {
        buffer[index++] = 0; // stepActivated [0..5] and [24..29]
    }

    // SEQ_VERSION3 extended header: motion lengths, dividers, Sub 1..6, global scale/modifiers & 4 Scenes
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 0; // motionSteps (0 = Sync)
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 1; // NoteDiv /1
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 0; // CCDiv Sync
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = 16; // subSteps
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = 1;  // subClockDiv
    }
    buffer[index++] = 0; // globalScale = Off/Chromatic
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 0; // KTrp Off
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 1; // Harm follow On
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 1; // Scene follow On
    }
    buffer[index++] = 0;      // globalTranspose
    buffer[index++] = 50;     // globalSwing (%)
    buffer[index++] = 100;    // globalVelPct (%)
    buffer[index++] = SEQ_SPEED_NORMAL; // globalTempoRatio (x1)
    buffer[index++] = 0;      // sceneSyncMode (Imm)
    buffer[index++] = 0xFFu;  // activeScene (none)
    SeqScene defScene = {};
    defScene.swing = 50;
    defScene.velPct = 100;
    defScene.tempoRatio = SEQ_SPEED_NORMAL;
    for (int sc = 0; sc < SEQ_SCENE_COUNT; sc++) {
        writeSceneToBuffer(defScene, buffer, index);
    }
    // SEQ_VERSION4 extension: shared TrackProfile (24 B) + HarmonicGrid (32 B)
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = (uint8_t) SEQ_TRK_FAM_UNKNOWN;
        buffer[index++] = 0u;
        buffer[index++] = 0u;
        buffer[index++] = 0u;
    }
    buffer[index++] = 4u;  // harmGrid.numSlots
    buffer[index++] = 0u;  // harmGrid.valid
    buffer[index++] = 16u; // harmGrid.slotRealSteps lo
    buffer[index++] = 0u;  // harmGrid.slotRealSteps hi
    for (int sl = 0; sl < 4; sl++) {
        for (int b = 0; b < 7; b++) {
            buffer[index++] = 0u;
        }
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = (uint8_t) SEQ_EVO_OFF; // evolveMode
        buffer[index++] = 20u;                   // evolveMutPct
    }
    // SEQ_VERSION5 extension: stepActivated[6..23] (18 B) + scene seqId[4][6] (24 B) + kitVoiceMute[6] (12 B)
    for (int s = NUMBER_OF_TIMBRES; s < SEQ_TRACK_SEQ_COUNT; s++) {
        buffer[index++] = 0u;
    }
    for (int sc = 0; sc < SEQ_SCENE_COUNT; sc++) {
        for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
            buffer[index++] = (uint8_t) (sc * NUMBER_OF_TIMBRES + t);
        }
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 0u;
        buffer[index++] = 0u;
    }

    *size = index;
}

void Sequencer::getFullState(uint8_t* buffer, uint32_t *size) {
    int index = 0;
    buffer[index++] = (uint8_t) SEQ_CURRENT_VERSION;
    for (int s = 0; s < 12; s++) {
        buffer[index++] = sequenceName_[s];
    }
    buffer[index++] = (uint8_t) (isExternalClockEnabled() ? 1 : 0);
    *((float*) &buffer[index]) = tempo_;
    index += sizeof(float);
    *((uint16_t*) &buffer[index]) = lastFreeAction_;
    index += sizeof(uint16_t);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        *((uint16_t*) &buffer[index]) = stepUniqueValue_[t];
        index += sizeof(uint16_t);
        *((uint16_t*) &buffer[index]) = instrumentTimerMask_[t];
        index += sizeof(uint16_t);
        buffer[index++] = (seqActivated_[t] ? 1 : 0);
        buffer[index++] = (recording_[t] ? 1 : 0);
        buffer[index++] = (muted_[t] ? 1 : 0);
        buffer[index++] = instrumentStepSeq_[t];
    }

    // Keep legacy 12-byte slot at V2 offset: [0..5] = tracks A, [6..11] = Hypersteps Sub1..6 (24..29)
    for (int s = 0; s < NUMBER_OF_TIMBRES; s++) {
        buffer[index++] = (stepActivated_[s] ? 1 : 0);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = (stepActivated_[SEQ_SUB_SEQ_BASE + s] ? 1 : 0);
    }

    // SEQ_VERSION3 extended header
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getMotionSteps(t);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getNoteClockDiv(t);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getMotionClockDiv(t);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = getSubSteps(s);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = getSubClockDiv(s);
    }
    buffer[index++] = getGlobalScalePacked();
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getKeyMode((uint8_t) t);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getTrackHarmMode((uint8_t) t);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = isTrackSceneFollow((uint8_t) t) ? 1 : 0;
    }
    buffer[index++] = (uint8_t) getGlobalTranspose();
    buffer[index++] = getGlobalSwing();
    buffer[index++] = getGlobalVelPct();
    buffer[index++] = getGlobalTempoRatio();
    buffer[index++] = getSceneSyncMode();
    buffer[index++] = getActiveScene();
    for (int sc = 0; sc < SEQ_SCENE_COUNT; sc++) {
        writeSceneToBuffer(seqExtra.scenes[sc], buffer, index);
    }
    // SEQ_VERSION4 extension: shared TrackProfile (24 B) + HarmonicGrid (32 B)
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        const SeqTrackProfile &p = seqExtra.tracks[t].profile;
        buffer[index++] = p.family;
        buffer[index++] = p.minPitch;
        buffer[index++] = p.maxPitch;
        buffer[index++] = p.subIdx;
    }
    const SeqHarmonicGrid &hg = seqExtra.harmGrid;
    buffer[index++] = hg.numSlots;
    buffer[index++] = hg.valid;
    buffer[index++] = (uint8_t) (hg.slotRealSteps & 0xFFu);
    buffer[index++] = (uint8_t) ((hg.slotRealSteps >> 8) & 0xFFu);
    for (int sl = 0; sl < 4; sl++) {
        buffer[index++] = hg.slots[sl].rootMidi;
        buffer[index++] = hg.slots[sl].scaleDeg;
        buffer[index++] = hg.slots[sl].noteCount;
        for (int n = 0; n < 4; n++) {
            buffer[index++] = hg.slots[sl].notes[n];
        }
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getTrackEvolveMode((uint8_t) t);
        buffer[index++] = getTrackEvolveMutPct((uint8_t) t);
    }
    // SEQ_VERSION5 extension: stepActivated[6..23] + scene seqId[4][6] + kitVoiceMute[6]
    for (int s = NUMBER_OF_TIMBRES; s < SEQ_TRACK_SEQ_COUNT; s++) {
        buffer[index++] = stepActivated_[s] ? 1u : 0u;
    }
    for (int sc = 0; sc < SEQ_SCENE_COUNT; sc++) {
        for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
            buffer[index++] = seqExtra.scenes[sc].seqId[t];
        }
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        uint16_t m = seqExtra.kitVoiceMute[t];
        buffer[index++] = (uint8_t) (m & 0xFFu);
        buffer[index++] = (uint8_t) ((m >> 8) & 0xFFu);
    }

    *size = index;
}

void Sequencer::setFullState(uint8_t* buffer) {
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        setSubSteps(s, 16);
        setSubClockDiv(s, 1);
    }
    seqResetGlobalAndScenes();
    seqGenResetAll();
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setTrackHarmFollow((uint8_t) t, true);
        setTrackSceneFollow((uint8_t) t, true);
        setKeyTranspose((uint8_t) t, false);
        seqExtra.tracks[t].profile.family = SEQ_TRK_FAM_UNKNOWN;
        seqExtra.tracks[t].profile.minPitch = 0u;
        seqExtra.tracks[t].profile.maxPitch = 0u;
        seqExtra.tracks[t].profile.subIdx = 0u;
        seqExtra.tracks[t].evolveMode = SEQ_EVO_OFF;
        seqExtra.tracks[t].evolveMutPct = 20u;
        seqExtra.tracks[t].evolveBarCounter = 0u;
        seqExtra.tracks[t].evolveAckCount = seqExtra.tracks[t].evolveReqCount;
        transpose_[t] = 0;
    }

    SEQ_VERSION version = (SEQ_VERSION) buffer[0];
    switch (version) {
    case SEQ_VERSION1:
        loadStateVersion1(buffer);
        break;
    case SEQ_VERSION2:
        loadStateVersion2(buffer);
        break;
    case SEQ_VERSION3:
        loadStateVersion3(buffer);
        break;
    case SEQ_VERSION4:
        loadStateVersion4(buffer);
        break;
    case SEQ_VERSION5:
        loadStateVersion5(buffer);
        break;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        instrumentStepIndex_[t] = 255;
        instrumentStepLastUnique_[t] = 0;
        seqExtra.tracks[t].activeSub = 0xFFu;
        seqExtra.tracks[t].lastHorizonTick = 0xFFFFu;
    }
    seqExtra.freeListDirty = 1;
    markMotionCursorsOutOfSync();
}

void Sequencer::loadStateVersion1(uint8_t* buffer) {
    uint32_t index = 1; // skip VERSION
    for (int s = 0; s < 12; s++) {
        sequenceName_[s] = buffer[index++];
    }
    setExternalClock(buffer[index++] == 1);

    uint8_t tempoUint8[4];
    for (int i = 0; i < 4; i++) {
        tempoUint8[i] = buffer[index++];
    }
    setTempo(*((float*) tempoUint8));

    lastFreeAction_ = *((uint16_t*) &buffer[index]);
    index += sizeof(uint16_t);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        stepUniqueValue_[t] = *((uint16_t*) (&buffer[index]));
        index += sizeof(uint16_t);
        instrumentTimerMask_[t] = *((uint16_t*) (&buffer[index]));
        index += sizeof(uint16_t);
        seqActivated_[t] = (buffer[index++] == 1);
        stepActivated_[t] = (buffer[index++] == 1);
        recording_[t] = (buffer[index++] == 1);
        muted_[t] = (buffer[index++] == 1);
        instrumentStepSeq_[t] = t;
        setMotionSteps(t, 0);
        setNoteClockDiv(t, 1);
        setMotionClockDiv(t, 0);
        actions[t * 2 + 1].when = MAX_TIME;
    }
}

void Sequencer::loadStateVersion2(uint8_t* buffer) {
    uint32_t index = 1; // skip VERSION
    for (int s = 0; s < 12; s++) {
        sequenceName_[s] = buffer[index++];
    }
    setExternalClock(buffer[index++] == 1);

    uint8_t tempoUint8[4];
    for (int i = 0; i < 4; i++) {
        tempoUint8[i] = buffer[index++];
    }
    setTempo(*((float*) tempoUint8));

    lastFreeAction_ = *((uint16_t*) &buffer[index]);
    index += sizeof(uint16_t);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        stepUniqueValue_[t] = *((uint16_t*) (&buffer[index]));
        index += sizeof(uint16_t);
        instrumentTimerMask_[t] = *((uint16_t*) (&buffer[index]));
        index += sizeof(uint16_t);
        seqActivated_[t] = (buffer[index++] == 1);
        recording_[t] = (buffer[index++] == 1);
        muted_[t] = (buffer[index++] == 1);
        instrumentStepSeq_[t] = buffer[index++];
        setMotionSteps(t, 0);
        setNoteClockDiv(t, 1);
        setMotionClockDiv(t, 0);
        actions[t * 2 + 1].when = MAX_TIME;
    }
    for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; s++) {
        stepActivated_[s] = false;
    }
    for (int s = 0; s < NUMBER_OF_TIMBRES; s++) {
        stepActivated_[s] = (buffer[index++] == 1);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        stepActivated_[SEQ_SUB_SEQ_BASE + s] = (buffer[index++] == 1);
    }
}

static uint32_t readV3ScenesAndReturnIndex(const uint8_t *buffer, uint32_t index) {
    for (int sc = 0; sc < SEQ_SCENE_COUNT; sc++) {
        readSceneFromBuffer(seqExtra.scenes[sc], buffer, index);
        for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
            seqExtra.scenes[sc].seqId[t] = (uint8_t) (sc * NUMBER_OF_TIMBRES + t);
        }
    }
    return index;
}

uint32_t Sequencer::loadStateVersion3(uint8_t* buffer) {
    uint32_t index = 1; // skip VERSION
    for (int s = 0; s < 12; s++) {
        sequenceName_[s] = buffer[index++];
    }
    setExternalClock(buffer[index++] == 1);

    uint8_t tempoUint8[4];
    for (int i = 0; i < 4; i++) {
        tempoUint8[i] = buffer[index++];
    }
    setTempo(*((float*) tempoUint8));

    lastFreeAction_ = *((uint16_t*) &buffer[index]);
    index += sizeof(uint16_t);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        stepUniqueValue_[t] = *((uint16_t*) (&buffer[index]));
        index += sizeof(uint16_t);
        instrumentTimerMask_[t] = *((uint16_t*) (&buffer[index]));
        index += sizeof(uint16_t);
        seqActivated_[t] = (buffer[index++] == 1);
        recording_[t] = (buffer[index++] == 1);
        muted_[t] = (buffer[index++] == 1);
        instrumentStepSeq_[t] = buffer[index++];
        actions[t * 2 + 1].when = MAX_TIME;
    }
    for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; s++) {
        stepActivated_[s] = false;
    }
    for (int s = 0; s < NUMBER_OF_TIMBRES; s++) {
        stepActivated_[s] = (buffer[index++] == 1);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        stepActivated_[SEQ_SUB_SEQ_BASE + s] = (buffer[index++] == 1);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setMotionSteps(t, buffer[index++]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setNoteClockDiv(t, buffer[index++]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setMotionClockDiv(t, buffer[index++]);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        setSubSteps(s, buffer[index++]);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        setSubClockDiv(s, buffer[index++]);
    }
    setGlobalScalePacked(buffer[index++]);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setKeyMode((uint8_t) t, buffer[index++]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setTrackHarmMode((uint8_t) t, buffer[index++]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setTrackSceneFollow((uint8_t) t, buffer[index++] != 0);
    }
    setGlobalTranspose((int8_t) buffer[index++]);
    setGlobalSwing(buffer[index++]);
    setGlobalVelPct(buffer[index++]);
    setGlobalTempoRatio(buffer[index++]);
    setSceneSyncMode(buffer[index++]);
    uint8_t actSc = buffer[index++];
    seqExtra.activeScene = (actSc < SEQ_SCENE_COUNT) ? actSc : 0xFFu;
    seqExtra.pendingScene = 0xFFu;
    index = readV3ScenesAndReturnIndex(buffer, index);
    if (seqExtra.activeScene < SEQ_SCENE_COUNT && seqExtra.scenes[seqExtra.activeScene].valid != 0) {
        applySceneNow(seqExtra.activeScene, true);
    }
    return index;
}

uint32_t Sequencer::loadStateVersion4(uint8_t* buffer) {
    uint32_t index = loadStateVersion3(buffer);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        SeqTrackProfile p;
        p.family = buffer[index++];
        if (p.family >= SEQ_TRK_FAM_COUNT) p.family = SEQ_TRK_FAM_UNKNOWN;
        p.minPitch = buffer[index++];
        p.maxPitch = buffer[index++];
        p.subIdx = buffer[index++];
        if (p.subIdx >= SEQ_SUB_COUNT) p.subIdx = 0u;
        setTrackProfile((uint8_t) t, p);
    }
    SeqHarmonicGrid hg;
    hg.numSlots = buffer[index++];
    if (hg.numSlots == 0u || hg.numSlots > 4u) hg.numSlots = 4u;
    hg.valid = (buffer[index++] != 0u) ? 1u : 0u;
    uint16_t lo = buffer[index++];
    uint16_t hi = buffer[index++];
    hg.slotRealSteps = (uint16_t) (lo | (hi << 8));
    if (hg.slotRealSteps < 4u || hg.slotRealSteps > 256u) hg.slotRealSteps = 16u;
    for (int sl = 0; sl < 4; sl++) {
        hg.slots[sl].rootMidi = buffer[index++];
        hg.slots[sl].scaleDeg = buffer[index++] % 7u;
        hg.slots[sl].noteCount = buffer[index++];
        if (hg.slots[sl].noteCount > 4u) hg.slots[sl].noteCount = 4u;
        for (int n = 0; n < 4; n++) {
            hg.slots[sl].notes[n] = buffer[index++];
        }
    }
    setHarmonicGrid(hg);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        uint8_t evoMode = buffer[index++];
        uint8_t evoMut = buffer[index++];
        if (evoMode >= SEQ_EVO_COUNT) evoMode = SEQ_EVO_OFF;
        setTrackEvolveMutPct((uint8_t) t, (evoMut >= 5u && evoMut <= 60u) ? evoMut : 20u);
        seqExtra.tracks[t].evolveMode = evoMode;
        seqExtra.tracks[t].evolveBarCounter = 0u;
        seqExtra.tracks[t].anchorDirty = 1u;
    }
    return index;
}

void Sequencer::loadStateVersion5(uint8_t* buffer) {
    uint32_t index = loadStateVersion4(buffer);
    for (int s = NUMBER_OF_TIMBRES; s < SEQ_TRACK_SEQ_COUNT; s++) {
        stepActivated_[s] = (buffer[index++] != 0u);
    }
    for (int sc = 0; sc < SEQ_SCENE_COUNT; sc++) {
        for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
            uint8_t sid = buffer[index++];
            seqExtra.scenes[sc].seqId[t] = (sid < SEQ_TRACK_SEQ_COUNT) ? sid : (uint8_t) (sc * NUMBER_OF_TIMBRES + t);
        }
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        uint16_t lo = buffer[index++];
        uint16_t hi = buffer[index++];
        seqExtra.kitVoiceMute[t] = (uint16_t) (lo | (hi << 8));
    }
}

const char* Sequencer::getSequenceNameInBuffer(char* buffer) {
    SEQ_VERSION version = (SEQ_VERSION) buffer[0];
    switch (version) {
    case SEQ_VERSION1:
    case SEQ_VERSION2:
    case SEQ_VERSION3:
    case SEQ_VERSION4:
    case SEQ_VERSION5:
        return buffer + 1;
    }
    return "##";
}

void Sequencer::setSequenceName(const char* newName) {
    for (int n = 0; n < 12; n++) {
        sequenceName_[n] = newName[n];
    }
    sequenceName_[12] = 0;
}
