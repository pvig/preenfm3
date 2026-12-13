/*
 * SequencerStorage.cpp — .seq bank serialization (V1..V6 backward-compatible)
 */

#include "SequencerInternal.h"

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

    for (int t = 0; t < NUMBER_OF_STEP_SEQUENCES; t++) {
        buffer[index++] = 0; // stepActivated
    }

    // SEQ_VERSION3: independent motion CC loop lengths (0 = Sync with noteSteps)
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 0;
    }
    // SEQ_VERSION4: per-track Note and CC clock dividers
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 1; // NoteDiv /1
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 0; // CCDiv Sync
    }
    // SEQ_VERSION5: Sub 1..6 lengths/dividers
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = 16; // subSteps
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = 1;  // subClockDiv
    }
    // SEQ_VERSION7: global Scale Quantizer (1 byte M8 packing) + Key Transpose (KTrp) + per-track Harm follow flags
    buffer[index++] = 0; // globalScale = Off/Chromatic
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 0; // KTrp Off
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = 1; // Harm follow On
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

    for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; s++) {
        buffer[index++] = (stepActivated_[s] ? 1 : 0);
    }

    // SEQ_VERSION3: independent motion CC loop lengths (0 = Sync)
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getMotionSteps(t);
    }
    // SEQ_VERSION4: independent Note & CC clock dividers
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getNoteClockDiv(t);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = getMotionClockDiv(t);
    }
    // SEQ_VERSION5: Sub 1..6 lengths/dividers
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = getSubSteps(s);
    }
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        buffer[index++] = getSubClockDiv(s);
    }
    // SEQ_VERSION7: global Scale Quantizer (1 byte M8 packing) + Key Transpose (KTrp) + per-track Harm follow flags
    buffer[index++] = getGlobalScalePacked();
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = isKeyTranspose((uint8_t) t) ? 1 : 0;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        buffer[index++] = isTrackHarmFollow((uint8_t) t) ? 1 : 0;
    }

    *size = index;
}

void Sequencer::setFullState(uint8_t* buffer) {
    for (int s = 0; s < SEQ_SUB_COUNT; s++) {
        setSubSteps(s, 16);
        setSubClockDiv(s, 1);
    }
    setGlobalScalePacked(0);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setTrackHarmFollow((uint8_t) t, true);
        setKeyTranspose((uint8_t) t, false);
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
    case SEQ_VERSION6:
        loadStateVersion6(buffer);
        break;
    case SEQ_VERSION7:
        loadStateVersion7(buffer);
        break;
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        nextActionTimerOutOfSync_[t] = true;
        instrumentStepIndex_[t] = 255;
        instrumentStepLastUnique_[t] = 0;
        seqExtra.tracks[t].activeSub = 0xFFu;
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
        stepActivated_[s] = (buffer[index++] == 1);
    }
}

uint32_t Sequencer::loadStateCommonV3(uint8_t* buffer) {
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
        stepActivated_[s] = (buffer[index++] == 1);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setMotionSteps(t, buffer[index++]);
    }
    return index;
}

void Sequencer::loadStateVersion3(uint8_t* buffer) {
    (void) loadStateCommonV3(buffer);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setNoteClockDiv(t, 1);
        setMotionClockDiv(t, 0);
    }
}

void Sequencer::loadStateVersion4(uint8_t* buffer) {
    uint32_t index = loadStateCommonV3(buffer);
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setNoteClockDiv(t, buffer[index++]);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setMotionClockDiv(t, buffer[index++]);
    }
}

void Sequencer::loadStateVersion5(uint8_t* buffer) {
    uint32_t index = loadStateCommonV3(buffer);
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
    uint8_t legacyRoot = buffer[index++];
    uint8_t legacyType = buffer[index++];
    setScaleRoot(legacyRoot);
    setScaleType(legacyType);
}

void Sequencer::loadStateVersion6(uint8_t* buffer) {
    uint32_t index = loadStateCommonV3(buffer);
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
    uint8_t legacyScales[NUMBER_OF_TIMBRES];
    uint8_t pickedScale = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        legacyScales[t] = buffer[index++];
        if ((pickedScale & 0x0Fu) == 0 && (legacyScales[t] & 0x0Fu) != 0) {
            pickedScale = legacyScales[t];
        }
    }
    setGlobalScalePacked(pickedScale);
    if ((pickedScale & 0x0Fu) != 0) {
        for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
            setTrackHarmFollow((uint8_t) t, (legacyScales[t] & 0x0Fu) != 0);
        }
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setKeyTranspose((uint8_t) t, buffer[index++] != 0);
    }
}

void Sequencer::loadStateVersion7(uint8_t* buffer) {
    uint32_t index = loadStateCommonV3(buffer);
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
        setKeyTranspose((uint8_t) t, buffer[index++] != 0);
    }
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        setTrackHarmFollow((uint8_t) t, buffer[index++] != 0);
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
    case SEQ_VERSION6:
    case SEQ_VERSION7:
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
