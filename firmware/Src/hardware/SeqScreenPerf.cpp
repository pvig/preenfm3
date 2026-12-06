/*
 * SeqScreenPerf.cpp — 6-track Performance overview & Quick Mute 1..6 screen
 */

#include "FMDisplaySequencerInternal.h"

void FMDisplaySequencer::refreshPerfScreenByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            break;
        case 15:
            tft_->setCharBackgroundColor(COLOR_BLACK);
            for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
                uint8_t stepAct = sequencer_->isStepActivated(i) ? 1 : 0;
                seqUi.activatedCache[i] = stepAct;
                tft_->setCursorInPixel(X_PERF_NOTE, Y_START_SEQ + 9 + i * 27);
                tft_->setCharColor(stepAct ? COLOR_CYAN : COLOR_DARK_GRAY);
                tft_->printSmallChar((char) 127); // Small 7x10 eighth-note glyph
            }
            break;
        case 14:
        case 13:
        case 12:
        case 11:
        case 10:
        case 9: {
            uint8_t inst = (uint8_t) (14 - refreshStatus);
            if (inst == (uint8_t) instrument) {
                seqUi.lastSelectedInstrument = inst;
            }
            int yRow = Y_START_SEQ + 7 + inst * 27;

            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(inst == instrument ? COLOR_YELLOW : COLOR_LIGHT_GRAY);
            tft_->setCursorInPixel(X_PERF_NUM, yRow);
            tft_->print(inst + 1);

            tft_->fillArea(X_PERF_CH, yRow, 22, 16, COLOR_BLACK);
            tft_->setCursorInPixel(X_PERF_CH, yRow + 2);
            seqPrintMidiChannel(tft_, synthState_->mixerState.instrumentState_[inst].midiChannel, true);

            tft_->setCharColor(inst == instrument ? COLOR_YELLOW : COLOR_LIGHT_GRAY);
            tft_->setCursorInPixel(X_PERF_NAME, yRow);
            tft_->print(synthState_->getTimbreName(inst), 5);

            tft_->setCursorInPixel(X_PERF_REC, yRow);
            tft_->setCharColor(sequencer_->isRecording(inst) ? COLOR_RED : COLOR_GRAY);
            tft_->print((char) 145);

            tft_->setCursorInPixel(X_PERF_MUTE, yRow);
            tft_->setCharColor(sequencer_->isMuted(inst) ? COLOR_GRAY : COLOR_GREEN);
            tft_->print((char) 144);

            // Clear length + clock div + transpose area (130..210)
            tft_->fillArea(130, yRow, 81, 16, COLOR_BLACK);
            uint8_t nSteps = sequencer_->getNoteSteps(inst);
            uint8_t mSteps = sequencer_->getMotionSteps(inst);
            tft_->setCursorInPixel(130, yRow + 2);
            tft_->setCharColor(COLOR_WHITE);
            seqPrintSmallInt(tft_, nSteps);
            if (mSteps > 0) {
                tft_->setCharColor(COLOR_CYAN);
                tft_->printSmallChar('/');
                seqPrintSmallInt(tft_, mSteps);
            } else {
                tft_->setCharColor(COLOR_GRAY);
                tft_->printSmallChar('s');
            }

            uint8_t nDiv = sequencer_->getNoteClockDiv(inst);
            if (nDiv > 1) {
                tft_->setCursorInPixel(166, yRow + 2);
                tft_->setCharColor(COLOR_GREEN);
                tft_->printSmallChar('/');
                seqPrintSmallInt(tft_, nDiv);
            }

            int8_t trp = sequencer_->getTranspose(inst);
            bool kTrp = sequencer_->isKeyTranspose(inst);
            if (kTrp || trp != 0) {
                int trpX = (nDiv >= 10) ? 189 : (nDiv > 1 ? 182 : (kTrp ? 174 : 179));
                tft_->setCursorInPixel(trpX, yRow + 2);
                if (kTrp) {
                    tft_->setCharColor(COLOR_CYAN);
                    tft_->printSmallChar('K');
                }
                if (trp != 0 || nDiv <= 1) {
                    if (nDiv < 10) {
                        tft_->setCharColor(COLOR_YELLOW);
                        if (trp > 0) {
                            tft_->printSmallChar('+');
                        }
                        seqPrintSmallInt(tft_, trp);
                    }
                }
            }

            uint8_t mState = seqGetMotionVisualState(sequencer_, inst);
            seqUi.motionStatusCache[inst] = mState;
            seqDrawMotionBadge(tft_, inst, mState);
            break;
        }
        default:
            break;
    }

    if (refreshStatus == endRefreshStatus) {
        endRefreshStatus = 0;
        refreshStatus = 0;
    }
}

void FMDisplaySequencer::noteOn(int instrument, bool show) {
    if (unlikely(*refreshStatusP_ != 0)) {
        return;
    }
    if (likely(seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE)) {
        tft_->setCharBackgroundColor(COLOR_BLACK);
        tft_->setCursorInPixel(X_PERF_REC, Y_START_SEQ + 7 + instrument * 27);
        tft_->setCharColor(sequencer_->isRecording(instrument) ? COLOR_RED : COLOR_GRAY);
        tft_->print((char) (145 + (show ? 1 : 0)));
    }
}

void FMDisplaySequencer::encoderTurnedPerf(int instrument, int encoder, int ticks) {
    switch (encoder) {
        case 0: { // Enc 1: Clock (Int / Ext)
            bool isExt = sequencer_->isExternalClockEnabled();
            bool newExt = (ticks < 0);
            if (isExt != newExt) {
                sequencer_->setExternalClock(newExt);
                refresh(19, 19);
            }
            break;
        }
        case 1: { // Enc 2: BPM
            if (!sequencer_->isExternalClockEnabled()) {
                int tempo = sequencer_->getTempo() + ticks;
                if (tempo < 10) tempo = 10;
                if (tempo > 255) tempo = 255;
                sequencer_->setTempo((float) tempo);
                refresh(19, 19);
            }
            break;
        }
        case 3: { // Enc 4: NoteLen (1..64 steps)
            int steps = (int) sequencer_->getNoteSteps(instrument) + ticks;
            if (steps < 1) steps = 1;
            if (steps > 64) steps = 64;
            if (steps != (int) sequencer_->getNoteSteps(instrument)) {
                sequencer_->setNoteSteps(instrument, (uint8_t) steps);
                refreshInstrument(instrument);
            }
            break;
        }
        case 4: { // Enc 5: CCLen (0=Sync, 1..64; leaving Sync starts from NoteSteps +/- 1)
            int cur = (int) sequencer_->getMotionSteps(instrument);
            int base = (cur == 0) ? (int) sequencer_->getNoteSteps(instrument) : cur;
            int mSteps = base + ticks;
            if (mSteps < 0) mSteps = 0;
            if (mSteps > 64) mSteps = 64;
            if (mSteps != cur) {
                sequencer_->setMotionSteps(instrument, (uint8_t) mSteps);
                refreshInstrument(instrument);
            }
            break;
        }
        case 5: { // Enc 6: Transpose (-24..+24)
            int trp = (int) sequencer_->getTranspose(instrument) + ticks;
            if (trp < -24) trp = -24;
            if (trp > 24) trp = 24;
            if (trp != (int) sequencer_->getTranspose(instrument)) {
                sequencer_->setTranspose(instrument, (int16_t) trp);
                refreshInstrument(instrument);
            }
            break;
        }
    }
}

void FMDisplaySequencer::tempoClickPerf() {
    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        uint8_t mState = seqGetMotionVisualState(sequencer_, (uint8_t) i);
        if (mState != seqUi.motionStatusCache[i]) {
            seqUi.motionStatusCache[i] = mState;
            seqDrawMotionBadge(tft_, (uint8_t) i, mState);
        }
        uint8_t stepAct = sequencer_->isStepActivated(i) ? 1 : 0;
        if (stepAct != seqUi.activatedCache[i]) {
            seqUi.activatedCache[i] = stepAct;
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(X_PERF_NOTE, Y_START_SEQ + 9 + i * 27);
            tft_->setCharColor(stepAct ? COLOR_CYAN : COLOR_DARK_GRAY);
            tft_->printSmallChar((char) 127);
        }
    }

    if (synthState_->mixerState.levelMeterWhere_ == 2) {
        for (int timbre = 0; timbre < NUMBER_OF_TIMBRES; timbre++) {
            if (synthState_->mixerState.instrumentState_[timbre].numberOfVoices > 0) {
                float volume = getCompInstrumentVolume(timbre);
                float gr = getCompInstrumentGainReduction(timbre);
                if (gr > -0.1f) {
                    gr = 0.0f;
                }
                if (volume != seqUi.lastVolume[timbre] || gr != seqUi.lastGainReduction[timbre]) {
                    seqUi.lastVolume[timbre] = volume;
                    seqUi.lastGainReduction[timbre] = gr;
                    bool isCompressed = synthState_->mixerState.instrumentState_[timbre].compressorType > 0;
                    tft_->drawLevelMetter(X_PERF_NUM, Y_START_SEQ + 7 + timbre * 27 + 20, 230, 3, 5, volume, isCompressed, gr);
                }
            }
        }
    }
}
