/*
 * SeqScreenPerf.cpp — Clean 6-track Performance overview, Track Detail (6-box), & Quick Mute 1..6
 */

#include "FMDisplaySequencerInternal.h"

static void drawTrackBoxLabels(TftDisplay *tft) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(6,   Y_START_SEQ + 32); seqPrintSmallStr(tft, "NLen");
    tft->setCursorInPixel(86,  Y_START_SEQ + 32); seqPrintSmallStr(tft, "NDiv");
    tft->setCursorInPixel(166, Y_START_SEQ + 32); seqPrintSmallStr(tft, "KTrp");
    tft->setCursorInPixel(6,   Y_START_SEQ + 90); seqPrintSmallStr(tft, "CCLen");
    tft->setCursorInPixel(86,  Y_START_SEQ + 90); seqPrintSmallStr(tft, "Harm");
    tft->setCursorInPixel(166, Y_START_SEQ + 90); seqPrintSmallStr(tft, "Scn");
}

static void drawTrackValNLen(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(6, Y_START_SEQ + 46, 56, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(6, Y_START_SEQ + 46);
    tft->setCharColor(COLOR_WHITE);
    tft->print((int) seq->getNoteSteps(instrument));
}

static void drawTrackValNDiv(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(86, Y_START_SEQ + 46, 56, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(86, Y_START_SEQ + 46);
    tft->setCharColor(COLOR_GREEN);
    tft->print('/');
    tft->print((int) seq->getNoteClockDiv(instrument));
}

static void drawTrackValKTrp(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(166, Y_START_SEQ + 46, 68, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    bool kTrp = seq->isKeyTranspose((uint8_t) instrument);
    int8_t trp = seq->getTranspose((uint8_t) instrument);
    tft->setCursorInPixel(166, Y_START_SEQ + 46);
    if (kTrp) {
        tft->setCharColor(COLOR_CYAN);
        tft->print("On");
        if (trp != 0) {
            tft->setCharColor(COLOR_YELLOW);
            tft->setCursorInPixel(194, Y_START_SEQ + 50);
            if (trp > 0) tft->printSmallChar('+');
            seqPrintSmallInt(tft, (int) trp);
        }
    } else {
        tft->setCharColor(COLOR_GRAY);
        tft->print("Off");
    }
}

static void drawTrackValCCLen(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(6, Y_START_SEQ + 104, 56, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    uint8_t mSteps = seq->getMotionSteps(instrument);
    tft->setCursorInPixel(6, Y_START_SEQ + 104);
    if (mSteps == 0) {
        tft->setCharColor(COLOR_GRAY);
        tft->print("Sync");
    } else {
        tft->setCharColor(COLOR_CYAN);
        tft->print((int) mSteps);
    }
}

static void drawTrackValHarm(TftDisplay *tft, Sequencer *seq, int instrument) {
    bool follow = seq->isTrackHarmFollow((uint8_t) instrument);
    tft->fillArea(86, Y_START_SEQ + 104, 68, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(86, Y_START_SEQ + 104);
    tft->setCharColor(follow ? COLOR_CYAN : COLOR_GRAY);
    tft->print(follow ? "On" : "Off");
}

static void drawTrackValScn(TftDisplay *tft, Sequencer *seq, int instrument) {
    bool follow = seq->isTrackSceneFollow((uint8_t) instrument);
    tft->fillArea(166, Y_START_SEQ + 104, 68, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(166, Y_START_SEQ + 104);
    tft->setCharColor(follow ? COLOR_CYAN : COLOR_GRAY);
    tft->print(follow ? "On" : "Off");
}

void FMDisplaySequencer::refreshPerfScreenByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        switch (refreshStatus) {
            case 16:
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
                tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, COLOR_DARK_YELLOW);
                drawTrackBoxLabels(tft_);
                break;
            case 15: {
                // Header: "Seq 1 ->Ch1" + timbre name
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_YELLOW);
                tft_->setCursorInPixel(6, Y_START_SEQ + 4);
                seqPrintSmallStr(tft_, "Seq ");
                seqPrintSmallInt(tft_, instrument + 1);

                uint8_t srcCh = synthState_->mixerState.instrumentState_[instrument].midiChannel;
                tft_->setCursorInPixel(44, Y_START_SEQ + 4);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "->");
                seqPrintMidiChannel(tft_, srcCh, false);

                tft_->setCursorInPixel(126, Y_START_SEQ + 4);
                tft_->setCharColor(COLOR_WHITE);
                const char *tName = synthState_->getTimbreName(instrument);
                for (int c = 0; c < 12 && tName[c] != '\0'; c++) {
                    tft_->printSmallChar(tName[c]);
                }
                break;
            }
            case 14:
                drawTrackValNLen(tft_, sequencer_, instrument);
                drawTrackValNDiv(tft_, sequencer_, instrument);
                drawTrackValKTrp(tft_, sequencer_, instrument);
                break;
            case 13:
                drawTrackValCCLen(tft_, sequencer_, instrument);
                drawTrackValHarm(tft_, sequencer_, instrument);
                drawTrackValScn(tft_, sequencer_, instrument);
                break;
            case 12: {
                // Bottom status strip
                tft_->fillArea(6, Y_START_SEQ + 148, 228, 14, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);

                bool stepAct = sequencer_->isStepActivated(instrument);
                tft_->setCursorInPixel(6, Y_START_SEQ + 150);
                tft_->setCharColor(stepAct ? COLOR_CYAN : COLOR_DARK_GRAY);
                tft_->printSmallChar((char) 127);

                uint8_t mState = seqGetMotionVisualState(sequencer_, (uint8_t) instrument);
                tft_->setCursorInPixel(18, Y_START_SEQ + 150);
                tft_->setCharColor(mState == 2 ? COLOR_RED : (mState == 1 ? COLOR_CYAN : COLOR_DARK_GRAY));
                seqPrintSmallStr(tft_, "CC");

                tft_->setCursorInPixel(46, Y_START_SEQ + 150);
                if (sequencer_->isMuted(instrument)) {
                    tft_->setCharColor(COLOR_GRAY);
                    seqPrintSmallStr(tft_, "Muted");
                } else if (sequencer_->isRecording(instrument)) {
                    tft_->setCharColor(COLOR_RED);
                    seqPrintSmallStr(tft_, "RecCC");
                } else {
                    tft_->setCharColor(COLOR_GREEN);
                    seqPrintSmallStr(tft_, "Active");
                }

                tft_->setCursorInPixel(158, Y_START_SEQ + 150);
                tft_->setCharColor(COLOR_CYAN);
                seqPrintSmallStr(tft_, "B1:Scene");

                // Skip empty cases 11..9 when continuing to case 8 (clear hints) & 6 (B1)
                if (endRefreshStatus < 9) {
                    refreshStatus = 9;
                }
                break;
            }
            default:
                break;
        }

        if (refreshStatus == endRefreshStatus) {
            endRefreshStatus = 0;
            refreshStatus = 0;
        }
        return;
    }

    // Clean, airy 6-track Perf overview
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
            tft_->print(synthState_->getTimbreName(inst), 8);

            tft_->setCursorInPixel(X_PERF_REC, yRow);
            tft_->setCharColor(sequencer_->isRecording(inst) ? COLOR_RED : COLOR_GRAY);
            tft_->print((char) 145);

            tft_->setCursorInPixel(X_PERF_MUTE, yRow);
            tft_->setCharColor(sequencer_->isMuted(inst) ? COLOR_GRAY : COLOR_GREEN);
            tft_->print((char) 144);

            // Discreet KTrp indicator (only shown when Key Transpose is active on this track)
            tft_->fillArea(X_PERF_KTRP, yRow, 32, 16, COLOR_BLACK);
            if (sequencer_->isKeyTranspose(inst)) {
                tft_->setCursorInPixel(X_PERF_KTRP, yRow + 2);
                tft_->setCharColor(COLOR_CYAN);
                tft_->printSmallChar('K');
                int8_t trp = sequencer_->getTranspose(inst);
                if (trp != 0) {
                    tft_->setCharColor(COLOR_YELLOW);
                    if (trp > 0) tft_->printSmallChar('+');
                    seqPrintSmallInt(tft_, (int) trp);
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
    if (likely((seqMode_ == SEQ_MODE_NORMAL && !seqUi.viewingTrack) || seqMode_ == SEQ_MODE_MUTE)) {
        tft_->setCharBackgroundColor(COLOR_BLACK);
        tft_->setCursorInPixel(X_PERF_REC, Y_START_SEQ + 7 + instrument * 27);
        tft_->setCharColor(sequencer_->isRecording(instrument) ? COLOR_RED : COLOR_GRAY);
        tft_->print((char) (145 + (show ? 1 : 0)));
    }
}

void FMDisplaySequencer::encoderTurnedPerf(int instrument, int encoder, int ticks) {
    if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        // Track Detail (6-box page): direct delta redraws per cell (instant, 0 full-screen clears)
        switch (encoder) {
            case 0: { // Enc 1: NLen (1..64)
                int steps = (int) sequencer_->getNoteSteps(instrument) + ticks;
                if (steps < 1) steps = 1;
                if (steps > 64) steps = 64;
                if (steps != (int) sequencer_->getNoteSteps(instrument)) {
                    sequencer_->setNoteSteps(instrument, (uint8_t) steps);
                    drawTrackValNLen(tft_, sequencer_, instrument);
                }
                break;
            }
            case 1: { // Enc 2: NDiv (1..32)
                int div = (int) sequencer_->getNoteClockDiv(instrument) + (ticks > 0 ? 1 : -1);
                if (div < 1) div = 1;
                if (div > 32) div = 32;
                if (div != (int) sequencer_->getNoteClockDiv(instrument)) {
                    sequencer_->setNoteClockDiv(instrument, (uint8_t) div);
                    drawTrackValNDiv(tft_, sequencer_, instrument);
                }
                break;
            }
            case 2: { // Enc 3: KTrp (Off / On)
                bool cur = sequencer_->isKeyTranspose((uint8_t) instrument);
                bool next = (ticks > 0);
                if (cur != next) {
                    sequencer_->setKeyTranspose((uint8_t) instrument, next);
                    drawTrackValKTrp(tft_, sequencer_, instrument);
                }
                break;
            }
            case 3: { // Enc 4: CCLen (0=Sync, 1..64)
                int cur = (int) sequencer_->getMotionSteps(instrument);
                int base = (cur == 0) ? (int) sequencer_->getNoteSteps(instrument) : cur;
                int mSteps = base + ticks;
                if (mSteps < 0) mSteps = 0;
                if (mSteps > 64) mSteps = 64;
                if (mSteps != cur) {
                    sequencer_->setMotionSteps(instrument, (uint8_t) mSteps);
                    drawTrackValCCLen(tft_, sequencer_, instrument);
                }
                break;
            }
            case 4: { // Enc 5: Follow global Scale/Harmony (On / Off — disable for drums/perc)
                bool cur = sequencer_->isTrackHarmFollow((uint8_t) instrument);
                bool next = (ticks > 0);
                if (cur != next) {
                    sequencer_->setTrackHarmFollow((uint8_t) instrument, next);
                    drawTrackValHarm(tft_, sequencer_, instrument);
                }
                break;
            }
            case 5: { // Enc 6: Follow Scenes S1..S4 (On / Off — isolate live/drone tracks from scenes)
                bool cur = sequencer_->isTrackSceneFollow((uint8_t) instrument);
                bool next = (ticks > 0);
                if (cur != next) {
                    sequencer_->setTrackSceneFollow((uint8_t) instrument, next);
                    drawTrackValScn(tft_, sequencer_, instrument);
                }
                break;
            }
        }
        return;
    }

    // Perf overview (global transport + global scale)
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
        case 2: { // Enc 3: Global Transpose (-24..+24)
            int trp = (int) sequencer_->getGlobalTranspose() + ticks;
            if (trp < -24) trp = -24;
            if (trp > 24) trp = 24;
            if (trp != (int) sequencer_->getGlobalTranspose()) {
                sequencer_->setGlobalTranspose((int8_t) trp);
                refresh(19, 19);
            }
            break;
        }
        case 3: { // Enc 4: Global Scale Root (C..B)
            int root = ((int) sequencer_->getScaleRoot() + (ticks > 0 ? 1 : -1) + 12) % 12;
            sequencer_->setScaleRoot((uint8_t) root);
            refresh(19, 19);
            break;
        }
        case 4: { // Enc 5: Global Scale Type (Off, Maj, Min, Dor, Phr, Lyd, Mix, HMn, Pm, PM)
            int st = (int) sequencer_->getScaleType() + (ticks > 0 ? 1 : -1);
            if (st < 0) st = 0;
            if (st >= SEQ_SCALE_COUNT) st = SEQ_SCALE_COUNT - 1;
            if (st != (int) sequencer_->getScaleType()) {
                sequencer_->setScaleType((uint8_t) st);
                refresh(19, 19);
            }
            break;
        }
        case 5: { // Enc 6: Global Swing (50..75%)
            int swg = (int) sequencer_->getGlobalSwing() + ticks;
            if (swg < 50) swg = 50;
            if (swg > 75) swg = 75;
            if (swg != (int) sequencer_->getGlobalSwing()) {
                sequencer_->setGlobalSwing((uint8_t) swg);
            }
            break;
        }
    }
}

void FMDisplaySequencer::tempoClickPerf() {
    if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        return;
    }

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

// ---------------------------------------------------------------------------
// Performance Scenes Screen (Global Modifiers + 4 Recall/Store Scenes S1..S4)
// ---------------------------------------------------------------------------

static const char * const seqSyncNames[3] = {"Imm", "Beat", "Bar"};
static const char * const seqSpeedNames[SEQ_SPEED_COUNT] = {"/8", "/4", "/2", "x1", "x2"};

static void drawSceneBoxLabels(TftDisplay *tft) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(6,   Y_START_SEQ + 20); seqPrintSmallStr(tft, "Root");
    tft->setCursorInPixel(86,  Y_START_SEQ + 20); seqPrintSmallStr(tft, "Scale");
    tft->setCursorInPixel(166, Y_START_SEQ + 20); seqPrintSmallStr(tft, "Trp");
    tft->setCursorInPixel(6,   Y_START_SEQ + 56); seqPrintSmallStr(tft, "Swing");
    tft->setCursorInPixel(86,  Y_START_SEQ + 56); seqPrintSmallStr(tft, "Vel");
    tft->setCursorInPixel(166, Y_START_SEQ + 56); seqPrintSmallStr(tft, "Speed");
}

static void drawSceneValRootScale(TftDisplay *tft, Sequencer *seq) {
    uint8_t rt = seq->getScaleRoot() % 12;
    uint8_t st = seq->getScaleType();
    tft->fillArea(6, Y_START_SEQ + 32, 148, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(6, Y_START_SEQ + 32);
    tft->setCharColor(st == 0 ? COLOR_GRAY : COLOR_YELLOW);
    tft->print(seqNoteNames[rt]);

    tft->setCursorInPixel(86, Y_START_SEQ + 32);
    if (st == 0 || st >= SEQ_SCALE_COUNT) {
        tft->setCharColor(COLOR_GRAY);
        tft->print("Off");
    } else {
        tft->setCharColor(COLOR_CYAN);
        tft->print(seqScaleNames[st]);
    }
}

static void drawSceneValTrp(TftDisplay *tft, Sequencer *seq) {
    int8_t trp = seq->getGlobalTranspose();
    tft->fillArea(166, Y_START_SEQ + 32, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(166, Y_START_SEQ + 32);
    tft->setCharColor(trp == 0 ? COLOR_GRAY : COLOR_YELLOW);
    if (trp > 0) tft->print('+');
    tft->print((int) trp);
}

static void drawSceneValSwing(TftDisplay *tft, Sequencer *seq) {
    uint8_t swg = seq->getGlobalSwing();
    tft->fillArea(6, Y_START_SEQ + 68, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(6, Y_START_SEQ + 68);
    tft->setCharColor(swg == 50 ? COLOR_WHITE : COLOR_GREEN);
    tft->print((int) swg);
    tft->print('%');
}

static void drawSceneValVel(TftDisplay *tft, Sequencer *seq) {
    uint8_t vel = seq->getGlobalVelPct();
    tft->fillArea(86, Y_START_SEQ + 68, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(86, Y_START_SEQ + 68);
    tft->setCharColor(vel == 100 ? COLOR_WHITE : (vel < 100 ? COLOR_CYAN : COLOR_YELLOW));
    tft->print((int) vel);
    tft->print('%');
}

static void drawSceneValSpeed(TftDisplay *tft, Sequencer *seq) {
    uint8_t rat = seq->getGlobalTempoRatio();
    tft->fillArea(166, Y_START_SEQ + 68, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(166, Y_START_SEQ + 68);
    tft->setCharColor(rat == SEQ_SPEED_NORMAL ? COLOR_WHITE : COLOR_ORANGE);
    tft->print(seqSpeedNames[rat < SEQ_SPEED_COUNT ? rat : SEQ_SPEED_NORMAL]);
}

static void drawSceneCard(TftDisplay *tft, Sequencer *seq, SynthState *synthState, uint8_t idx) {
    int x = 6 + (int) idx * 58;
    int y = Y_START_SEQ + 98;
    bool valid = seq->isSceneValid(idx);
    bool isAct = (seq->getActiveScene() == idx);
    bool isPend = (seq->getPendingScene() == idx);

    tft->fillArea(x, y, 54, 64, COLOR_BLACK);
    TFT_COLOR hdrBg = isPend ? COLOR_CYAN : (isAct ? COLOR_YELLOW : (valid ? COLOR_DARK_GRAY : COLOR_BLACK));
    TFT_COLOR hdrFg = (isAct || isPend) ? COLOR_BLACK : (valid ? COLOR_WHITE : COLOR_GRAY);
    tft->fillArea(x, y, 54, 13, hdrBg);
    tft->setCharBackgroundColor(hdrBg);
    tft->setCharColor(hdrFg);
    tft->setCursorInPixel(x + 18, y + 2);
    tft->printSmallChar('S');
    seqPrintSmallInt(tft, (int) idx + 1);

    tft->setCharBackgroundColor(COLOR_BLACK);
    if (!valid) {
        tft->setCharColor(COLOR_DARK_GRAY);
        tft->setCursorInPixel(x + 14, y + 28);
        seqPrintSmallStr(tft, "---");
        return;
    }

    uint8_t scPacked, swg, vel, rat, mMask;
    int8_t trp;
    seq->getSceneParams(idx, scPacked, trp, swg, vel, rat, mMask);
    uint8_t rt = ((scPacked >> 4) & 0x0Fu) % 12u;
    uint8_t st = scPacked & 0x0Fu;

    // Line 1: Scale (e.g. "C Maj", "F#Min", "Off")
    tft->setCursorInPixel(x + 3, y + 17);
    if (st == 0 || st >= SEQ_SCALE_COUNT) {
        tft->setCharColor(COLOR_GRAY);
        seqPrintSmallStr(tft, "Off");
    } else {
        tft->setCharColor(COLOR_YELLOW);
        seqPrintSmallStr(tft, seqNoteNames[rt]);
        tft->setCharColor(COLOR_CYAN);
        seqPrintSmallStr(tft, seqScaleNames[st]);
    }

    // Line 2: Transpose + Speed
    tft->setCursorInPixel(x + 3, y + 30);
    tft->setCharColor(trp == 0 ? COLOR_GRAY : COLOR_YELLOW);
    if (trp > 0) tft->printSmallChar('+');
    seqPrintSmallInt(tft, (int) trp);
    if (rat != SEQ_SPEED_NORMAL) {
        tft->setCursorInPixel(x + 32, y + 30);
        tft->setCharColor(COLOR_ORANGE);
        seqPrintSmallStr(tft, seqSpeedNames[rat < SEQ_SPEED_COUNT ? rat : SEQ_SPEED_NORMAL]);
    }

    // Line 3: Swing or Vel%
    tft->setCursorInPixel(x + 3, y + 43);
    if (vel != 100u) {
        tft->setCharColor(vel < 100u ? COLOR_CYAN : COLOR_YELLOW);
        tft->printSmallChar('V');
        seqPrintSmallInt(tft, (int) vel);
    } else {
        tft->setCharColor(swg == 50 ? COLOR_GRAY : COLOR_GREEN);
        seqPrintSmallInt(tft, (int) swg);
        tft->printSmallChar('%');
    }

    // Bottom strip: 6 track active/mute indicators (blank if 0 voices or Scn:Off, gray if muted, green if active)
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (synthState->mixerState.instrumentState_[t].numberOfVoices == 0 || !seq->isTrackSceneFollow((uint8_t) t)) {
            continue;
        }
        bool isMuted = ((mMask & (1u << t)) != 0);
        tft->fillArea(x + 3 + t * 8, y + 57, 6, 4, isMuted ? COLOR_DARK_GRAY : COLOR_GREEN);
    }
}

void FMDisplaySequencer::refreshSceneScreenByStep(int &refreshStatus, int &endRefreshStatus) {
    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            tft_->fillArea(6, Y_START_SEQ + 16, 228, 1, COLOR_DARK_YELLOW);
            tft_->fillArea(6, Y_START_SEQ + 93, 228, 1, COLOR_DARK_GRAY);
            drawSceneBoxLabels(tft_);
            break;
        case 15: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 13, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_YELLOW);
            seqPrintSmallStr(tft_, "SCENES");
            tft_->setCursorInPixel(62, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_CYAN);
            seqPrintSmallStr(tft_, "Sync:");
            seqPrintSmallStr(tft_, seqSyncNames[sequencer_->getSceneSyncMode()]);
            tft_->setCursorInPixel(152, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Hold:Save");
            break;
        }
        case 14:
            drawSceneValRootScale(tft_, sequencer_);
            drawSceneValTrp(tft_, sequencer_);
            break;
        case 13:
            drawSceneValSwing(tft_, sequencer_);
            drawSceneValVel(tft_, sequencer_);
            drawSceneValSpeed(tft_, sequencer_);
            break;
        case 12:
            drawSceneCard(tft_, sequencer_, synthState_, 0);
            drawSceneCard(tft_, sequencer_, synthState_, 1);
            break;
        case 11:
            drawSceneCard(tft_, sequencer_, synthState_, 2);
            drawSceneCard(tft_, sequencer_, synthState_, 3);
            seqUi.activeSceneCache = sequencer_->getActiveScene();
            seqUi.pendingSceneCache = sequencer_->getPendingScene();
            if (endRefreshStatus < 9) {
                refreshStatus = 9;
            }
            break;
        default:
            break;
    }

    if (refreshStatus == endRefreshStatus) {
        endRefreshStatus = 0;
        refreshStatus = 0;
    }
}

void FMDisplaySequencer::encoderTurnedScene(int encoder, int ticks) {
    switch (encoder) {
        case 0: { // Enc 1: Global Scale Root
            int root = ((int) sequencer_->getScaleRoot() + (ticks > 0 ? 1 : -1) + 12) % 12;
            sequencer_->setScaleRoot((uint8_t) root);
            drawSceneValRootScale(tft_, sequencer_);
            seqDrawHeaderScale(tft_, sequencer_);
            break;
        }
        case 1: { // Enc 2: Global Scale Type
            int st = (int) sequencer_->getScaleType() + (ticks > 0 ? 1 : -1);
            if (st < 0) st = 0;
            if (st >= SEQ_SCALE_COUNT) st = SEQ_SCALE_COUNT - 1;
            if (st != (int) sequencer_->getScaleType()) {
                sequencer_->setScaleType((uint8_t) st);
                drawSceneValRootScale(tft_, sequencer_);
                seqDrawHeaderScale(tft_, sequencer_);
            }
            break;
        }
        case 2: { // Enc 3: Global Transpose (-24..+24)
            int trp = (int) sequencer_->getGlobalTranspose() + ticks;
            if (trp < -24) trp = -24;
            if (trp > 24) trp = 24;
            if (trp != (int) sequencer_->getGlobalTranspose()) {
                sequencer_->setGlobalTranspose((int8_t) trp);
                drawSceneValTrp(tft_, sequencer_);
                seqDrawHeaderScale(tft_, sequencer_);
            }
            break;
        }
        case 3: { // Enc 4: Global Swing (50..75%)
            int swg = (int) sequencer_->getGlobalSwing() + ticks;
            if (swg < 50) swg = 50;
            if (swg > 75) swg = 75;
            if (swg != (int) sequencer_->getGlobalSwing()) {
                sequencer_->setGlobalSwing((uint8_t) swg);
                drawSceneValSwing(tft_, sequencer_);
            }
            break;
        }
        case 4: { // Enc 5: Global Velocity % (25..150% in 5% steps)
            int vel = (int) sequencer_->getGlobalVelPct() + (ticks > 0 ? 5 : -5);
            if (vel < 25) vel = 25;
            if (vel > 150) vel = 150;
            if (vel != (int) sequencer_->getGlobalVelPct()) {
                sequencer_->setGlobalVelPct((uint8_t) vel);
                drawSceneValVel(tft_, sequencer_);
            }
            break;
        }
        case 5: { // Enc 6: Global Speed Ratio (/8, /4, /2, x1, x2)
            int rat = (int) sequencer_->getGlobalTempoRatio() + (ticks > 0 ? 1 : -1);
            if (rat < 0) rat = 0;
            if (rat >= SEQ_SPEED_COUNT) rat = SEQ_SPEED_COUNT - 1;
            if (rat != (int) sequencer_->getGlobalTempoRatio()) {
                sequencer_->setGlobalTempoRatio((uint8_t) rat);
                drawSceneValSpeed(tft_, sequencer_);
            }
            break;
        }
    }
}

void FMDisplaySequencer::tempoClickScene() {
    uint8_t act = sequencer_->getActiveScene();
    uint8_t pend = sequencer_->getPendingScene();
    if (act != seqUi.activeSceneCache || pend != seqUi.pendingSceneCache) {
        seqUi.activeSceneCache = act;
        seqUi.pendingSceneCache = pend;
        seqDrawHeaderScale(tft_, sequencer_);
        refresh(14, 3);
    }
}
