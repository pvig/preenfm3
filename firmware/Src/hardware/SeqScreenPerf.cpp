/*
 * SeqScreenPerf.cpp — Clean 6-track Performance overview, Track Detail (6-box), & Quick Mute 1..6
 */

#include "FMDisplaySequencerInternal.h"

#define X_TRK_C1   14
#define X_TRK_C2   88
#define X_TRK_C3   162
#define Y_TRK_R1L  (Y_START_SEQ + 35)
#define Y_TRK_R1V  (Y_START_SEQ + 50)
#define Y_TRK_R2L  (Y_START_SEQ + 97)
#define Y_TRK_R2V  (Y_START_SEQ + 112)

static void drawTrackBoxLabels(TftDisplay *tft) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(X_TRK_C1, Y_TRK_R1L); seqPrintSmallStr(tft, "NLen");
    tft->setCursorInPixel(X_TRK_C2, Y_TRK_R1L); seqPrintSmallStr(tft, "NDiv");
    tft->setCursorInPixel(X_TRK_C3, Y_TRK_R1L); seqPrintSmallStr(tft, "KTrp");
    tft->setCursorInPixel(X_TRK_C1, Y_TRK_R2L); seqPrintSmallStr(tft, "CCLen");
    tft->setCursorInPixel(X_TRK_C2, Y_TRK_R2L); seqPrintSmallStr(tft, "Harm");
    tft->setCursorInPixel(X_TRK_C3, Y_TRK_R2L); seqPrintSmallStr(tft, "Scn");
}

static void drawTrackValNLen(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(X_TRK_C1, Y_TRK_R1V, 56, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(X_TRK_C1, Y_TRK_R1V);
    tft->setCharColor(COLOR_WHITE);
    tft->print((int) seq->getNoteSteps(instrument));
}

static void drawTrackValNDiv(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(X_TRK_C2, Y_TRK_R1V, 56, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(X_TRK_C2, Y_TRK_R1V);
    tft->setCharColor(COLOR_GREEN);
    tft->print('/');
    tft->print((int) seq->getNoteClockDiv(instrument));
}

static void drawTrackValKTrp(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(X_TRK_C3, Y_TRK_R1V, 64, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    uint8_t kMode = seq->getKeyMode((uint8_t) instrument);
    tft->setCursorInPixel(X_TRK_C3, Y_TRK_R1V);
    if (kMode == SEQ_KEY_TRP) {
        int8_t trp = seq->getTranspose((uint8_t) instrument);
        tft->setCharColor(COLOR_CYAN);
        tft->print("Trp");
        if (trp != 0) {
            tft->setCharColor(COLOR_YELLOW);
            tft->setCursorInPixel(X_TRK_C3 + 36, Y_TRK_R1V + 4);
            if (trp > 0) tft->printSmallChar('+');
            seqPrintSmallInt(tft, (int) trp);
        }
    } else if (kMode == SEQ_KEY_CHD || kMode == SEQ_KEY_CHD_PLAY) {
        tft->setCharColor(kMode == SEQ_KEY_CHD_PLAY ? COLOR_YELLOW : COLOR_GOLD);
        tft->print(kMode == SEQ_KEY_CHD_PLAY ? "Chd+" : "Chd");
        if (seq->isLiveChordActive()) {
            uint8_t r = seq->getActiveHarmonicRoot();
            if (r < 12u) {
                tft->setCharColor(COLOR_CYAN);
                tft->setCursorInPixel(X_TRK_C3 + 46, Y_TRK_R1V + 4);
                seqPrintSmallStr(tft, seqNoteNames[r]);
            }
        }
    } else {
        tft->setCharColor(COLOR_GRAY);
        tft->print("Off");
    }
}

static void drawTrackValCCLen(TftDisplay *tft, Sequencer *seq, int instrument) {
    tft->fillArea(X_TRK_C1, Y_TRK_R2V, 56, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    uint8_t mSteps = seq->getMotionSteps(instrument);
    tft->setCursorInPixel(X_TRK_C1, Y_TRK_R2V);
    if (mSteps == 0) {
        tft->setCharColor(COLOR_GRAY);
        tft->print("Sync");
    } else {
        tft->setCharColor(COLOR_CYAN);
        tft->print((int) mSteps);
    }
}

static const char* const perfEvolveShort[SEQ_EVO_COUNT] = {
    "", "D1", "D2", "D4", "D8", "O1", "O2", "O4", "O8"
};

static void drawTrackHarmRoot(TftDisplay *tft, Sequencer *seq) {
    uint8_t r = seq->getActiveHarmonicRoot();
    seqUi.harmRootCache = r;
    tft->fillArea(X_TRK_C2 + 37, Y_TRK_R2V, 24, 20, COLOR_BLACK);
    if (r < 12u) {
        tft->setCharBackgroundColor(COLOR_BLACK);
        tft->setCharColor(COLOR_YELLOW);
        tft->setCursorInPixel(X_TRK_C2 + 38, Y_TRK_R2V + 4);
        seqPrintSmallStr(tft, seqNoteNames[r]);
    }
}

static void drawTrackValHarm(TftDisplay *tft, Sequencer *seq, int instrument) {
    uint8_t mode = seq->getTrackHarmMode((uint8_t) instrument);
    tft->fillArea(X_TRK_C2, Y_TRK_R2V, 64, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(X_TRK_C2, Y_TRK_R2V);
    if (mode == SEQ_HARM_CHORD) {
        bool valid = (seq->isLiveChordActive() || seq->getHarmonicGrid().valid != 0u);
        tft->setCharColor(seq->isLiveChordActive() ? COLOR_CYAN : (valid ? COLOR_GOLD : COLOR_GRAY));
        tft->print("Chd");
        if (valid) {
            drawTrackHarmRoot(tft, seq);
        } else {
            seqUi.harmRootCache = 0xFFu;
        }
    } else if (mode == SEQ_HARM_SCALE) {
        seqUi.harmRootCache = 0xFFu;
        tft->setCharColor(COLOR_CYAN);
        tft->print("Scl");
    } else {
        seqUi.harmRootCache = 0xFFu;
        tft->setCharColor(COLOR_GRAY);
        tft->print("Off");
    }
}

static void drawTrackValScn(TftDisplay *tft, Sequencer *seq, int instrument) {
    bool follow = seq->isTrackSceneFollow((uint8_t) instrument);
    tft->fillArea(X_TRK_C3, Y_TRK_R2V, 64, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(X_TRK_C3, Y_TRK_R2V);
    tft->setCharColor(follow ? COLOR_CYAN : COLOR_GRAY);
    tft->print(follow ? "On" : "Off");
}

void FMDisplaySequencer::refreshPerfScreenByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        switch (refreshStatus) {
            case 16:
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
                tft_->fillArea(10, Y_START_SEQ + 22, 220, 1, COLOR_YELLOW);
                tft_->fillArea(X_TRK_C1, Y_START_SEQ + 84, 212, 1, COLOR_DARK_YELLOW);
                tft_->fillArea(X_TRK_C1, Y_START_SEQ + 144, 212, 1, COLOR_DARK_YELLOW);
                drawTrackBoxLabels(tft_);
                break;
            case 15: {
                // Header: "Seq 1A ->Ch1" + timbre name
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 18, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_YELLOW);
                tft_->setCursorInPixel(X_TRK_C1, Y_START_SEQ + 6);
                seqPrintSmallStr(tft_, "Seq ");
                seqPrintSmallInt(tft_, instrument + 1);
                {
                    uint8_t seqId = sequencer_->getInstrumentStepSeq(instrument);
                    if (seqId < SEQ_TRACK_SEQ_COUNT && (seqId % NUMBER_OF_TIMBRES) == (uint8_t) instrument) {
                        tft_->setCharColor(COLOR_CYAN);
                        tft_->printSmallChar((char) ('A' + (seqId / NUMBER_OF_TIMBRES)));
                    } else {
                        tft_->setCharColor(COLOR_CYAN);
                        seqPrintSmallStr(tft_, ":P");
                        int p = (int) seqId + 1;
                        if (p < 10) tft_->printSmallChar('0');
                        seqPrintSmallInt(tft_, p);
                    }
                }

                uint8_t srcCh = synthState_->mixerState.instrumentState_[instrument].midiChannel;
                tft_->setCursorInPixel(74, Y_START_SEQ + 6);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "->");
                seqPrintMidiChannel(tft_, srcCh, false);

                tft_->setCursorInPixel(138, Y_START_SEQ + 6);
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
                tft_->fillArea(X_TRK_C1, Y_START_SEQ + 148, 212, 14, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);

                bool stepAct = sequencer_->isStepActivated(instrument);
                tft_->setCursorInPixel(X_TRK_C1, Y_START_SEQ + 151);
                tft_->setCharColor(stepAct ? COLOR_GOLD : COLOR_DARK_GRAY);
                tft_->printSmallChar((char) 127);

                uint8_t mState = seqGetMotionVisualState(sequencer_, (uint8_t) instrument);
                tft_->setCursorInPixel(X_TRK_C1 + 12, Y_START_SEQ + 151);
                tft_->setCharColor(mState == 2 ? COLOR_RED : (mState == 1 ? COLOR_CYAN : COLOR_DARK_GRAY));
                seqPrintSmallStr(tft_, "CC");

                tft_->setCursorInPixel(X_TRK_C1 + 38, Y_START_SEQ + 151);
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

                uint8_t evoMode = sequencer_->getTrackEvolveMode((uint8_t) instrument);
                if (evoMode != SEQ_EVO_OFF && evoMode < SEQ_EVO_COUNT) {
                    tft_->setCursorInPixel(112, Y_START_SEQ + 151);
                    tft_->setCharColor(evoMode >= SEQ_EVO_ORBIT_1B ? COLOR_GOLD : COLOR_CYAN);
                    seqPrintSmallStr(tft_, "EVO:");
                    seqPrintSmallStr(tft_, perfEvolveShort[evoMode]);
                }

                tft_->setCursorInPixel(177, Y_START_SEQ + 151);
                tft_->setCharColor(COLOR_YELLOW);
                seqPrintSmallStr(tft_, "B1:Ovw ");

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
                tft_->setCharColor(stepAct ? COLOR_GOLD : COLOR_DARK_GRAY);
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
            tft_->setCursorInPixel(X_PERF_NAME, yRow + 2);
            seqPrintPerfName(tft_, synthState_->getTimbreName(inst));

            {
                bool rec = sequencer_->isRecording(inst);
                bool muted = sequencer_->isMuted(inst);
                TFT_COLOR discCol = rec ? COLOR_RED : COLOR_BLACK;
                TFT_COLOR iconCol = rec ? (muted ? COLOR_BLACK : COLOR_WHITE) : (muted ? COLOR_GRAY : COLOR_GREEN);
                seqDrawPerfStateDisc(tft_, yRow, discCol, iconCol);
            }

            // Discreet track status tag (KTrp/Conductor > EVO > Chd) in X_PERF_KTRP slot
            tft_->fillArea(X_PERF_KTRP, yRow, 29, 16, COLOR_BLACK);
            uint8_t kMode = sequencer_->getKeyMode(inst);
            if (kMode == SEQ_KEY_TRP) {
                tft_->setCursorInPixel(X_PERF_KTRP, yRow + 2);
                tft_->setCharColor(COLOR_CYAN);
                tft_->printSmallChar('K');
                int8_t trp = sequencer_->getTranspose(inst);
                if (trp != 0) {
                    tft_->setCharColor(COLOR_YELLOW);
                    if (trp > 0) tft_->printSmallChar('+');
                    seqPrintSmallInt(tft_, (int) trp);
                }
            } else if (kMode == SEQ_KEY_CHD || kMode == SEQ_KEY_CHD_PLAY) {
                tft_->setCursorInPixel(X_PERF_KTRP + 1, yRow + 2);
                tft_->setCharColor(kMode == SEQ_KEY_CHD_PLAY ? COLOR_YELLOW : COLOR_GOLD);
                seqPrintSmallStr(tft_, kMode == SEQ_KEY_CHD_PLAY ? "Chd+" : "Chd");
            } else {
                uint8_t evoMode = sequencer_->getTrackEvolveMode(inst);
                if (evoMode != SEQ_EVO_OFF && evoMode < SEQ_EVO_COUNT) {
                    tft_->setCursorInPixel(X_PERF_KTRP + 4, yRow + 2);
                    tft_->setCharColor(evoMode >= SEQ_EVO_ORBIT_1B ? COLOR_GOLD : COLOR_CYAN);
                    seqPrintSmallStr(tft_, perfEvolveShort[evoMode]);
                } else if (sequencer_->getTrackHarmMode(inst) == SEQ_HARM_CHORD
                           && (sequencer_->isLiveChordActive() || sequencer_->getHarmonicGrid().valid != 0u)) {
                    tft_->setCursorInPixel(X_PERF_KTRP + 2, yRow + 2);
                    tft_->setCharColor(sequencer_->isLiveChordActive() ? COLOR_CYAN : COLOR_GOLD);
                    seqPrintSmallStr(tft_, "Chd");
                }
            }

            uint8_t mState = seqGetMotionVisualState(sequencer_, inst);
            seqUi.motionStatusCache[inst] = mState;
            seqDrawMotionBadge(tft_, inst, mState);
            seqUi.phaseBarCache[inst] = 0xFFu;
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
    (void) instrument;
    (void) show;
    // External MIDI note activity is already shown in the top-right banner;
    // avoid expensive disc redraws here. Seq note activity blinks the ♪ glyph in tempoClickPerf().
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
            case 2: { // Enc 3: KTrp (Off / Trp / Chd / Chd+ Live Chord Conductor)
                int cur = (int) sequencer_->getKeyMode((uint8_t) instrument);
                int next = cur + ((ticks > 0) ? 1 : -1);
                if (next < 0) next = 0;
                if (next >= SEQ_KEY_COUNT) next = SEQ_KEY_COUNT - 1;
                if (next != cur) {
                    sequencer_->setKeyMode((uint8_t) instrument, (uint8_t) next);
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
            case 4: { // Enc 5: Harmony mode (Off / Scl / Chd — live Chord-Follow via shared HarmonicGrid)
                int cur = (int) sequencer_->getTrackHarmMode((uint8_t) instrument);
                int next = cur + ((ticks > 0) ? 1 : -1);
                if (next < 0) next = 0;
                if (next >= SEQ_HARM_COUNT) next = SEQ_HARM_COUNT - 1;
                if (next != cur) {
                    if (next == SEQ_HARM_CHORD) {
                        sequencer_->ensureHarmonicGridFromTracks();
                    }
                    sequencer_->setTrackHarmMode((uint8_t) instrument, (uint8_t) next);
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
                seqDrawHeaderScale(tft_, sequencer_);
            }
            break;
        }
    }
}

void FMDisplaySequencer::tempoClickPerf() {
    uint16_t chdSig = sequencer_->getLiveChordSignature();
    if (chdSig != seqUi.liveChordSigCache) {
        seqUi.liveChordSigCache = chdSig;
        seqDrawHeaderScale(tft_, sequencer_);
    }
    uint8_t mp = sequencer_->getMutePendingMask();
    if (mp != seqUi.mutePendingCache) {
        seqUi.mutePendingCache = mp;
        if (seqMode_ == SEQ_MODE_MUTE) {
            refresh(14, 0);
        } else if (seqMode_ == SEQ_MODE_NORMAL && !seqUi.viewingTrack) {
            refresh(14, 9);
        }
    }
    if (seqMode_ == SEQ_MODE_NORMAL) {
        uint8_t br = sequencer_->isBarResyncPending() ? 1u : 0u;
        if (br != seqUi.barResyncCache) {
            seqUi.barResyncCache = br;
            refresh(2, 2);
        }
    }
    if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        int curInst = synthState_->getCurrentTimbre();
        bool showHarm = (sequencer_->getTrackHarmMode((uint8_t) curInst) == SEQ_HARM_CHORD);
        bool showCond = (sequencer_->getKeyMode((uint8_t) curInst) >= SEQ_KEY_CHD);
        if (showHarm || showCond) {
            uint8_t liveRoot = sequencer_->getActiveHarmonicRoot();
            if (liveRoot != seqUi.harmRootCache) {
                if (showHarm) {
                    drawTrackValHarm(tft_, sequencer_, curInst);
                } else {
                    seqUi.harmRootCache = liveRoot;
                }
                if (showCond) {
                    drawTrackValKTrp(tft_, sequencer_, curInst);
                }
            }
        }
        return;
    }

    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        uint8_t mState = seqGetMotionVisualState(sequencer_, (uint8_t) i);
        if (mState != seqUi.motionStatusCache[i]) {
            seqUi.motionStatusCache[i] = mState;
            seqDrawMotionBadge(tft_, (uint8_t) i, mState);
        }
        uint8_t noteState = sequencer_->isStepActivated(i)
            ? (sequencer_->isTrackSounding((uint8_t) i) ? 2u : 1u) : 0u;
        if (noteState != seqUi.activatedCache[i]) {
            seqUi.activatedCache[i] = noteState;
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(X_PERF_NOTE, Y_START_SEQ + 9 + i * 27);
            tft_->setCharColor(noteState == 2u ? COLOR_YELLOW : (noteState == 1u ? COLOR_GOLD : COLOR_DARK_GRAY));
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
    } else {
        // Lightweight 2px polymetric loop phase bar under each track row
        int curInst = synthState_->getCurrentTimbre();
        for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
            bool active = sequencer_->isStepActivated(i) || sequencer_->isSeqActivated((uint8_t) i);
            uint8_t fillW = 0u;
            if (active && sequencer_->isRunning()) {
                fillW = sequencer_->getTrackPhaseWidth((uint8_t) i, 228u);
            }
            uint8_t prev = seqUi.phaseBarCache[i];
            if (prev == 0xFFu || fillW < prev || (uint8_t) (fillW - prev) >= 2u) {
                int by = Y_START_SEQ + 7 + i * 27 + 21;
                if (prev == 0xFFu || fillW < prev) {
                    tft_->fillArea(X_PERF_NUM, by, 228, 2, COLOR_DARK_GRAY);
                }
                if (fillW > 0u) {
                    tft_->fillArea(X_PERF_NUM, by, fillW, 2,
                        (i == curInst) ? COLOR_YELLOW : (sequencer_->isMuted(i) ? COLOR_GRAY : COLOR_GOLD));
                }
                seqUi.phaseBarCache[i] = fillW;
            }
        }
    }
}
