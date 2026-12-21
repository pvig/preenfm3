/*
 * SeqScreenScene.cpp — Performance Scenes Screen (Global Modifiers + 4 Recall/Store Scenes S1..S4)
 */

#include "FMDisplaySequencerInternal.h"

static const char * const seqSyncNames[3] = {"Imm", "Beat", "Bar"};
static const char * const seqSpeedNames[SEQ_SPEED_COUNT] = {"/32", "/16", "/8", "/4", "/2", "x1", "x2"};

static void drawSceneBoxLabels(TftDisplay *tft) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(14,  Y_START_SEQ + 22); seqPrintSmallStr(tft, "Vel");
    tft->setCursorInPixel(88,  Y_START_SEQ + 22); seqPrintSmallStr(tft, "Speed");
    tft->setCursorInPixel(162, Y_START_SEQ + 22); seqPrintSmallStr(tft, "Trp");
    tft->setCursorInPixel(14,  Y_START_SEQ + 58); seqPrintSmallStr(tft, "Root");
    tft->setCursorInPixel(88,  Y_START_SEQ + 58); seqPrintSmallStr(tft, "Scale");
    tft->setCursorInPixel(162, Y_START_SEQ + 58); seqPrintSmallStr(tft, "Swing");
}

static void drawSceneValRootScale(TftDisplay *tft, Sequencer *seq) {
    uint8_t rt = seq->getScaleRoot() % 12;
    uint8_t st = seq->getScaleType();
    tft->fillArea(14, Y_START_SEQ + 70, 140, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(14, Y_START_SEQ + 70);
    tft->setCharColor(COLOR_YELLOW);
    tft->print(seqNoteNames[rt]);

    tft->setCursorInPixel(88, Y_START_SEQ + 70);
    tft->setCharColor(COLOR_YELLOW);
    if (st == 0 || st >= SEQ_SCALE_COUNT) {
        tft->print("Off");
    } else {
        tft->print(seqScaleNames[st]);
    }
}

static void drawSceneValTrp(TftDisplay *tft, Sequencer *seq) {
    int8_t trp = seq->getGlobalTranspose();
    tft->fillArea(162, Y_START_SEQ + 34, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(162, Y_START_SEQ + 34);
    tft->setCharColor(COLOR_YELLOW);
    if (trp > 0) tft->print('+');
    tft->print((int) trp);
}

static void drawSceneValSwing(TftDisplay *tft, Sequencer *seq) {
    uint8_t swg = seq->getGlobalSwing();
    tft->fillArea(162, Y_START_SEQ + 70, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(162, Y_START_SEQ + 70);
    tft->setCharColor(COLOR_YELLOW);
    tft->print((int) swg);
    tft->print('%');
}

static void drawSceneValVel(TftDisplay *tft, Sequencer *seq) {
    uint8_t vel = seq->getGlobalVelPct();
    tft->fillArea(14, Y_START_SEQ + 34, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(14, Y_START_SEQ + 34);
    tft->setCharColor(COLOR_YELLOW);
    tft->print((int) vel);
    tft->print('%');
}

static void drawSceneValSpeed(TftDisplay *tft, Sequencer *seq) {
    uint8_t rat = seq->getGlobalTempoRatio();
    tft->fillArea(88, Y_START_SEQ + 34, 66, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(88, Y_START_SEQ + 34);
    tft->setCharColor(COLOR_YELLOW);
    tft->print(seqSpeedNames[rat < SEQ_SPEED_COUNT ? rat : SEQ_SPEED_NORMAL]);
}

static void drawSceneCard(TftDisplay *tft, Sequencer *seq, SynthState *synthState, uint8_t idx) {
    int x = 6 + (int) idx * 58;
    int y = Y_START_SEQ + 98;
    bool valid = seq->isSceneValid(idx);
    bool isAct = (seq->getActiveScene() == idx);
    bool isPend = (seq->getPendingScene() == idx);

    tft->fillArea(x, y, 54, 64, COLOR_BLACK);
    TFT_COLOR hdrBg = isPend ? COLOR_CYAN : (isAct ? COLOR_DARK_YELLOW : (valid ? COLOR_DARK_GRAY : COLOR_BLACK));
    TFT_COLOR hdrFg = isPend ? COLOR_BLACK : (isAct ? COLOR_WHITE : (valid ? COLOR_LIGHT_GRAY : COLOR_GRAY));
    tft->fillArea(x, y, 54, 13, hdrBg);
    if (isAct && !isPend) {
        tft->fillArea(x, y + 12, 54, 2, COLOR_YELLOW);
    }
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
        tft->setCharColor(COLOR_GOLD);
        seqPrintSmallStr(tft, seqScaleNames[st]);
    }

    // Line 2: Transpose + Speed
    tft->setCursorInPixel(x + 3, y + 30);
    tft->setCharColor(trp == 0 ? COLOR_GRAY : COLOR_YELLOW);
    if (trp > 0) tft->printSmallChar('+');
    seqPrintSmallInt(tft, (int) trp);
    if (rat != SEQ_SPEED_NORMAL) {
        tft->setCursorInPixel(x + 30, y + 30);
        tft->setCharColor(COLOR_GOLD);
        seqPrintSmallStr(tft, seqSpeedNames[rat < SEQ_SPEED_COUNT ? rat : SEQ_SPEED_NORMAL]);
    }

    // Line 3: Swing or Vel%
    tft->setCursorInPixel(x + 3, y + 43);
    if (vel != 100u) {
        tft->setCharColor(vel < 100u ? COLOR_GOLD : COLOR_YELLOW);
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
            tft_->fillArea(6, Y_START_SEQ + 16, 228, 1, COLOR_GRAY);
            tft_->fillArea(6, Y_START_SEQ + 93, 228, 1, COLOR_DARK_YELLOW);
            for (int i = 1; i < SEQ_SCENE_COUNT; ++i) {
                int dx = 4 + i * 58;
                for (int dy = 0; dy < 64; dy += 6) {
                    tft_->fillArea(dx, Y_START_SEQ + 98 + dy, 1, 3, COLOR_GRAY);
                }
            }
            drawSceneBoxLabels(tft_);
            break;
        case 15: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 13, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 4);
            if (sequencer_->isFillActive()) {
                tft_->setCharColor(COLOR_CYAN);
                seqPrintSmallStr(tft_, "FILL! ");
            } else {
                tft_->setCharColor(COLOR_YELLOW);
                seqPrintSmallStr(tft_, "SCENES");
            }
            tft_->setCursorInPixel(62, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_GOLD);
            seqPrintSmallStr(tft_, "Sync:");
            seqPrintSmallStr(tft_, seqSyncNames[sequencer_->getSceneSyncMode()]);
            tft_->setCursorInPixel(146, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "H1:Fill");
            seqUi.fillActiveCache = sequencer_->isFillActive() ? 1u : 0u;
            break;
        }
        case 14:
            drawSceneValVel(tft_, sequencer_);
            drawSceneValSpeed(tft_, sequencer_);
            drawSceneValTrp(tft_, sequencer_);
            break;
        case 13:
            drawSceneValRootScale(tft_, sequencer_);
            drawSceneValSwing(tft_, sequencer_);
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
        case 0: { // Enc 1: Global Velocity % (25..150% in 5% steps)
            int vel = (int) sequencer_->getGlobalVelPct() + (ticks > 0 ? 5 : -5);
            if (vel < 25) vel = 25;
            if (vel > 150) vel = 150;
            if (vel != (int) sequencer_->getGlobalVelPct()) {
                sequencer_->setGlobalVelPct((uint8_t) vel);
                drawSceneValVel(tft_, sequencer_);
            }
            break;
        }
        case 1: { // Enc 2: Global Speed Ratio (/8, /4, /2, x1, x2)
            int rat = (int) sequencer_->getGlobalTempoRatio() + (ticks > 0 ? 1 : -1);
            if (rat < 0) rat = 0;
            if (rat >= SEQ_SPEED_COUNT) rat = SEQ_SPEED_COUNT - 1;
            if (rat != (int) sequencer_->getGlobalTempoRatio()) {
                sequencer_->setGlobalTempoRatio((uint8_t) rat);
                drawSceneValSpeed(tft_, sequencer_);
            }
            break;
        }
        case 2: { // Enc 3: Global Transpose (-24..+24) — aligned with Perf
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
        case 3: { // Enc 4: Global Scale Root — aligned with Perf
            int root = ((int) sequencer_->getScaleRoot() + (ticks > 0 ? 1 : -1) + 12) % 12;
            sequencer_->setScaleRoot((uint8_t) root);
            drawSceneValRootScale(tft_, sequencer_);
            seqDrawHeaderScale(tft_, sequencer_);
            break;
        }
        case 4: { // Enc 5: Global Scale Type — aligned with Perf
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
        case 5: { // Enc 6: Global Swing (50..75%) — aligned with Perf
            int swg = (int) sequencer_->getGlobalSwing() + ticks;
            if (swg < 50) swg = 50;
            if (swg > 75) swg = 75;
            if (swg != (int) sequencer_->getGlobalSwing()) {
                sequencer_->setGlobalSwing((uint8_t) swg);
                drawSceneValSwing(tft_, sequencer_);
                seqDrawHeaderScale(tft_, sequencer_);
            }
            break;
        }
    }
}

void FMDisplaySequencer::buttonPressedScene(int button) {
    if (button == BUTTON_PFM3_1) {
        enterScreen(SEQ_MODE_NORMAL);
        return;
    }
    if (button == BUTTON_PFM3_MENU) {
        uint8_t nextSync = (uint8_t) ((sequencer_->getSceneSyncMode() + 1u) % 3u);
        sequencer_->setSceneSyncMode(nextSync);
        refresh(15, 15);
        return;
    }
    if (button >= BUTTON_PFM3_2 && button <= BUTTON_PFM3_5) {
        uint8_t scIdx = (uint8_t) (button - BUTTON_PFM3_2);
        sequencer_->recallScene(scIdx);
        syncSeqTheme(0, false);
        seqDrawHeaderScale(tft_, sequencer_);
        refresh(14, 2);
        return;
    }
    if (button == BUTTON_PFM3_6) {
        if (sequencer_->isRunning()) {
            sequencer_->stop();
        } else {
            sequencer_->start();
        }
        refreshPlayButton();
        refresh(17, 17);
    }
}

void FMDisplaySequencer::tempoClickScene() {
    uint16_t chdSig = sequencer_->getLiveChordSignature();
    if (chdSig != seqUi.liveChordSigCache) {
        seqUi.liveChordSigCache = chdSig;
        seqDrawHeaderScale(tft_, sequencer_);
    }
    uint8_t act = sequencer_->getActiveScene();
    uint8_t pend = sequencer_->getPendingScene();
    uint8_t fill = sequencer_->isFillActive() ? 1u : 0u;
    if (act != seqUi.activeSceneCache || pend != seqUi.pendingSceneCache) {
        seqUi.activeSceneCache = act;
        seqUi.pendingSceneCache = pend;
        seqUi.fillActiveCache = fill;
        syncSeqTheme(0, false);
        seqDrawHeaderScale(tft_, sequencer_);
        refresh(15, 2);
    } else if (fill != seqUi.fillActiveCache) {
        seqUi.fillActiveCache = fill;
        syncSeqTheme(0, false);
        refresh(15, 15);
        refresh(6, 6);
    }
}
