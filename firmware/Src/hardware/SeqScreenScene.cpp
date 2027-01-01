/*
 * SeqScreenScene.cpp — Performance Scenes Screen (Global Modifiers + 4 Recall/Store Scenes S1..S4)
 */

#include "FMDisplaySequencerInternal.h"

static const char * const seqSyncNames[3] = {"Imm", "Beat", "Bar"};
static const char * const seqSpeedNames[SEQ_SPEED_COUNT] = {"/32", "/16", "/8", "/4", "/2", "x1", "x2"};

static void drawSceneBoxLabels(TftDisplay *tft, uint8_t subPage) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    if (subPage == 0u) {
        tft->setCursorInPixel(14,  Y_START_SEQ + 22); seqPrintSmallStr(tft, "Scene");
        tft->setCursorInPixel(88,  Y_START_SEQ + 22); seqPrintSmallStr(tft, "Sync");
        tft->setCursorInPixel(162, Y_START_SEQ + 22); seqPrintSmallStr(tft, "Fill");
        tft->setCursorInPixel(14,  Y_START_SEQ + 58); seqPrintSmallStr(tft, "Vel");
        tft->setCursorInPixel(88,  Y_START_SEQ + 58); seqPrintSmallStr(tft, "Speed");
        tft->setCursorInPixel(162, Y_START_SEQ + 58); seqPrintSmallStr(tft, "Swing");
    } else {
        tft->setCursorInPixel(14,  Y_START_SEQ + 35); seqPrintSmallStr(tft, "Vel");
        tft->setCursorInPixel(88,  Y_START_SEQ + 35); seqPrintSmallStr(tft, "Speed");
        tft->setCursorInPixel(162, Y_START_SEQ + 35); seqPrintSmallStr(tft, "Trp");
        tft->setCursorInPixel(14,  Y_START_SEQ + 97); seqPrintSmallStr(tft, "Root");
        tft->setCursorInPixel(88,  Y_START_SEQ + 97); seqPrintSmallStr(tft, "Scale");
        tft->setCursorInPixel(162, Y_START_SEQ + 97); seqPrintSmallStr(tft, "Swing");
    }
}

static void drawSceneValQuickTop(TftDisplay *tft, Sequencer *seq) {
    uint8_t act = seq->getActiveScene();
    uint8_t pend = seq->getPendingScene();
    tft->fillArea(14, Y_START_SEQ + 34, 214, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCursorInPixel(14, Y_START_SEQ + 34);
    tft->setCharColor(pend < SEQ_SCENE_COUNT ? COLOR_CYAN : COLOR_YELLOW);
    if (act < SEQ_SCENE_COUNT) {
        tft->print('S');
        tft->print((int) act + 1);
    } else {
        tft->print("---");
    }

    tft->setCursorInPixel(88, Y_START_SEQ + 34);
    tft->setCharColor(COLOR_GOLD);
    tft->print(seqSyncNames[seq->getSceneSyncMode()]);

    tft->setCursorInPixel(162, Y_START_SEQ + 34);
    bool fill = seq->isFillActive();
    tft->setCharColor(fill ? COLOR_CYAN : COLOR_GRAY);
    tft->print(fill ? "ON" : "Off");
}

static void drawSceneValQuickBot(TftDisplay *tft, Sequencer *seq) {
    tft->fillArea(14, Y_START_SEQ + 70, 214, 20, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_YELLOW);

    tft->setCursorInPixel(14, Y_START_SEQ + 70);
    tft->print((int) seq->getGlobalVelPct());
    tft->print('%');

    uint8_t rat = seq->getGlobalTempoRatio();
    tft->setCursorInPixel(88, Y_START_SEQ + 70);
    tft->print(seqSpeedNames[rat < SEQ_SPEED_COUNT ? rat : SEQ_SPEED_NORMAL]);

    tft->setCursorInPixel(162, Y_START_SEQ + 70);
    tft->print((int) seq->getGlobalSwing());
    tft->print('%');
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
    uint8_t sp = seqUi.subPage[SEQ_FAM_SCENE];
    if (sp == 1u) {
        // Sub-page 1 (MOD): Global Modifiers (Vel, Speed, Trp, Root, Scale, Swing)
        switch (refreshStatus) {
            case 16:
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
                tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, COLOR_GOLD);
                tft_->fillArea(6, Y_START_SEQ + 84, 228, 1, COLOR_DARK_YELLOW);
                tft_->fillArea(6, Y_START_SEQ + 144, 228, 1, COLOR_DARK_YELLOW);
                drawSceneBoxLabels(tft_, 1u);
                break;
            case 15:
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_GOLD);
                tft_->setCursorInPixel(14, Y_START_SEQ + 6);
                seqPrintSmallStr(tft_, "GLOBAL MODIFIERS");
                break;
            case 14: {
                tft_->fillArea(14, Y_START_SEQ + 50, 214, 20, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_YELLOW);
                tft_->setCursorInPixel(14, Y_START_SEQ + 50);
                tft_->print((int) sequencer_->getGlobalVelPct()); tft_->print('%');
                uint8_t rat = sequencer_->getGlobalTempoRatio();
                tft_->setCursorInPixel(88, Y_START_SEQ + 50);
                tft_->print(seqSpeedNames[rat < SEQ_SPEED_COUNT ? rat : SEQ_SPEED_NORMAL]);
                int8_t trp = sequencer_->getGlobalTranspose();
                tft_->setCursorInPixel(162, Y_START_SEQ + 50);
                if (trp > 0) tft_->print('+');
                tft_->print((int) trp);
                break;
            }
            case 13: {
                tft_->fillArea(14, Y_START_SEQ + 112, 214, 20, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_YELLOW);
                uint8_t rt = sequencer_->getScaleRoot() % 12;
                uint8_t st = sequencer_->getScaleType();
                tft_->setCursorInPixel(14, Y_START_SEQ + 112);
                tft_->print(seqNoteNames[rt]);
                tft_->setCursorInPixel(88, Y_START_SEQ + 112);
                tft_->print((st == 0 || st >= SEQ_SCALE_COUNT) ? "Off" : seqScaleNames[st]);
                tft_->setCursorInPixel(162, Y_START_SEQ + 112);
                tft_->print((int) sequencer_->getGlobalSwing()); tft_->print('%');
                break;
            }
            case 12:
                tft_->fillArea(14, Y_START_SEQ + 148, 212, 14, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(14, Y_START_SEQ + 151);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "B4:Clips  SEQ+2:Store");
                if (endRefreshStatus < 9) refreshStatus = 9;
                break;
            default:
                break;
        }
        if (refreshStatus == endRefreshStatus) {
            endRefreshStatus = 0;
            refreshStatus = 0;
        }
        return;
    }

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
            drawSceneBoxLabels(tft_, 0u);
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
            tft_->setCursorInPixel(136, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "SEQ+ 1:Fil 2:Sto");
            seqUi.fillActiveCache = sequencer_->isFillActive() ? 1u : 0u;
            break;
        }
        case 14:
            drawSceneValQuickTop(tft_, sequencer_);
            break;
        case 13:
            drawSceneValQuickBot(tft_, sequencer_);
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
    if (seqUi.subPage[SEQ_FAM_SCENE] == 1u) {
        switch (encoder) {
            case 0: {
                int vel = (int) sequencer_->getGlobalVelPct() + (ticks > 0 ? 5 : -5);
                if (vel < 25) vel = 25;
                if (vel > 150) vel = 150;
                if (vel != (int) sequencer_->getGlobalVelPct()) {
                    sequencer_->setGlobalVelPct((uint8_t) vel);
                    refresh(14, 14);
                }
                break;
            }
            case 1: {
                int rat = (int) sequencer_->getGlobalTempoRatio() + (ticks > 0 ? 1 : -1);
                if (rat < 0) rat = 0;
                if (rat >= SEQ_SPEED_COUNT) rat = SEQ_SPEED_COUNT - 1;
                if (rat != (int) sequencer_->getGlobalTempoRatio()) {
                    sequencer_->setGlobalTempoRatio((uint8_t) rat);
                    refresh(14, 14);
                }
                break;
            }
            case 2: {
                int trp = (int) sequencer_->getGlobalTranspose() + ticks;
                if (trp < -24) trp = -24;
                if (trp > 24) trp = 24;
                if (trp != (int) sequencer_->getGlobalTranspose()) {
                    sequencer_->setGlobalTranspose((int8_t) trp);
                    refresh(14, 14);
                    seqDrawHeaderScale(tft_, sequencer_);
                }
                break;
            }
            case 3: {
                int root = ((int) sequencer_->getScaleRoot() + (ticks > 0 ? 1 : -1) + 12) % 12;
                sequencer_->setScaleRoot((uint8_t) root);
                refresh(13, 13);
                seqDrawHeaderScale(tft_, sequencer_);
                break;
            }
            case 4: {
                int st = (int) sequencer_->getScaleType() + (ticks > 0 ? 1 : -1);
                if (st < 0) st = 0;
                if (st >= SEQ_SCALE_COUNT) st = SEQ_SCALE_COUNT - 1;
                if (st != (int) sequencer_->getScaleType()) {
                    sequencer_->setScaleType((uint8_t) st);
                    refresh(13, 13);
                    seqDrawHeaderScale(tft_, sequencer_);
                }
                break;
            }
            case 5: {
                int swg = (int) sequencer_->getGlobalSwing() + ticks;
                if (swg < 50) swg = 50;
                if (swg > 75) swg = 75;
                if (swg != (int) sequencer_->getGlobalSwing()) {
                    sequencer_->setGlobalSwing((uint8_t) swg);
                    refresh(13, 13);
                    seqDrawHeaderScale(tft_, sequencer_);
                }
                break;
            }
        }
        return;
    }

    // Sub-page 0 (SCN): Scene, Sync, Fill, Vel, Speed, Swing
    switch (encoder) {
        case 0: {
            uint8_t cur = sequencer_->getActiveScene();
            int base = (cur < SEQ_SCENE_COUNT) ? (int) cur : 0;
            int next = base + (ticks > 0 ? 1 : -1);
            if (next < 0) next = 0;
            if (next >= SEQ_SCENE_COUNT) next = SEQ_SCENE_COUNT - 1;
            if (next != (int) cur) {
                sequencer_->recallScene((uint8_t) next);
                syncSeqTheme(0, false);
                seqDrawHeaderScale(tft_, sequencer_);
                refresh(14, 11);
            }
            break;
        }
        case 1: {
            int sm = (int) sequencer_->getSceneSyncMode() + (ticks > 0 ? 1 : -1);
            if (sm < 0) sm = 0;
            if (sm > 2) sm = 2;
            if (sm != (int) sequencer_->getSceneSyncMode()) {
                sequencer_->setSceneSyncMode((uint8_t) sm);
                refresh(15, 14);
            }
            break;
        }
        case 2: {
            bool wantFill = (ticks > 0);
            if (wantFill != sequencer_->isFillActive()) {
                sequencer_->toggleFill();
                seqUi.fillActiveCache = wantFill ? 1u : 0u;
                syncSeqTheme(0, false);
                refresh(15, 14);
            }
            break;
        }
        case 3: {
            int vel = (int) sequencer_->getGlobalVelPct() + (ticks > 0 ? 5 : -5);
            if (vel < 25) vel = 25;
            if (vel > 150) vel = 150;
            if (vel != (int) sequencer_->getGlobalVelPct()) {
                sequencer_->setGlobalVelPct((uint8_t) vel);
                drawSceneValQuickBot(tft_, sequencer_);
            }
            break;
        }
        case 4: {
            int rat = (int) sequencer_->getGlobalTempoRatio() + (ticks > 0 ? 1 : -1);
            if (rat < 0) rat = 0;
            if (rat >= SEQ_SPEED_COUNT) rat = SEQ_SPEED_COUNT - 1;
            if (rat != (int) sequencer_->getGlobalTempoRatio()) {
                sequencer_->setGlobalTempoRatio((uint8_t) rat);
                drawSceneValQuickBot(tft_, sequencer_);
            }
            break;
        }
        case 5: {
            int swg = (int) sequencer_->getGlobalSwing() + ticks;
            if (swg < 50) swg = 50;
            if (swg > 75) swg = 75;
            if (swg != (int) sequencer_->getGlobalSwing()) {
                sequencer_->setGlobalSwing((uint8_t) swg);
                drawSceneValQuickBot(tft_, sequencer_);
                seqDrawHeaderScale(tft_, sequencer_);
            }
            break;
        }
    }
}

// ---------------------------------------------------------------------------
// Scene Family Sub-page 2: Clips Matrix (Pat A..D per track & per scene)
// ---------------------------------------------------------------------------
static void drawSceneClipRow(TftDisplay *tft, Sequencer *seq, uint8_t sc, uint8_t editSc, uint8_t actSc) {
    int y = Y_START_SEQ + 36 + (int) sc * 27;
    bool isEdit = (sc == editSc);
    bool isAct = (sc == actSc);
    tft->fillArea(4, y, 232, 22, isEdit ? COLOR_DARK_GRAY : COLOR_BLACK);

    TFT_COLOR bg = isEdit ? COLOR_DARK_GRAY : COLOR_BLACK;
    tft->setCharBackgroundColor(bg);
    tft->setCursorInPixel(8, y + 6);
    tft->setCharColor(isEdit ? COLOR_YELLOW : (isAct ? COLOR_CYAN : COLOR_LIGHT_GRAY));
    tft->printSmallChar('S');
    seqPrintSmallInt(tft, (int) sc + 1);

    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
        int x = 34 + (int) t * 33;
        uint8_t sid = seq->getSceneSeqId(sc, t);
        bool hasEv = seq->seqSequenceHasEvents(sid);
        tft->setCursorInPixel(x, y + 6);
        if (sid < SEQ_TRACK_SEQ_COUNT && (sid % NUMBER_OF_TIMBRES) == t) {
            tft->setCharColor(isEdit ? (hasEv ? COLOR_WHITE : COLOR_GRAY) : (hasEv ? COLOR_CYAN : COLOR_DARK_GRAY));
            tft->printSmallChar((char) ('A' + (sid / NUMBER_OF_TIMBRES)));
        } else {
            tft->setCharColor(COLOR_GOLD);
            tft->printSmallChar('P');
            seqPrintSmallInt(tft, (int) sid + 1);
        }
    }
}

void FMDisplaySequencer::refreshSceneClipsByStep(int &refreshStatus, int &endRefreshStatus) {
    uint8_t editSc = seqUi.sceneClipEditScene & 3u;
    uint8_t actSc = sequencer_->getActiveScene();

    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            tft_->fillArea(6, Y_START_SEQ + 18, 228, 1, COLOR_CYAN);
            tft_->fillArea(6, Y_START_SEQ + 145, 228, 1, COLOR_DARK_YELLOW);
            break;
        case 15:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 15, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_CYAN);
            seqPrintSmallStr(tft_, "CLIPS MATRIX");
            tft_->setCursorInPixel(104, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "SEQ+E:S1-4  +2:App");
            break;
        case 14:
            tft_->fillArea(4, Y_START_SEQ + 21, 232, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
                tft_->setCursorInPixel(32 + (int) t * 33, Y_START_SEQ + 22);
                tft_->printSmallChar('T');
                seqPrintSmallInt(tft_, (int) t + 1);
            }
            break;
        case 13:
            drawSceneClipRow(tft_, sequencer_, 0u, editSc, actSc);
            drawSceneClipRow(tft_, sequencer_, 1u, editSc, actSc);
            break;
        case 12:
            drawSceneClipRow(tft_, sequencer_, 2u, editSc, actSc);
            drawSceneClipRow(tft_, sequencer_, 3u, editSc, actSc);
            break;
        case 11:
            tft_->fillArea(6, Y_START_SEQ + 149, 228, 14, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 151);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "E1..E6: Clip A..D for S");
            seqPrintSmallInt(tft_, (int) editSc + 1);
            if (endRefreshStatus < 9) refreshStatus = 9;
            break;
        default:
            break;
    }

    if (refreshStatus == endRefreshStatus) {
        endRefreshStatus = 0;
        refreshStatus = 0;
    }
}

void FMDisplaySequencer::encoderTurnedSceneClips(int encoder, int ticks) {
    if (encoder < 0 || encoder >= NUMBER_OF_TIMBRES) return;
    uint8_t sc = seqUi.sceneClipEditScene & 3u;
    uint8_t t = (uint8_t) encoder;
    uint8_t curSid = sequencer_->getSceneSeqId(sc, t);
    int pat = (curSid < SEQ_TRACK_SEQ_COUNT && (curSid % NUMBER_OF_TIMBRES) == t)
        ? (int) (curSid / NUMBER_OF_TIMBRES) : 0;
    int nextPat = pat + (ticks > 0 ? 1 : -1);
    if (nextPat < 0) nextPat = 0;
    if (nextPat > 3) nextPat = 3;
    uint8_t nextSid = (uint8_t) (nextPat * NUMBER_OF_TIMBRES + t);
    if (nextSid != curSid) {
        sequencer_->setSceneSeqId(sc, t, nextSid);
        if (sc == sequencer_->getActiveScene()) {
            sequencer_->setInstrumentStepSeq(t, nextSid);
        }
        drawSceneClipRow(tft_, sequencer_, sc, sc, sequencer_->getActiveScene());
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
