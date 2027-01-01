/*
 * SeqScreenGen.cpp — Sequencer Generator & Evolve family (B5 GEN)
 *
 * Sub-page 0 (GEN): Target, Style/Arc, Density, Mut%, Spice, Evolve + live 16-step / 4-scene preview
 * Sub-page 1 (EVO): Direct 6-track Evolve mode matrix (Off / D1..D8 / O1..O8)
 */

#include "FMDisplaySequencerInternal.h"
#include "SequencerGenerator.h"

static const char * const evoModeShort[SEQ_EVO_COUNT] = {
    "Off", "D1", "D2", "D4", "D8", "O1", "O2", "O4", "O8"
};

static void drawGenCell(TftDisplay *tft, int x, int y, const char *label, const char *val, TFT_COLOR col) {
    tft->fillArea(x, y, 72, 36, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(x, y);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, label);
    tft->setCursorInPixel(x, y + 13);
    tft->setCharColor(col);
    tft->print(val);
}

static void drawGenPctCell(TftDisplay *tft, int x, int y, const char *label, uint8_t pct, TFT_COLOR col) {
    tft->fillArea(x, y, 72, 36, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(x, y);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, label);
    tft->setCursorInPixel(x, y + 13);
    tft->setCharColor(col);
    tft->print((int) pct);
    tft->print('%');
}

static void drawGenPreview(TftDisplay *tft, Sequencer *seq) {
    tft->fillArea(6, Y_START_SEQ + 124, 228, 22, COLOR_BLACK);
    if (seqGenIsTargetScenesOnly()) {
        uint8_t actSc = seq->getActiveScene();
        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            int sx = 12 + (int) sc * 56;
            bool valid = seq->isSceneValid(sc);
            TFT_COLOR col = (sc == actSc && valid) ? COLOR_YELLOW : (valid ? COLOR_GOLD : COLOR_DARK_GRAY);
            tft->fillArea(sx, Y_START_SEQ + 127, 48, 16, col);
            tft->setCharBackgroundColor(col);
            tft->setCharColor(valid ? COLOR_BLACK : COLOR_GRAY);
            tft->setCursorInPixel(sx + 16, Y_START_SEQ + 129);
            tft->printSmallChar('S');
            seqPrintSmallInt(tft, (int) sc + 1);
        }
        tft->setCharBackgroundColor(COLOR_BLACK);
        return;
    }

    for (uint8_t s = 0; s < 16u; ++s) {
        uint8_t vel = 0u;
        bool isChord = false;
        seqGenGetPreviewStep(seq, s, vel, isChord);
        int sx = 12 + (int) s * 14;
        if (vel == 0u) {
            tft->fillArea(sx, Y_START_SEQ + 142, 10, 2, COLOR_DARK_GRAY);
        } else {
            int h = 3 + ((int) vel * 15) / 127;
            if (h > 18) h = 18;
            TFT_COLOR col = isChord ? COLOR_CYAN : ((vel >= 100u) ? COLOR_YELLOW : COLOR_BLUE);
            tft->fillArea(sx, Y_START_SEQ + 144 - h, 10, h, col);
        }
    }
}

void FMDisplaySequencer::refreshGenScreenByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    (void) instrument;
    uint8_t sp = seqUi.subPage[SEQ_FAM_GEN];

    if (sp == 1u) {
        // Sub-page 1 (EVO): 6-track Evolve Matrix
        switch (refreshStatus) {
            case 16:
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
                tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, COLOR_CYAN);
                tft_->fillArea(6, Y_START_SEQ + 84, 228, 1, COLOR_DARK_YELLOW);
                tft_->fillArea(6, Y_START_SEQ + 144, 228, 1, COLOR_DARK_YELLOW);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->setCursorInPixel(14,  Y_START_SEQ + 35); seqPrintSmallStr(tft_, "Trk 1");
                tft_->setCursorInPixel(88,  Y_START_SEQ + 35); seqPrintSmallStr(tft_, "Trk 2");
                tft_->setCursorInPixel(162, Y_START_SEQ + 35); seqPrintSmallStr(tft_, "Trk 3");
                tft_->setCursorInPixel(14,  Y_START_SEQ + 97); seqPrintSmallStr(tft_, "Trk 4");
                tft_->setCursorInPixel(88,  Y_START_SEQ + 97); seqPrintSmallStr(tft_, "Trk 5");
                tft_->setCursorInPixel(162, Y_START_SEQ + 97); seqPrintSmallStr(tft_, "Trk 6");
                break;
            case 15:
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(14, Y_START_SEQ + 6);
                tft_->setCharColor(COLOR_CYAN);
                seqPrintSmallStr(tft_, "EVOLVE MATRIX");
                tft_->setCursorInPixel(132, Y_START_SEQ + 6);
                tft_->setCharColor(COLOR_GOLD);
                seqPrintSmallStr(tft_, "Mut:");
                seqPrintSmallInt(tft_, (int) seqGenGetMutPct());
                tft_->printSmallChar('%');
                break;
            case 14: {
                for (uint8_t t = 0u; t < 3u; ++t) {
                    int x = 14 + (int) t * 74;
                    uint8_t m = sequencer_->getTrackEvolveMode(t);
                    tft_->fillArea(x, Y_START_SEQ + 50, 60, 20, COLOR_BLACK);
                    tft_->setCharBackgroundColor(COLOR_BLACK);
                    tft_->setCursorInPixel(x, Y_START_SEQ + 50);
                    tft_->setCharColor(m == SEQ_EVO_OFF ? COLOR_GRAY : (m >= SEQ_EVO_ORBIT_1B ? COLOR_GOLD : COLOR_CYAN));
                    tft_->print(evoModeShort[m < SEQ_EVO_COUNT ? m : 0u]);
                }
                break;
            }
            case 13: {
                for (uint8_t t = 3u; t < 6u; ++t) {
                    int x = 14 + (int) (t - 3u) * 74;
                    uint8_t m = sequencer_->getTrackEvolveMode(t);
                    tft_->fillArea(x, Y_START_SEQ + 112, 60, 20, COLOR_BLACK);
                    tft_->setCharBackgroundColor(COLOR_BLACK);
                    tft_->setCursorInPixel(x, Y_START_SEQ + 112);
                    tft_->setCharColor(m == SEQ_EVO_OFF ? COLOR_GRAY : (m >= SEQ_EVO_ORBIT_1B ? COLOR_GOLD : COLOR_CYAN));
                    tft_->print(evoModeShort[m < SEQ_EVO_COUNT ? m : 0u]);
                }
                break;
            }
            case 12:
                tft_->fillArea(14, Y_START_SEQ + 148, 212, 14, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(14, Y_START_SEQ + 151);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "D=Drift  O=Orbit  B5:Gen");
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

    // Sub-page 0 (GEN): Generator parameters & actions
    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            tft_->fillArea(6, Y_START_SEQ + 22, 228, 1, COLOR_DARK_RED);
            tft_->fillArea(6, Y_START_SEQ + 120, 228, 1, COLOR_DARK_YELLOW);
            tft_->fillArea(6, Y_START_SEQ + 148, 228, 1, COLOR_DARK_YELLOW);
            break;
        case 15: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 18, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 5);
            tft_->setCharColor(COLOR_CYAN);
            seqPrintSmallStr(tft_, seqGenGetLastActionMsg());
            const char *badge = seqGenGetStatusBadge(sequencer_);
            tft_->setCursorInPixel(176, Y_START_SEQ + 5);
            tft_->setCharColor(badge[0] == 'E' ? COLOR_GRAY : COLOR_YELLOW);
            seqPrintSmallStr(tft_, badge);
            break;
        }
        case 14: {
            char tBuf[12];
            bool scenesOnly = seqGenIsTargetScenesOnly();
            bool sceneMode = seqGenIsTargetSceneMode();
            drawGenCell(tft_, 6,   Y_START_SEQ + 28, "Target", seqGenGetTargetLabel(tBuf), COLOR_YELLOW);
            drawGenCell(tft_, 86,  Y_START_SEQ + 28, sceneMode ? "Arc" : "Style", seqGenGetStyleLabel(),
                sceneMode ? COLOR_CYAN : COLOR_WHITE);
            drawGenPctCell(tft_, 166, Y_START_SEQ + 28, "Density", seqGenGetDensity(),
                scenesOnly ? COLOR_DARK_GRAY : COLOR_WHITE);
            break;
        }
        case 13: {
            bool scenesOnly = seqGenIsTargetScenesOnly();
            const char *evoLbl = seqGenGetEvolveLabel(sequencer_);
            TFT_COLOR evoCol = scenesOnly ? COLOR_DARK_GRAY
                : ((evoLbl[0] == 'O' && evoLbl[1] == 'f') ? COLOR_GRAY : COLOR_CYAN);
            drawGenPctCell(tft_, 6,  Y_START_SEQ + 74, "Mut%", seqGenGetMutPct(), COLOR_GOLD);
            drawGenPctCell(tft_, 86, Y_START_SEQ + 74, "Spice", seqGenGetSpice(), COLOR_WHITE);
            drawGenCell(tft_, 166, Y_START_SEQ + 74, "Evolve", evoLbl, evoCol);
            break;
        }
        case 12:
            drawGenPreview(tft_, sequencer_);
            break;
        case 11:
            tft_->fillArea(6, Y_START_SEQ + 151, 228, 14, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 152);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "SEQ+ 1:Gen 2:Mut 3:Nt 4:Rh 5:Und");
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

void FMDisplaySequencer::encoderTurnedGen(int instrument, int encoder, int ticks) {
    (void) instrument;
    if (seqUi.subPage[SEQ_FAM_GEN] == 1u) {
        if (encoder >= 0 && encoder < NUMBER_OF_TIMBRES) {
            uint8_t t = (uint8_t) encoder;
            int cur = (int) sequencer_->getTrackEvolveMode(t);
            int next = cur + (ticks > 0 ? 1 : -1);
            if (next < 0) next = 0;
            if (next >= SEQ_EVO_COUNT) next = SEQ_EVO_COUNT - 1;
            if (next != cur) {
                sequencer_->setTrackEvolveMode(t, (uint8_t) next);
                refresh(14, 13);
            }
        }
        return;
    }

    if (seqGenChangeParam(sequencer_, encoder, ticks)) {
        refresh(15, 12);
    }
}

bool FMDisplaySequencer::handleGenAction(int buttonIdx) {
    switch (buttonIdx) {
        case 0: seqGenActionGen(sequencer_); break;
        case 1: seqGenActionMutate(sequencer_); break;
        case 2: seqGenActionNotes(sequencer_); break;
        case 3: seqGenActionRhythm(sequencer_); break;
        case 4: seqGenActionUndo(sequencer_); break;
        default: return false;
    }
    refresh(15, 11);
    return true;
}

void FMDisplaySequencer::tempoClickGen(int instrument) {
    (void) instrument;
}
