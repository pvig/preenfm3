/*
 * SeqScreenCC.cpp — Motion CC layers, polymetric dephasing (CCLen) & CC clock divider (CCDiv)
 */

#include "FMDisplaySequencerInternal.h"

void FMDisplaySequencer::refreshCCSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            break;
        case 15: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 42, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);

            // Title row (y+4): unified small header matching Step & SUB screens
            tft_->setCharColor(COLOR_YELLOW);
            tft_->setCursorInPixel(6, Y_START_SEQ + 4);
            tft_->printSmallChar('T');
            seqPrintSmallInt(tft_, instrument + 1);
            tft_->printSmallChar(' ');
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            tft_->printSmallChars(synthState_->getTimbreName(instrument), 8);

            // Row 1 (y+18: Enc 1 = NLen, Enc 2 = CCLen, Enc 3 = Layer)
            tft_->setCursorInPixel(6, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "NLen:");
            tft_->setCharColor(COLOR_WHITE);
            seqPrintSmallInt(tft_, sequencer_->getNoteSteps(instrument));

            tft_->setCursorInPixel(86, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "CCLen:");
            tft_->setCharColor(COLOR_CYAN);
            uint8_t mSteps = sequencer_->getMotionSteps(instrument);
            if (mSteps == 0) {
                seqPrintSmallStr(tft_, "Sync");
            } else {
                seqPrintSmallInt(tft_, mSteps);
            }

            tft_->setCursorInPixel(166, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Lyr:");
            tft_->setCharColor(COLOR_YELLOW);
            if (seqUi.ccSelectedLayer == 0) {
                seqPrintSmallStr(tft_, "MW");
            } else if (seqUi.ccSelectedLayer <= 4) {
                tft_->printSmallChar('U');
                seqPrintSmallInt(tft_, (int) seqUi.ccSelectedLayer);
            } else {
                seqPrintSmallStr(tft_, "All");
            }

            // Row 2 (y+30: Enc 4 = NDiv, Enc 5 = CCDiv)
            tft_->setCursorInPixel(6, Y_START_SEQ + 30);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "NDiv:");
            tft_->setCharColor(COLOR_GREEN);
            tft_->printSmallChar('/');
            seqPrintSmallInt(tft_, sequencer_->getNoteClockDiv(instrument));

            tft_->setCursorInPixel(86, Y_START_SEQ + 30);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "CCDiv:");
            tft_->setCharColor(COLOR_GREEN);
            uint8_t mDiv = sequencer_->getMotionClockDiv(instrument);
            if (mDiv == 0) {
                seqPrintSmallStr(tft_, "Sync");
            } else {
                tft_->printSmallChar('/');
                seqPrintSmallInt(tft_, mDiv);
            }

            // Unified thin separator at y+42 (matches Step screen)
            tft_->fillArea(6, Y_START_SEQ + 42, 228, 1, COLOR_DARK_YELLOW);
            break;
        }
        case 14:
        case 13:
        case 12:
        case 11:
        case 10:
        case 9: {
            uint8_t row = (uint8_t) (14 - refreshStatus); // 0=ModW, 1..4=UserCC1..4, 5=All
            int y = Y_START_SEQ + 48 + row * 19;
            bool selected = (row == seqUi.ccSelectedLayer);
            tft_->fillArea(4, y, 232, 16, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);

            tft_->setCursorInPixel(8, y);
            tft_->setCharColor(selected ? COLOR_YELLOW : COLOR_BLACK);
            tft_->print(selected ? '>' : ' ');

            uint8_t ccNum = 0xFF;
            char nameBuf[12];
            if (row == 0) {
                ccNum = 1;
                nameBuf[0] = 'M'; nameBuf[1] = 'o'; nameBuf[2] = 'd'; nameBuf[3] = 'W';
                nameBuf[4] = ' '; nameBuf[5] = '('; nameBuf[6] = 'C'; nameBuf[7] = 'C';
                nameBuf[8] = '1'; nameBuf[9] = ')'; nameBuf[10] = '\0';
            } else if (row <= 4) {
                ccNum = synthState_->mixerState.userCC_[row - 1];
                nameBuf[0] = 'U'; nameBuf[1] = '-'; nameBuf[2] = 'C'; nameBuf[3] = 'C';
                nameBuf[4] = (char) ('0' + row); nameBuf[5] = ' '; nameBuf[6] = '(';
                char ccStr[8];
                seqFormatCCNumber(ccStr, ccNum);
                int p = 7;
                for (int k = 0; ccStr[k] != '\0' && p < 10; ++k) {
                    nameBuf[p++] = ccStr[k];
                }
                nameBuf[p++] = ')';
                nameBuf[p] = '\0';
            } else {
                nameBuf[0] = 'A'; nameBuf[1] = 'l'; nameBuf[2] = 'l';
                nameBuf[3] = ' '; nameBuf[4] = 'C'; nameBuf[5] = 'C'; nameBuf[6] = '\0';
            }

            bool has = sequencer_->hasMotion((uint8_t) instrument, ccNum);
            bool recLive = sequencer_->isMotionCapturing((uint8_t) instrument);

            tft_->setCursorInPixel(24, y + 2);
            tft_->setCharColor(selected ? COLOR_YELLOW : (has ? COLOR_WHITE : COLOR_GRAY));
            seqPrintSmallStr(tft_, nameBuf);

            tft_->setCursorInPixel(184, y + 2);
            if (recLive && (row == 5 || has)) {
                tft_->setCharColor(COLOR_RED);
                seqPrintSmallStr(tft_, "REC");
            } else if (has) {
                tft_->setCharColor(COLOR_CYAN);
                seqPrintSmallStr(tft_, "ON ");
            } else {
                tft_->setCharColor(COLOR_DARK_GRAY);
                seqPrintSmallStr(tft_, "-- ");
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
}

void FMDisplaySequencer::encoderTurnedCC(int instrument, int encoder, int ticks) {
    switch (encoder) {
        case 0: { // Enc 1: NoteLen (1..64)
            int steps = (int) sequencer_->getNoteSteps(instrument) + ticks;
            if (steps < 1) steps = 1;
            if (steps > 64) steps = 64;
            if (steps != (int) sequencer_->getNoteSteps(instrument)) {
                sequencer_->setNoteSteps(instrument, (uint8_t) steps);
                refresh(15, 15);
            }
            break;
        }
        case 1: { // Enc 2: CCLen (0=Sync, 1..64; leaving Sync starts from NoteSteps +/- 1)
            int cur = (int) sequencer_->getMotionSteps(instrument);
            int base = (cur == 0) ? (int) sequencer_->getNoteSteps(instrument) : cur;
            int mSteps = base + ticks;
            if (mSteps < 0) mSteps = 0;
            if (mSteps > 64) mSteps = 64;
            if (mSteps != cur) {
                sequencer_->setMotionSteps(instrument, (uint8_t) mSteps);
                refresh(15, 15);
            }
            break;
        }
        case 2: { // Enc 3: Select CC Layer (0..5)
            int layer = (int) seqUi.ccSelectedLayer + (ticks > 0 ? 1 : -1);
            if (layer < 0) layer = 0;
            if (layer > 5) layer = 5;
            if (layer != (int) seqUi.ccSelectedLayer) {
                seqUi.ccSelectedLayer = (uint8_t) layer;
                refresh(15, 9);
            }
            break;
        }
        case 3: { // Enc 4: Note Clock Divider NDiv (1..32)
            int div = (int) sequencer_->getNoteClockDiv(instrument) + (ticks > 0 ? 1 : -1);
            if (div < 1) div = 1;
            if (div > 32) div = 32;
            if (div != (int) sequencer_->getNoteClockDiv(instrument)) {
                sequencer_->setNoteClockDiv(instrument, (uint8_t) div);
                refresh(15, 15);
            }
            break;
        }
        case 4: { // Enc 5: Independent CC Clock Divider (0=Sync to NDiv, 1..32=/1../32)
            int cur = (int) sequencer_->getMotionClockDiv(instrument);
            int div = cur + (ticks > 0 ? 1 : -1);
            if (div < 0) div = 0;
            if (div > 32) div = 32;
            if (div != cur) {
                sequencer_->setMotionClockDiv(instrument, (uint8_t) div);
                refresh(15, 15);
            }
            break;
        }
    }
}

void FMDisplaySequencer::tempoClickCC() {
    bool anyMotionChanged = false;
    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        uint8_t mState = seqGetMotionVisualState(sequencer_, (uint8_t) i);
        if (mState != seqUi.motionStatusCache[i]) {
            seqUi.motionStatusCache[i] = mState;
            anyMotionChanged = true;
        }
    }
    if (anyMotionChanged) {
        refresh(14, 9);
    }
}
