/*
 * SeqScreenCC.cpp — Motion CC layers (ModW, U-CC1, U-CC2, Arp, Arp Latch, All),
 *                   polymetric CCLen/CCDiv, & ModWheel-to-layer capture
 */

#include "FMDisplaySequencerInternal.h"

static const char * const seqArpClockNames[3] = {"Off", "Int", "Ext"};

static inline uint8_t getArpClockState(SynthState *synthState) {
    int clk = (int) synthState->params->engineArp1.clock;
    if (clk < 0) clk = 0;
    if (clk > 2) clk = 2;
    return (uint8_t) clk;
}

static inline bool isArpLatchOn(SynthState *synthState) {
    return (synthState->params->engineArp2.latche > 0.5f);
}

static void drawCCLayerRow(TftDisplay *tft, SynthState *synthState, Sequencer *seq, int instrument, uint8_t row, int y) {
    bool selected = (row == seqUi.ccSelectedLayer);
    tft->fillArea(4, y, 232, 16, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCursorInPixel(8, y);
    tft->setCharColor(selected ? COLOR_YELLOW : COLOR_BLACK);
    tft->print(selected ? '>' : ' ');

    uint8_t ccNum = seqGetCCLayerFilter(synthState, row);
    bool has = seq->hasMotion((uint8_t) instrument, ccNum);
    bool recLive = seq->isMotionCapturing((uint8_t) instrument);

    tft->setCursorInPixel(24, y + 2);
    tft->setCharColor(selected ? COLOR_YELLOW : (has ? COLOR_WHITE : COLOR_GRAY));
    if (row == 0) {
        seqPrintSmallStr(tft, "ModW (CC1)");
    } else if (row == 1 || row == 2) {
        char ccStr[8];
        seqFormatCCNumber(ccStr, ccNum);
        seqPrintSmallStr(tft, row == 1 ? "U-CC1 (" : "U-CC2 (");
        seqPrintSmallStr(tft, ccStr);
        tft->printSmallChar(')');
    } else if (row == 3) {
        seqPrintSmallStr(tft, "Arp");
        uint8_t clk = getArpClockState(synthState);
        tft->setCursorInPixel(126, y + 2);
        tft->setCharColor(clk == 0 ? COLOR_GRAY : (clk == 1 ? COLOR_GREEN : COLOR_CYAN));
        seqPrintSmallStr(tft, seqArpClockNames[clk]);
    } else if (row == 4) {
        seqPrintSmallStr(tft, "Arp Latch");
        bool latch = isArpLatchOn(synthState);
        tft->setCursorInPixel(126, y + 2);
        tft->setCharColor(latch ? COLOR_YELLOW : COLOR_GRAY);
        seqPrintSmallStr(tft, latch ? "On " : "Off");
    } else {
        seqPrintSmallStr(tft, "All CC");
    }

    tft->setCursorInPixel(184, y + 2);
    if (recLive && (row == 5 || selected || has)) {
        tft->setCharColor(COLOR_RED);
        seqPrintSmallStr(tft, "REC");
    } else if (has) {
        tft->setCharColor(COLOR_CYAN);
        seqPrintSmallStr(tft, "ON ");
    } else {
        tft->setCharColor(COLOR_DARK_GRAY);
        seqPrintSmallStr(tft, "-- ");
    }
}

void FMDisplaySequencer::refreshCCSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (seqUi.ccSelectedLayer > 5) {
        seqUi.ccSelectedLayer = 5;
    }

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

            // ModWheel routing hint on top right when a non-ModW layer is selected
            if (seqUi.ccSelectedLayer >= 1 && seqUi.ccSelectedLayer <= 4) {
                tft_->setCursorInPixel(146, Y_START_SEQ + 4);
                tft_->setCharColor(COLOR_CYAN);
                seqPrintSmallStr(tft_, "MW->");
                if (seqUi.ccSelectedLayer == 1) seqPrintSmallStr(tft_, "U1");
                else if (seqUi.ccSelectedLayer == 2) seqPrintSmallStr(tft_, "U2");
                else if (seqUi.ccSelectedLayer == 3) seqPrintSmallStr(tft_, "Arp");
                else seqPrintSmallStr(tft_, "Ltch");
            }

            // Row 1 (y+18: Enc 1 = NLen, Enc 2 = CCLen, Enc 3 = Layer)
            tft_->setCursorInPixel(6, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "NLen:");
            tft_->setCharColor(COLOR_WHITE);
            seqPrintSmallInt(tft_, sequencer_->getNoteSteps(instrument));

            tft_->setCursorInPixel(86, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "CCLn:");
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
            if (seqUi.ccSelectedLayer == 0) seqPrintSmallStr(tft_, "MW");
            else if (seqUi.ccSelectedLayer == 1) seqPrintSmallStr(tft_, "U1");
            else if (seqUi.ccSelectedLayer == 2) seqPrintSmallStr(tft_, "U2");
            else if (seqUi.ccSelectedLayer == 3) seqPrintSmallStr(tft_, "Arp");
            else if (seqUi.ccSelectedLayer == 4) seqPrintSmallStr(tft_, "Ltch");
            else seqPrintSmallStr(tft_, "All");

            // Row 2 (y+30: Enc 4 = NDiv, Enc 5 = CCDiv, Enc 6 = Arp/Latch direct toggle when selected)
            tft_->setCursorInPixel(6, Y_START_SEQ + 30);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "NDiv:");
            tft_->setCharColor(COLOR_GREEN);
            tft_->printSmallChar('/');
            seqPrintSmallInt(tft_, sequencer_->getNoteClockDiv(instrument));

            tft_->setCursorInPixel(86, Y_START_SEQ + 30);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "CCDv:");
            tft_->setCharColor(COLOR_GREEN);
            uint8_t mDiv = sequencer_->getMotionClockDiv(instrument);
            if (mDiv == 0) {
                seqPrintSmallStr(tft_, "Sync");
            } else {
                tft_->printSmallChar('/');
                seqPrintSmallInt(tft_, mDiv);
            }

            if (seqUi.ccSelectedLayer == 3) {
                uint8_t clk = getArpClockState(synthState_);
                tft_->setCursorInPixel(166, Y_START_SEQ + 30);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Val:");
                tft_->setCharColor(clk == 0 ? COLOR_GRAY : (clk == 1 ? COLOR_GREEN : COLOR_CYAN));
                seqPrintSmallStr(tft_, seqArpClockNames[clk]);
            } else if (seqUi.ccSelectedLayer == 4) {
                bool latch = isArpLatchOn(synthState_);
                tft_->setCursorInPixel(166, Y_START_SEQ + 30);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Val:");
                tft_->setCharColor(latch ? COLOR_YELLOW : COLOR_GRAY);
                seqPrintSmallStr(tft_, latch ? "On" : "Off");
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
            uint8_t row = (uint8_t) (14 - refreshStatus); // 0=ModW, 1=U-CC1, 2=U-CC2, 3=Arp, 4=Arp Latch, 5=All
            int y = Y_START_SEQ + 48 + row * 19;
            drawCCLayerRow(tft_, synthState_, sequencer_, instrument, row, y);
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
        case 2: { // Enc 3: Select CC Layer (0..5) + route ModWheel to it
            int layer = (int) seqUi.ccSelectedLayer + (ticks > 0 ? 1 : -1);
            if (layer < 0) layer = 0;
            if (layer > 5) layer = 5;
            if (layer != (int) seqUi.ccSelectedLayer) {
                seqUi.ccSelectedLayer = (uint8_t) layer;
                seqSyncModWheelTarget(sequencer_, synthState_, true);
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
        case 5: { // Enc 6: Direct value toggle & Motion recording when Arp or Arp Latch is selected
            if (seqUi.ccSelectedLayer == 3) {
                float oldVal = synthState_->params->engineArp1.clock;
                int next = (int) oldVal + (ticks > 0 ? 1 : -1);
                if (next < 0) next = 0;
                if (next > 2) next = 2;
                if ((float) next != oldVal) {
                    synthState_->params->engineArp1.clock = (float) next;
                    synthState_->propagateNewParamValue(
                        instrument, ROW_ARPEGGIATOR1, ENCODER_ARPEGGIATOR_CLOCK,
                        &(allParameterRows.row[ROW_ARPEGGIATOR1]->params[ENCODER_ARPEGGIATOR_CLOCK]),
                        oldVal, (float) next);
                    if (sequencer_->isMotionRecording((uint8_t) instrument)) {
                        uint8_t encoded = (next == 0) ? 0u : ((next == 1) ? 64u : 127u);
                        sequencer_->insertCC((uint8_t) instrument, SEQ_CC_ARP_CLOCK, encoded);
                    }
                    refresh(15, 15);
                    drawCCLayerRow(tft_, synthState_, sequencer_, instrument, 3, Y_START_SEQ + 48 + 3 * 19);
                }
            } else if (seqUi.ccSelectedLayer == 4) {
                float oldVal = synthState_->params->engineArp2.latche;
                float next = (ticks > 0) ? 1.0f : 0.0f;
                if (next != oldVal) {
                    synthState_->params->engineArp2.latche = next;
                    synthState_->propagateNewParamValue(
                        instrument, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_LATCH,
                        &(allParameterRows.row[ROW_ARPEGGIATOR2]->params[ENCODER_ARPEGGIATOR_LATCH]),
                        oldVal, next);
                    if (sequencer_->isMotionRecording((uint8_t) instrument)) {
                        sequencer_->insertCC((uint8_t) instrument, SEQ_CC_ARP_LATCH, (next > 0.5f) ? 127u : 0u);
                    }
                    refresh(15, 15);
                    drawCCLayerRow(tft_, synthState_, sequencer_, instrument, 4, Y_START_SEQ + 48 + 4 * 19);
                }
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
    uint8_t arpPacked = (uint8_t) ((getArpClockState(synthState_) << 1) | (isArpLatchOn(synthState_) ? 1u : 0u));
    if (arpPacked != seqUi.arpUiCache) {
        seqUi.arpUiCache = arpPacked;
        int inst = synthState_->getCurrentTimbre();
        drawCCLayerRow(tft_, synthState_, sequencer_, inst, 3, Y_START_SEQ + 48 + 3 * 19);
        drawCCLayerRow(tft_, synthState_, sequencer_, inst, 4, Y_START_SEQ + 48 + 4 * 19);
        if (seqUi.ccSelectedLayer == 3 || seqUi.ccSelectedLayer == 4) {
            refresh(15, 15);
        }
    }
    if (anyMotionChanged) {
        refresh(14, 9);
    }
}
