/*
 * SeqScreenCC.cpp — Motion CC layers (ModW, U-CC1, U-CC2, V-Role, V-Rule, All),
 *                   polymetric CCLen/CCDiv, & ModWheel-to-layer capture
 */

#include "FMDisplaySequencerInternal.h"

static inline uint8_t getVoiceRoleState(SynthState *synthState, int instrument) {
    uint8_t v = synthState->mixerState.instrumentState_[instrument].cptPart;
    return (v < CPT_PART_COUNT) ? v : 0;
}

static inline uint8_t getVoiceRuleState(SynthState *synthState, int instrument) {
    uint8_t v = synthState->mixerState.instrumentState_[instrument].cptRule;
    return (v < CPT_RULE_COUNT) ? v : 0;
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
        seqPrintSmallStr(tft, "V-Role");
        uint8_t role = getVoiceRoleState(synthState, instrument);
        tft->setCursorInPixel(112, y + 2);
        tft->setCharColor(role == 0 ? COLOR_GRAY : COLOR_GREEN);
        seqPrintSmallStr(tft, cptPartDisplay[role]);
    } else if (row == 4) {
        seqPrintSmallStr(tft, "V-Rule");
        uint8_t rule = getVoiceRuleState(synthState, instrument);
        tft->setCursorInPixel(112, y + 2);
        tft->setCharColor(rule == 0 ? COLOR_GRAY : COLOR_CYAN);
        seqPrintSmallStr(tft, cptRuleDisplay[rule]);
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
                else if (seqUi.ccSelectedLayer == 3) seqPrintSmallStr(tft_, "Role");
                else seqPrintSmallStr(tft_, "Rule");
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
            else if (seqUi.ccSelectedLayer == 3) seqPrintSmallStr(tft_, "Role");
            else if (seqUi.ccSelectedLayer == 4) seqPrintSmallStr(tft_, "Rule");
            else seqPrintSmallStr(tft_, "All");

            // Row 2 (y+30: Enc 4 = NDiv, Enc 5 = CCDiv, Enc 6 = Voice Role/Rule value when selected)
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
                uint8_t role = getVoiceRoleState(synthState_, instrument);
                tft_->setCursorInPixel(166, Y_START_SEQ + 30);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Val:");
                tft_->setCharColor(role == 0 ? COLOR_GRAY : COLOR_GREEN);
                seqPrintSmallStr(tft_, cptPartDisplay[role]);
            } else if (seqUi.ccSelectedLayer == 4) {
                uint8_t rule = getVoiceRuleState(synthState_, instrument);
                tft_->setCursorInPixel(166, Y_START_SEQ + 30);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Val:");
                tft_->setCharColor(rule == 0 ? COLOR_GRAY : COLOR_CYAN);
                seqPrintSmallStr(tft_, cptRuleDisplay[rule]);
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
            uint8_t row = (uint8_t) (14 - refreshStatus); // 0=ModW, 1=U-CC1, 2=U-CC2, 3=V-Role, 4=V-Rule, 5=All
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
        case 5: { // Enc 6: Step Voice Role or Voice Rule + record Motion when RecCC is armed
            if (seqUi.ccSelectedLayer == 3) {
                uint8_t oldVal = getVoiceRoleState(synthState_, instrument);
                int next = (int) oldVal + (ticks > 0 ? 1 : -1);
                if (next < 0) next = 0;
                if (next >= CPT_PART_COUNT) next = CPT_PART_COUNT - 1;
                if (next != (int) oldVal) {
                    synthState_->mixerState.instrumentState_[instrument].cptPart = (uint8_t) next;
                    synthState_->propagateNewMixerValue(MIXER_VALUE_CPT_PART, instrument, (float) oldVal, (float) next);
                    if (sequencer_->isMotionRecording((uint8_t) instrument)) {
                        sequencer_->insertCC((uint8_t) instrument, SEQ_CC_VOICE_ROLE, (uint8_t) next);
                    }
                    refresh(15, 15);
                    drawCCLayerRow(tft_, synthState_, sequencer_, instrument, 3, Y_START_SEQ + 48 + 3 * 19);
                }
            } else if (seqUi.ccSelectedLayer == 4) {
                uint8_t oldVal = getVoiceRuleState(synthState_, instrument);
                int next = (int) oldVal + (ticks > 0 ? 1 : -1);
                if (next < 0) next = 0;
                if (next >= CPT_RULE_COUNT) next = CPT_RULE_COUNT - 1;
                if (next != (int) oldVal) {
                    synthState_->mixerState.instrumentState_[instrument].cptRule = (uint8_t) next;
                    synthState_->propagateNewMixerValue(MIXER_VALUE_CPT_RULE, instrument, (float) oldVal, (float) next);
                    if (sequencer_->isMotionRecording((uint8_t) instrument)) {
                        sequencer_->insertCC((uint8_t) instrument, SEQ_CC_VOICE_RULE, (uint8_t) next);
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
    int inst = synthState_->getCurrentTimbre();
    uint8_t voicePacked = (uint8_t) ((getVoiceRoleState(synthState_, inst) << 4) | getVoiceRuleState(synthState_, inst));
    if (voicePacked != seqUi.voiceUiCache) {
        seqUi.voiceUiCache = voicePacked;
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

// ---------------------------------------------------------------------------
// CC Family Sub-page 2: CC Gen (Layer, Shape, CCLen, CCDiv, RecCC, Trigger)
// ---------------------------------------------------------------------------
static const char * const ccGenShapeNames[4] = { "Wave", "Ramp", "Decay", "S&H" };
static const char * const ccGenLayerNames[6] = { "ModW", "U-CC1", "U-CC2", "V-Role", "V-Rule", "All CC" };

void FMDisplaySequencer::refreshCCGenByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (seqUi.ccSelectedLayer > 5) seqUi.ccSelectedLayer = 5;
    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, COLOR_CYAN);
            tft_->fillArea(6, Y_START_SEQ + 84, 228, 1, COLOR_DARK_YELLOW);
            tft_->fillArea(6, Y_START_SEQ + 144, 228, 1, COLOR_DARK_YELLOW);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            tft_->setCursorInPixel(14,  Y_START_SEQ + 35); seqPrintSmallStr(tft_, "Layer");
            tft_->setCursorInPixel(88,  Y_START_SEQ + 35); seqPrintSmallStr(tft_, "Shape");
            tft_->setCursorInPixel(162, Y_START_SEQ + 35); seqPrintSmallStr(tft_, "CCLen");
            tft_->setCursorInPixel(14,  Y_START_SEQ + 97); seqPrintSmallStr(tft_, "CCDiv");
            tft_->setCursorInPixel(88,  Y_START_SEQ + 97); seqPrintSmallStr(tft_, "RecCC");
            tft_->setCursorInPixel(162, Y_START_SEQ + 97); seqPrintSmallStr(tft_, "Action");
            break;
        case 15:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(COLOR_YELLOW);
            tft_->setCursorInPixel(14, Y_START_SEQ + 6);
            tft_->printSmallChar('T');
            seqPrintSmallInt(tft_, instrument + 1);
            tft_->setCharColor(COLOR_CYAN);
            seqPrintSmallStr(tft_, " CC Generator");
            break;
        case 14: {
            tft_->fillArea(14,  Y_START_SEQ + 50, 70, 20, COLOR_BLACK);
            tft_->fillArea(88,  Y_START_SEQ + 50, 70, 20, COLOR_BLACK);
            tft_->fillArea(162, Y_START_SEQ + 50, 68, 20, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(14, Y_START_SEQ + 50);
            tft_->setCharColor(COLOR_YELLOW);
            tft_->print(ccGenLayerNames[seqUi.ccSelectedLayer]);
            tft_->setCursorInPixel(88, Y_START_SEQ + 50);
            tft_->setCharColor(COLOR_CYAN);
            tft_->print(ccGenShapeNames[seqUi.ccGenShape & 3u]);
            tft_->setCursorInPixel(162, Y_START_SEQ + 50);
            uint8_t mSteps = sequencer_->getMotionSteps(instrument);
            tft_->setCharColor(mSteps ? COLOR_WHITE : COLOR_GRAY);
            if (mSteps == 0) tft_->print("Sync");
            else tft_->print((int) mSteps);
            break;
        }
        case 13: {
            tft_->fillArea(14,  Y_START_SEQ + 112, 70, 20, COLOR_BLACK);
            tft_->fillArea(88,  Y_START_SEQ + 112, 70, 20, COLOR_BLACK);
            tft_->fillArea(162, Y_START_SEQ + 112, 68, 20, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            uint8_t mDiv = sequencer_->getMotionClockDiv(instrument);
            tft_->setCursorInPixel(14, Y_START_SEQ + 112);
            tft_->setCharColor(mDiv ? COLOR_GREEN : COLOR_GRAY);
            if (mDiv == 0) tft_->print("Sync");
            else { tft_->print('/'); tft_->print((int) mDiv); }
            bool rec = sequencer_->isRecording((uint8_t) instrument);
            tft_->setCursorInPixel(88, Y_START_SEQ + 112);
            tft_->setCharColor(rec ? COLOR_RED : COLOR_GRAY);
            tft_->print(rec ? "ON" : "Off");
            tft_->setCursorInPixel(162, Y_START_SEQ + 112);
            tft_->setCharColor(COLOR_GOLD);
            tft_->print("Gen!");
            break;
        }
        case 12:
            tft_->fillArea(14, Y_START_SEQ + 148, 212, 14, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(14, Y_START_SEQ + 151);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Turn E6 or SEQ+1:Gen  B3:Motion");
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

void FMDisplaySequencer::encoderTurnedCCGen(int instrument, int encoder, int ticks) {
    switch (encoder) {
        case 0: {
            int l = (int) seqUi.ccSelectedLayer + (ticks > 0 ? 1 : -1);
            if (l < 0) l = 0;
            if (l > 5) l = 5;
            if (l != (int) seqUi.ccSelectedLayer) {
                seqUi.ccSelectedLayer = (uint8_t) l;
                seqSyncModWheelTarget(sequencer_, synthState_, false);
                refresh(14, 14);
            }
            break;
        }
        case 1:
            seqUi.ccGenShape = (uint8_t) ((seqUi.ccGenShape + (ticks > 0 ? 1 : 3)) & 3u);
            refresh(14, 14);
            break;
        case 2: {
            int cur = (int) sequencer_->getMotionSteps(instrument);
            int base = (cur == 0) ? (int) sequencer_->getNoteSteps(instrument) : cur;
            int mSteps = base + ticks;
            if (mSteps < 0) mSteps = 0;
            if (mSteps > 64) mSteps = 64;
            if (mSteps != cur) {
                sequencer_->setMotionSteps(instrument, (uint8_t) mSteps);
                refresh(14, 14);
            }
            break;
        }
        case 3: {
            int cur = (int) sequencer_->getMotionClockDiv(instrument);
            int div = cur + (ticks > 0 ? 1 : -1);
            if (div < 0) div = 0;
            if (div > 32) div = 32;
            if (div != cur) {
                sequencer_->setMotionClockDiv(instrument, (uint8_t) div);
                refresh(13, 13);
            }
            break;
        }
        case 4: {
            bool rec = (ticks > 0);
            if (rec != sequencer_->isRecording((uint8_t) instrument)) {
                sequencer_->toggleRecording((uint8_t) instrument);
                syncSeqTheme(instrument, false);
                refresh(13, 13);
            }
            break;
        }
        case 5: {
            uint8_t ccFilter = seqGetCCLayerFilter(synthState_, seqUi.ccSelectedLayer);
            sequencer_->generateCCMotion((uint8_t) instrument, ccFilter, seqUi.ccGenShape);
            seqUi.btnFlashIdx = 0;
            seqUi.btnFlashTicks = 2;
            refresh(13, 13);
            break;
        }
    }
}
