/*
 * SeqScreenStep.cpp — Polymetric Step Sequencer grid, Step Detail (5 notes + Velo), & Hyperstep SUB editor
 */

#include "FMDisplaySequencerInternal.h"

static inline bool isEditingSub() {
    return (seqUi.editingSub >= 0 && seqUi.editingSub < SEQ_SUB_COUNT);
}

static inline int getActiveStepCount(Sequencer *seq, int instrument) {
    return isEditingSub() ? (int) seq->getSubSteps(seqUi.editingSub) : (int) seq->getNoteSteps(instrument);
}

static inline StepSeqValue* getActiveSequence(Sequencer *seq, int instrument) {
    return isEditingSub() ? seq->subGetSequence(seqUi.editingSub) : seq->stepGetSequence(instrument);
}

static inline int countNormalNotes(const uint8_t *v) {
    int count = 0;
    for (int n = 3; n <= 7; n++) {
        if (v[n] > 0 && v[n] < SEQ_STEP_SUB_BASE) count++;
    }
    return count;
}

static inline uint8_t firstNormalNote(const uint8_t *v) {
    for (int n = 3; n <= 7; n++) {
        if (v[n] > 0 && v[n] < SEQ_STEP_SUB_BASE) return v[n];
    }
    return 0;
}

static inline int countStepNotes(const StepSeqValue &cell) {
    int count = 0;
    for (int n = 3; n <= 7; n++) {
        if (cell.values[n] != 0) count++;
    }
    return count;
}

static void drawStepSizeLabel(TftDisplay *tft, int stepSize) {
    if (stepSize == 1) seqPrintSmallStr(tft, "1/64");
    else if (stepSize == 2) seqPrintSmallStr(tft, "1/32");
    else if (stepSize == 4) seqPrintSmallStr(tft, "1/16");
    else if (stepSize == 8) seqPrintSmallStr(tft, "1/8");
    else if (stepSize == 16) seqPrintSmallStr(tft, "1/4");
    else if (stepSize == 32) seqPrintSmallStr(tft, "1/2");
    else if (stepSize == 64) seqPrintSmallStr(tft, "1bar");
    else {
        seqPrintSmallInt(tft, stepSize);
        seqPrintSmallStr(tft, "/64");
    }
}

static void snapCursorToEventAt(const StepSeqValue *seq, int pos, int maxSub, int &cursorOut, int &sizeOut) {
    uint16_t uid = seq[pos].unique;
    int start = pos;
    while (start > 0 && countStepNotes(seq[start - 1]) > 0 && seq[start - 1].unique == uid) {
        start--;
    }
    int end = pos + 1;
    while (end < maxSub && countStepNotes(seq[end]) > 0 && seq[end].unique == uid) {
        end++;
    }
    cursorOut = start;
    sizeOut = (end > start) ? (end - start) : 1;
}

static void drawStepHeaderTitle(TftDisplay *tft, SynthState *synthState, int instrument, bool subMode, bool showTargets) {
    if (subMode) {
        tft->setCharColor(COLOR_GOLD);
        tft->setCursorInPixel(6, Y_START_SEQ + 4);
        seqPrintSmallStr(tft, "SUB ");
        seqPrintSmallInt(tft, (int) seqUi.editingSub + 1);
        return;
    }

    tft->setCharColor(COLOR_YELLOW);
    tft->setCursorInPixel(6, Y_START_SEQ + 4);
    seqPrintSmallInt(tft, instrument + 1);

    uint8_t srcCh = synthState->mixerState.instrumentState_[instrument].midiChannel;
    tft->setCursorInPixel(16, Y_START_SEQ + 4);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, "->");
    seqPrintMidiChannel(tft, srcCh, false);

    if (!showTargets) {
        return;
    }
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, " [");
    tft->setCharColor(COLOR_YELLOW);
    if (srcCh == 0) {
        seqPrintSmallInt(tft, instrument + 1);
    } else {
        for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
            const MixerInstrumentState &st = synthState->mixerState.instrumentState_[t];
            if (st.numberOfVoices > 0 && (st.midiChannel == srcCh || st.midiChannel == 0)) {
                seqPrintSmallInt(tft, t + 1);
            }
        }
    }
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->printSmallChar(']');
}

static void drawStepGridBars(TftDisplay *tft, int totalSubSteps, bool subMode) {
    uint8_t activeColor = subMode ? COLOR_GOLD : COLOR_WHITE;
    for (int m = 0; m < 4; m++) {
        uint8_t x = X_START_STEP;
        uint16_t y = Y_START_STEP + m * Y_HEIGHT;
        int activeInBar = totalSubSteps - m * 64;
        if (activeInBar < 0) activeInBar = 0;
        if (activeInBar > 64) activeInBar = 64;

        tft->fillArea(X_START_STEP, y, 192, 2, COLOR_DARK_GRAY);
        if (activeInBar > 0) {
            tft->fillArea(X_START_STEP, y, (uint8_t) (activeInBar * 3), 2, activeColor);
        }
        for (int b = 0; b < 4; b++) {
            int x2 = x + b * 48;
            uint8_t tickColor = ((b * 16) < activeInBar) ? activeColor : COLOR_DARK_GRAY;
            tft->fillArea(x2, y + 2, 2, 4, tickColor);
        }
    }
}

static void drawStepDetailNoteCell(TftDisplay *tft, int x, int y, const char *label, uint8_t noteVal) {
    tft->fillArea(x, y, 74, 38, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(x, y);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, label);

    tft->setCursorInPixel(x, y + 14);
    if (noteVal > 0 && noteVal < SEQ_STEP_SUB_BASE) {
        int octave = ((int) noteVal / 12) - 1;
        int noteIndex = (int) noteVal % 12;
        tft->setCharColor(COLOR_YELLOW);
        tft->print(seqNoteNames[noteIndex]);
        tft->print(octave);
    } else if (seqIsHyperstep(noteVal)) {
        tft->setCharColor(COLOR_GOLD);
        tft->print("Sub");
        tft->print((int) (noteVal - SEQ_STEP_SUB_BASE) + 1);
    } else {
        tft->setCharColor(COLOR_GRAY);
        tft->print("---");
    }
}

void FMDisplaySequencer::refreshStepDetailByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    bool subMode = isEditingSub();

    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            seqUi.stepPlayheadCache = 0xFF;
            tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, subMode ? COLOR_WHITE : COLOR_YELLOW);
            break;
        case 15:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            drawStepHeaderTitle(tft_, synthState_, instrument, subMode, false);
            stepCurrentInstrument_ = instrument;

            tft_->setCursorInPixel(112, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Step ");
            tft_->setCharColor(COLOR_YELLOW);
            seqPrintSmallInt(tft_, (stepCursor_ / 4) + 1);

            tft_->setCursorInPixel(176, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Sz:");
            tft_->setCharColor(COLOR_WHITE);
            drawStepSizeLabel(tft_, stepSize_);
            break;
        case 14:
            updateCurrentData();
            break;
        case 13: {
            const uint8_t *v = (const uint8_t *) &stepCurrentData_;
            drawStepDetailNoteCell(tft_, 6,   Y_START_SEQ + 32, "Note 1", v[3]);
            drawStepDetailNoteCell(tft_, 86,  Y_START_SEQ + 32, "Note 2", v[4]);
            drawStepDetailNoteCell(tft_, 166, Y_START_SEQ + 32, "Note 3", v[5]);
            break;
        }
        case 12: {
            const uint8_t *v = (const uint8_t *) &stepCurrentData_;
            drawStepDetailNoteCell(tft_, 6,   Y_START_SEQ + 90, "Note 4", v[6]);
            drawStepDetailNoteCell(tft_, 86,  Y_START_SEQ + 90, "Note 5", v[7]);

            tft_->fillArea(166, Y_START_SEQ + 90, 70, 38, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(166, Y_START_SEQ + 90);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Velo");
            tft_->setCursorInPixel(166, Y_START_SEQ + 104);
            if (countNormalNotes(v) > 0 && v[2] > 0) {
                tft_->setCharColor(COLOR_CYAN);
                tft_->print((int) v[2]);
            } else {
                tft_->setCharColor(COLOR_GRAY);
                tft_->print("---");
            }
            break;
        }
        case 11: {
            const uint8_t *v = (const uint8_t *) &stepCurrentData_;
            int count = countNormalNotes(v);
            tft_->fillArea(6, Y_START_SEQ + 148, 228, 14, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 150);
            if (seqIsHyperstep(v[3])) {
                tft_->setCharColor(COLOR_GOLD);
                seqPrintSmallStr(tft_, "Hyperstep");
            } else if (count > 0) {
                tft_->setCharColor(COLOR_CYAN);
                seqPrintSmallInt(tft_, count);
                seqPrintSmallStr(tft_, count > 1 ? " notes" : " note");
            } else {
                tft_->setCharColor(COLOR_GRAY);
                seqPrintSmallStr(tft_, "Empty step");
            }
            tft_->setCursorInPixel(142, Y_START_SEQ + 150);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "B1:Back B2:+");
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

static const char * const seqQuantGridLabels[7] = {
    "Off", "1/4", "1/8", "1/16", "1/32", "1/8T", "1/16T"
};

static void drawToolsCell(TftDisplay *tft, int x, int y, const char *label, const char *valStr, TFT_COLOR valCol) {
    tft->fillArea(x, y, 72, 38, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(x, y);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, label);
    tft->setCursorInPixel(x, y + 14);
    tft->setCharColor(valCol);
    tft->print(valStr);
}

static void drawToolsIntCell(TftDisplay *tft, int x, int y, const char *label, int val, const char *suffix, bool showSign, TFT_COLOR valCol) {
    tft->fillArea(x, y, 72, 38, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(x, y);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, label);
    tft->setCursorInPixel(x, y + 14);
    tft->setCharColor(valCol);
    if (showSign && val > 0) {
        tft->print('+');
    }
    tft->print(val);
    if (suffix != 0 && suffix[0] != '\0') {
        tft->print(suffix);
    }
}

void FMDisplaySequencer::refreshStepToolsByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    bool subMode = isEditingSub();

    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            seqUi.stepPlayheadCache = 0xFF;
            tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, COLOR_CYAN);
            break;
        case 15:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            drawStepHeaderTitle(tft_, synthState_, instrument, subMode, false);
            stepCurrentInstrument_ = instrument;

            tft_->setCursorInPixel(112, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_CYAN);
            seqPrintSmallStr(tft_, "Tools");

            if (sequencer_->getTrackQuantGrid((uint8_t) instrument) > 0u) {
                tft_->setCursorInPixel(176, Y_START_SEQ + 4);
                tft_->setCharColor(COLOR_YELLOW);
                seqPrintSmallStr(tft_, "LiveQ");
            }
            break;
        case 14:
            break;
        case 13: {
            uint8_t qGrid = sequencer_->getTrackQuantGrid((uint8_t) instrument);
            uint8_t qStr  = sequencer_->getTrackQuantStrength((uint8_t) instrument);
            drawToolsCell(tft_, 6, Y_START_SEQ + 32, "Grid",
                seqQuantGridLabels[qGrid < 7u ? qGrid : 0u],
                qGrid > 0u ? COLOR_CYAN : COLOR_GRAY);
            drawToolsIntCell(tft_, 86, Y_START_SEQ + 32, "Strength", (int) qStr, "%", false,
                qGrid > 0u ? COLOR_WHITE : COLOR_GRAY);
            drawToolsIntCell(tft_, 166, Y_START_SEQ + 32, "Shift", (int) seqUi.toolsShiftAcc, "", true,
                seqUi.toolsShiftAcc != 0 ? COLOR_YELLOW : COLOR_LIGHT_GRAY);
            break;
        }
        case 12: {
            uint8_t swing = sequencer_->getGlobalSwing();
            drawToolsIntCell(tft_, 6, Y_START_SEQ + 90, "Transp", (int) seqUi.toolsTrpAcc, "", true,
                seqUi.toolsTrpAcc != 0 ? COLOR_YELLOW : COLOR_LIGHT_GRAY);
            drawToolsIntCell(tft_, 86, Y_START_SEQ + 90, "Swing", (int) swing, "%", false,
                swing > 50u ? COLOR_GOLD : COLOR_WHITE);
            char modeLbl[8];
            if (subMode) {
                modeLbl[0] = 'S'; modeLbl[1] = 'u'; modeLbl[2] = 'b'; modeLbl[3] = ' ';
                modeLbl[4] = (char) ('1' + seqUi.editingSub);
                modeLbl[5] = '\0';
            } else {
                modeLbl[0] = 'T'; modeLbl[1] = 'r'; modeLbl[2] = 'a'; modeLbl[3] = 'c';
                modeLbl[4] = 'k'; modeLbl[5] = '\0';
            }
            drawToolsCell(tft_, 166, Y_START_SEQ + 90, "Mode",
                modeLbl, subMode ? COLOR_GOLD : COLOR_WHITE);
            break;
        }
        case 11: {
            tft_->fillArea(6, Y_START_SEQ + 148, 228, 14, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 150);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "B1:Back B2:Commit B5:Undo");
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

void FMDisplaySequencer::refreshStepSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (seqUi.editingTools) {
        refreshStepToolsByStep(instrument, refreshStatus, endRefreshStatus);
        return;
    }
    if (seqUi.editingStep) {
        refreshStepDetailByStep(instrument, refreshStatus, endRefreshStatus);
        return;
    }

    bool subMode = isEditingSub();

    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            seqUi.stepPlayheadCache = 0xFF;
            alignStepCursor(instrument);
            drawStepGridBars(tft_, getActiveMaxSubSteps(instrument), subMode);
            break;
        case 15: {
            // Clear title row + Enc 3 (Div) cell only so refresh(15, 15) on Div never wipes Curs/Sz/Note/Velo/Len
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 15, COLOR_BLACK);
            tft_->fillArea(166, Y_START_SEQ + 18, 68, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);

            drawStepHeaderTitle(tft_, synthState_, instrument, subMode, true);
            stepCurrentInstrument_ = instrument;

            // Enc 3 (col 3 = x 166, row 1 = y+18): Div
            tft_->setCursorInPixel(166, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Div:");
            tft_->setCharColor(COLOR_GREEN);
            tft_->printSmallChar('/');
            int curDiv = subMode ? (int) sequencer_->getSubClockDiv(seqUi.editingSub)
                                 : (int) sequencer_->getNoteClockDiv(instrument);
            seqPrintSmallInt(tft_, curDiv);

            tft_->fillArea(6, Y_START_SEQ + 42, 228, 1, subMode ? COLOR_GOLD : COLOR_DARK_YELLOW);
            stepRedrawSequenceIndex_ = 0;
            break;
        }
        case 14:
            if (!refreshSequence(instrument)) {
                refreshStatus++;
            }
            updateCurrentData();
            break;
        case 13: {
            for (int m = 0; m < 4; m++) {
                tft_->fillArea(X_START_STEP, Y_START_STEP + m * Y_HEIGHT - 17, 194, 3, COLOR_BLACK);
            }
            int x = X_START_STEP + (stepCursor_ % 64) * 3 + 1;
            int y = Y_START_STEP + (stepCursor_ / 64) * Y_HEIGHT;
            int maxInRow = 64 - (stepCursor_ % 64);
            int drawLen = (stepSize_ < maxInRow) ? stepSize_ : maxInRow;
            tft_->fillArea(x, y - 17, drawLen * 3, 3, COLOR_YELLOW);

            // Enc 1 (col 1 = x 6): Curs & Enc 2 (col 2 = x 86): Sz
            tft_->fillArea(6, Y_START_SEQ + 18, 158, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Curs:");
            tft_->setCharColor(COLOR_YELLOW);
            seqPrintSmallInt(tft_, (stepCursor_ / 4) + 1);

            tft_->setCursorInPixel(86, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Sz:");
            tft_->setCharColor(seqUi.stepSizeManual ? COLOR_WHITE : COLOR_GOLD);
            if (!seqUi.stepSizeManual) {
                tft_->printSmallChar('A');
                tft_->printSmallChar(':');
            }
            drawStepSizeLabel(tft_, stepSize_);
            break;
        }
        case 12: {
            // Enc 4 (col 1 = x 6): Note / Sub
            tft_->fillArea(6, Y_START_SEQ + 30, 78, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 30);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Note:");
            const uint8_t *v = (const uint8_t *) &stepCurrentData_;
            bool onSub = (!subMode && seqIsHyperstep(v[3]));
            if (onSub) {
                tft_->setCharColor(COLOR_GOLD);
                seqPrintSmallStr(tft_, "Sub");
                seqPrintSmallInt(tft_, (int) (v[3] - SEQ_STEP_SUB_BASE) + 1);
            } else {
                uint8_t firstNote = firstNormalNote(v);
                if (firstNote > 0) {
                    int octave = ((int) firstNote / 12) - 1;
                    int noteIndex = (int) firstNote % 12;
                    tft_->setCharColor(COLOR_YELLOW);
                    seqPrintSmallStr(tft_, seqNoteNames[noteIndex]);
                    seqPrintSmallInt(tft_, octave);
                }
            }
            if (!subMode && (onSub ? 1 : 0) != seqUi.cursorOnSubCache) {
                seqUi.cursorOnSubCache = onSub ? 1 : 0;
                tft_->drawSimpleButton(onSub ? "Sub>" : "Edit", 270, 29, 0, COLOR_BLACK, COLOR_GOLD);
            }
            break;
        }
        case 11: {
            // Enc 5 (bottom mid): Velo / Trp
            tft_->fillArea(84, Y_START_SEQ + 30, 80, 12, COLOR_BLACK);
            const uint8_t *v = (const uint8_t *) &stepCurrentData_;
            tft_->setCharBackgroundColor(COLOR_BLACK);
            if (!subMode && seqIsHyperstep(v[3])) {
                int trp = (int) v[2] - (int) SEQ_SUB_TRANSP_ZERO;
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->setCursorInPixel(86, Y_START_SEQ + 30);
                seqPrintSmallStr(tft_, "Trp:");
                tft_->setCharColor(COLOR_GOLD);
                if (trp > 0) tft_->printSmallChar('+');
                seqPrintSmallInt(tft_, trp);
            } else {
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->setCursorInPixel(86, Y_START_SEQ + 30);
                seqPrintSmallStr(tft_, "Velo:");
                if (v[2] > 0 && countNormalNotes(v) > 0) {
                    tft_->setCharColor(COLOR_WHITE);
                    seqPrintSmallInt(tft_, (int) v[2]);
                }
            }
            // Enc 6 (bottom right): Len
            tft_->fillArea(166, Y_START_SEQ + 30, 68, 12, COLOR_BLACK);
            tft_->setCursorInPixel(166, Y_START_SEQ + 30);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Len:");
            tft_->setCharColor(COLOR_WHITE);
            seqPrintSmallInt(tft_, getActiveStepCount(sequencer_, instrument));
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

bool FMDisplaySequencer::refreshSequence(int instrument) {
    bool subMode = isEditingSub();
    StepSeqValue *sequence = getActiveSequence(sequencer_, instrument);
    int numberOfBlocks = 0;
    int activeSubSteps = getActiveMaxSubSteps(instrument);
    while (stepRedrawSequenceIndex_ < 256 && numberOfBlocks < 10) {
        int noteCount = countStepNotes(sequence[stepRedrawSequenceIndex_]);
        if (noteCount == 0) {
            stepRedrawSequenceIndex_++;
        } else {
            int startBlock = stepRedrawSequenceIndex_;
            uint8_t v3 = sequence[startBlock].values[3];
            bool isHyperstep = (!subMode && seqIsHyperstep(v3));
            bool moreThanOneNote = (!isHyperstep && noteCount > 1);
            int size = 0;
            uint16_t unique = sequence[startBlock].unique;
            int rowEnd = ((startBlock / 64) + 1) * 64;
            while (stepRedrawSequenceIndex_ < rowEnd && stepRedrawSequenceIndex_ < 256
                    && countStepNotes(sequence[stepRedrawSequenceIndex_]) > 0
                    && sequence[stepRedrawSequenceIndex_].unique == unique) {
                size += 3;
                stepRedrawSequenceIndex_++;
            }
            if (size > 2) {
                size -= 2;
            }

            int x = X_START_STEP + (startBlock % 64) * 3 + 1;
            int y = Y_START_STEP + (startBlock / 64) * Y_HEIGHT;

            uint8_t col = COLOR_GRAY;
            if (startBlock < activeSubSteps) {
                col = isHyperstep ? COLOR_GOLD : (moreThanOneNote ? COLOR_CYAN : COLOR_BLUE);
            }
            tft_->fillArea(x, y - 10, size, 10, col);
            numberOfBlocks++;
        }
    }
    return (stepRedrawSequenceIndex_ == 256);
}

void FMDisplaySequencer::newNoteInSequence(int instrument, int start, int end, bool moreThanOneNote) {
    int activeSubSteps = getActiveMaxSubSteps(instrument);
    int pos = start;
    while (pos < end && pos < 256) {
        int rowEnd = ((pos / 64) + 1) * 64;
        int segEnd = (end < rowEnd) ? end : rowEnd;
        int x = X_START_STEP + (pos % 64) * 3 + 1;
        int y = Y_START_STEP + (pos / 64) * Y_HEIGHT;
        int size = (segEnd - pos) * 3 - 2;
        if (size < 1) size = 1;

        uint8_t col = (pos < activeSubSteps) ? (moreThanOneNote ? COLOR_CYAN : COLOR_BLUE) : COLOR_GRAY;
        tft_->fillArea(x, y - 10, size, 10, col);
        tft_->fillArea(x + size, y - 10, 2, 10, COLOR_BLACK);
        if (x >= 2) {
            tft_->fillArea(x - 2, y - 10, 2, 10, COLOR_BLACK);
        }
        pos = segEnd;
    }
}

void FMDisplaySequencer::clearSequence(int start, int end) {
    int pos = start;
    while (pos < end && pos < 256) {
        int rowEnd = ((pos / 64) + 1) * 64;
        int segEnd = (end < rowEnd) ? end : rowEnd;
        int x = X_START_STEP + (pos % 64) * 3;
        int y = Y_START_STEP + (pos / 64) * Y_HEIGHT;
        int size = (segEnd - pos) * 3;
        tft_->fillArea(x, y - 10, size, 10, COLOR_BLACK);
        pos = segEnd;
    }
}

int FMDisplaySequencer::getActiveMaxSubSteps(int instrument) const {
    int maxSub = getActiveStepCount(sequencer_, instrument) * 4;
    return (maxSub < 4) ? 4 : maxSub;
}

void FMDisplaySequencer::alignStepCursor(int instrument) {
    int maxSub = getActiveMaxSubSteps(instrument);
    if (!seqUi.stepSizeManual) {
        if (stepCursor_ < 0) stepCursor_ = 0;
        if (stepCursor_ >= maxSub) stepCursor_ = maxSub - 1;
        const StepSeqValue *sequence = getActiveSequence(sequencer_, instrument);
        if (countStepNotes(sequence[stepCursor_]) > 0) {
            snapCursorToEventAt(sequence, stepCursor_, maxSub, stepCursor_, stepSize_);
        } else {
            int cellStart = (stepCursor_ / 4) * 4;
            int cellEnd = cellStart + 4;
            if (cellEnd > maxSub) cellEnd = maxSub;
            int found = -1;
            for (int p = cellStart; p < cellEnd; ++p) {
                if (countStepNotes(sequence[p]) > 0) {
                    found = p;
                    break;
                }
            }
            if (found >= 0) {
                snapCursorToEventAt(sequence, found, maxSub, stepCursor_, stepSize_);
            } else {
                stepCursor_ = cellStart;
                stepSize_ = (maxSub - cellStart >= 4) ? 4 : (maxSub - cellStart);
                if (stepSize_ < 1) stepSize_ = 1;
            }
        }
        return;
    }
    if (stepSize_ > maxSub) {
        stepSize_ = maxSub;
    }
    if (stepSize_ < 1) {
        stepSize_ = 1;
    }
    stepCursor_ = (stepCursor_ / stepSize_) * stepSize_;
    if (stepCursor_ < 0) {
        stepCursor_ = 0;
    } else if (stepCursor_ >= maxSub) {
        stepCursor_ = ((maxSub - 1) / stepSize_) * stepSize_;
    }
}

void FMDisplaySequencer::moveStepCursor(int instrument, int stepDelta) {
    int maxSub = getActiveMaxSubSteps(instrument);
    if (seqUi.stepSizeManual) {
        stepCursor_ = (stepCursor_ / stepSize_) * stepSize_ + stepSize_ * stepDelta;
        if (stepCursor_ < 0) {
            stepCursor_ = ((maxSub - 1) / stepSize_) * stepSize_;
        } else if (stepCursor_ >= maxSub) {
            stepCursor_ = 0;
        }
        return;
    }

    // Auto-fit mode: snap exactly to each available event (any length or off-grid position),
    // and step cleanly on the 1/16 grid across empty rests.
    const StepSeqValue *sequence = getActiveSequence(sequencer_, instrument);

    int stepsToMove = (stepDelta >= 0) ? stepDelta : -stepDelta;
    for (int d = 0; d < stepsToMove; ++d) {
        if (stepDelta > 0) {
            int nextPos = stepCursor_ + stepSize_;
            if (nextPos >= maxSub) {
                nextPos = 0;
            }
            if (countStepNotes(sequence[nextPos]) > 0) {
                snapCursorToEventAt(sequence, nextPos, maxSub, stepCursor_, stepSize_);
                continue;
            }
            // Look ahead inside the current 1/16 cell for an off-grid event start
            int cellEnd = ((nextPos / 4) + 1) * 4;
            if (cellEnd > maxSub) cellEnd = maxSub;
            int found = -1;
            for (int p = nextPos + 1; p < cellEnd; ++p) {
                if (countStepNotes(sequence[p]) > 0) {
                    found = p;
                    break;
                }
            }
            if (found >= 0) {
                snapCursorToEventAt(sequence, found, maxSub, stepCursor_, stepSize_);
            } else {
                // Empty 1/16 slot
                int emptyPos = (nextPos % 4 == 0) ? nextPos : cellEnd;
                if (emptyPos >= maxSub) emptyPos = 0;
                if (countStepNotes(sequence[emptyPos]) > 0) {
                    snapCursorToEventAt(sequence, emptyPos, maxSub, stepCursor_, stepSize_);
                } else {
                    stepCursor_ = emptyPos;
                    stepSize_ = (maxSub - emptyPos >= 4) ? 4 : (maxSub - emptyPos);
                    if (stepSize_ < 1) stepSize_ = 1;
                }
            }
        } else {
            int prevPos = stepCursor_ - 1;
            if (prevPos < 0) {
                prevPos = maxSub - 1;
            }
            if (countStepNotes(sequence[prevPos]) > 0) {
                snapCursorToEventAt(sequence, prevPos, maxSub, stepCursor_, stepSize_);
                continue;
            }
            // Look back inside prevPos's 1/16 cell for an off-grid event
            int cellStart = (prevPos / 4) * 4;
            int found = -1;
            for (int p = prevPos - 1; p >= cellStart; --p) {
                if (countStepNotes(sequence[p]) > 0) {
                    found = p;
                    break;
                }
            }
            if (found >= 0) {
                snapCursorToEventAt(sequence, found, maxSub, stepCursor_, stepSize_);
            } else {
                stepCursor_ = cellStart;
                stepSize_ = (maxSub - cellStart >= 4) ? 4 : (maxSub - cellStart);
                if (stepSize_ < 1) stepSize_ = 1;
            }
        }
    }
}

bool FMDisplaySequencer::resizeStepCursor(int instrument, int ticks) {
    if (!seqUi.stepSizeManual) {
        // Leaving Auto mode: lock to nearest power-of-2 grid size
        seqUi.stepSizeManual = 1;
        int pow2 = 1;
        while (pow2 < stepSize_ && pow2 < 64) {
            pow2 *= 2;
        }
        stepSize_ = pow2;
        if (ticks < 0 && stepSize_ > 1) {
            stepSize_ /= 2;
        } else if (ticks > 0 && stepSize_ < 64) {
            stepSize_ *= 2;
        }
        alignStepCursor(instrument);
        return true;
    }
    if (ticks > 0) {
        if (stepSize_ >= 64) {
            return false;
        }
        stepSize_ *= 2;
    } else {
        if (stepSize_ <= 1) {
            // Turning below 1/64 returns to Auto-fit mode
            seqUi.stepSizeManual = 0;
            alignStepCursor(instrument);
            return true;
        }
        stepSize_ /= 2;
    }
    alignStepCursor(instrument);
    return true;
}

void FMDisplaySequencer::encoderTurnedStep(int instrument, int encoder, int ticks) {
    if (seqUi.editingTools) {
        if (encoder == 0) {
            int g = (int) sequencer_->getTrackQuantGrid((uint8_t) instrument) + (ticks > 0 ? 1 : -1);
            if (g < 0) g = 0;
            else if (g > 6) g = 6;
            sequencer_->setTrackQuantGrid((uint8_t) instrument, (uint8_t) g);
            refresh(15, 13);
            refresh(5, 4);
        } else if (encoder == 1) {
            int s = (int) sequencer_->getTrackQuantStrength((uint8_t) instrument) + ticks * 5;
            if (s < 0) s = 0;
            else if (s > 100) s = 100;
            sequencer_->setTrackQuantStrength((uint8_t) instrument, (uint8_t) s);
            refresh(13, 13);
            refresh(5, 4);
        } else if (encoder == 2) {
            sequencer_->rotateStepSequence(instrument, seqUi.editingSub, ticks);
            int acc = (int) seqUi.toolsShiftAcc + ticks;
            if (acc > 64) acc = 64;
            else if (acc < -64) acc = -64;
            seqUi.toolsShiftAcc = (int8_t) acc;
            refresh(13, 13);
        } else if (encoder == 3) {
            sequencer_->transposeStepSequence(instrument, seqUi.editingSub, ticks);
            int acc = (int) seqUi.toolsTrpAcc + ticks;
            if (acc > 48) acc = 48;
            else if (acc < -48) acc = -48;
            seqUi.toolsTrpAcc = (int8_t) acc;
            refresh(12, 12);
        } else if (encoder == 4) {
            int sw = (int) sequencer_->getGlobalSwing() + ticks;
            if (sw < 50) sw = 50;
            else if (sw > 75) sw = 75;
            sequencer_->setGlobalSwing((uint8_t) sw);
            refresh(12, 12);
        } else if (encoder == 5) {
            int m = (int) seqUi.editingSub + (ticks > 0 ? 1 : -1);
            if (m < -1) m = -1;
            else if (m >= SEQ_SUB_COUNT) m = SEQ_SUB_COUNT - 1;
            if (m != (int) seqUi.editingSub) {
                seqUi.editingSub = (int8_t) m;
                sequencer_->captureStepToolsUndo(instrument, seqUi.editingSub);
                seqUi.toolsShiftAcc = 0;
                seqUi.toolsTrpAcc = 0;
                refresh(15, 12);
                refresh(4, 4);
            }
        }
        return;
    }
    if (seqUi.editingStep) {
        if (encoder >= 0 && encoder <= 4) {
            sequencer_->changeStepNoteSlot(instrument, seqUi.editingSub, stepCursor_, stepSize_, encoder, ticks);
            refresh(14, 11);
        } else if (encoder == 5) {
            sequencer_->changeStepVelocity(instrument, seqUi.editingSub, stepCursor_, stepSize_, ticks);
            refresh(14, 11);
        }
        return;
    }

    bool subMode = isEditingSub();

    switch (encoder) {
        case 0: // Enc 1: Cursor
            moveStepCursor(instrument, ticks);
            refreshStepCursor();
            break;
        case 1: // Enc 2: StepSize
            if (resizeStepCursor(instrument, ticks)) {
                refreshStepCursor();
            }
            break;
        case 3: // Enc 4: Note (or Sub1..Sub6 on parent track)
            if (subMode) {
                sequencer_->subChangeCurrentNote(seqUi.editingSub, stepCursor_, stepSize_, ticks);
            } else {
                sequencer_->changeCurrentNote(instrument, stepCursor_, stepSize_, ticks);
            }
            refreshStepCursor();
            break;
        case 4: // Enc 5: Velocity (or per-step Sub Transpose on Hyperstep)
            if (subMode) {
                sequencer_->subChangeCurrentVelocity(seqUi.editingSub, stepCursor_, stepSize_, ticks);
            } else {
                sequencer_->changeCurrentVelocity(instrument, stepCursor_, stepSize_, ticks);
            }
            refreshStepCursor();
            break;
        case 5: { // Enc 6: Pattern length NLen (1..64)
            int curSteps = getActiveStepCount(sequencer_, instrument);
            int steps = curSteps + ticks;
            if (steps < 1) steps = 1;
            if (steps > 64) steps = 64;
            if (steps != curSteps) {
                if (subMode) {
                    sequencer_->setSubSteps(seqUi.editingSub, (uint8_t) steps);
                } else {
                    sequencer_->setNoteSteps(instrument, (uint8_t) steps);
                }
                alignStepCursor(instrument);
                drawStepGridBars(tft_, getActiveMaxSubSteps(instrument), subMode);
                refresh(15, 11);
            }
            break;
        }
    }
}

void FMDisplaySequencer::encoderTurnedWhileButtonPressed(int encoder6, int ticks, int button) {
    (void) encoder6;
    if (seqMode_ == SEQ_MODE_STEP && !isEditingSub() && !seqUi.editingStep) {
        if (button == BUTTON_PFM3_1) {
            sequencer_->changeCurrentNote(stepCurrentInstrument_, stepCursor_, stepSize_, ticks);
        } else if (button == BUTTON_PFM3_5) {
            sequencer_->changeCurrentVelocity(stepCurrentInstrument_, stepCursor_, stepSize_, ticks);
        }
    }
}

void FMDisplaySequencer::newNoteEntered(int instrumentNO) {
    (void) instrumentNO;
    bool subMode = isEditingSub();
    bool moreThanOneNote = subMode
        ? sequencer_->subRecordNotes(seqUi.editingSub, stepCursor_, stepSize_)
        : sequencer_->stepRecordNotes(stepCurrentInstrument_, stepCursor_, stepSize_);
    if (seqUi.editingStep) {
        refresh(14, 11);
        return;
    }
    newNoteInSequence(stepCurrentInstrument_, stepCursor_, stepCursor_ + stepSize_, moreThanOneNote);
    moveStepCursor(stepCurrentInstrument_, 1);
    refreshStepCursor();
}

void FMDisplaySequencer::refreshStepCursor() {
    updateCurrentData();
    refresh(13, 11);
}

void FMDisplaySequencer::updateCurrentData() {
    stepCurrentData_ = isEditingSub()
        ? sequencer_->getSubStepData(seqUi.editingSub, stepCursor_)
        : sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
}

void FMDisplaySequencer::tempoClickStep(int instrument) {
    if (isEditingSub() || seqUi.editingStep || seqUi.editingTools) {
        return;
    }
    if (sequencer_->consumeLiveStepDirty()) {
        stepRedrawSequenceIndex_ = 0;
        refresh(14, 14);
    }
    uint8_t curIdx = sequencer_->getLivePlayheadIndex((uint8_t) instrument);
    if (curIdx != seqUi.stepPlayheadCache) {
        if (seqUi.stepPlayheadCache < 255) {
            int ox = X_START_STEP + (seqUi.stepPlayheadCache % 64) * 3 + 1;
            int oy = Y_START_STEP + (seqUi.stepPlayheadCache / 64) * Y_HEIGHT - 13;
            tft_->fillArea(ox, oy, 3, 2, COLOR_BLACK);
        }
        seqUi.stepPlayheadCache = curIdx;
        if (curIdx < 255) {
            int nx = X_START_STEP + (curIdx % 64) * 3 + 1;
            int ny = Y_START_STEP + (curIdx / 64) * Y_HEIGHT - 13;
            tft_->fillArea(nx, ny, 3, 2, sequencer_->isLiveStepRecording() ? COLOR_RED : COLOR_GREEN);
        }
    }
}

bool FMDisplaySequencer::buttonPressedStep(int instrument, int button) {
    if (seqUi.editingTools) {
        switch (button) {
            case BUTTON_PFM3_1:
                seqUi.editingTools = 0;
                seqUi.editingSub = -1;
                refresh(16, 0);
                return true;
            case BUTTON_PFM3_2:
                if (sequencer_->getTrackQuantGrid((uint8_t) instrument) > 0u
                    && sequencer_->getTrackQuantStrength((uint8_t) instrument) > 0u) {
                    sequencer_->commitGridQuantize(instrument, seqUi.editingSub);
                    seqUi.btnFlashIdx = 1;
                    seqUi.btnFlashTicks = 2;
                    refresh(15, 0);
                }
                return true;
            case BUTTON_PFM3_3:
                sequencer_->scaleQuantizeStepSequence(instrument, seqUi.editingSub);
                seqUi.btnFlashIdx = 2;
                seqUi.btnFlashTicks = 2;
                refresh(15, 0);
                return true;
            case BUTTON_PFM3_4:
                sequencer_->humanizeStepSequenceVelocity(instrument, seqUi.editingSub);
                seqUi.btnFlashIdx = 3;
                seqUi.btnFlashTicks = 2;
                refresh(15, 0);
                return true;
            case BUTTON_PFM3_5:
                if (sequencer_->restoreStepToolsUndo(instrument, seqUi.editingSub)) {
                    seqUi.toolsShiftAcc = 0;
                    seqUi.toolsTrpAcc = 0;
                    seqUi.btnFlashIdx = 4;
                    seqUi.btnFlashTicks = 2;
                    refresh(15, 0);
                }
                return true;
            default:
                return false;
        }
    }
    switch (button) {
        case BUTTON_PFM3_1:
            if (seqUi.editingStep) {
                seqUi.editingStep = 0;
                refresh(16, 0);
            } else if (seqUi.editingSub >= 0) {
                seqUi.editingSub = -1;
                stepCursor_ = seqUi.parentStepCursor;
                refresh(16, 0);
            } else {
                sequencer_->setLiveStepRecording(0, false);
                uint64_t data = sequencer_->getStepData(instrument, stepCursor_);
                uint8_t v3 = ((uint8_t *) &data)[3];
                if (seqIsHyperstep(v3)) {
                    seqUi.parentStepCursor = stepCursor_;
                    seqUi.editingSub = (int8_t) (v3 - SEQ_STEP_SUB_BASE);
                    stepCursor_ = 0;
                } else {
                    seqUi.editingStep = 1;
                }
                refresh(16, 0);
            }
            return true;
        case BUTTON_PFM3_2:
            if (seqUi.editingStep) {
                moveStepCursor(instrument, 1);
                refresh(15, 11);
            } else if (seqUi.editingSub >= 0) {
                seqUi.editingStep = 1;
                refresh(16, 0);
            } else {
                // Step -> Perf (toggle symmetry on B2)
                enterScreen(SEQ_MODE_NORMAL);
            }
            return true;
        case BUTTON_PFM3_3:
            if (seqUi.editingStep || seqUi.editingSub >= 0) {
                return true;
            }
            sequencer_->setLiveStepRecording(0, false);
            sequencer_->captureStepToolsUndo(instrument, seqUi.editingSub);
            seqUi.toolsShiftAcc = 0;
            seqUi.toolsTrpAcc = 0;
            seqUi.editingTools = 1;
            refresh(16, 0);
            return true;
        case BUTTON_PFM3_4:
            sequencer_->setLiveStepRecording((uint8_t) instrument, !sequencer_->isLiveStepRecording());
            syncSeqTheme(instrument, false);
            refresh(3, 3);
            return true;
        case BUTTON_PFM3_5:
            if (seqUi.editingSub >= 0) {
                sequencer_->subClearPart(seqUi.editingSub, stepCursor_, stepSize_);
            } else {
                sequencer_->stepClearPart(instrument, stepCursor_, stepSize_);
            }
            if (seqUi.editingStep) {
                refresh(14, 11);
            } else {
                clearSequence(stepCursor_, stepCursor_ + stepSize_);
                moveStepCursor(instrument, 1);
                refreshStepCursor();
            }
            seqUi.btnFlashIdx = 4;
            seqUi.btnFlashTicks = 2;
            refresh(2, 2);
            return true;
        default:
            return false;
    }
}
