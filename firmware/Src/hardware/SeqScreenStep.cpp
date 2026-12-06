/*
 * SeqScreenStep.cpp — Polymetric Step Sequencer grid, Hypersteps (Sub 1..6) & SUB editor
 */

#include "FMDisplaySequencerInternal.h"

static inline bool isEditingSub() {
    return (seqUi.editingSub >= 0 && seqUi.editingSub < 6);
}

static inline int getActiveStepCount(Sequencer *seq, int instrument) {
    return isEditingSub() ? (int) seq->getSubSteps(seqUi.editingSub) : (int) seq->getNoteSteps(instrument);
}

static void drawStepGridBars(TftDisplay *tft, int totalSubSteps, bool subMode) {
    uint8_t activeColor = subMode ? COLOR_ORANGE : COLOR_WHITE;
    for (int m = 0; m < 4; m++) {
        uint8_t x = X_START_STEP;
        uint16_t y = Y_START_STEP + m * Y_HEIGHT;
        int barStart = m * 64;
        int activeInBar = totalSubSteps - barStart;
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
    if (noteVal > 0 && noteVal < 128) {
        int octave = ((int) noteVal / 12) - 1;
        int noteIndex = (int) noteVal % 12;
        tft->setCharColor(COLOR_YELLOW);
        tft->print(seqNoteNames[noteIndex]);
        tft->print(octave);
    } else if (seqIsHyperstep(noteVal)) {
        tft->setCharColor(COLOR_ORANGE);
        tft->print("Sub");
        tft->print((int) (noteVal - SEQ_STEP_SUB_BASE) + 1);
    } else {
        tft->setCharColor(COLOR_GRAY);
        tft->print("---");
    }
}

static void drawStepSizeLabel(TftDisplay *tft, int stepSize) {
    if (stepSize == 1) seqPrintSmallStr(tft, "1/64");
    else if (stepSize == 2) seqPrintSmallStr(tft, "1/32");
    else if (stepSize == 4) seqPrintSmallStr(tft, "1/16");
    else if (stepSize == 8) seqPrintSmallStr(tft, "1/8");
    else if (stepSize == 16) seqPrintSmallStr(tft, "1/4");
    else if (stepSize == 32) seqPrintSmallStr(tft, "1/2");
    else seqPrintSmallStr(tft, "1bar");
}

void FMDisplaySequencer::refreshStepSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    bool subMode = isEditingSub();

    if (seqUi.editingStep) {
        switch (refreshStatus) {
            case 16:
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
                tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, COLOR_DARK_YELLOW);
                break;
            case 15: {
                tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                if (subMode) {
                    tft_->setCharColor(COLOR_ORANGE);
                    tft_->setCursorInPixel(6, Y_START_SEQ + 4);
                    seqPrintSmallStr(tft_, "SUB ");
                    seqPrintSmallInt(tft_, (int) seqUi.editingSub + 1);
                } else {
                    tft_->setCharColor(COLOR_YELLOW);
                    tft_->setCursorInPixel(6, Y_START_SEQ + 4);
                    seqPrintSmallInt(tft_, instrument + 1);

                    uint8_t srcCh = synthState_->mixerState.instrumentState_[instrument].midiChannel;
                    tft_->setCursorInPixel(16, Y_START_SEQ + 4);
                    tft_->setCharColor(COLOR_LIGHT_GRAY);
                    seqPrintSmallStr(tft_, "->");
                    seqPrintMidiChannel(tft_, srcCh, false);
                }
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
            }
            case 14:
                stepCurrentData_ = subMode
                    ? sequencer_->getSubStepData(seqUi.editingSub, stepCursor_)
                    : sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
                break;
            case 13: {
                uint8_t *v = (uint8_t *) &stepCurrentData_;
                drawStepDetailNoteCell(tft_, 6,   Y_START_SEQ + 32, "Note 1", v[3]);
                drawStepDetailNoteCell(tft_, 86,  Y_START_SEQ + 32, "Note 2", v[4]);
                drawStepDetailNoteCell(tft_, 166, Y_START_SEQ + 32, "Note 3", v[5]);
                break;
            }
            case 12: {
                uint8_t *v = (uint8_t *) &stepCurrentData_;
                drawStepDetailNoteCell(tft_, 6,   Y_START_SEQ + 90, "Note 4", v[6]);
                drawStepDetailNoteCell(tft_, 86,  Y_START_SEQ + 90, "Note 5", v[7]);

                // Enc 6: Velocity
                tft_->fillArea(166, Y_START_SEQ + 90, 70, 38, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(166, Y_START_SEQ + 90);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Velo");
                tft_->setCursorInPixel(166, Y_START_SEQ + 104);
                bool anyNote = false;
                for (int n = 3; n <= 7; n++) {
                    if (v[n] > 0 && v[n] < 128) anyNote = true;
                }
                if (anyNote && v[2] > 0) {
                    tft_->setCharColor(COLOR_CYAN);
                    tft_->print((int) v[2]);
                } else {
                    tft_->setCharColor(COLOR_GRAY);
                    tft_->print("---");
                }
                break;
            }
            case 11: {
                uint8_t *v = (uint8_t *) &stepCurrentData_;
                int count = 0;
                for (int n = 3; n <= 7; n++) {
                    if (v[n] > 0 && v[n] < 128) count++;
                }
                tft_->fillArea(6, Y_START_SEQ + 148, 228, 14, COLOR_BLACK);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(6, Y_START_SEQ + 150);
                if (seqIsHyperstep(v[3])) {
                    tft_->setCharColor(COLOR_ORANGE);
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
        return;
    }

    switch (refreshStatus) {
        case 16: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            drawStepGridBars(tft_, getActiveStepCount(sequencer_, instrument) * 4, subMode);
            break;
        }
        case 15: {
            // Clear title row + Enc 3 (Div) cell only so refresh(15, 15) on Div never wipes Curs/Sz/Note/Velo/Len
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 15, COLOR_BLACK);
            tft_->fillArea(166, Y_START_SEQ + 18, 68, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);

            // Title row (y+4): "1 ->Ch1 [123]" or "SUB 1" — unified small header across Step & CC
            if (subMode) {
                tft_->setCharColor(COLOR_ORANGE);
                tft_->setCursorInPixel(6, Y_START_SEQ + 4);
                seqPrintSmallStr(tft_, "SUB ");
                seqPrintSmallInt(tft_, (int) seqUi.editingSub + 1);
            } else {
                tft_->setCharColor(COLOR_YELLOW);
                tft_->setCursorInPixel(6, Y_START_SEQ + 4);
                seqPrintSmallInt(tft_, instrument + 1);

                uint8_t srcCh = synthState_->mixerState.instrumentState_[instrument].midiChannel;
                tft_->setCursorInPixel(16, Y_START_SEQ + 4);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "->");
                seqPrintMidiChannel(tft_, srcCh, false);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, " [");
                tft_->setCharColor(COLOR_YELLOW);
                if (srcCh == 0) {
                    seqPrintSmallInt(tft_, instrument + 1);
                } else {
                    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
                        const MixerInstrumentState &st = synthState_->mixerState.instrumentState_[t];
                        if (st.numberOfVoices > 0 && (st.midiChannel == srcCh || st.midiChannel == 0)) {
                            seqPrintSmallInt(tft_, t + 1);
                        }
                    }
                }
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->printSmallChar(']');
            }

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

            // Unified thin separator at y+42 (matches CC screen)
            tft_->fillArea(6, Y_START_SEQ + 42, 228, 1, COLOR_DARK_YELLOW);

            stepRedrawSequenceIndex_ = 0;
            break;
        }
        case 14: {
            if (!refreshSequence(instrument)) {
                refreshStatus++;
            }
            stepCurrentData_ = subMode
                ? sequencer_->getSubStepData(seqUi.editingSub, stepCursor_)
                : sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
            break;
        }
        case 13: {
            for (int m = 0; m < 4; m++) {
                tft_->fillArea(X_START_STEP, Y_START_STEP + m * Y_HEIGHT - 15, 194, 4, COLOR_BLACK);
            }
            int x = X_START_STEP + (stepCursor_ % 64) * 3 + 1;
            int y = Y_START_STEP + (stepCursor_ / 64) * Y_HEIGHT;
            int maxInRow = 64 - (stepCursor_ % 64);
            int drawLen = (stepSize_ < maxInRow) ? stepSize_ : maxInRow;
            tft_->fillArea(x, y - 15, drawLen * 3, 4, COLOR_YELLOW);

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
            tft_->setCharColor(COLOR_WHITE);
            if (stepSize_ == 1) seqPrintSmallStr(tft_, "1/64");
            else if (stepSize_ == 2) seqPrintSmallStr(tft_, "1/32");
            else if (stepSize_ == 4) seqPrintSmallStr(tft_, "1/16");
            else if (stepSize_ == 8) seqPrintSmallStr(tft_, "1/8");
            else if (stepSize_ == 16) seqPrintSmallStr(tft_, "1/4");
            else if (stepSize_ == 32) seqPrintSmallStr(tft_, "1/2");
            else seqPrintSmallStr(tft_, "1bar");
            break;
        }
        case 12: {
            // Enc 4 (col 1 = x 6): Note / Sub
            tft_->fillArea(6, Y_START_SEQ + 30, 78, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 30);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Note:");
            uint8_t *v = (uint8_t *) &stepCurrentData_;
            uint8_t v3 = v[3];
            bool onSub = (!subMode && seqIsHyperstep(v3));
            if (onSub) {
                tft_->setCharColor(COLOR_ORANGE);
                seqPrintSmallStr(tft_, "Sub");
                seqPrintSmallInt(tft_, (int) (v3 - SEQ_STEP_SUB_BASE) + 1);
            } else {
                uint8_t firstNote = 0;
                for (int n = 3; n <= 7; n++) {
                    if (v[n] > 0 && v[n] < 128) {
                        firstNote = v[n];
                        break;
                    }
                }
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
                if (onSub) {
                    tft_->drawSimpleButton("Sub>", 270, 29, 1, COLOR_ORANGE, COLOR_DARK_YELLOW);
                } else {
                    tft_->drawSimpleButton("Edit", 270, 29, 1, COLOR_YELLOW, COLOR_DARK_YELLOW);
                }
            }
            break;
        }
        case 11: {
            // Enc 5 (bottom mid): Velo / Trp
            tft_->fillArea(84, Y_START_SEQ + 30, 80, 12, COLOR_BLACK);
            uint8_t *v = (uint8_t *) &stepCurrentData_;
            uint8_t v3 = v[3];
            uint8_t v2 = v[2];
            tft_->setCharBackgroundColor(COLOR_BLACK);
            if (!subMode && seqIsHyperstep(v3)) {
                int trp = (int) v2 - 64;
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->setCursorInPixel(86, Y_START_SEQ + 30);
                seqPrintSmallStr(tft_, "Trp:");
                tft_->setCharColor(COLOR_ORANGE);
                if (trp > 0) tft_->printSmallChar('+');
                seqPrintSmallInt(tft_, trp);
            } else {
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->setCursorInPixel(86, Y_START_SEQ + 30);
                seqPrintSmallStr(tft_, "Velo:");
                bool anyNote = false;
                for (int n = 3; n <= 7; n++) {
                    if (v[n] > 0 && v[n] < 128) anyNote = true;
                }
                if (v2 > 0 && anyNote) {
                    tft_->setCharColor(COLOR_WHITE);
                    seqPrintSmallInt(tft_, (int) v2);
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

static inline int countStepNotes(const StepSeqValue &cell) {
    int count = 0;
    for (int n = 3; n <= 7; n++) {
        if (cell.values[n] != 0) count++;
    }
    return count;
}

bool FMDisplaySequencer::refreshSequence(int instrument) {
    bool subMode = isEditingSub();
    StepSeqValue *sequence = subMode ? sequencer_->subGetSequence(seqUi.editingSub)
                                     : sequencer_->stepGetSequence(instrument);
    int numberOfBlocks = 0;
    int activeSubSteps = getActiveStepCount(sequencer_, instrument) * 4;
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
                col = isHyperstep ? COLOR_ORANGE : (moreThanOneNote ? COLOR_CYAN : COLOR_BLUE);
            }
            tft_->fillArea(x, y - 10, size, 10, col);
            numberOfBlocks++;
        }
    }
    return (stepRedrawSequenceIndex_ == 256);
}

void FMDisplaySequencer::newNoteInSequence(int instrument, int start, int end, bool moreThanOneNote) {
    int activeSubSteps = getActiveStepCount(sequencer_, instrument) * 4;
    int pos = start;
    while (pos < end && pos < 256) {
        int rowEnd = ((pos / 64) + 1) * 64;
        int segEnd = (end < rowEnd) ? end : rowEnd;
        int x = X_START_STEP + (pos % 64) * 3 + 1;
        int y = Y_START_STEP + (pos / 64) * Y_HEIGHT;
        int size = (segEnd - pos) * 3 - 2;
        if (size < 1) size = 1;

        if (pos < activeSubSteps) {
            tft_->fillArea(x, y - 10, size, 10, moreThanOneNote ? COLOR_CYAN : COLOR_BLUE);
        } else {
            tft_->fillArea(x, y - 10, size, 10, COLOR_GRAY);
        }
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

void FMDisplaySequencer::encoderTurnedStep(int instrument, int encoder, int ticks) {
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
    int maxSub = getActiveStepCount(sequencer_, instrument) * 4;
    if (maxSub < 4) maxSub = 4;

    switch (encoder) {
        case 0: // Enc 1: Cursor
            stepCursor_ += stepSize_ * ticks;
            while (stepCursor_ < 0) stepCursor_ += maxSub;
            while (stepCursor_ >= maxSub) stepCursor_ -= maxSub;
            refreshStepCursor();
            break;
        case 1: // Enc 2: StepSize
            if (ticks > 0) {
                if (stepSize_ < 64) {
                    stepSize_ *= 2;
                    stepCursor_ = (stepCursor_ / stepSize_) * stepSize_;
                    if (stepCursor_ >= maxSub) stepCursor_ = 0;
                    refreshStepCursor();
                }
            } else {
                if (stepSize_ > 1) {
                    stepSize_ /= 2;
                    refreshStepCursor();
                }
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
                int newMaxSub = steps * 4;
                if (stepCursor_ >= newMaxSub) {
                    stepCursor_ = (newMaxSub > stepSize_) ? (newMaxSub - stepSize_) : 0;
                }
                // Update only the 4 thin bar lines + header/blocks (avoid clearing the full 236x166 area!)
                drawStepGridBars(tft_, newMaxSub, subMode);
                refresh(15, 11);
            }
            break;
        }
    }
}

void FMDisplaySequencer::encoderTurnedWhileButtonPressed(int encoder6, int ticks, int button) {
    (void) encoder6;
    if (seqMode_ == SEQ_MODE_STEP && !isEditingSub()) {
        if (button == BUTTON_PFM3_2) {
            sequencer_->changeCurrentNote(stepCurrentInstrument_, stepCursor_, stepSize_, ticks);
        } else if (button == BUTTON_PFM3_5) {
            sequencer_->changeCurrentVelocity(stepCurrentInstrument_, stepCursor_, stepSize_, ticks);
        }
    }
}

void FMDisplaySequencer::newNoteEntered(int instrumentNO) {
    (void) instrumentNO;
    bool subMode = isEditingSub();
    int maxSub = getActiveStepCount(sequencer_, stepCurrentInstrument_) * 4;
    if (maxSub < 4) maxSub = 4;
    bool moreThanOneNote = subMode
        ? sequencer_->subRecordNotes(seqUi.editingSub, stepCursor_, stepSize_)
        : sequencer_->stepRecordNotes(stepCurrentInstrument_, stepCursor_, stepSize_);
    if (seqUi.editingStep) {
        refresh(14, 11);
        return;
    }
    newNoteInSequence(stepCurrentInstrument_, stepCursor_, stepCursor_ + stepSize_, moreThanOneNote);
    stepCursor_ += stepSize_;
    if (stepCursor_ >= maxSub) {
        stepCursor_ -= maxSub;
    }
    refreshStepCursor();
}

void FMDisplaySequencer::refreshStepCursor() {
    stepCurrentData_ = isEditingSub()
        ? sequencer_->getSubStepData(seqUi.editingSub, stepCursor_)
        : sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
    refresh(13, 11);
}

void FMDisplaySequencer::updateCurrentData() {
    stepCurrentData_ = isEditingSub()
        ? sequencer_->getSubStepData(seqUi.editingSub, stepCursor_)
        : sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
}
