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

void FMDisplaySequencer::refreshStepSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    bool subMode = isEditingSub();

    switch (refreshStatus) {
        case 16: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            int totalSubSteps = getActiveStepCount(sequencer_, instrument) * 4;
            for (int m = 0; m < 4; m++) {
                uint8_t x = X_START_STEP;
                uint16_t y = Y_START_STEP + m * Y_HEIGHT;
                int barStart = m * 64;
                int activeInBar = totalSubSteps - barStart;
                if (activeInBar < 0) activeInBar = 0;
                if (activeInBar > 64) activeInBar = 64;

                tft_->fillArea(X_START_STEP, y, 192, 2, COLOR_DARK_GRAY);
                if (activeInBar > 0) {
                    tft_->fillArea(X_START_STEP, y, (uint8_t) (activeInBar * 3), 2, subMode ? COLOR_ORANGE : COLOR_WHITE);
                }
                for (int b = 0; b < 4; b++) {
                    int x2 = x + b * 48;
                    uint8_t tickColor = ((b * 16) < activeInBar) ? (subMode ? COLOR_ORANGE : COLOR_WHITE) : COLOR_DARK_GRAY;
                    tft_->fillArea(x2, y + 2, 2, 4, tickColor);
                }
            }
            break;
        }
        case 15: {
            // Clear only header row 1 (y+2..y+23) so refresh(15, 15) on NDiv/SDiv never wipes Note/Velo/Sz row!
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 21, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);

            if (subMode) {
                tft_->setCharColor(COLOR_ORANGE);
                tft_->setCursorInPixel(8, Y_START_SEQ + 6);
                tft_->print("SUB ");
                tft_->print((int) seqUi.editingSub + 1);
            } else {
                tft_->setCharColor(COLOR_YELLOW);
                tft_->setCursorInPixel(8, Y_START_SEQ + 6);
                tft_->print(instrument + 1);

                uint8_t srcCh = synthState_->mixerState.instrumentState_[instrument].midiChannel;
                tft_->setCursorInPixel(20, Y_START_SEQ + 8);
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

            tft_->setCharColor(COLOR_WHITE);
            tft_->setCursorInPixel(136, Y_START_SEQ + 8);
            seqPrintSmallInt(tft_, getActiveStepCount(sequencer_, instrument));
            tft_->printSmallChar('s');

            tft_->setCharColor(COLOR_GREEN);
            tft_->setCursorInPixel(164, Y_START_SEQ + 8);
            tft_->printSmallChar('/');
            int curDiv = subMode ? (int) sequencer_->getSubClockDiv(seqUi.editingSub)
                                 : (int) sequencer_->getNoteClockDiv(instrument);
            seqPrintSmallInt(tft_, curDiv);

            if (!subMode) {
                tft_->setCharColor(COLOR_CYAN);
                int seqNumber = sequencer_->getInstrumentStepSeq(instrument) + 1;
                tft_->setCursorInPixel(198, Y_START_SEQ + 6);
                tft_->print('#');
                tft_->print(seqNumber);
            }

            stepRedrawSequenceIndex_ = 0;

            tft_->setCharColor(COLOR_LIGHT_GRAY);
            tft_->setCursorInPixel(8, Y_START_SEQ + 25);
            seqPrintSmallStr(tft_, "Note:");
            tft_->setCursorInPixel(164, Y_START_SEQ + 25);
            seqPrintSmallStr(tft_, "Sz:");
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
            break;
        }
        case 12: {
            tft_->fillArea(46, Y_START_SEQ + 25, 38, 12, COLOR_BLACK);
            uint8_t v3 = ((uint8_t *) &stepCurrentData_)[3];
            if (v3 >= 128 && v3 < 134) {
                tft_->setCharColor(COLOR_ORANGE);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(46, Y_START_SEQ + 25);
                seqPrintSmallStr(tft_, "Sub");
                seqPrintSmallInt(tft_, (int) (v3 - 128) + 1);
            } else if (v3 > 0) {
                int octave = ((int) v3 / 12) - 1;
                int noteIndex = (int) v3 % 12;
                tft_->setCharColor(COLOR_YELLOW);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(46, Y_START_SEQ + 25);
                seqPrintSmallStr(tft_, seqNoteNames[noteIndex]);
                seqPrintSmallInt(tft_, octave);
            }
            break;
        }
        case 11: {
            tft_->fillArea(88, Y_START_SEQ + 25, 74, 12, COLOR_BLACK);
            uint8_t v3 = ((uint8_t *) &stepCurrentData_)[3];
            uint8_t v2 = ((uint8_t *) &stepCurrentData_)[2];
            tft_->setCharBackgroundColor(COLOR_BLACK);
            if (!subMode && v3 >= 128 && v3 < 134) {
                int trp = (int) v2 - 64;
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->setCursorInPixel(88, Y_START_SEQ + 25);
                seqPrintSmallStr(tft_, "Trp:");
                tft_->setCharColor(COLOR_ORANGE);
                if (trp > 0) tft_->printSmallChar('+');
                seqPrintSmallInt(tft_, trp);
            } else {
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                tft_->setCursorInPixel(88, Y_START_SEQ + 25);
                seqPrintSmallStr(tft_, "Velo:");
                if (v2 > 0 && v3 > 0) {
                    tft_->setCharColor(COLOR_WHITE);
                    tft_->setCursorInPixel(126, Y_START_SEQ + 25);
                    seqPrintSmallInt(tft_, (int) v2);
                }
            }
            tft_->fillArea(188, Y_START_SEQ + 25, 44, 12, COLOR_BLACK);
            tft_->setCharColor(COLOR_CYAN);
            tft_->setCursorInPixel(188, Y_START_SEQ + 25);
            if (stepSize_ == 1) seqPrintSmallStr(tft_, "1/64");
            else if (stepSize_ == 2) seqPrintSmallStr(tft_, "1/32");
            else if (stepSize_ == 4) seqPrintSmallStr(tft_, "1/16");
            else if (stepSize_ == 8) seqPrintSmallStr(tft_, "1/8");
            else if (stepSize_ == 16) seqPrintSmallStr(tft_, "1/4");
            else if (stepSize_ == 32) seqPrintSmallStr(tft_, "1/2");
            else seqPrintSmallStr(tft_, "1bar");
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
    StepSeqValue *sequence = subMode ? sequencer_->subGetSequence(seqUi.editingSub)
                                     : sequencer_->stepGetSequence(instrument);
    int numberOfBlocks = 0;
    int activeSubSteps = getActiveStepCount(sequencer_, instrument) * 4;
    while (stepRedrawSequenceIndex_ < 256 && numberOfBlocks < 10) {
        if (sequence[stepRedrawSequenceIndex_].values[3] == 0) {
            stepRedrawSequenceIndex_++;
        } else {
            int startBlock = stepRedrawSequenceIndex_;
            uint8_t v3 = sequence[startBlock].values[3];
            bool isHyperstep = (!subMode && v3 >= 128 && v3 < 134);
            bool moreThanOneNote = (!isHyperstep && sequence[startBlock].values[4] > 0);
            int size = 0;
            uint16_t unique = sequence[startBlock].unique;
            int rowEnd = ((startBlock / 64) + 1) * 64;
            while (stepRedrawSequenceIndex_ < rowEnd && stepRedrawSequenceIndex_ < 256
                    && sequence[stepRedrawSequenceIndex_].values[3] != 0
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
    if (seqUi.stepClearAllConfirm) {
        seqUi.stepClearAllConfirm = 0;
        refresh(2, 2);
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
                refresh(16, 11);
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
