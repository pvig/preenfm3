/*
 * Copyright 2019 Xavier Hosxe
 *
 * Author: Xavier Hosxe (xavier . hosxe (at) gmail . com)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "FMDisplaySequencer.h"
#include "SynthState.h"
#include "TftDisplay.h"
#include "TftAlgo.h"
#include "Sequencer.h"
#include "preenfm3.h"

#define Y_START_SEQ   72
#define X_START_STEP  24
#define Y_START_STEP  (Y_START_SEQ + 56)
#define Y_HEIGHT      30
#define X_PERF_REC    133
#define X_PERF_MUTE   151
#define X_PERF_LEN    170

static const char *noteNames[] = {"C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"};

// Cached visual states & CC screen state in RAM_D3 (0 bytes DTCMRAM)
static uint8_t seqMotionStatusCache[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d3")));
static uint8_t seqActivatedCache[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d3")));
static uint8_t seqMemoryCache __attribute__((section(".ram_d3")));
static uint8_t ccSelectedLayer __attribute__((section(".ram_d3"))); // 0=ModW, 1..4=UserCC1..4, 5=All
static uint8_t stepClearAllConfirm __attribute__((section(".ram_d3")));

static uint8_t getMotionVisualState(Sequencer *seq, uint8_t inst) {
    if (seq->isMotionCapturing(inst)) {
        return 2;
    }
    return seq->hasMotion(inst) ? 1 : 0;
}

static void drawMotionBadge(TftDisplay *tft, uint8_t inst, uint8_t state) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(122, Y_START_SEQ + 9 + inst * 27);
    if (state == 2) {
        tft->setCharColor(COLOR_RED);
    } else if (state == 1) {
        tft->setCharColor(COLOR_CYAN);
    } else {
        tft->setCharColor(COLOR_DARK_GRAY);
    }
    tft->printSmallChar('M');
}

static void formatCCNumber(char *buf, uint8_t cc) {
    buf[0] = 'C';
    buf[1] = 'C';
    int p = 2;
    if (cc >= 100) buf[p++] = (char) ('0' + (cc / 100));
    if (cc >= 10)  buf[p++] = (char) ('0' + ((cc / 10) % 10));
    buf[p++] = (char) ('0' + (cc % 10));
    buf[p] = '\0';
}

static void printSmallStr(TftDisplay *tft, const char *s) {
    while (*s) {
        tft->printSmallChar(*s++);
    }
}

static void printSmallInt(TftDisplay *tft, int v) {
    if (v < 0) {
        tft->printSmallChar('-');
        v = -v;
    }
    if (v >= 100) {
        tft->printSmallChar((char) ('0' + (v / 100) % 10));
    }
    if (v >= 10) {
        tft->printSmallChar((char) ('0' + (v / 10) % 10));
    }
    tft->printSmallChar((char) ('0' + (v % 10)));
}

FMDisplaySequencer::FMDisplaySequencer() {
    seqMode_ = SEQ_MODE_NORMAL;
    stepSize_ = 16;
    stepCursor_ = 0;
    stepRedrawSequenceIndex_ = 0;
    stepCurrentInstrument_ = 0;
    stepCurrentData_ = 0;
    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        seqMotionStatusCache[i] = 0xFF;
        seqActivatedCache[i] = 0xFF;
    }
    seqMemoryCache = 0xFF;
    ccSelectedLayer = 0;
    stepClearAllConfirm = 0;
}

void FMDisplaySequencer::setSequencer(Sequencer *sequencer) {
    sequencer_ = sequencer;
}

void FMDisplaySequencer::newTimbre(int instrument, int &refreshStatus, int &endRefreshStatus) {
    stepClearAllConfirm = 0;
    if (seqMode_ == SEQ_MODE_STEP) {
        int maxSub = sequencer_->getNoteSteps(instrument) * 4;
        if (stepCursor_ >= maxSub) {
            stepCursor_ = 0;
        }
        refreshStatus = 16;
        endRefreshStatus = 1;
    } else if (seqMode_ == SEQ_MODE_CC) {
        refreshStatus = 16;
        endRefreshStatus = 1;
    } else {
        // Refresh all 6 tracks + Mute/Rec buttons (B4/B5 reflect selected track)
        refreshStatus = 14;
        endRefreshStatus = 1;
    }
}

void FMDisplaySequencer::drawEncoderHints() {
    // Kept for header compatibility; actual drawing is split across case 8 (line 1) and case 7 (line 2)
    // to keep TFTAction ring buffer usage well below TFTACTION_BUFFER_SIZE (128).
}

static void drawEncoderHintRow(TftDisplay *tft, int y, const char *c1, const char *c2, const char *c3) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(6, y);
    printSmallStr(tft, c1);
    tft->setCursorInPixel(86, y);
    printSmallStr(tft, c2);
    tft->setCursorInPixel(166, y);
    printSmallStr(tft, c3);
}

void FMDisplaySequencer::refreshSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (refreshStatus <= 16 && refreshStatus >= 9) {
        if (seqMode_ == SEQ_MODE_STEP) {
            refreshStepSequencerByStep(instrument, refreshStatus, endRefreshStatus);
            return;
        } else if (seqMode_ == SEQ_MODE_CC) {
            refreshCCSequencerByStep(instrument, refreshStatus, endRefreshStatus);
            return;
        }
    }

    switch (refreshStatus) {
        case 20:
            // Do NOT call tft_->pauseRefresh() here: TFTACTION_BUFFER_SIZE is 128,
            // and pausing across cases 20..1 overflows the ring buffer and drops early draw commands.
            tft_->clear();
            tft_->fillArea(0, 0, 240, 21, COLOR_DARK_YELLOW);
            tft_->setCursorInPixel(2, 2);
            tft_->print("SEQ ", COLOR_YELLOW, COLOR_DARK_YELLOW);
            tft_->print(sequencer_->getSequenceName(), COLOR_WHITE, COLOR_DARK_YELLOW);

            tft_->fillArea(0, Y_START_SEQ, 240, 2, COLOR_DARK_YELLOW);
            tft_->fillArea(0, Y_START_SEQ + 168, 240, 2, COLOR_DARK_YELLOW);
            tft_->fillArea(0, Y_START_SEQ + 2, 2, 166, COLOR_DARK_YELLOW);
            tft_->fillArea(238, Y_START_SEQ + 2, 2, 166, COLOR_DARK_YELLOW);
            break;
        case 19:
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(COLOR_WHITE);
            tft_->setCursor(2, 2);
            if (sequencer_->isExternalClockEnabled()) {
                tft_->print("Ext");
                tft_->setCursor(6, 2);
                tft_->print("   ");
            } else {
                tft_->print("Int");
                tft_->setCursor(6, 2);
                tft_->print(sequencer_->getTempo());
                if (sequencer_->getTempo() < 100) {
                    tft_->print(' ');
                }
            }
            break;
        case 18: {
            int mem = sequencer_->getMemory();
            seqMemoryCache = (uint8_t) mem;
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(mem < 90 ? COLOR_GRAY : COLOR_RED);
            tft_->setCursor(18, 2);
            if (mem < 10) {
                tft_->print(' ');
            }
            tft_->print(mem);
            tft_->print('%');
            break;
        }
        case 17:
            displayBeat();
            break;
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            break;
        case 15:
            tft_->setCharBackgroundColor(COLOR_BLACK);
            for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
                uint8_t seqAct = sequencer_->isSeqActivated(i) ? 1 : 0;
                seqActivatedCache[i] = seqAct;
                tft_->setCursorInPixel(6, Y_START_SEQ + 9 + i * 27);
                tft_->setCharColor(seqAct ? COLOR_RED : COLOR_DARK_GRAY);
                tft_->printSmallChar((char) 127);
                tft_->setCharColor(sequencer_->isStepActivated(i) ? COLOR_RED : COLOR_DARK_GRAY);
                tft_->printSmallChar((char) 127);
            }
            break;
        case 14:
        case 13:
        case 12:
        case 11:
        case 10:
        case 9: {
            uint8_t inst = (uint8_t) (14 - refreshStatus);
            int yRow = Y_START_SEQ + 7 + inst * 27;

            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(inst == instrument ? COLOR_YELLOW : COLOR_LIGHT_GRAY);
            tft_->setCursorInPixel(22, yRow);
            tft_->print(inst + 1);

            tft_->setCursorInPixel(38, yRow);
            tft_->print(synthState_->getTimbreName(inst), 7);

            uint8_t mState = getMotionVisualState(sequencer_, inst);
            seqMotionStatusCache[inst] = mState;
            drawMotionBadge(tft_, inst, mState);

            tft_->setCursorInPixel(X_PERF_REC, yRow);
            tft_->setCharColor(sequencer_->isRecording(inst) ? COLOR_RED : COLOR_GRAY);
            tft_->print((char) 145);

            tft_->setCursorInPixel(X_PERF_MUTE, yRow);
            tft_->setCharColor(sequencer_->isMuted(inst) ? COLOR_GRAY : COLOR_GREEN);
            tft_->print((char) 144);

            // Clear length + div + transpose area (166..236)
            tft_->fillArea(166, yRow, 70, 16, COLOR_BLACK);
            uint8_t nSteps = sequencer_->getNoteSteps(inst);
            uint8_t mSteps = sequencer_->getMotionSteps(inst);
            tft_->setCursorInPixel(166, yRow + 2);
            tft_->setCharColor(COLOR_WHITE);
            printSmallInt(tft_, nSteps);
            if (mSteps > 0) {
                tft_->setCharColor(COLOR_CYAN);
                tft_->printSmallChar('/');
                printSmallInt(tft_, mSteps);
            } else {
                tft_->setCharColor(COLOR_GRAY);
                tft_->printSmallChar('s');
            }

            uint8_t nDiv = sequencer_->getNoteClockDiv(inst);
            if (nDiv > 1) {
                tft_->setCursorInPixel(201, yRow + 2);
                tft_->setCharColor(COLOR_GREEN);
                tft_->printSmallChar('/');
                printSmallInt(tft_, nDiv);
            }

            int8_t trp = sequencer_->getTranspose(inst);
            bool kTrp = sequencer_->isKeyTranspose(inst);
            if (kTrp || trp != 0) {
                tft_->setCursorInPixel(nDiv > 1 ? 216 : (kTrp ? 206 : 211), yRow + 2);
                if (kTrp) {
                    tft_->setCharColor(COLOR_CYAN);
                    tft_->printSmallChar('K');
                }
                if (trp != 0 || !nDiv || nDiv == 1) {
                    tft_->setCharColor(COLOR_YELLOW);
                    if (trp > 0) {
                        tft_->printSmallChar('+');
                    }
                    printSmallInt(tft_, trp);
                }
            }
            break;
        }
        case 8:
            tft_->fillArea(0, 242, 240, 26, COLOR_BLACK);
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_GREEN);
                tft_->setCursorInPixel(28, 250);
                printSmallStr(tft_, "MUTE 1..6 (Menu:Back)");
            } else if (seqMode_ == SEQ_MODE_NORMAL) {
                drawEncoderHintRow(tft_, 244, "1:Clk", "2:BPM", "3:NDiv");
            } else if (seqMode_ == SEQ_MODE_STEP) {
                drawEncoderHintRow(tft_, 244, "1:Curs", "2:Size", "3:NDiv");
            } else if (seqMode_ == SEQ_MODE_CC) {
                drawEncoderHintRow(tft_, 244, "1:NLen", "2:CCLen", "3:NDiv");
            }
            break;
        case 7:
            if (seqMode_ == SEQ_MODE_NORMAL) {
                drawEncoderHintRow(tft_, 256, "4:NLen", "5:CCLen", "6:Trp");
            } else if (seqMode_ == SEQ_MODE_STEP) {
                drawEncoderHintRow(tft_, 256, "4:Note", "5:Velo", "6:NLen");
            } else if (seqMode_ == SEQ_MODE_CC) {
                drawEncoderHintRow(tft_, 256, "4:Layer", "5:CCDiv", "B3:Clr");
            }
            break;
        case 6:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("1", 270, 29, 0,
                    sequencer_->isMuted(0) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_NORMAL) {
                bool kTrp = sequencer_->isKeyTranspose((uint8_t) instrument);
                tft_->drawSimpleButton("KTrp", 270, 29, 0,
                    kTrp ? COLOR_BLACK : COLOR_WHITE,
                    kTrp ? COLOR_YELLOW : COLOR_DARK_YELLOW);
            } else {
                tft_->drawSimpleButton("Perf", 270, 29, 0, COLOR_WHITE, COLOR_DARK_YELLOW);
            }
            break;
        case 5:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("2", 270, 29, 1,
                    sequencer_->isMuted(1) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_STEP) {
                tft_->drawSimpleButton("ClrSt", 270, 29, 1, COLOR_ORANGE, COLOR_DARK_YELLOW);
            } else {
                tft_->drawSimpleButton("Step", 270, 29, 1, COLOR_WHITE, COLOR_DARK_YELLOW);
            }
            break;
        case 4:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("3", 270, 29, 2,
                    sequencer_->isMuted(2) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_CC) {
                tft_->drawSimpleButton("ClrCC", 270, 29, 2, COLOR_BLACK, COLOR_CYAN);
            } else {
                tft_->drawSimpleButton("CC", 270, 29, 2, COLOR_CYAN, COLOR_DARK_YELLOW);
            }
            break;
        case 3:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("4", 270, 29, 3,
                    sequencer_->isMuted(3) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else {
                bool muted = sequencer_->isMuted(instrument);
                tft_->drawSimpleButton("Mute", 270, 29, 3,
                    muted ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            }
            break;
        case 2:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("5", 270, 29, 4,
                    sequencer_->isMuted(4) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_STEP) {
                if (stepClearAllConfirm) {
                    tft_->drawSimpleButton("Sure?", 270, 29, 4, COLOR_WHITE, COLOR_RED);
                } else {
                    tft_->drawSimpleButton("ClrAl", 270, 29, 4, COLOR_RED, COLOR_DARK_YELLOW);
                }
            } else {
                bool rec = sequencer_->isRecording(instrument);
                tft_->drawSimpleButton("Rec", 270, 29, 4,
                    rec ? COLOR_WHITE : COLOR_RED,
                    rec ? COLOR_RED : COLOR_DARK_YELLOW);
            }
            break;
        case 1:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("6", 270, 29, 5,
                    sequencer_->isMuted(5) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else {
                refreshPlayButton();
            }
            break;
    }

    if (refreshStatus == endRefreshStatus) {
        endRefreshStatus = 0;
        refreshStatus = 0;
    }
}

void FMDisplaySequencer::refreshStepSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    switch (refreshStatus) {
        case 16: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            int totalSubSteps = sequencer_->getNoteSteps(instrument) * 4;
            for (int m = 0; m < 4; m++) {
                uint8_t x = X_START_STEP;
                uint16_t y = Y_START_STEP + m * Y_HEIGHT;
                int barStart = m * 64;
                int activeInBar = totalSubSteps - barStart;
                if (activeInBar < 0) activeInBar = 0;
                if (activeInBar > 64) activeInBar = 64;

                // Full bar in dark gray, active portion in white
                tft_->fillArea(X_START_STEP, y, 192, 2, COLOR_DARK_GRAY);
                if (activeInBar > 0) {
                    tft_->fillArea(X_START_STEP, y, (uint8_t) (activeInBar * 3), 2, COLOR_WHITE);
                }
                for (int b = 0; b < 4; b++) {
                    int x2 = x + b * 48;
                    uint8_t tickColor = ((b * 16) < activeInBar) ? COLOR_WHITE : COLOR_DARK_GRAY;
                    tft_->fillArea(x2, y + 2, 2, 4, tickColor);
                }
            }
            break;
        }
        case 15: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 36, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(COLOR_YELLOW);
            tft_->setCursorInPixel(8, Y_START_SEQ + 6);
            tft_->print(instrument + 1);
            tft_->print(' ');
            tft_->print(synthState_->getTimbreName(instrument), 8);

            stepCurrentInstrument_ = instrument;

            tft_->setCharColor(COLOR_WHITE);
            tft_->setCursorInPixel(136, Y_START_SEQ + 8);
            printSmallInt(tft_, sequencer_->getNoteSteps(instrument));
            tft_->printSmallChar('s');

            tft_->setCharColor(COLOR_GREEN);
            tft_->setCursorInPixel(164, Y_START_SEQ + 8);
            tft_->printSmallChar('/');
            printSmallInt(tft_, sequencer_->getNoteClockDiv(instrument));

            tft_->setCharColor(COLOR_CYAN);
            int seqNumber = sequencer_->getInstrumentStepSeq(instrument) + 1;
            tft_->setCursorInPixel(192, Y_START_SEQ + 6);
            tft_->print('#');
            tft_->print(seqNumber);

            stepRedrawSequenceIndex_ = 0;

            tft_->setCharColor(COLOR_LIGHT_GRAY);
            tft_->setCursorInPixel(8, Y_START_SEQ + 25);
            printSmallStr(tft_, "Note:");
            tft_->setCursorInPixel(88, Y_START_SEQ + 25);
            printSmallStr(tft_, "Velo:");
            tft_->setCursorInPixel(164, Y_START_SEQ + 25);
            printSmallStr(tft_, "Sz:");
            break;
        }
        case 14: {
            if (!refreshSequence(instrument)) {
                refreshStatus++;
            }
            stepCurrentData_ = sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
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
            // Display midi note
            tft_->fillArea(46, Y_START_SEQ + 25, 38, 12, COLOR_BLACK);
            int midiNote = (int) ((uint8_t *) &stepCurrentData_)[3];
            if (midiNote > 0) {
                int octave = (midiNote / 12) - 1;
                int noteIndex = midiNote % 12;
                tft_->setCharColor(COLOR_YELLOW);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(46, Y_START_SEQ + 25);
                printSmallStr(tft_, noteNames[noteIndex]);
                printSmallInt(tft_, octave);
            }
            break;
        }
        case 11: {
            // Display velocity & step size
            tft_->fillArea(126, Y_START_SEQ + 25, 34, 12, COLOR_BLACK);
            int velocity = (int) ((uint8_t *) &stepCurrentData_)[2];
            if (velocity > 0) {
                tft_->setCharColor(COLOR_WHITE);
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(126, Y_START_SEQ + 25);
                printSmallInt(tft_, velocity);
            }
            tft_->fillArea(188, Y_START_SEQ + 25, 44, 12, COLOR_BLACK);
            tft_->setCharColor(COLOR_CYAN);
            tft_->setCursorInPixel(188, Y_START_SEQ + 25);
            if (stepSize_ == 1) printSmallStr(tft_, "1/64");
            else if (stepSize_ == 2) printSmallStr(tft_, "1/32");
            else if (stepSize_ == 4) printSmallStr(tft_, "1/16");
            else if (stepSize_ == 8) printSmallStr(tft_, "1/8");
            else if (stepSize_ == 16) printSmallStr(tft_, "1/4");
            else if (stepSize_ == 32) printSmallStr(tft_, "1/2");
            else printSmallStr(tft_, "1bar");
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

void FMDisplaySequencer::refreshCCSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            break;
        case 15: {
            // Clear header area cleanly so changing NLen/CCLen never leaves trailing characters
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 38, COLOR_BLACK);
            // Track header + polymetric phase summary
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(COLOR_YELLOW);
            tft_->setCursorInPixel(8, Y_START_SEQ + 6);
            tft_->print(instrument + 1);
            tft_->print(' ');
            tft_->print(synthState_->getTimbreName(instrument), 8);

            tft_->setCursorInPixel(8, Y_START_SEQ + 25);
            tft_->setCharColor(COLOR_WHITE);
            printSmallStr(tft_, "N:");
            printSmallInt(tft_, sequencer_->getNoteSteps(instrument));
            tft_->printSmallChar('s');
            tft_->setCharColor(COLOR_GREEN);
            tft_->printSmallChar('/');
            printSmallInt(tft_, sequencer_->getNoteClockDiv(instrument));

            tft_->setCursorInPixel(110, Y_START_SEQ + 25);
            tft_->setCharColor(COLOR_CYAN);
            printSmallStr(tft_, "CC:");
            uint8_t mSteps = sequencer_->getMotionSteps(instrument);
            if (mSteps == 0) {
                printSmallStr(tft_, "Sync");
            } else {
                printSmallInt(tft_, mSteps);
                tft_->printSmallChar('s');
            }
            tft_->setCharColor(COLOR_GREEN);
            uint8_t mDiv = sequencer_->getMotionClockDiv(instrument);
            if (mDiv == 0) {
                printSmallStr(tft_, " =");
            } else {
                tft_->printSmallChar('/');
                printSmallInt(tft_, mDiv);
            }
            tft_->fillArea(6, Y_START_SEQ + 39, 228, 1, COLOR_DARK_YELLOW);
            break;
        }
        case 14:
        case 13:
        case 12:
        case 11:
        case 10:
        case 9: {
            uint8_t row = (uint8_t) (14 - refreshStatus); // 0=ModW, 1..4=UserCC1..4, 5=All
            int y = Y_START_SEQ + 46 + row * 20;
            bool selected = (row == ccSelectedLayer);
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
                formatCCNumber(ccStr, ccNum);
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
            printSmallStr(tft_, nameBuf);

            tft_->setCursorInPixel(184, y + 2);
            if (recLive && (row == 5 || has)) {
                tft_->setCharColor(COLOR_RED);
                printSmallStr(tft_, "REC");
            } else if (has) {
                tft_->setCharColor(COLOR_CYAN);
                printSmallStr(tft_, "ON ");
            } else {
                tft_->setCharColor(COLOR_DARK_GRAY);
                printSmallStr(tft_, "-- ");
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

void FMDisplaySequencer::refreshPlayButton() {
    tft_->drawSimpleButton("\x93", 270, 29, 5, sequencer_->isRunning() ? COLOR_BLACK : COLOR_LIGHT_GRAY,
        sequencer_->isRunning() ? COLOR_YELLOW : COLOR_DARK_YELLOW);
}

// stepRedrawSequenceIndex must have been initialized before the first call
bool FMDisplaySequencer::refreshSequence(int instrument) {
    StepSeqValue *sequence = sequencer_->stepGetSequence(instrument);
    int numberOfBlocks = 0;
    int activeSubSteps = sequencer_->getNoteSteps(instrument) * 4;
    while (stepRedrawSequenceIndex_ < 256 && numberOfBlocks < 10) {
        if (sequence[stepRedrawSequenceIndex_].values[3] == 0) {
            stepRedrawSequenceIndex_++;
        } else {
            int startBlock = stepRedrawSequenceIndex_;
            bool moreThanOneNote = (sequence[stepRedrawSequenceIndex_].values[4] > 0);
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

            if (startBlock < activeSubSteps) {
                tft_->fillArea(x, y - 10, size, 10, moreThanOneNote ? COLOR_CYAN : COLOR_BLUE);
            } else {
                tft_->fillArea(x, y - 10, size, 10, COLOR_GRAY);
            }
            numberOfBlocks++;
        }
    }
    return (stepRedrawSequenceIndex_ == 256);
}

void FMDisplaySequencer::newNoteInSequence(int instrument, int start, int end, bool moreThanOneNote) {
    int activeSubSteps = sequencer_->getNoteSteps(instrument) * 4;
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

void FMDisplaySequencer::noteOn(int instrument, bool show) {
    if (unlikely(*refreshStatusP_ != 0)) {
        return;
    }
    if (likely(seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE)) {
        tft_->setCharBackgroundColor(COLOR_BLACK);
        tft_->setCursorInPixel(X_PERF_REC, Y_START_SEQ + 7 + instrument * 27);
        tft_->setCharColor(sequencer_->isRecording(instrument) ? COLOR_RED : COLOR_GRAY);
        tft_->print((char) (145 + (show ? 1 : 0)));
    }
}

void FMDisplaySequencer::displayBeat() {
    if (unlikely(synthState_->fullState.synthMode == SYNTH_MODE_SEQUENCER)) {
        float precount = sequencer_->getPrecount();
        uint8_t measure;
        uint8_t beat;
        tft_->setCharBackgroundColor(COLOR_BLACK);
        if (precount > 0) {
            tft_->setCharColor(COLOR_RED);
            measure = (uint8_t) (precount / 1024);
            beat = (uint8_t) ((precount - measure * 1024) / 256);
            tft_->fillArea(0, 62, 240, 4, COLOR_DARK_GRAY);
            tft_->fillArea(180 - beat * 60, 62, 60, 4, COLOR_RED);
        } else {
            measure = sequencer_->getMeasure();
            beat = sequencer_->getBeat();

            tft_->fillArea(0, 62, 240, 4, COLOR_DARK_GRAY);
            tft_->fillArea((beat - 1) * 60, 62, 60, 4, COLOR_BLUE);
            tft_->fillArea(measure * 60, 62, 20, 4, COLOR_CYAN);

            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCharColor(sequencer_->isRunning() ? COLOR_WHITE : COLOR_GRAY);
        }
        tft_->setCursor(11, 2);
        tft_->print(measure + 1);
        tft_->print(':');
        tft_->print(beat);
    }
}

void FMDisplaySequencer::encoderTurned(int instrument, int encoder, int ticks) {
    // Enc 3 (encoder == 2): Note Clock Divider (1..8) across all 3 screens
    if (encoder == 2) {
        int div = (int) sequencer_->getNoteClockDiv(instrument) + (ticks > 0 ? 1 : -1);
        if (div < 1) div = 1;
        if (div > 8) div = 8;
        if (div != (int) sequencer_->getNoteClockDiv(instrument)) {
            sequencer_->setNoteClockDiv(instrument, (uint8_t) div);
            if (seqMode_ == SEQ_MODE_STEP || seqMode_ == SEQ_MODE_CC) {
                refresh(15, 15);
            } else {
                refreshInstrument(instrument);
            }
        }
        return;
    }

    if (seqMode_ == SEQ_MODE_STEP) {
        if (stepClearAllConfirm) {
            stepClearAllConfirm = 0;
            refresh(2, 2);
        }
        int maxSub = sequencer_->getNoteSteps(instrument) * 4;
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
            case 3: // Enc 4: Note (direct, no button hold required!)
                sequencer_->changeCurrentNote(instrument, stepCursor_, stepSize_, ticks);
                refreshStepCursor();
                break;
            case 4: // Enc 5: Velocity (direct, no button hold required!)
                sequencer_->changeCurrentVelocity(instrument, stepCursor_, stepSize_, ticks);
                refreshStepCursor();
                break;
            case 5: { // Enc 6: Pattern length NLen (1..64 sixteenth-note steps for polyrhythms)
                int steps = (int) sequencer_->getNoteSteps(instrument) + ticks;
                if (steps < 1) steps = 1;
                if (steps > 64) steps = 64;
                if (steps != (int) sequencer_->getNoteSteps(instrument)) {
                    sequencer_->setNoteSteps(instrument, (uint8_t) steps);
                    int newMaxSub = steps * 4;
                    if (stepCursor_ >= newMaxSub) {
                        stepCursor_ = (newMaxSub > stepSize_) ? (newMaxSub - stepSize_) : 0;
                    }
                    refresh(16, 11);
                }
                break;
            }
        }
        return;
    }

    if (seqMode_ == SEQ_MODE_CC) {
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
            case 3: { // Enc 4: Select CC Layer (0..5)
                int layer = (int) ccSelectedLayer + (ticks > 0 ? 1 : -1);
                if (layer < 0) layer = 0;
                if (layer > 5) layer = 5;
                if (layer != (int) ccSelectedLayer) {
                    ccSelectedLayer = (uint8_t) layer;
                    refresh(14, 9);
                }
                break;
            }
            case 4: { // Enc 5: Independent CC Clock Divider (0=Sync to NDiv, 1..8=/1../8)
                int cur = (int) sequencer_->getMotionClockDiv(instrument);
                int div = cur + (ticks > 0 ? 1 : -1);
                if (div < 0) div = 0;
                if (div > 8) div = 8;
                if (div != cur) {
                    sequencer_->setMotionClockDiv(instrument, (uint8_t) div);
                    refresh(15, 15);
                }
                break;
            }
        }
        return;
    }

    // SEQ_MODE_NORMAL (Perf) or SEQ_MODE_MUTE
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
        case 3: { // Enc 4: NoteLen (1..64 steps)
            int steps = (int) sequencer_->getNoteSteps(instrument) + ticks;
            if (steps < 1) steps = 1;
            if (steps > 64) steps = 64;
            if (steps != (int) sequencer_->getNoteSteps(instrument)) {
                sequencer_->setNoteSteps(instrument, (uint8_t) steps);
                refreshInstrument(instrument);
            }
            break;
        }
        case 4: { // Enc 5: CCLen (0=Sync, 1..64; leaving Sync starts from NoteSteps +/- 1)
            int cur = (int) sequencer_->getMotionSteps(instrument);
            int base = (cur == 0) ? (int) sequencer_->getNoteSteps(instrument) : cur;
            int mSteps = base + ticks;
            if (mSteps < 0) mSteps = 0;
            if (mSteps > 64) mSteps = 64;
            if (mSteps != cur) {
                sequencer_->setMotionSteps(instrument, (uint8_t) mSteps);
                refreshInstrument(instrument);
            }
            break;
        }
        case 5: { // Enc 6: Transpose (-24..+24)
            int trp = (int) sequencer_->getTranspose(instrument) + ticks;
            if (trp < -24) trp = -24;
            if (trp > 24) trp = 24;
            if (trp != (int) sequencer_->getTranspose(instrument)) {
                sequencer_->setTranspose(instrument, (int16_t) trp);
                refreshInstrument(instrument);
            }
            break;
        }
    }
}

void FMDisplaySequencer::buttonLongPressed(int instrument, int button) {
    // B6 long press: Stop + Rewind (always active)
    if (button == BUTTON_PFM3_6) {
        sequencer_->stop();
        sequencer_->rewind();
        refresh(17, 17);
        refreshPlayButton();
        return;
    }

    switch (button) {
        case BUTTON_PFM3_1:
            // Long press B1: Quick Mute 1..6 overlay
            sequencer_->setStepMode(false);
            seqMode_ = SEQ_MODE_MUTE;
            refresh(16, 0);
            break;
        case BUTTON_PFM3_2:
            // Long press B2: Clear all steps of selected track
            stepCursor_ = 0;
            sequencer_->stepClearAll(instrument);
            if (seqMode_ == SEQ_MODE_STEP) {
                refresh(16, 11);
            } else {
                refresh(15, 15);
            }
            break;
        case BUTTON_PFM3_3:
            // Long press B3: Clear all CC motion of selected track
            sequencer_->clearCC((uint8_t) instrument);
            refresh(18, 0);
            break;
        case BUTTON_PFM3_4:
            // Long press B4: Clear Notes + CC of selected track
            sequencer_->clear((uint8_t) instrument);
            refresh(18, 0);
            break;
        case BUTTON_PFM3_5:
            // Long press B5: Reset entire sequence
            sequencer_->stop();
            sequencer_->reset(true);
            refresh(19, 0);
            break;
    }
}

void FMDisplaySequencer::encoderTurnedWhileButtonPressed(int encoder6, int ticks, int button) {
    // Kept for compatibility, though direct Enc 4/5 editing in Step mode removes the need for 2-hand combos
    if (seqMode_ == SEQ_MODE_STEP) {
        if (button == BUTTON_PFM3_2) {
            sequencer_->changeCurrentNote(stepCurrentInstrument_, stepCursor_, stepSize_, ticks);
        } else if (button == BUTTON_PFM3_5) {
            sequencer_->changeCurrentVelocity(stepCurrentInstrument_, stepCursor_, stepSize_, ticks);
        }
    }
}

void FMDisplaySequencer::buttonPressed(int instrument, int button) {
    // Pressing hardware SEQ button while inside Step/CC/Mute returns to Perf (menu-up)
    if (button == BUTTON_PFM3_SEQUENCER) {
        if (seqMode_ != SEQ_MODE_NORMAL) {
            stepClearAllConfirm = 0;
            seqMode_ = SEQ_MODE_NORMAL;
            sequencer_->setStepMode(false);
            refresh(16, 0);
        }
        return;
    }

    // Quick Mute 1..6 overlay
    if (seqMode_ == SEQ_MODE_MUTE) {
        if (button == BUTTON_PFM3_MENU) {
            seqMode_ = SEQ_MODE_NORMAL;
            refresh(8, 0);
            return;
        }
        if (button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_6) {
            int actionInst = button - BUTTON_PFM3_1;
            sequencer_->toggleMuted((uint8_t) actionInst);
            refreshInstrument(actionInst);
            refresh(6 - actionInst, 6 - actionInst);
            return;
        }
        return;
    }

    // Cancel pending Clear-All confirmation on any button other than B5 in Step mode
    if (stepClearAllConfirm && !(seqMode_ == SEQ_MODE_STEP && button == BUTTON_PFM3_5)) {
        stepClearAllConfirm = 0;
        if (seqMode_ == SEQ_MODE_STEP) {
            refresh(2, 2);
        }
    }

    // Global 6-button bar across Perf, Step, and CC screens
    switch (button) {
        case BUTTON_PFM3_1: // Perf (or toggle KTrp if already on Perf)
            if (seqMode_ != SEQ_MODE_NORMAL) {
                seqMode_ = SEQ_MODE_NORMAL;
                sequencer_->setStepMode(false);
                refresh(16, 0);
            } else {
                sequencer_->toggleKeyTranspose((uint8_t) instrument);
                refreshInstrument(instrument);
                refresh(6, 6);
            }
            break;
        case BUTTON_PFM3_2: // Step (or Clear current step if already on Step)
            if (seqMode_ != SEQ_MODE_STEP) {
                seqMode_ = SEQ_MODE_STEP;
                sequencer_->setStepMode(true);
                int maxSub = sequencer_->getNoteSteps(instrument) * 4;
                if (stepCursor_ >= maxSub) stepCursor_ = 0;
                refresh(16, 0);
            } else {
                int maxSub = sequencer_->getNoteSteps(instrument) * 4;
                if (maxSub < 4) maxSub = 4;
                sequencer_->stepClearPart(instrument, stepCursor_, stepSize_);
                clearSequence(stepCursor_, stepCursor_ + stepSize_);
                stepCursor_ += stepSize_;
                if (stepCursor_ >= maxSub) {
                    stepCursor_ -= maxSub;
                }
                refreshStepCursor();
            }
            break;
        case BUTTON_PFM3_3: // CC (or Clear selected CC layer if already on CC)
            if (seqMode_ != SEQ_MODE_CC) {
                seqMode_ = SEQ_MODE_CC;
                sequencer_->setStepMode(false);
                refresh(16, 0);
            } else {
                uint8_t ccFilter = 0xFF;
                if (ccSelectedLayer == 0) {
                    ccFilter = 1;
                } else if (ccSelectedLayer >= 1 && ccSelectedLayer <= 4) {
                    ccFilter = synthState_->mixerState.userCC_[ccSelectedLayer - 1];
                }
                sequencer_->clearCC((uint8_t) instrument, ccFilter);
                refresh(14, 9);
            }
            break;
        case BUTTON_PFM3_4: // Mute selected track (1 click)
            sequencer_->toggleMuted((uint8_t) instrument);
            if (seqMode_ == SEQ_MODE_NORMAL) {
                refreshInstrument(instrument);
            }
            refresh(3, 3);
            break;
        case BUTTON_PFM3_5: // Step mode: Clear All (2-click confirm); Perf/CC: Rec selected track
            if (seqMode_ == SEQ_MODE_STEP) {
                if (!stepClearAllConfirm) {
                    stepClearAllConfirm = 1;
                    refresh(2, 2);
                } else {
                    stepClearAllConfirm = 0;
                    stepCursor_ = 0;
                    sequencer_->stepClearAll(instrument);
                    refresh(16, 11);
                    refresh(2, 2);
                }
            } else {
                sequencer_->toggleRecording((uint8_t) instrument);
                if (seqMode_ == SEQ_MODE_NORMAL) {
                    refreshInstrument(instrument);
                }
                refresh(2, 2);
            }
            break;
        case BUTTON_PFM3_6: // Play / Stop (always active)
            if (sequencer_->isRunning()) {
                sequencer_->stop();
            } else {
                sequencer_->start();
            }
            refreshPlayButton();
            refresh(17, 17);
            break;
    }
}

void FMDisplaySequencer::newNoteEntered(int instrumentNO) {
    (void) instrumentNO;
    int maxSub = sequencer_->getNoteSteps(stepCurrentInstrument_) * 4;
    if (maxSub < 4) maxSub = 4;
    bool moreThanOneNote = sequencer_->stepRecordNotes(stepCurrentInstrument_, stepCursor_, stepSize_);
    newNoteInSequence(stepCurrentInstrument_, stepCursor_, stepCursor_ + stepSize_, moreThanOneNote);
    stepCursor_ += stepSize_;
    if (stepCursor_ >= maxSub) {
        stepCursor_ -= maxSub;
    }
    refreshStepCursor();
}

const char* FMDisplaySequencer::getSequenceName() {
    return sequencer_->getSequenceName();
}

void FMDisplaySequencer::tempoClick() {
    static float lastVolume[NUMBER_OF_TIMBRES];
    static float lastGainReduction[NUMBER_OF_TIMBRES];

    // Never interleave async TFT writes while a stepped screen refresh is in progress
    if (*refreshStatusP_ != 0) {
        return;
    }

    uint8_t mem = sequencer_->getMemory();
    if (mem != seqMemoryCache) {
        seqMemoryCache = mem;
        tft_->setCharBackgroundColor(COLOR_BLACK);
        tft_->setCharColor(mem < 90 ? COLOR_GRAY : COLOR_RED);
        tft_->setCursor(18, 2);
        if (mem < 10) {
            tft_->print(' ');
        }
        tft_->print(mem);
        tft_->print('%');
    }

    if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
        for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
            uint8_t mState = getMotionVisualState(sequencer_, (uint8_t) i);
            if (mState != seqMotionStatusCache[i]) {
                seqMotionStatusCache[i] = mState;
                drawMotionBadge(tft_, (uint8_t) i, mState);
            }
            uint8_t seqAct = sequencer_->isSeqActivated(i) ? 1 : 0;
            if (seqAct != seqActivatedCache[i]) {
                seqActivatedCache[i] = seqAct;
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCursorInPixel(6, Y_START_SEQ + 9 + i * 27);
                tft_->setCharColor(seqAct ? COLOR_RED : COLOR_DARK_GRAY);
                tft_->printSmallChar((char) 127);
            }
        }

        if (synthState_->mixerState.levelMeterWhere_ == 2) {
            for (int timbre = 0; timbre < NUMBER_OF_TIMBRES; timbre++) {
                if (synthState_->mixerState.instrumentState_[timbre].numberOfVoices > 0) {
                    float volume = getCompInstrumentVolume(timbre);
                    float gr = getCompInstrumentGainReduction(timbre);
                    if (gr > -.1f) {
                        gr = 0;
                    }
                    if ((volume != lastVolume[timbre] || gr != lastGainReduction[timbre])) {
                        lastVolume[timbre] = volume;
                        lastGainReduction[timbre] = gr;
                        bool isCompressed = synthState_->mixerState.instrumentState_[timbre].compressorType > 0;
                        tft_->drawLevelMetter(22, Y_START_SEQ + 7 + timbre * 27 + 20, 214, 3, 5, volume, isCompressed, gr);
                    }
                }
            }
        }
    } else if (seqMode_ == SEQ_MODE_CC) {
        bool anyMotionChanged = false;
        for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
            uint8_t mState = getMotionVisualState(sequencer_, (uint8_t) i);
            if (mState != seqMotionStatusCache[i]) {
                seqMotionStatusCache[i] = mState;
                anyMotionChanged = true;
            }
        }
        if (anyMotionChanged) {
            refresh(14, 9);
        }
    }
}

void FMDisplaySequencer::cleanCurrentState() {
    sequencer_->cleanCurrentState();
}

void FMDisplaySequencer::sequencerWasUpdated(uint8_t timbre, uint8_t seqValue, uint8_t newValue) {
    (void) timbre;
    (void) newValue;
    if (this->synthState_->fullState.synthMode != SYNTH_MODE_SEQUENCER) {
        return;
    }

    switch (seqValue) {
        case SEQ_VALUE_PLAY_ALL:
            refreshPlayButton();
            refresh(17, 17);
            break;
        case SEQ_VALUE_PLAY_INST:
        case SEQ_VALUE_RECORD_INST:
            if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
                refreshAllInstruments();
            }
            refresh(3, 2);
            break;
        case SEQ_VALUE_SEQUENCE_NUMBER:
            if (seqMode_ == SEQ_MODE_STEP) {
                refresh(16, 11);
            }
            break;
        case SEQ_VALUE_TRANSPOSE:
            if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
                refreshAllInstruments();
            }
            break;
    }
}

void FMDisplaySequencer::refreshStepCursor() {
    stepCurrentData_ = sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
    refresh(13, 11);
}

void FMDisplaySequencer::updateCurrentData() {
    stepCurrentData_ = sequencer_->getStepData(stepCurrentInstrument_, stepCursor_);
}
