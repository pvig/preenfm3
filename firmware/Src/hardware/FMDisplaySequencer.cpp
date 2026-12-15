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
 *
 * FMDisplaySequencer.cpp — Common Sequencer UI shell, header, 6-button bar & screen router.
 * Per-screen implementations live in:
 *   - SeqScreenPerf.cpp (6-track overview, Mute 1..6, level meters)
 *   - SeqScreenStep.cpp (polymetric step sequencer grid & direct editor)
 *   - SeqScreenCC.cpp   (motion CC layers, CCLen dephasing & CCDiv)
 */

#include "FMDisplaySequencerInternal.h"

__attribute__((section(".ram_d3"))) SeqUiState seqUi;
const char * const seqNoteNames[12] = {"C", "C#", "D", "D#", "E", "F", "F#", "G", "G#", "A", "A#", "B"};
const char * const seqScaleNames[SEQ_SCALE_COUNT] = {"Off", "Maj", "Min", "Dor", "Phr", "Lyd", "Mix", "HMn", "Pm", "PM"};

FMDisplaySequencer::FMDisplaySequencer() {
    seqMode_ = SEQ_MODE_NORMAL;
    stepSize_ = 16;
    stepCursor_ = 0;
    stepRedrawSequenceIndex_ = 0;
    stepCurrentInstrument_ = 0;
    stepCurrentData_ = 0;
    for (int i = 0; i < NUMBER_OF_TIMBRES; i++) {
        seqUi.motionStatusCache[i] = 0xFF;
        seqUi.activatedCache[i] = 0xFF;
        seqUi.lastVolume[i] = 0.0f;
        seqUi.lastGainReduction[i] = 0.0f;
    }
    seqUi.memoryCache = 0xFF;
    seqUi.ccSelectedLayer = 0;
    seqUi.editingSub = -1;
    seqUi.editingStep = 0;
    seqUi.viewingTrack = 0;
    seqUi.cursorOnSubCache = 0;
    seqUi.parentStepCursor = 0;
    seqUi.lastSelectedInstrument = 0;
    seqUi.activeSceneCache = 0xFF;
    seqUi.pendingSceneCache = 0xFF;
}

void FMDisplaySequencer::setSequencer(Sequencer *sequencer) {
    sequencer_ = sequencer;
}

void FMDisplaySequencer::newTimbre(int instrument, int &refreshStatus, int &endRefreshStatus) {
    seqUi.editingSub = -1;
    seqUi.editingStep = 0;
    if (seqMode_ == SEQ_MODE_SCENE) {
        return;
    }
    if (seqMode_ == SEQ_MODE_STEP) {
        alignStepCursor(instrument);
        refreshStatus = 16;
        endRefreshStatus = 1;
    } else if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        // Stay on Track Detail: refresh content (15..12) + B4/B5 without wiping the whole box
        seqUi.lastSelectedInstrument = (uint8_t) instrument;
        refreshStatus = 15;
        endRefreshStatus = 12;
        seqDrawMuteButton(tft_, sequencer_, instrument);
        seqDrawRecButton(tft_, sequencer_, instrument);
    } else if (seqMode_ == SEQ_MODE_CC) {
        refreshStatus = 16;
        endRefreshStatus = 1;
    } else {
        // Fast delta update on Perf: recolor old & new track title + update Mute/Rec buttons + header Scale
        uint8_t oldInst = seqUi.lastSelectedInstrument;
        seqUi.lastSelectedInstrument = (uint8_t) instrument;
        if (oldInst < NUMBER_OF_TIMBRES && oldInst != (uint8_t) instrument && refreshStatus == 0) {
            tft_->setCharBackgroundColor(COLOR_BLACK);
            int yOld = Y_START_SEQ + 7 + oldInst * 27;
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            tft_->setCursorInPixel(X_PERF_NUM, yOld);
            tft_->print(oldInst + 1);
            tft_->setCursorInPixel(X_PERF_NAME, yOld);
            tft_->print(synthState_->getTimbreName(oldInst), 8);

            int yNew = Y_START_SEQ + 7 + instrument * 27;
            tft_->setCharColor(COLOR_YELLOW);
            tft_->setCursorInPixel(X_PERF_NUM, yNew);
            tft_->print(instrument + 1);
            tft_->setCursorInPixel(X_PERF_NAME, yNew);
            tft_->print(synthState_->getTimbreName(instrument), 8);
        } else {
            refreshStatus = 14;
            endRefreshStatus = 9;
        }
        if (seqMode_ == SEQ_MODE_NORMAL) {
            seqDrawMuteButton(tft_, sequencer_, instrument);
            seqDrawRecButton(tft_, sequencer_, instrument);
        }
    }
}

void FMDisplaySequencer::refreshInstrument(int instrument) {
    if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        if (instrument == synthState_->getCurrentTimbre()) {
            refresh(14, 14);
        }
    } else if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
        refresh(14 - instrument, 14 - instrument);
    }
}

void FMDisplaySequencer::refreshSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (refreshStatus <= 16 && refreshStatus >= 9) {
        if (seqMode_ == SEQ_MODE_STEP) {
            refreshStepSequencerByStep(instrument, refreshStatus, endRefreshStatus);
            return;
        } else if (seqMode_ == SEQ_MODE_CC) {
            refreshCCSequencerByStep(instrument, refreshStatus, endRefreshStatus);
            return;
        } else if (seqMode_ == SEQ_MODE_SCENE) {
            refreshSceneScreenByStep(refreshStatus, endRefreshStatus);
            return;
        } else {
            refreshPerfScreenByStep(instrument, refreshStatus, endRefreshStatus);
            return;
        }
    }

    switch (refreshStatus) {
        case 20:
            // Do NOT call tft_->pauseRefresh(): TFTACTION_BUFFER_SIZE is 128.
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
        case 19: {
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
            seqDrawHeaderScale(tft_, sequencer_);
            break;
        }
        case 18: {
            int mem = sequencer_->getMemory();
            seqUi.memoryCache = (uint8_t) mem;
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
        case 8:
            tft_->fillArea(0, 242, 240, 26, COLOR_BLACK);
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->setCharBackgroundColor(COLOR_BLACK);
                tft_->setCharColor(COLOR_GREEN);
                tft_->setCursorInPixel(28, 250);
                seqPrintSmallStr(tft_, "MUTE 1..6 (Menu:Back)");
            } else if (seqMode_ == SEQ_MODE_NORMAL && !seqUi.viewingTrack) {
                seqDrawEncoderHintRow(tft_, 244, "1:Clk", "2:BPM", "3:Trp");
            }
            break;
        case 7:
            if (seqMode_ == SEQ_MODE_NORMAL && !seqUi.viewingTrack) {
                seqDrawEncoderHintRow(tft_, 256, "4:Root", "5:Scale", "6:Swg");
            }
            break;
        case 6:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("1", 270, 29, 0,
                    sequencer_->isMuted(0) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_SCENE) {
                bool isAct = (sequencer_->getActiveScene() == 0);
                bool isPend = (sequencer_->getPendingScene() == 0);
                tft_->drawSimpleButton("S1", 270, 29, 0,
                    (isAct || isPend) ? COLOR_BLACK : (sequencer_->isSceneValid(0) ? COLOR_WHITE : COLOR_GRAY),
                    isPend ? COLOR_CYAN : (isAct ? COLOR_YELLOW : COLOR_DARK_YELLOW));
            } else if (seqMode_ == SEQ_MODE_NORMAL) {
                if (seqUi.viewingTrack) {
                    tft_->drawSimpleButton("Scene", 270, 29, 0, COLOR_CYAN, COLOR_DARK_YELLOW);
                } else {
                    tft_->drawSimpleButton("Track", 270, 29, 0, COLOR_WHITE, COLOR_DARK_YELLOW);
                }
            } else if (seqMode_ == SEQ_MODE_STEP && seqUi.editingStep) {
                tft_->drawSimpleButton("Back", 270, 29, 0, COLOR_BLACK, COLOR_YELLOW);
            } else if (seqMode_ == SEQ_MODE_STEP && seqUi.editingSub >= 0) {
                tft_->drawSimpleButton("Back", 270, 29, 0, COLOR_BLACK, COLOR_ORANGE);
            } else {
                tft_->drawSimpleButton("Perf", 270, 29, 0, COLOR_WHITE, COLOR_DARK_YELLOW);
            }
            break;
        case 5:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("2", 270, 29, 1,
                    sequencer_->isMuted(1) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_SCENE) {
                bool isAct = (sequencer_->getActiveScene() == 1);
                bool isPend = (sequencer_->getPendingScene() == 1);
                tft_->drawSimpleButton("S2", 270, 29, 1,
                    (isAct || isPend) ? COLOR_BLACK : (sequencer_->isSceneValid(1) ? COLOR_WHITE : COLOR_GRAY),
                    isPend ? COLOR_CYAN : (isAct ? COLOR_YELLOW : COLOR_DARK_YELLOW));
            } else if (seqMode_ == SEQ_MODE_STEP) {
                if (seqUi.editingStep) {
                    tft_->drawSimpleButton("Step+", 270, 29, 1, COLOR_BLACK, COLOR_YELLOW);
                } else if (seqUi.editingSub >= 0) {
                    tft_->drawSimpleButton("Edit", 270, 29, 1, COLOR_ORANGE, COLOR_DARK_YELLOW);
                } else {
                    uint8_t v3 = ((uint8_t *) &stepCurrentData_)[3];
                    bool onSub = seqIsHyperstep(v3);
                    seqUi.cursorOnSubCache = onSub ? 1 : 0;
                    if (onSub) {
                        tft_->drawSimpleButton("Sub>", 270, 29, 1, COLOR_ORANGE, COLOR_DARK_YELLOW);
                    } else {
                        tft_->drawSimpleButton("Edit", 270, 29, 1, COLOR_YELLOW, COLOR_DARK_YELLOW);
                    }
                }
            } else {
                tft_->drawSimpleButton("Step", 270, 29, 1, COLOR_WHITE, COLOR_DARK_YELLOW);
            }
            break;
        case 4:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("3", 270, 29, 2,
                    sequencer_->isMuted(2) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_SCENE) {
                bool isAct = (sequencer_->getActiveScene() == 2);
                bool isPend = (sequencer_->getPendingScene() == 2);
                tft_->drawSimpleButton("S3", 270, 29, 2,
                    (isAct || isPend) ? COLOR_BLACK : (sequencer_->isSceneValid(2) ? COLOR_WHITE : COLOR_GRAY),
                    isPend ? COLOR_CYAN : (isAct ? COLOR_YELLOW : COLOR_DARK_YELLOW));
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
            } else if (seqMode_ == SEQ_MODE_SCENE) {
                bool isAct = (sequencer_->getActiveScene() == 3);
                bool isPend = (sequencer_->getPendingScene() == 3);
                tft_->drawSimpleButton("S4", 270, 29, 3,
                    (isAct || isPend) ? COLOR_BLACK : (sequencer_->isSceneValid(3) ? COLOR_WHITE : COLOR_GRAY),
                    isPend ? COLOR_CYAN : (isAct ? COLOR_YELLOW : COLOR_DARK_YELLOW));
            } else {
                seqDrawMuteButton(tft_, sequencer_, instrument);
            }
            break;
        case 2:
            if (seqMode_ == SEQ_MODE_MUTE) {
                tft_->drawSimpleButton("5", 270, 29, 4,
                    sequencer_->isMuted(4) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
            } else if (seqMode_ == SEQ_MODE_SCENE) {
                tft_->drawSimpleButton("Back", 270, 29, 4, COLOR_BLACK, COLOR_YELLOW);
            } else if (seqMode_ == SEQ_MODE_STEP) {
                tft_->drawSimpleButton("ClrSt", 270, 29, 4, COLOR_ORANGE, COLOR_DARK_YELLOW);
            } else {
                seqDrawRecButton(tft_, sequencer_, instrument);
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

void FMDisplaySequencer::refreshPlayButton() {
    tft_->drawSimpleButton("\x93", 270, 29, 5,
        sequencer_->isRunning() ? COLOR_BLACK : COLOR_LIGHT_GRAY,
        sequencer_->isRunning() ? COLOR_YELLOW : COLOR_DARK_YELLOW);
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
            tft_->setCharColor(sequencer_->isRunning() ? COLOR_WHITE : COLOR_GRAY);
        }
        tft_->setCursor(11, 2);
        tft_->print(measure + 1);
        tft_->print(':');
        tft_->print(beat);
    }
}

void FMDisplaySequencer::encoderTurned(int instrument, int encoder, int ticks) {
    // Enc 3 (encoder == 2): Clock Divider (1..32) on Step grid and Sub grid (Perf uses Enc 3 for Scale Root, Track uses Enc 3 for KTrp)
    if (encoder == 2 && seqMode_ == SEQ_MODE_STEP && !seqUi.editingStep) {
        if (seqMode_ == SEQ_MODE_STEP && seqUi.editingSub >= 0) {
            int div = (int) sequencer_->getSubClockDiv(seqUi.editingSub) + (ticks > 0 ? 1 : -1);
            if (div < 1) div = 1;
            if (div > 32) div = 32;
            if (div != (int) sequencer_->getSubClockDiv(seqUi.editingSub)) {
                sequencer_->setSubClockDiv(seqUi.editingSub, (uint8_t) div);
                refresh(15, 15);
            }
        } else {
            int div = (int) sequencer_->getNoteClockDiv(instrument) + (ticks > 0 ? 1 : -1);
            if (div < 1) div = 1;
            if (div > 32) div = 32;
            if (div != (int) sequencer_->getNoteClockDiv(instrument)) {
                sequencer_->setNoteClockDiv(instrument, (uint8_t) div);
                if (seqMode_ == SEQ_MODE_STEP) {
                    refresh(15, 15);
                } else {
                    refreshInstrument(instrument);
                }
            }
        }
        return;
    }

    if (seqMode_ == SEQ_MODE_STEP) {
        encoderTurnedStep(instrument, encoder, ticks);
    } else if (seqMode_ == SEQ_MODE_CC) {
        encoderTurnedCC(instrument, encoder, ticks);
    } else if (seqMode_ == SEQ_MODE_SCENE) {
        encoderTurnedScene(encoder, ticks);
    } else {
        encoderTurnedPerf(instrument, encoder, ticks);
    }
}

void FMDisplaySequencer::twoButtonsPressed(int button1, int button2) {
    if (seqMode_ == SEQ_MODE_SCENE
            && button1 >= BUTTON_PFM3_1 && button1 <= BUTTON_PFM3_4
            && button2 >= BUTTON_PFM3_1 && button2 <= BUTTON_PFM3_4
            && button1 != button2) {
        uint8_t srcIdx = (uint8_t) (button1 - BUTTON_PFM3_1);
        uint8_t dstIdx = (uint8_t) (button2 - BUTTON_PFM3_1);
        sequencer_->copyScene(srcIdx, dstIdx);
        refresh(12, 3);
    }
}

void FMDisplaySequencer::buttonLongPressed(int instrument, int button) {
    if (button == BUTTON_PFM3_6) {
        sequencer_->stop();
        sequencer_->rewind();
        refresh(17, 17);
        refreshPlayButton();
        return;
    }

    if (seqMode_ == SEQ_MODE_SCENE) {
        if (button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_4) {
            uint8_t scIdx = (uint8_t) (button - BUTTON_PFM3_1);
            sequencer_->storeCurrentToScene(scIdx);
            refresh(12, 3);
        } else if (button == BUTTON_PFM3_5) {
            uint8_t nextSync = (uint8_t) ((sequencer_->getSceneSyncMode() + 1u) % 3u);
            sequencer_->setSceneSyncMode(nextSync);
            refresh(15, 15);
        }
        return;
    }

    switch (button) {
        case BUTTON_PFM3_1:
            seqUi.editingStep = 0;
            seqUi.viewingTrack = 0;
            sequencer_->setStepMode(false);
            seqMode_ = SEQ_MODE_MUTE;
            seqSyncModWheelTarget(sequencer_, synthState_, false);
            refresh(16, 0);
            break;
        case BUTTON_PFM3_2:
            if (seqMode_ == SEQ_MODE_STEP && !seqUi.editingStep) {
                if (seqUi.editingSub >= 0) {
                    // Long press B2 inside SUB editor: cycle SUB 1..6
                    seqUi.editingSub = (int8_t) ((seqUi.editingSub + 1) % 6);
                    alignStepCursor(instrument);
                    refresh(16, 0);
                } else {
                    // Long press B2 on Step grid: jump directly into SUB 1 editor
                    seqUi.parentStepCursor = stepCursor_;
                    seqUi.editingSub = 0;
                    stepCursor_ = 0;
                    refresh(16, 0);
                }
            } else if (seqMode_ != SEQ_MODE_STEP) {
                stepCursor_ = 0;
                sequencer_->stepClearAll(instrument);
                refresh(15, 15);
            }
            break;
        case BUTTON_PFM3_3:
            sequencer_->clearCC((uint8_t) instrument);
            refresh(18, 0);
            break;
        case BUTTON_PFM3_4:
            // Long press B4: clear entire selected track (Step + CC + any legacy realtime notes)
            sequencer_->stepClearAll(instrument);
            sequencer_->clear((uint8_t) instrument);
            refresh(18, 0);
            break;
        case BUTTON_PFM3_5:
            if (seqMode_ == SEQ_MODE_STEP) {
                // Long press B5 on Step/Sub screen: Clear All steps of current pattern or Sub
                stepCursor_ = 0;
                if (seqUi.editingSub >= 0) {
                    sequencer_->subClearAll(seqUi.editingSub);
                } else {
                    sequencer_->stepClearAll(instrument);
                }
                refresh(16, 11);
            } else {
                // Long press B5 on Perf/CC: Reset entire sequence
                sequencer_->stop();
                sequencer_->reset(true);
                refresh(19, 0);
            }
            break;
    }
}

void FMDisplaySequencer::buttonPressed(int instrument, int button) {
    // Hardware SEQ button acts as menu-up (Step Detail -> grid, Sub -> parent Step, Track -> Perf, Step/CC/Mute -> Perf)
    if (button == BUTTON_PFM3_SEQUENCER) {
        if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
            seqUi.viewingTrack = 0;
            refresh(16, 6);
            return;
        }
        if (seqMode_ == SEQ_MODE_STEP && seqUi.editingStep) {
            seqUi.editingStep = 0;
            refresh(16, 0);
            return;
        }
        if (seqMode_ == SEQ_MODE_STEP && seqUi.editingSub >= 0) {
            seqUi.editingSub = -1;
            stepCursor_ = seqUi.parentStepCursor;
            refresh(16, 0);
            return;
        }
        if (seqMode_ != SEQ_MODE_NORMAL) {
            seqUi.editingSub = -1;
            seqUi.editingStep = 0;
            seqMode_ = SEQ_MODE_NORMAL;
            sequencer_->setStepMode(false);
            seqSyncModWheelTarget(sequencer_, synthState_, false);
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
        }
        return;
    }

    // Performance Scenes screen (B1..B4 recall, hold B1..B4 store, B5 Back / hold Sync, B6 Play)
    if (seqMode_ == SEQ_MODE_SCENE) {
        if (button == BUTTON_PFM3_MENU || button == BUTTON_PFM3_5) {
            seqMode_ = SEQ_MODE_NORMAL;
            seqUi.viewingTrack = 0;
            refresh(16, 0);
            return;
        }
        if (button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_4) {
            uint8_t scIdx = (uint8_t) (button - BUTTON_PFM3_1);
            sequencer_->recallScene(scIdx);
            seqDrawHeaderScale(tft_, sequencer_);
            refresh(14, 3);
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
        return;
    }

    switch (button) {
        case BUTTON_PFM3_1:
            if (seqMode_ == SEQ_MODE_STEP && seqUi.editingStep) {
                // Back from Step Detail to Step/Sub grid
                seqUi.editingStep = 0;
                refresh(16, 0);
            } else if (seqMode_ == SEQ_MODE_STEP && seqUi.editingSub >= 0) {
                // Back from Sub editor to parent track Step screen
                seqUi.editingSub = -1;
                stepCursor_ = seqUi.parentStepCursor;
                refresh(16, 0);
            } else if (seqMode_ != SEQ_MODE_NORMAL) {
                seqUi.editingSub = -1;
                seqUi.editingStep = 0;
                seqUi.viewingTrack = 0;
                seqMode_ = SEQ_MODE_NORMAL;
                sequencer_->setStepMode(false);
                seqSyncModWheelTarget(sequencer_, synthState_, false);
                refresh(16, 0);
            } else if (!seqUi.viewingTrack) {
                // Perf -> Track Detail (B2..B6 identical, only B1 changes!)
                seqUi.viewingTrack = 1;
                refresh(16, 6);
            } else {
                // Track Detail -> Scene page (SEQ button always jumps back to Perf)
                seqUi.viewingTrack = 0;
                seqMode_ = SEQ_MODE_SCENE;
                refresh(16, 0);
            }
            break;
        case BUTTON_PFM3_2:
            if (seqMode_ != SEQ_MODE_STEP) {
                seqUi.editingSub = -1;
                seqUi.editingStep = 0;
                seqUi.viewingTrack = 0;
                seqMode_ = SEQ_MODE_STEP;
                sequencer_->setStepMode(true);
                seqSyncModWheelTarget(sequencer_, synthState_, false);
                alignStepCursor(instrument);
                refresh(16, 0);
            } else if (seqUi.editingStep) {
                // In Step Detail, B2 (Step+) advances to next step while staying in Step Detail
                moveStepCursor(instrument, 1);
                refresh(15, 11);
            } else if (seqUi.editingSub >= 0) {
                // In Sub grid, B2 (Edit) enters Step Detail for the substep's current step
                seqUi.editingStep = 1;
                refresh(16, 0);
            } else {
                // On Step grid, B2 is contextual: Sub> if cursor is on a Hyperstep, Edit otherwise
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
            break;
        case BUTTON_PFM3_3:
            if (seqMode_ != SEQ_MODE_CC) {
                seqUi.editingSub = -1;
                seqUi.editingStep = 0;
                seqUi.viewingTrack = 0;
                seqMode_ = SEQ_MODE_CC;
                sequencer_->setStepMode(false);
                seqSyncModWheelTarget(sequencer_, synthState_, true);
                refresh(16, 0);
            } else {
                uint8_t ccFilter = seqGetCCLayerFilter(synthState_, seqUi.ccSelectedLayer);
                sequencer_->clearCC((uint8_t) instrument, ccFilter);
                refresh(14, 9);
            }
            break;
        case BUTTON_PFM3_4:
            sequencer_->toggleMuted((uint8_t) instrument);
            if (seqMode_ == SEQ_MODE_NORMAL) {
                if (seqUi.viewingTrack) {
                    refresh(12, 12);
                } else {
                    refreshInstrument(instrument);
                }
            }
            refresh(3, 3);
            break;
        case BUTTON_PFM3_5:
            if (seqMode_ == SEQ_MODE_STEP) {
                // Short press B5 on Step/Sub screen: Clear current step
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
            } else {
                sequencer_->toggleRecording((uint8_t) instrument);
                if (seqMode_ == SEQ_MODE_NORMAL) {
                    if (seqUi.viewingTrack) {
                        refresh(12, 12);
                    } else {
                        refreshInstrument(instrument);
                    }
                }
                refresh(2, 2);
            }
            break;
        case BUTTON_PFM3_6:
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

const char* FMDisplaySequencer::getSequenceName() {
    return sequencer_->getSequenceName();
}

void FMDisplaySequencer::tempoClick() {
    if (*refreshStatusP_ != 0) {
        return;
    }

    uint8_t mem = sequencer_->getMemory();
    if (mem != seqUi.memoryCache) {
        seqUi.memoryCache = mem;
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
        tempoClickPerf();
    } else if (seqMode_ == SEQ_MODE_SCENE) {
        tempoClickScene();
    } else if (seqMode_ == SEQ_MODE_CC) {
        tempoClickCC();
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
        case SEQ_VALUE_SCENE:
            if (seqMode_ == SEQ_MODE_SCENE) {
                seqDrawHeaderScale(tft_, sequencer_);
                refresh(14, 3);
            } else {
                refresh(19, 19);
                if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
                    refreshAllInstruments();
                }
            }
            break;
    }
}
