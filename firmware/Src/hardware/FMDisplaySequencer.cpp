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
#include "SequencerGenerator.h"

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
        seqUi.phaseBarCache[i] = 0xFF;
        seqUi.lastVolume[i] = 0.0f;
        seqUi.lastGainReduction[i] = 0.0f;
    }
    seqUi.memoryCache = 0xFF;
    seqUi.ccSelectedLayer = 0;
    seqUi.editingSub = -1;
    seqUi.editingStep = 0;
    seqUi.editingTools = 0;
    seqUi.toolsShiftAcc = 0;
    seqUi.toolsTrpAcc = 0;
    seqUi.viewingTrack = 0;
    seqUi.cursorOnSubCache = 0;
    seqUi.parentStepCursor = 0;
    seqUi.lastSelectedInstrument = 0;
    seqUi.activeSceneCache = 0xFF;
    seqUi.pendingSceneCache = 0xFF;
    seqUi.btnFlashIdx = 0xFF;
    seqUi.btnFlashTicks = 0;
    seqUi.barResyncCache = 0xFF;
    seqUi.stepPlayheadCache = 0xFF;
    seqUi.bannerBgCache = 0xFF;
    seqUi.borderColCache = 0xFF;
    seqUi.bannerInstCache = 0xFE;
    seqUi.bannerPageCache = 0xFF;
    seqUi.kitSelectedVoice = 0;
    seqUi.stepDetailPage = 0;
    seqUi.defaultGateCode = 3;
}

void FMDisplaySequencer::setSequencer(Sequencer *sequencer) {
    sequencer_ = sequencer;
}

void FMDisplaySequencer::newTimbre(int instrument, int &refreshStatus, int &endRefreshStatus) {
    seqUi.editingSub = -1;
    seqUi.editingStep = 0;
    seqUi.editingTools = 0;
    seqUi.stepDetailPage = 0;
    seqUi.kitSelectedVoice = 0;
    seqUi.stepPlayheadCache = 0xFF;
    sequencer_->setLiveStepRecording(0, false);
    if (seqMode_ == SEQ_MODE_SCENE) {
        return;
    }
    if (seqMode_ == SEQ_MODE_STEP) {
        alignStepCursor(instrument);
        refreshStatus = 16;
        endRefreshStatus = 1;
    } else if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
        // Stay on Track Detail: refresh content (15..12) + Mute button without wiping the whole box
        seqUi.lastSelectedInstrument = (uint8_t) instrument;
        syncSeqTheme(instrument, false);
        refreshStatus = 15;
        endRefreshStatus = 12;
        seqDrawMuteButton(tft_, sequencer_, instrument);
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
            tft_->setCursorInPixel(X_PERF_NAME, yOld + 2);
            seqPrintPerfName(tft_, synthState_->getTimbreName(oldInst));

            int yNew = Y_START_SEQ + 7 + instrument * 27;
            tft_->setCharColor(COLOR_YELLOW);
            tft_->setCursorInPixel(X_PERF_NUM, yNew);
            tft_->print(instrument + 1);
            tft_->setCursorInPixel(X_PERF_NAME, yNew + 2);
            seqPrintPerfName(tft_, synthState_->getTimbreName(instrument));
        } else {
            refreshStatus = 14;
            endRefreshStatus = 9;
        }
        if (seqMode_ == SEQ_MODE_NORMAL) {
            syncSeqTheme(instrument, false);
            seqDrawMuteButton(tft_, sequencer_, instrument);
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

static void drawMuteOverlayButton(TftDisplay *tft, Sequencer *seq, uint8_t idx) {
    bool pend = seq->isMutePending(idx);
    char lbl[3] = {(char) ('1' + idx), pend ? '*' : '\0', '\0'};
    if (pend) {
        tft->drawSimpleButton(lbl, 270, 29, idx, COLOR_BLACK, COLOR_CYAN);
    } else {
        tft->drawSimpleButton(lbl, 270, 29, idx,
            seq->isMuted(idx) ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
    }
}

static void drawHoldHintMark(TftDisplay *tft, uint8_t btn) {
    int left = (btn % 3) * 80 + 40 - 36;
    int by = 270 + (btn > 2 ? 29 : 0);
    tft->fillArea(left, by, 72, 1, COLOR_GOLD);
}

static void drawSceneRecallButton(TftDisplay *tft, Sequencer *seq, uint8_t idx) {
    char lbl[3] = {'S', (char) ('1' + idx), '\0'};
    uint8_t btn = (uint8_t) (idx + 1);
    bool isFlash = (seqUi.btnFlashIdx == btn && seqUi.btnFlashTicks > 0u);
    bool isAct = (seq->getActiveScene() == idx);
    bool isPend = (seq->getPendingScene() == idx);
    if (isFlash) {
        tft->drawSimpleButton(lbl, 270, 29, btn, COLOR_BLACK, COLOR_YELLOW);
    } else if (isPend) {
        tft->drawSimpleButton(lbl, 270, 29, btn, COLOR_BLACK, COLOR_CYAN);
    } else if (isAct) {
        tft->drawSimpleButton(lbl, 270, 29, btn, COLOR_WHITE, COLOR_DARK_YELLOW);
        int left = (btn % 3) * 80 + 40 - 36;
        int by = 270 + (btn > 2 ? 29 : 0);
        tft->fillArea(left, by + 19, 72, 2, COLOR_YELLOW);
    } else {
        tft->drawSimpleButton(lbl, 270, 29, btn,
            seq->isSceneValid(idx) ? COLOR_WHITE : COLOR_GRAY, COLOR_DARK_YELLOW);
    }
    drawHoldHintMark(tft, btn);
}

void FMDisplaySequencer::drawSeqButton(int instrument, uint8_t btn) {
    if (seqMode_ == SEQ_MODE_MUTE) {
        drawMuteOverlayButton(tft_, sequencer_, btn);
        if (btn == 3) {
            drawHoldHintMark(tft_, 3);
        }
        return;
    }
    if (seqMode_ == SEQ_MODE_SCENE) {
        if (btn == 0) {
            if (sequencer_->isFillActive()) {
                tft_->drawSimpleButton("FILL!", 270, 29, 0, COLOR_BLACK, COLOR_CYAN);
            } else {
                tft_->drawSimpleButton("Perf", 270, 29, 0, COLOR_BLACK, COLOR_GOLD);
            }
            drawHoldHintMark(tft_, 0);
        } else if (btn <= SEQ_SCENE_COUNT) {
            drawSceneRecallButton(tft_, sequencer_, (uint8_t) (btn - 1));
        } else {
            refreshPlayButton();
            drawHoldHintMark(tft_, 5);
        }
        return;
    }
    bool flashB0 = (btn == 0 && seqUi.btnFlashIdx == 0 && seqUi.btnFlashTicks > 0u);
    bool flashB1 = (btn == 1 && seqUi.btnFlashIdx == 1 && seqUi.btnFlashTicks > 0u);
    bool flashB2 = (btn == 2 && seqUi.btnFlashIdx == 2 && seqUi.btnFlashTicks > 0u);
    bool flashB3 = (btn == 3 && seqUi.btnFlashIdx == 3 && seqUi.btnFlashTicks > 0u);
    bool flashB4 = (btn == 4 && seqUi.btnFlashIdx == 4 && seqUi.btnFlashTicks > 0u);
    switch (btn) {
        case 0:
            if (seqMode_ == SEQ_MODE_NORMAL) {
                tft_->drawSimpleButton(seqUi.viewingTrack ? "Perf" : "Scene", 270, 29, 0, COLOR_BLACK, COLOR_GOLD);
                drawHoldHintMark(tft_, 0);
            } else if (seqMode_ == SEQ_MODE_STEP) {
                if (seqUi.editingTools || seqUi.editingStep || seqUi.editingSub >= 0) {
                    tft_->drawSimpleButton("Back", 270, 29, 0, COLOR_BLACK, COLOR_GOLD);
                    if (!seqUi.editingStep && !seqUi.editingTools) {
                        drawHoldHintMark(tft_, 0);
                    }
                } else {
                    uint8_t v3 = ((uint8_t *) &stepCurrentData_)[3];
                    bool onSub = seqIsHyperstep(v3);
                    seqUi.cursorOnSubCache = onSub ? 1 : 0;
                    tft_->drawSimpleButton(onSub ? "Sub>" : "Edit", 270, 29, 0,
                        COLOR_BLACK, COLOR_GOLD);
                    drawHoldHintMark(tft_, 0);
                }
            } else {
                tft_->drawSimpleButton("GenCC", 270, 29, 0,
                    flashB0 ? COLOR_BLACK : COLOR_GOLD,
                    flashB0 ? COLOR_YELLOW : COLOR_DARK_YELLOW);
            }
            break;
        case 1:
            if (seqMode_ == SEQ_MODE_STEP) {
                if (seqUi.editingTools) {
                    bool canCommit = (sequencer_->getTrackQuantGrid((uint8_t) instrument) > 0u
                        && sequencer_->getTrackQuantStrength((uint8_t) instrument) > 0u);
                    tft_->drawSimpleButton(flashB1 ? "Baked!" : "Commit", 270, 29, 1,
                        flashB1 ? COLOR_BLACK : (canCommit ? COLOR_CYAN : COLOR_GRAY),
                        flashB1 ? COLOR_YELLOW : (canCommit ? COLOR_DARK_YELLOW : COLOR_BLACK));
                } else if (seqUi.editingStep) {
                    tft_->drawSimpleButton("Step+", 270, 29, 1, COLOR_GOLD, COLOR_DARK_YELLOW);
                } else if (seqUi.editingSub >= 0) {
                    tft_->drawSimpleButton("Edit", 270, 29, 1, COLOR_BLACK, COLOR_GOLD);
                } else {
                    tft_->drawSimpleButton("Perf", 270, 29, 1, COLOR_BLACK, COLOR_GOLD);
                }
            } else {
                tft_->drawSimpleButton("Step", 270, 29, 1, COLOR_BLACK, COLOR_GOLD);
                if (seqMode_ == SEQ_MODE_NORMAL) {
                    drawHoldHintMark(tft_, 1);
                }
            }
            break;
        case 2:
            if (seqMode_ == SEQ_MODE_CC) {
                tft_->drawSimpleButton("Perf", 270, 29, 2, COLOR_BLACK, COLOR_GOLD);
            } else if (seqMode_ == SEQ_MODE_STEP) {
                if (seqUi.editingTools) {
                    tft_->drawSimpleButton(flashB2 ? "SclQ!" : "ScaleQ", 270, 29, 2,
                        flashB2 ? COLOR_BLACK : COLOR_GOLD,
                        flashB2 ? COLOR_YELLOW : COLOR_DARK_YELLOW);
                } else if (seqUi.editingStep) {
                    if (seqUi.editingSub < 0 && sequencer_->isTimbreKitEngine((uint8_t) instrument)) {
                        uint16_t mm = sequencer_->getKitVoiceMuteMask((uint8_t) instrument);
                        bool vm = ((mm & (1u << seqUi.kitSelectedVoice)) != 0u);
                        tft_->drawSimpleButton(vm ? "VMuted" : "VMute", 270, 29, 2,
                            vm ? COLOR_BLACK : COLOR_GOLD,
                            vm ? COLOR_GRAY : COLOR_DARK_YELLOW);
                    } else {
                        tft_->drawSimpleButton(seqUi.stepDetailPage ? "Notes" : "More", 270, 29, 2,
                            COLOR_CYAN, COLOR_DARK_YELLOW);
                    }
                } else if (seqUi.editingSub >= 0) {
                    tft_->drawSimpleButton("", 270, 29, 2, COLOR_BLACK, COLOR_BLACK);
                } else {
                    tft_->drawSimpleButton("Tools", 270, 29, 2, COLOR_BLACK, COLOR_GOLD);
                    drawHoldHintMark(tft_, 2);
                }
            } else {
                bool isNormal = (seqMode_ == SEQ_MODE_NORMAL);
                tft_->drawSimpleButton("CC", 270, 29, 2,
                    isNormal ? COLOR_BLACK : COLOR_WHITE,
                    isNormal ? COLOR_GOLD : COLOR_DARK_YELLOW);
            }
            break;
        case 3:
            if (seqMode_ == SEQ_MODE_STEP) {
                if (seqUi.editingTools) {
                    tft_->drawSimpleButton(flashB3 ? "Hum!" : "Human", 270, 29, 3,
                        flashB3 ? COLOR_BLACK : COLOR_GOLD,
                        flashB3 ? COLOR_YELLOW : COLOR_DARK_YELLOW);
                } else {
                    bool liveRec = sequencer_->isLiveStepRecording();
                    tft_->drawSimpleButton(flashB3 ? "Dup!" : "Rec", 270, 29, 3,
                        flashB3 ? COLOR_BLACK : (liveRec ? COLOR_WHITE : COLOR_RED),
                        flashB3 ? COLOR_YELLOW : (liveRec ? COLOR_RED : COLOR_DARK_YELLOW));
                    if (!seqUi.editingStep) {
                        drawHoldHintMark(tft_, 3);
                    }
                }
            } else if (seqMode_ == SEQ_MODE_CC) {
                seqDrawRecButton(tft_, sequencer_, instrument, 3);
            } else {
                if (flashB3 && seqMode_ == SEQ_MODE_STEP) {
                    tft_->drawSimpleButton("Dup!", 270, 29, 3, COLOR_BLACK, COLOR_YELLOW);
                } else {
                    seqDrawMuteButton(tft_, sequencer_, instrument);
                }
                if (seqMode_ == SEQ_MODE_NORMAL || (seqMode_ == SEQ_MODE_STEP && !seqUi.editingStep)) {
                    drawHoldHintMark(tft_, 3);
                }
            }
            break;
        case 4:
            if (seqMode_ == SEQ_MODE_STEP) {
                if (seqUi.editingTools) {
                    bool hasUndo = sequencer_->hasStepToolsUndo(instrument, seqUi.editingSub);
                    tft_->drawSimpleButton(flashB4 ? "Undo!" : "Undo", 270, 29, 4,
                        flashB4 ? COLOR_BLACK : (hasUndo ? COLOR_CYAN : COLOR_GRAY),
                        flashB4 ? COLOR_YELLOW : (hasUndo ? COLOR_DARK_YELLOW : COLOR_BLACK));
                } else {
                    tft_->drawSimpleButton("ClrSt", 270, 29, 4,
                        flashB4 ? COLOR_BLACK : COLOR_GOLD,
                        flashB4 ? COLOR_YELLOW : COLOR_DARK_YELLOW);
                }
            } else if (seqMode_ == SEQ_MODE_CC) {
                tft_->drawSimpleButton("ClrCC", 270, 29, 4,
                    flashB4 ? COLOR_BLACK : COLOR_GOLD,
                    flashB4 ? COLOR_YELLOW : COLOR_DARK_YELLOW);
            } else {
                bool pending = sequencer_->isBarResyncPending();
                seqUi.barResyncCache = pending ? 1u : 0u;
                tft_->drawSimpleButton("ReSync", 270, 29, 4,
                    (flashB4 || pending) ? COLOR_BLACK : COLOR_GOLD,
                    flashB4 ? COLOR_YELLOW : (pending ? COLOR_CYAN : COLOR_DARK_YELLOW));
            }
            drawHoldHintMark(tft_, 4);
            break;
        case 5:
            refreshPlayButton();
            drawHoldHintMark(tft_, 5);
            break;
    }
}

struct SeqPageTheme {
    uint8_t pageId;
    TFT_COLOR bannerBg;
    TFT_COLOR borderCol;
    const char *tag;
};

static SeqPageTheme resolveSeqPageTheme(SequencerButtonMode mode, const SeqUiState &ui, Sequencer *seq, int instrument) {
    // Monochromatic gold/amber SEQ palette: depth coded by border luminance
    // Level 0 (DARK_YELLOW) -> Level 1 (YELLOW / ORANGE) -> Level 2 (WHITE)
    // Alert overrides: Rec = RED, Pending Scene = CYAN
    switch (mode) {
        case SEQ_MODE_MUTE: {
            bool barSync = (seq != 0 && seq->isMuteSyncBar());
            return {barSync ? (uint8_t) 11 : (uint8_t) 1, COLOR_DARK_YELLOW,
                barSync ? COLOR_CYAN : COLOR_GREEN, barSync ? "M:Bar" : "M:Imm"};
        }
        case SEQ_MODE_SCENE: {
            bool isFill = (seq != 0 && seq->isFillActive());
            bool isPend = (seq != 0 && seq->getPendingScene() < SEQ_SCENE_COUNT);
            if (isFill) {
                return {12, COLOR_DARK_YELLOW, COLOR_CYAN, "FILL"};
            }
            return {2, COLOR_DARK_YELLOW, isPend ? COLOR_CYAN : COLOR_GRAY, "SCN"};
        }
        case SEQ_MODE_CC: {
            bool isRec = (seq != 0 && seq->isRecording((uint8_t) instrument));
            return {3, COLOR_DARK_YELLOW, isRec ? COLOR_RED : COLOR_DARK_YELLOW, "CC"};
        }
        case SEQ_MODE_STEP: {
            if (ui.editingTools) {
                return {13, COLOR_DARK_YELLOW, COLOR_CYAN, "TLS"};
            }
            if (ui.editingStep) {
                // Level 2 (Sub -> Edit) = WHITE, Level 1 (Step -> Edit) = YELLOW
                return {4, COLOR_DARK_YELLOW, (ui.editingSub >= 0) ? COLOR_WHITE : COLOR_YELLOW, "EDT"};
            }
            if (ui.editingSub >= 0) {
                // Level 1: Step -> Sub
                return {5, COLOR_DARK_YELLOW, COLOR_GOLD, "SUB"};
            }
            // Level 0: Step root
            bool liveRec = (seq != 0 && seq->isLiveStepRecording());
            return {6, COLOR_DARK_YELLOW, liveRec ? COLOR_RED : COLOR_DARK_YELLOW, "STP"};
        }
        case SEQ_MODE_NORMAL:
        default:
            if (ui.viewingTrack) {
                // Level 1: Perf -> Hold B2 -> Track
                return {7, COLOR_DARK_YELLOW, COLOR_YELLOW, "TRK"};
            }
            // Level 0: Perf root
            return {0, COLOR_DARK_YELLOW, COLOR_DARK_YELLOW, ""};
    }
}

static void drawBannerTrackBadge(TftDisplay *tft, uint8_t inst) {
    tft->setCursorInPixel(44, 2);
    tft->print((char) ('1' + inst), COLOR_YELLOW, COLOR_DARK_YELLOW);
}

void FMDisplaySequencer::enterScreen(SequencerButtonMode mode, uint8_t viewingTrack) {
    seqUi.editingSub = -1;
    seqUi.editingStep = 0;
    seqUi.editingTools = 0;
    seqUi.stepDetailPage = 0;
    seqUi.viewingTrack = (mode == SEQ_MODE_NORMAL) ? viewingTrack : 0u;
    seqMode_ = mode;
    sequencer_->setStepMode(mode == SEQ_MODE_STEP);
    seqSyncModWheelTarget(sequencer_, synthState_, mode == SEQ_MODE_CC);
    refresh(16, 0);
}

uint8_t FMDisplaySequencer::getBannerColor() const {
    return (uint8_t) resolveSeqPageTheme(seqMode_, seqUi, sequencer_, 0).bannerBg;
}

void FMDisplaySequencer::syncSeqTheme(int instrument, bool force) {
    SeqPageTheme th = resolveSeqPageTheme(seqMode_, seqUi, sequencer_, instrument);
    uint8_t wantInst = (seqMode_ == SEQ_MODE_SCENE || seqMode_ == SEQ_MODE_MUTE)
        ? 0xFFu : (uint8_t) instrument;
    bool fullBanner = force
        || seqUi.bannerBgCache != (uint8_t) th.bannerBg
        || seqUi.bannerPageCache != th.pageId
        || ((seqUi.bannerInstCache == 0xFFu) != (wantInst == 0xFFu));

    if (fullBanner) {
        seqUi.bannerBgCache = (uint8_t) th.bannerBg;
        seqUi.bannerPageCache = th.pageId;
        seqUi.bannerInstCache = wantInst;
        tft_->fillArea(0, 0, 240, 21, th.bannerBg);
        tft_->setCursorInPixel(3, 2);
        tft_->print("SEQ", COLOR_YELLOW, th.bannerBg);
        if (wantInst < NUMBER_OF_TIMBRES) {
            drawBannerTrackBadge(tft_, wantInst);
            tft_->setCharBackgroundColor(th.bannerBg);
            tft_->setCharColor(COLOR_WHITE);
            if (th.tag[0] != '\0') {
                tft_->setCursorInPixel(64, 7);
                seqPrintSmallStr(tft_, th.tag);
                tft_->setCursorInPixel(93, 2);
                tft_->print(sequencer_->getSequenceName(), 10);
            } else {
                tft_->setCursorInPixel(65, 2);
                tft_->print(sequencer_->getSequenceName(), 12);
            }
        } else {
            tft_->setCharBackgroundColor(th.bannerBg);
            tft_->setCharColor(COLOR_WHITE);
            if (th.tag[0] != '\0') {
                tft_->setCursorInPixel(44, 7);
                seqPrintSmallStr(tft_, th.tag);
                tft_->setCursorInPixel(74, 2);
                tft_->print(sequencer_->getSequenceName(), 12);
            } else {
                tft_->setCursorInPixel(48, 2);
                tft_->print(sequencer_->getSequenceName(), 14);
            }
        }
    } else if (seqUi.bannerInstCache != wantInst && wantInst < NUMBER_OF_TIMBRES) {
        seqUi.bannerInstCache = wantInst;
        drawBannerTrackBadge(tft_, wantInst);
    }
    // Clean borderless central area: alert state (Rec / Pending Scene) still reflected via buttons/header
    seqUi.borderColCache = (uint8_t) th.borderCol;
}

void FMDisplaySequencer::refreshSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    if (refreshStatus == 16) {
        syncSeqTheme(instrument, false);
    }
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
            syncSeqTheme(instrument, true);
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
            int trackCtx = (seqMode_ == SEQ_MODE_STEP || seqMode_ == SEQ_MODE_CC
                            || (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack))
                ? instrument : -1;
            seqDrawHeaderScale(tft_, sequencer_, trackCtx);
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
        case 5:
        case 4:
        case 3:
        case 2:
        case 1:
            drawSeqButton(instrument, (uint8_t) (6 - refreshStatus));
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
    if (encoder == 2 && seqMode_ == SEQ_MODE_STEP && !seqUi.editingStep && !seqUi.editingTools) {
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
    if (seqMode_ == SEQ_MODE_MUTE
            && button1 >= BUTTON_PFM3_1 && button1 <= BUTTON_PFM3_6
            && button2 >= BUTTON_PFM3_1 && button2 <= BUTTON_PFM3_6
            && button1 != button2) {
        uint8_t t1 = (uint8_t) (button1 - BUTTON_PFM3_1);
        uint8_t t2 = (uint8_t) (button2 - BUTTON_PFM3_1);
        uint32_t now = HAL_GetTick();
        // When 3..6 buttons are pressed simultaneously, Encoders emits (B1,B2), (B1,B3), (B1,B4)...
        // Only toggle the anchor button t1 on the first pair of the chord.
        if (t1 != seqUi.muteComboAnchor || (now - seqUi.muteComboTick) >= 350u) {
            sequencer_->toggleMuteOrQueue(t1);
            refreshInstrument(t1);
            seqUi.muteComboAnchor = t1;
        }
        sequencer_->toggleMuteOrQueue(t2);
        refreshInstrument(t2);
        seqUi.mutePendingCache = sequencer_->getMutePendingMask();
        seqUi.muteComboTick = now;
        refresh(6, 0);
        return;
    }
    if (seqMode_ == SEQ_MODE_SCENE
            && button1 >= BUTTON_PFM3_2 && button1 <= BUTTON_PFM3_5
            && button2 >= BUTTON_PFM3_2 && button2 <= BUTTON_PFM3_5
            && button1 != button2) {
        uint8_t srcIdx = (uint8_t) (button1 - BUTTON_PFM3_2);
        uint8_t dstIdx = (uint8_t) (button2 - BUTTON_PFM3_2);
        sequencer_->copyScene(srcIdx, dstIdx);
        refresh(12, 2);
    }
}

void FMDisplaySequencer::buttonLongPressed(int instrument, int button) {
    seqUi.muteComboAnchor = 0xFFu;
    if (seqMode_ == SEQ_MODE_MUTE) {
        if (button == BUTTON_PFM3_4) {
            seqMode_ = SEQ_MODE_NORMAL;
            syncSeqTheme(instrument, false);
            refresh(8, 0);
        }
        return;
    }

    if (button == BUTTON_PFM3_6) {
        sequencer_->stop();
        sequencer_->rewind();
        refresh(17, 17);
        refreshPlayButton();
        return;
    }

    if (seqMode_ == SEQ_MODE_SCENE) {
        if (button == BUTTON_PFM3_1) {
            sequencer_->toggleFill();
            seqUi.fillActiveCache = sequencer_->isFillActive() ? 1u : 0u;
            syncSeqTheme(0, false);
            refresh(15, 15);
            drawSeqButton(0, 0);
        } else if (button >= BUTTON_PFM3_2 && button <= BUTTON_PFM3_5) {
            uint8_t scIdx = (uint8_t) (button - BUTTON_PFM3_2);
            sequencer_->storeCurrentToScene(scIdx);
            seqUi.btnFlashIdx = (uint8_t) (scIdx + 1u);
            seqUi.btnFlashTicks = 3;
            refresh(12, 2);
        }
        return;
    }

    switch (button) {
        case BUTTON_PFM3_1:
            if (seqMode_ == SEQ_MODE_NORMAL) {
                // Long press B1 on Perf / Track: direct shortcut to Sequencer Generator (SEQ returns to Perf)
                synthState_->fullState.synthModeBeforeMenu = SYNTH_MODE_SEQUENCER;
                synthState_->fullState.synthMode = SYNTH_MODE_MENU;
                synthState_->fullState.currentMenuItem = MenuItemUtil::getMenuItem(MENU_SEQUENCER_GEN);
                synthState_->fullState.menuSelect = 0;
                seqGenOnEnterMenu(sequencer_, (uint8_t) instrument);
                synthState_->propagateNewSynthMode();
            } else if (seqMode_ == SEQ_MODE_STEP && !seqUi.editingStep) {
                if (seqUi.editingSub >= 0) {
                    // Long press B1 inside SUB editor: cycle SUB 1..6
                    seqUi.editingSub = (int8_t) ((seqUi.editingSub + 1) % 6);
                    stepCursor_ = 0;
                    refresh(16, 0);
                } else {
                    // Long press B1 on Step grid: jump directly into SUB 1 editor
                    seqUi.parentStepCursor = stepCursor_;
                    seqUi.editingSub = 0;
                    stepCursor_ = 0;
                    refresh(16, 0);
                }
            }
            break;
        case BUTTON_PFM3_2:
            if (seqMode_ == SEQ_MODE_NORMAL) {
                // Long press B2 on Perf <-> Track: symmetric toggle
                enterScreen(SEQ_MODE_NORMAL, seqUi.viewingTrack ? 0 : 1);
            }
            break;
        case BUTTON_PFM3_3:
            if (seqMode_ == SEQ_MODE_STEP && !seqUi.editingStep && !seqUi.editingTools && seqUi.editingSub < 0) {
                // Long press B3 on Step root: jump to Perf Track detail
                enterScreen(SEQ_MODE_NORMAL, 1);
            }
            break;
        case BUTTON_PFM3_4:
            if (seqMode_ == SEQ_MODE_NORMAL) {
                // Long press B4 (Mute) on Perf/Track: open Mute 1..6 overlay
                enterScreen(SEQ_MODE_MUTE);
            } else if (seqMode_ == SEQ_MODE_STEP && !seqUi.editingStep) {
                // Long press B4 on Step / Sub: Duplicate pattern (N -> 2*N steps, up to 64)
                bool ok = (seqUi.editingSub >= 0)
                    ? sequencer_->subDuplicate(seqUi.editingSub)
                    : sequencer_->stepDuplicate(instrument);
                if (ok) {
                    seqUi.btnFlashIdx = 3u;
                    seqUi.btnFlashTicks = 3u;
                    refresh(16, 0);
                }
            }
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
            } else if (seqMode_ == SEQ_MODE_CC) {
                // Long press B5 on CC screen: Clear All CC layers of current track
                sequencer_->clearCC((uint8_t) instrument);
                refresh(14, 9);
            } else if (seqMode_ == SEQ_MODE_NORMAL) {
                // Long press B5 on Perf / Track: Bar-quantized ReSync (all tracks at next bar)
                sequencer_->requestBarResync();
                refresh(2, 2);
            }
            break;
    }
}

void FMDisplaySequencer::buttonPressed(int instrument, int button) {
    seqUi.muteComboAnchor = 0xFFu;
    // Hardware SEQ button acts as menu-up (Step Detail -> grid, Sub -> parent Step, Track -> Perf, Step/CC/Mute -> Perf)
    if (button == BUTTON_PFM3_SEQUENCER) {
        if (seqMode_ == SEQ_MODE_NORMAL && seqUi.viewingTrack) {
            enterScreen(SEQ_MODE_NORMAL);
            return;
        }
        if (seqMode_ == SEQ_MODE_STEP && seqUi.editingTools) {
            seqUi.editingTools = 0;
            seqUi.editingSub = -1;
            refresh(16, 0);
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
            enterScreen(SEQ_MODE_NORMAL);
        }
        return;
    }

    // Quick Mute 1..6 overlay (MENU toggles Imm / Bar quantized mute; SEQ or Hold B4 exits)
    if (seqMode_ == SEQ_MODE_MUTE) {
        if (button == BUTTON_PFM3_MENU) {
            sequencer_->toggleMuteSyncBar();
            seqUi.mutePendingCache = sequencer_->getMutePendingMask();
            syncSeqTheme(instrument, false);
            refresh(6, 0);
            return;
        }
        if (button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_6) {
            int actionInst = button - BUTTON_PFM3_1;
            sequencer_->toggleMuteOrQueue((uint8_t) actionInst);
            seqUi.mutePendingCache = sequencer_->getMutePendingMask();
            refreshInstrument(actionInst);
            refresh(6 - actionInst, 6 - actionInst);
        }
        return;
    }

    if (seqMode_ == SEQ_MODE_SCENE) {
        buttonPressedScene(button);
        return;
    }

    if (seqMode_ == SEQ_MODE_STEP && buttonPressedStep(instrument, button)) {
        return;
    }

    switch (button) {
        case BUTTON_PFM3_1:
            if (seqMode_ == SEQ_MODE_NORMAL && !seqUi.viewingTrack) {
                enterScreen(SEQ_MODE_SCENE);
            } else if (seqMode_ == SEQ_MODE_CC) {
                uint8_t ccFilter = seqGetCCLayerFilter(synthState_, seqUi.ccSelectedLayer);
                sequencer_->generateCCMotion((uint8_t) instrument, ccFilter, seqUi.ccGenShape);
                seqUi.ccGenShape = (uint8_t) ((seqUi.ccGenShape + 1u) & 3u);
                seqUi.btnFlashIdx = 0;
                seqUi.btnFlashTicks = 3;
                refresh(14, 0);
            } else {
                enterScreen(SEQ_MODE_NORMAL);
            }
            break;
        case BUTTON_PFM3_2:
            enterScreen(SEQ_MODE_STEP);
            alignStepCursor(instrument);
            break;
        case BUTTON_PFM3_3:
            enterScreen(seqMode_ == SEQ_MODE_CC ? SEQ_MODE_NORMAL : SEQ_MODE_CC);
            break;
        case BUTTON_PFM3_4:
            if (seqMode_ == SEQ_MODE_CC) {
                sequencer_->toggleRecording((uint8_t) instrument);
                syncSeqTheme(instrument, false);
                refresh(3, 3);
            } else {
                sequencer_->toggleMuted((uint8_t) instrument);
                if (seqMode_ == SEQ_MODE_NORMAL) {
                    if (seqUi.viewingTrack) {
                        refresh(12, 12);
                    } else {
                        refreshInstrument(instrument);
                    }
                }
                refresh(3, 3);
            }
            break;
        case BUTTON_PFM3_5:
            if (seqMode_ == SEQ_MODE_CC) {
                uint8_t ccFilter = seqGetCCLayerFilter(synthState_, seqUi.ccSelectedLayer);
                sequencer_->clearCC((uint8_t) instrument, ccFilter);
                seqUi.btnFlashIdx = 4;
                seqUi.btnFlashTicks = 2;
                refresh(14, 2);
            } else {
                // Perf / Track: Track ReSync (current track only; Hold B5 = Bar ReSync)
                sequencer_->requestTrackResync((uint8_t) instrument);
                seqUi.btnFlashIdx = 4;
                seqUi.btnFlashTicks = 2;
                refresh(2, 2);
            }
            break;
        case BUTTON_PFM3_6:
            if (sequencer_->isRunning()) {
                sequencer_->stop();
                if (seqMode_ == SEQ_MODE_STEP) {
                    syncSeqTheme(instrument, false);
                    refresh(3, 3);
                }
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

    if (seqUi.btnFlashTicks > 0u) {
        seqUi.btnFlashTicks--;
        if (seqUi.btnFlashTicks == 0u && seqUi.btnFlashIdx < 6u) {
            uint8_t oldBtn = seqUi.btnFlashIdx;
            seqUi.btnFlashIdx = 0xFFu;
            refresh(6 - oldBtn, 6 - oldBtn);
        }
    }

    if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
        tempoClickPerf();
    } else if (seqMode_ == SEQ_MODE_SCENE) {
        tempoClickScene();
    } else if (seqMode_ == SEQ_MODE_STEP) {
        tempoClickStep(synthState_->getCurrentTimbre());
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
            if (seqUi.btnFlashTicks > 0u) {
        seqUi.btnFlashTicks--;
        if (seqUi.btnFlashTicks == 0u && seqUi.btnFlashIdx < 6u) {
            uint8_t oldBtn = seqUi.btnFlashIdx;
            seqUi.btnFlashIdx = 0xFFu;
            refresh(6 - oldBtn, 6 - oldBtn);
        }
    }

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
            if (seqUi.btnFlashTicks > 0u) {
        seqUi.btnFlashTicks--;
        if (seqUi.btnFlashTicks == 0u && seqUi.btnFlashIdx < 6u) {
            uint8_t oldBtn = seqUi.btnFlashIdx;
            seqUi.btnFlashIdx = 0xFFu;
            refresh(6 - oldBtn, 6 - oldBtn);
        }
    }

    if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
                refreshAllInstruments();
            }
            break;
        case SEQ_VALUE_SCENE:
            if (seqMode_ == SEQ_MODE_SCENE) {
                seqDrawHeaderScale(tft_, sequencer_);
                refresh(14, 2);
            } else {
                refresh(19, 19);
                if (seqUi.btnFlashTicks > 0u) {
        seqUi.btnFlashTicks--;
        if (seqUi.btnFlashTicks == 0u && seqUi.btnFlashIdx < 6u) {
            uint8_t oldBtn = seqUi.btnFlashIdx;
            seqUi.btnFlashIdx = 0xFFu;
            refresh(6 - oldBtn, 6 - oldBtn);
        }
    }

    if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
                    refreshAllInstruments();
                }
            }
            break;
    }
}
