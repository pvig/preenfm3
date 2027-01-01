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
    seqUi.family = SEQ_FAM_PERF;
    for (int f = 0; f < SEQ_FAM_COUNT; ++f) {
        seqUi.subPage[f] = 0u;
    }
    seqUi.seqShiftHeld = 0u;
    seqUi.mixerShiftHeld = 0u;
    seqUi.sceneClipEditScene = 0u;
    seqUi.genInitialized = 0u;
}

void FMDisplaySequencer::setSequencer(Sequencer *sequencer) {
    sequencer_ = sequencer;
}

void FMDisplaySequencer::newTimbre(int instrument, int &refreshStatus, int &endRefreshStatus) {
    seqUi.editingSub = -1;
    seqUi.kitSelectedVoice = 0;
    seqUi.stepPlayheadCache = 0xFF;
    sequencer_->setLiveStepRecording(0, false);
    syncCompatFlagsFromFamily(instrument);

    if (seqUi.family == SEQ_FAM_SCENE) {
        return;
    }
    if (seqUi.family == SEQ_FAM_STEP) {
        alignStepCursor(instrument);
        refreshStatus = 16;
        endRefreshStatus = 1;
    } else if (seqUi.family == SEQ_FAM_PERF && seqUi.viewingTrack) {
        seqUi.lastSelectedInstrument = (uint8_t) instrument;
        syncSeqTheme(instrument, false);
        refreshStatus = 15;
        endRefreshStatus = 12;
        drawSeqButton(instrument, 3);
    } else if (seqUi.family == SEQ_FAM_CC || seqUi.family == SEQ_FAM_GEN) {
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
    if (btn > 5u) return;

    if (seqUi.mixerShiftHeld != 0u) {
        uint8_t t = btn;
        bool muted = sequencer_->isMuted(t);
        bool pend = sequencer_->isMutePending(t);
        char lbl[8] = { 'M', (char) ('1' + t), ' ', muted ? 'M' : 'O', muted ? 'T' : 'N', '\0', '\0', '\0' };
        TFT_COLOR fg = pend ? COLOR_BLACK : (muted ? COLOR_LIGHT_GRAY : COLOR_WHITE);
        TFT_COLOR bg = pend ? COLOR_CYAN : (muted ? COLOR_DARK_GRAY : COLOR_DARK_GREEN);
        tft_->drawSimpleButton(lbl, 270, 29, btn, fg, bg);
        return;
    }

    if (seqUi.seqShiftHeld != 0u && btn < 5u) {
        bool flash = (seqUi.btnFlashIdx == btn && seqUi.btnFlashTicks > 0u);
        const char *actLbl = "---";
        TFT_COLOR fg = flash ? COLOR_BLACK : COLOR_CYAN;
        TFT_COLOR bg = flash ? COLOR_YELLOW : COLOR_DARK_YELLOW;
        switch (seqUi.family) {
            case SEQ_FAM_PERF: {
                static const char * const kPerfActs[5] = { "Fill", "TrkSyn", "BarSyn", "Mute", "M:Sync" };
                actLbl = kPerfActs[btn];
                if (btn == 0 && sequencer_->isFillActive()) { fg = COLOR_BLACK; bg = COLOR_CYAN; }
                if (btn == 3 && sequencer_->isMuted(instrument)) { fg = COLOR_GRAY; }
                if (btn == 4) actLbl = sequencer_->isMuteSyncBar() ? "M:Bar" : "M:Imm";
                break;
            }
            case SEQ_FAM_STEP: {
                if (seqUi.editingTools) {
                    static const char * const kToolActs[5] = { "Commit", "ScaleQ", "Human", "Undo", "ClrAll" };
                    actLbl = kToolActs[btn];
                } else {
                    static const char * const kStepActs[5] = { "Rec", "Dup", "ClrSt", "ClrAll", "VMute" };
                    actLbl = kStepActs[btn];
                    if (btn == 0 && sequencer_->isLiveStepRecording()) { fg = COLOR_WHITE; bg = COLOR_RED; }
                    if (btn == 4) {
                        if (seqUi.editingStep && seqUi.editingSub < 0 && sequencer_->isTimbreKitEngine((uint8_t) instrument)) {
                            uint16_t mm = sequencer_->getKitVoiceMuteMask((uint8_t) instrument);
                            bool vm = ((mm & (1u << seqUi.kitSelectedVoice)) != 0u);
                            actLbl = vm ? "VUnMut" : "VMute";
                        } else {
                            uint8_t v3 = ((uint8_t *) &stepCurrentData_)[3];
                            actLbl = seqIsHyperstep(v3) ? "Sub>" : "---";
                        }
                    }
                }
                break;
            }
            case SEQ_FAM_CC: {
                static const char * const kCcActs[5] = { "GenCC", "RecCC", "ClrLyr", "ClrAll", "---" };
                actLbl = kCcActs[btn];
                if (btn == 1 && sequencer_->isRecording((uint8_t) instrument)) { fg = COLOR_WHITE; bg = COLOR_RED; }
                break;
            }
            case SEQ_FAM_SCENE: {
                if (seqUi.subPage[SEQ_FAM_SCENE] == 2u) {
                    static const char * const kClipActs[5] = { "Fill", "Apply", "Sync", "---", "M:Sync" };
                    actLbl = kClipActs[btn];
                } else {
                    static const char * const kScnActs[5] = { "Fill", "Store", "Sync", "---", "M:Sync" };
                    actLbl = kScnActs[btn];
                }
                if (btn == 0 && sequencer_->isFillActive()) { fg = COLOR_BLACK; bg = COLOR_CYAN; }
                if (btn == 4) actLbl = sequencer_->isMuteSyncBar() ? "M:Bar" : "M:Imm";
                break;
            }
            case SEQ_FAM_GEN: {
                static const char * const kGenActs[5] = { "Gen!", "Mut", "Note", "Rhtm", "Undo" };
                actLbl = kGenActs[btn];
                if (btn == 4 && !seqGenCanUndo()) fg = COLOR_GRAY;
                break;
            }
        }
        tft_->drawSimpleButton(actLbl, 270, 29, btn, fg, bg);
        return;
    }

    if (btn == 5u) {
        refreshPlayButton();
        return;
    }

    static const char * const kFamLabels[SEQ_FAM_COUNT] = { "Perf", "Step", "CC", "Scene", "Gen" };
    uint8_t nStates = getFamilySubPageCount(btn, instrument);
    uint8_t activeState = (btn == seqUi.family) ? (uint8_t) (seqUi.subPage[btn] + 1u) : 0u;
    TFT_COLOR bg = (btn == seqUi.family) ? COLOR_DARK_BLUE : COLOR_DARK_YELLOW;
    tft_->drawButton(kFamLabels[btn], 270, 29, btn, nStates, activeState, bg);
}

struct SeqPageTheme {
    uint8_t pageId;
    TFT_COLOR bannerBg;
    TFT_COLOR borderCol;
    const char *tag;
};

static SeqPageTheme resolveSeqPageTheme(SequencerButtonMode mode, const SeqUiState &ui, Sequencer *seq, int instrument) {
    (void) mode;
    switch (ui.family) {
        case SEQ_FAM_STEP: {
            if (ui.editingSub >= 0) {
                return {5, COLOR_DARK_YELLOW, COLOR_GOLD, "SUB"};
            }
            if (ui.editingTools) {
                return {13, COLOR_DARK_YELLOW, COLOR_CYAN, "TLS"};
            }
            if (ui.editingStep) {
                return {ui.stepDetailPage ? (uint8_t) 14 : (uint8_t) 4, COLOR_DARK_YELLOW, COLOR_YELLOW,
                    ui.stepDetailPage ? "DT+" : "DET"};
            }
            bool liveRec = (seq != 0 && seq->isLiveStepRecording());
            return {6, COLOR_DARK_YELLOW, liveRec ? COLOR_RED : COLOR_DARK_YELLOW, "GRD"};
        }
        case SEQ_FAM_CC: {
            bool isRec = (seq != 0 && seq->isRecording((uint8_t) instrument));
            if (ui.subPage[SEQ_FAM_CC] == 1u) {
                return {15, COLOR_DARK_BLUE, isRec ? COLOR_RED : COLOR_CYAN, "CCG"};
            }
            return {3, COLOR_DARK_BLUE, isRec ? COLOR_RED : COLOR_CYAN, "CC"};
        }
        case SEQ_FAM_SCENE: {
            bool isFill = (seq != 0 && seq->isFillActive());
            bool isPend = (seq != 0 && seq->getPendingScene() < SEQ_SCENE_COUNT);
            if (isFill) {
                return {12, COLOR_DARK_GREEN, COLOR_CYAN, "FILL"};
            }
            uint8_t sp = ui.subPage[SEQ_FAM_SCENE];
            if (sp == 1u) return {16, COLOR_DARK_GREEN, COLOR_GOLD, "MOD"};
            if (sp == 2u) return {17, COLOR_DARK_GREEN, COLOR_CYAN, "CLP"};
            return {2, COLOR_DARK_GREEN, isPend ? COLOR_CYAN : COLOR_GRAY, "SCN"};
        }
        case SEQ_FAM_GEN: {
            uint8_t sp = ui.subPage[SEQ_FAM_GEN];
            return {sp ? (uint8_t) 19 : (uint8_t) 18, COLOR_DARK_RED, COLOR_GOLD, sp ? "EVO" : "GEN"};
        }
        case SEQ_FAM_PERF:
        default:
            if (ui.viewingTrack) {
                return {7, COLOR_DARK_YELLOW, COLOR_YELLOW, "TRK"};
            }
            return {0, COLOR_DARK_YELLOW, COLOR_DARK_YELLOW, "OVW"};
    }
}

static void drawBannerTrackBadge(TftDisplay *tft, uint8_t inst) {
    tft->setCursorInPixel(44, 2);
    tft->print((char) ('1' + inst), COLOR_YELLOW, COLOR_DARK_YELLOW);
}

uint8_t FMDisplaySequencer::getFamilySubPageCount(uint8_t fam, int instrument) const {
    switch (fam) {
        case SEQ_FAM_PERF:  return 2u;
        case SEQ_FAM_STEP: {
            bool kit = (seqUi.editingSub < 0 && sequencer_ != 0 && sequencer_->isTimbreKitEngine((uint8_t) instrument));
            return kit ? 3u : 4u;
        }
        case SEQ_FAM_CC:    return 2u;
        case SEQ_FAM_SCENE: return 3u;
        case SEQ_FAM_GEN:   return 2u;
        default:            return 1u;
    }
}

void FMDisplaySequencer::syncCompatFlagsFromFamily(int instrument) {
    uint8_t n = getFamilySubPageCount(seqUi.family, instrument);
    if (seqUi.subPage[seqUi.family] >= n) {
        seqUi.subPage[seqUi.family] = 0u;
    }
    uint8_t sp = seqUi.subPage[seqUi.family];

    seqUi.viewingTrack = 0u;
    seqUi.editingStep = 0u;
    seqUi.stepDetailPage = 0u;
    seqUi.editingTools = 0u;

    switch (seqUi.family) {
        case SEQ_FAM_PERF:
            seqMode_ = SEQ_MODE_NORMAL;
            seqUi.viewingTrack = (sp == 1u) ? 1u : 0u;
            break;
        case SEQ_FAM_STEP: {
            seqMode_ = SEQ_MODE_STEP;
            bool kit = (seqUi.editingSub < 0 && sequencer_ != 0 && sequencer_->isTimbreKitEngine((uint8_t) instrument));
            if (sp == 1u) {
                seqUi.editingStep = 1u;
                seqUi.stepDetailPage = 0u;
            } else if (!kit && sp == 2u) {
                seqUi.editingStep = 1u;
                seqUi.stepDetailPage = 1u;
            } else if ((kit && sp == 2u) || (!kit && sp == 3u)) {
                seqUi.editingTools = 1u;
                sequencer_->captureStepToolsUndo(instrument, seqUi.editingSub);
                seqUi.toolsShiftAcc = 0;
                seqUi.toolsTrpAcc = 0;
            }
            break;
        }
        case SEQ_FAM_CC:
            seqMode_ = SEQ_MODE_CC;
            break;
        case SEQ_FAM_SCENE:
            seqMode_ = SEQ_MODE_SCENE;
            break;
        case SEQ_FAM_GEN:
            seqMode_ = SEQ_MODE_GEN;
            break;
    }
    if (sequencer_ != 0) {
        sequencer_->setStepMode(seqMode_ == SEQ_MODE_STEP);
        seqSyncModWheelTarget(sequencer_, synthState_, seqMode_ == SEQ_MODE_CC && seqUi.subPage[SEQ_FAM_CC] == 0u);
    }
}

void FMDisplaySequencer::selectFamilyOrCycle(uint8_t fam, int instrument) {
    if (fam >= SEQ_FAM_COUNT) return;
    if (seqUi.family == fam) {
        uint8_t n = getFamilySubPageCount(fam, instrument);
        seqUi.subPage[fam] = (uint8_t) ((seqUi.subPage[fam] + 1u) % n);
    } else {
        seqUi.family = fam;
    }
    if (fam == SEQ_FAM_GEN && seqUi.genInitialized == 0u) {
        seqGenOnEnterMenu(sequencer_, (uint8_t) instrument);
        seqUi.genInitialized = 1u;
    }
    if (fam != SEQ_FAM_STEP) {
        seqUi.editingSub = -1;
    }
    syncCompatFlagsFromFamily(instrument);
    if (fam == SEQ_FAM_STEP) {
        alignStepCursor(instrument);
    }
    refresh(16, 0);
}

bool FMDisplaySequencer::isTrackMuted(uint8_t t) const {
    return (sequencer_ != 0 && t < NUMBER_OF_TIMBRES) ? sequencer_->isMuted(t) : false;
}

bool FMDisplaySequencer::isTrackMutePending(uint8_t t) const {
    return (sequencer_ != 0 && t < NUMBER_OF_TIMBRES) ? sequencer_->isMutePending(t) : false;
}

void FMDisplaySequencer::setModifierHeld(int button, bool held) {
    uint8_t h = held ? 1u : 0u;
    if (button == BUTTON_PFM3_SEQUENCER) {
        if (seqUi.seqShiftHeld == h) return;
        seqUi.seqShiftHeld = h;
        refresh(6, 1);
    } else if (button == BUTTON_PFM3_MIXER) {
        if (seqUi.mixerShiftHeld == h) return;
        seqUi.mixerShiftHeld = h;
        refresh(6, 1);
    }
}

void FMDisplaySequencer::enterScreen(SequencerButtonMode mode, uint8_t viewingTrack) {
    seqUi.editingSub = -1;
    switch (mode) {
        case SEQ_MODE_STEP:
            seqUi.family = SEQ_FAM_STEP;
            seqUi.subPage[SEQ_FAM_STEP] = 0u;
            break;
        case SEQ_MODE_CC:
            seqUi.family = SEQ_FAM_CC;
            break;
        case SEQ_MODE_SCENE:
            seqUi.family = SEQ_FAM_SCENE;
            break;
        case SEQ_MODE_GEN:
            seqUi.family = SEQ_FAM_GEN;
            break;
        case SEQ_MODE_NORMAL:
        default:
            seqUi.family = SEQ_FAM_PERF;
            seqUi.subPage[SEQ_FAM_PERF] = viewingTrack ? 1u : 0u;
            break;
    }
    syncCompatFlagsFromFamily(synthState_->getCurrentTimbre());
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
        if (seqUi.family == SEQ_FAM_STEP) {
            refreshStepSequencerByStep(instrument, refreshStatus, endRefreshStatus);
            return;
        } else if (seqUi.family == SEQ_FAM_CC) {
            if (seqUi.subPage[SEQ_FAM_CC] == 1u) {
                refreshCCGenByStep(instrument, refreshStatus, endRefreshStatus);
            } else {
                refreshCCSequencerByStep(instrument, refreshStatus, endRefreshStatus);
            }
            return;
        } else if (seqUi.family == SEQ_FAM_SCENE) {
            if (seqUi.subPage[SEQ_FAM_SCENE] == 2u) {
                refreshSceneClipsByStep(refreshStatus, endRefreshStatus);
            } else {
                refreshSceneScreenByStep(refreshStatus, endRefreshStatus);
            }
            return;
        } else if (seqUi.family == SEQ_FAM_GEN) {
            refreshGenScreenByStep(instrument, refreshStatus, endRefreshStatus);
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
            if (seqUi.family == SEQ_FAM_PERF && !seqUi.viewingTrack) {
                seqDrawEncoderHintRow(tft_, 244, "1:Clk", "2:BPM", "3:Trp");
            }
            break;
        case 7:
            if (seqUi.family == SEQ_FAM_PERF && !seqUi.viewingTrack) {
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

    if (seqUi.family == SEQ_FAM_STEP) {
        encoderTurnedStep(instrument, encoder, ticks);
    } else if (seqUi.family == SEQ_FAM_CC) {
        if (seqUi.subPage[SEQ_FAM_CC] == 1u) {
            encoderTurnedCCGen(instrument, encoder, ticks);
        } else {
            encoderTurnedCC(instrument, encoder, ticks);
        }
    } else if (seqUi.family == SEQ_FAM_SCENE) {
        if (seqUi.subPage[SEQ_FAM_SCENE] == 2u) {
            encoderTurnedSceneClips(encoder, ticks);
        } else {
            encoderTurnedScene(encoder, ticks);
        }
    } else if (seqUi.family == SEQ_FAM_GEN) {
        encoderTurnedGen(instrument, encoder, ticks);
    } else {
        encoderTurnedPerf(instrument, encoder, ticks);
    }
}

void FMDisplaySequencer::twoButtonsPressed(int button1, int button2) {
    // MIXER + B1..B6: Live Mute 1..6 from any SEQ page
    if (button1 == BUTTON_PFM3_MIXER && button2 >= BUTTON_PFM3_1 && button2 <= BUTTON_PFM3_6) {
        int t = button2 - BUTTON_PFM3_1;
        sequencer_->toggleMuteOrQueue((uint8_t) t);
        seqUi.mutePendingCache = sequencer_->getMutePendingMask();
        if (seqUi.family == SEQ_FAM_PERF && !seqUi.viewingTrack) {
            refreshInstrument(t);
        } else if (seqUi.family == SEQ_FAM_PERF && seqUi.viewingTrack && t == synthState_->getCurrentTimbre()) {
            refresh(12, 12);
        }
        drawSeqButton(synthState_->getCurrentTimbre(), (uint8_t) t);
        return;
    }

    // SEQ + B1..B5: Contextual Action Layer for active family
    if (button1 == BUTTON_PFM3_SEQUENCER && button2 >= BUTTON_PFM3_1 && button2 <= BUTTON_PFM3_5) {
        int instrument = synthState_->getCurrentTimbre();
        int act = button2 - BUTTON_PFM3_1;
        seqUi.btnFlashIdx = (uint8_t) act;
        seqUi.btnFlashTicks = 2u;

        switch (seqUi.family) {
            case SEQ_FAM_PERF:
                if (act == 0) {
                    sequencer_->toggleFill();
                    seqUi.fillActiveCache = sequencer_->isFillActive() ? 1u : 0u;
                    syncSeqTheme(instrument, false);
                } else if (act == 1) {
                    sequencer_->requestTrackResync((uint8_t) instrument);
                } else if (act == 2) {
                    sequencer_->requestBarResync();
                } else if (act == 3) {
                    sequencer_->toggleMuted((uint8_t) instrument);
                    if (seqUi.viewingTrack) refresh(12, 12);
                    else refreshInstrument(instrument);
                } else if (act == 4) {
                    sequencer_->toggleMuteSyncBar();
                }
                refresh(6, 1);
                break;
            case SEQ_FAM_STEP:
                if (seqUi.editingTools) {
                    if (act == 0 && sequencer_->getTrackQuantGrid((uint8_t) instrument) > 0u
                            && sequencer_->getTrackQuantStrength((uint8_t) instrument) > 0u) {
                        sequencer_->commitGridQuantize(instrument, seqUi.editingSub);
                        refresh(15, 0);
                    } else if (act == 1) {
                        sequencer_->scaleQuantizeStepSequence(instrument, seqUi.editingSub);
                        refresh(15, 0);
                    } else if (act == 2) {
                        sequencer_->humanizeStepSequenceVelocity(instrument, seqUi.editingSub);
                        refresh(15, 0);
                    } else if (act == 3 && sequencer_->restoreStepToolsUndo(instrument, seqUi.editingSub)) {
                        seqUi.toolsShiftAcc = 0;
                        seqUi.toolsTrpAcc = 0;
                        refresh(15, 0);
                    } else if (act == 4) {
                        stepCursor_ = 0;
                        if (seqUi.editingSub >= 0) sequencer_->subClearAll(seqUi.editingSub);
                        else sequencer_->stepClearAll(instrument);
                        refresh(16, 0);
                    }
                } else {
                    if (act == 0) {
                        sequencer_->setLiveStepRecording((uint8_t) instrument, !sequencer_->isLiveStepRecording());
                        syncSeqTheme(instrument, false);
                        refresh(6, 1);
                    } else if (act == 1) {
                        bool ok = (seqUi.editingSub >= 0)
                            ? sequencer_->subDuplicate(seqUi.editingSub)
                            : sequencer_->stepDuplicate(instrument);
                        if (ok) refresh(16, 0);
                    } else if (act == 2) {
                        if (seqUi.editingSub >= 0) sequencer_->subClearPart(seqUi.editingSub, stepCursor_, 1);
                        else if (sequencer_->isTimbreKitEngine((uint8_t) instrument)) {
                            uint8_t kn = sequencer_->getKitVoiceMidiNote((uint8_t) instrument, seqUi.kitSelectedVoice);
                            sequencer_->kitToggleOrSetHit(instrument, stepCursor_, kn, 0u, seqUi.defaultGateCode);
                        } else {
                            sequencer_->stepClearPart(instrument, stepCursor_, 1);
                        }
                        moveStepCursor(instrument, 1);
                        refresh(15, 11);
                    } else if (act == 3) {
                        stepCursor_ = 0;
                        if (seqUi.editingSub >= 0) sequencer_->subClearAll(seqUi.editingSub);
                        else sequencer_->stepClearAll(instrument);
                        refresh(16, 0);
                    } else if (act == 4) {
                        if (seqUi.editingStep && seqUi.editingSub < 0 && sequencer_->isTimbreKitEngine((uint8_t) instrument)) {
                            sequencer_->toggleKitVoiceMute((uint8_t) instrument, seqUi.kitSelectedVoice);
                            refresh(15, 11);
                        } else {
                            uint8_t v3 = ((uint8_t *) &stepCurrentData_)[3];
                            if (seqIsHyperstep(v3)) {
                                seqUi.parentStepCursor = stepCursor_;
                                seqUi.editingSub = (int8_t) (v3 - SEQ_STEP_SUB_BASE);
                                seqUi.subPage[SEQ_FAM_STEP] = 0u;
                                stepCursor_ = 0;
                                syncCompatFlagsFromFamily(instrument);
                                refresh(16, 0);
                            }
                        }
                    }
                }
                break;
            case SEQ_FAM_CC:
                if (act == 0) {
                    uint8_t ccFilter = seqGetCCLayerFilter(synthState_, seqUi.ccSelectedLayer);
                    sequencer_->generateCCMotion((uint8_t) instrument, ccFilter, seqUi.ccGenShape);
                    seqUi.ccGenShape = (uint8_t) ((seqUi.ccGenShape + 1u) & 3u);
                    refresh(15, 0);
                } else if (act == 1) {
                    sequencer_->toggleRecording((uint8_t) instrument);
                    syncSeqTheme(instrument, false);
                    refresh(15, 0);
                } else if (act == 2) {
                    uint8_t ccFilter = seqGetCCLayerFilter(synthState_, seqUi.ccSelectedLayer);
                    sequencer_->clearCC((uint8_t) instrument, ccFilter);
                    refresh(15, 0);
                } else if (act == 3) {
                    sequencer_->clearCC((uint8_t) instrument);
                    refresh(15, 0);
                }
                break;
            case SEQ_FAM_SCENE:
                if (act == 0) {
                    sequencer_->toggleFill();
                    seqUi.fillActiveCache = sequencer_->isFillActive() ? 1u : 0u;
                    syncSeqTheme(0, false);
                    refresh(15, 15);
                } else if (act == 1) {
                    if (seqUi.subPage[SEQ_FAM_SCENE] == 2u) {
                        sequencer_->recallScene(seqUi.sceneClipEditScene);
                    } else {
                        uint8_t sc = sequencer_->getActiveScene();
                        if (sc >= SEQ_SCENE_COUNT) sc = 0u;
                        sequencer_->storeCurrentToScene(sc);
                    }
                    refresh(15, 2);
                } else if (act == 2) {
                    uint8_t nextSync = (uint8_t) ((sequencer_->getSceneSyncMode() + 1u) % 3u);
                    sequencer_->setSceneSyncMode(nextSync);
                    refresh(15, 15);
                } else if (act == 4) {
                    sequencer_->toggleMuteSyncBar();
                }
                refresh(6, 1);
                break;
            case SEQ_FAM_GEN:
                handleGenAction(act);
                break;
        }
        return;
    }

    if (seqUi.family == SEQ_FAM_SCENE && seqUi.subPage[SEQ_FAM_SCENE] == 0u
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
    (void) instrument;
    seqUi.muteComboAnchor = 0xFFu;
    if (button == BUTTON_PFM3_6) {
        sequencer_->stop();
        sequencer_->rewind();
        refresh(17, 17);
        refreshPlayButton();
    }
}

void FMDisplaySequencer::buttonPressed(int instrument, int button) {
    seqUi.muteComboAnchor = 0xFFu;

    // Short press SEQ: return to root sub-page (or exit Sub editor)
    if (button == BUTTON_PFM3_SEQUENCER) {
        if (seqUi.family == SEQ_FAM_STEP && seqUi.editingSub >= 0) {
            seqUi.editingSub = -1;
            stepCursor_ = seqUi.parentStepCursor;
            seqUi.subPage[SEQ_FAM_STEP] = 0u;
            syncCompatFlagsFromFamily(instrument);
            refresh(16, 0);
            return;
        }
        if (seqUi.subPage[seqUi.family] != 0u) {
            seqUi.subPage[seqUi.family] = 0u;
            syncCompatFlagsFromFamily(instrument);
            refresh(16, 0);
        }
        return;
    }

    if (button == BUTTON_PFM3_MENU) {
        if (seqUi.family == SEQ_FAM_SCENE) {
            if (seqUi.subPage[SEQ_FAM_SCENE] == 2u) {
                seqUi.sceneClipEditScene = (uint8_t) ((seqUi.sceneClipEditScene + 1u) % SEQ_SCENE_COUNT);
                refresh(15, 9);
            } else {
                uint8_t nextSync = (uint8_t) ((sequencer_->getSceneSyncMode() + 1u) % 3u);
                sequencer_->setSceneSyncMode(nextSync);
                refresh(15, 15);
            }
        } else if (seqUi.family == SEQ_FAM_PERF) {
            sequencer_->toggleMuteSyncBar();
            refresh(6, 1);
        } else if (seqUi.family == SEQ_FAM_STEP && seqUi.editingSub < 0) {
            uint8_t v3 = ((uint8_t *) &stepCurrentData_)[3];
            if (seqIsHyperstep(v3)) {
                seqUi.parentStepCursor = stepCursor_;
                seqUi.editingSub = (int8_t) (v3 - SEQ_STEP_SUB_BASE);
                seqUi.subPage[SEQ_FAM_STEP] = 0u;
                stepCursor_ = 0;
                syncCompatFlagsFromFamily(instrument);
                refresh(16, 0);
            }
        } else if (seqUi.family == SEQ_FAM_GEN) {
            handleGenAction(0);
        }
        return;
    }

    if (button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_5) {
        selectFamilyOrCycle((uint8_t) (button - BUTTON_PFM3_1), instrument);
        return;
    }

    if (button == BUTTON_PFM3_6) {
        if (sequencer_->isRunning()) {
            sequencer_->stop();
            if (seqUi.family == SEQ_FAM_STEP) {
                syncSeqTheme(instrument, false);
            }
        } else {
            sequencer_->start();
        }
        refreshPlayButton();
        refresh(17, 17);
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

    if (seqUi.family == SEQ_FAM_PERF) {
        tempoClickPerf();
    } else if (seqUi.family == SEQ_FAM_SCENE) {
        tempoClickScene();
    } else if (seqUi.family == SEQ_FAM_STEP) {
        tempoClickStep(synthState_->getCurrentTimbre());
    } else if (seqUi.family == SEQ_FAM_CC) {
        tempoClickCC();
    } else if (seqUi.family == SEQ_FAM_GEN) {
        tempoClickGen(synthState_->getCurrentTimbre());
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
