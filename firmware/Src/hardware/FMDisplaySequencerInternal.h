/*
 * Internal shared state & drawing helpers for Sequencer UI screens.
 * All UI cache state lives in .ram_d3 (0 bytes DTCMRAM).
 */
#ifndef FMDISPLAY_SEQUENCER_INTERNAL_H_
#define FMDISPLAY_SEQUENCER_INTERNAL_H_

#include "FMDisplaySequencer.h"
#include "SynthState.h"
#include "TftDisplay.h"
#include "TftAlgo.h"
#include "Sequencer.h"
#include "preenfm3.h"

#define Y_START_SEQ   72
#define X_START_STEP  24
#define Y_START_STEP  (Y_START_SEQ + 65)
#define Y_HEIGHT      28
#define X_PERF_NUM    6
#define X_PERF_CH     19
#define X_PERF_NAME   50
#define X_PERF_STATE  141
#define X_PERF_KTRP   172
#define X_PERF_NOTE   210
#define X_PERF_CC     221

struct SeqUiState {
    uint8_t motionStatusCache[NUMBER_OF_TIMBRES];
    uint8_t activatedCache[NUMBER_OF_TIMBRES];
    uint8_t phaseBarCache[NUMBER_OF_TIMBRES]; // Cached 2px phase bar fill width on Perf (0..228, 0xFF = none)
    uint8_t memoryCache;
    uint8_t ccSelectedLayer;      // 0=ModW, 1=U-CC1, 2=U-CC2, 3=V-Role, 4=V-Rule, 5=All
    uint8_t voiceUiCache;         // Cached (cptPart << 4) | cptRule for live CC screen refresh
    int8_t  editingSub;           // -1 = normal track Step screen, 0..5 = editing Hyperstep Sub1..Sub6
    uint8_t editingStep;          // 0 = Step grid, 1 = Step Detail (5 notes + Velocity)
    uint8_t editingTools;         // 0 = Step Detail, 1 = Step Tools (Grid Quantize, Shift, Trp, ScaleQ, Human, Undo)
    int8_t  toolsShiftAcc;        // Accumulated Shift display in Tools
    int8_t  toolsTrpAcc;          // Accumulated Transpose display in Tools
    uint8_t viewingTrack;         // 0 = Perf 6-track overview, 1 = Track Detail (6-box page)
    uint8_t cursorOnSubCache;     // Cached flag so B2 flips smoothly between Edit and Sub>
    int     parentStepCursor;     // Saved cursor position when entering Sub editor
    uint8_t lastSelectedInstrument;
    uint8_t activeSceneCache;
    uint8_t pendingSceneCache;
    uint8_t btnFlashIdx;          // Button index flashing yellow after action (0..5 or 0xFF)
    uint8_t btnFlashTicks;        // Remaining tempoClick ticks for the button flash
    uint8_t barResyncCache;       // Cached Sequencer::isBarResyncPending() for B5 highlight
    uint8_t stepPlayheadCache;    // Last drawn playhead sub-step index (0..255, 0xFF = none)
    uint8_t bannerBgCache;        // Cached TFT_COLOR for top 240x21 banner
    uint8_t borderColCache;       // Cached TFT_COLOR for 2px frame border
    uint8_t bannerInstCache;      // Cached track badge in banner (0..5, or 0xFF = hidden)
    uint8_t bannerPageCache;      // Cached SeqPageTheme::pageId
    uint8_t muteComboAnchor;      // First button of an active multi-button Mute chord (0..5, 0xFF = none)
    uint32_t muteComboTick;       // HAL_GetTick() of last event in the Mute chord
    uint8_t ccGenShape;           // Cycles 0..3 (Wave / Ramp / Decay / S&H) for GenCC button on CC screen
    uint8_t stepSizeManual;       // 0 = Auto-fit exact event span, 1 = explicit fixed stepSize_ grid
    uint8_t harmRootCache;        // Cached live Chord-Follow root (0..11 or 0xFF) for Perf Track Detail
    uint8_t fillActiveCache;      // Cached Sequencer::isFillActive() for Scene screen auto-refresh
    uint8_t mutePendingCache;     // Cached Sequencer::getMutePendingMask() for Mute/Perf auto-refresh
    uint16_t liveChordSigCache;   // Cached Sequencer::getLiveChordSignature() for Perf/Scene header
    uint8_t kitSelectedVoice;     // Selected kit voice index (0..10) for KIT view
    uint8_t stepDetailPage;       // 0 = Note1..5/Velo, 1 = Micro/Gate/Cond/Ratch/Velo/Flags
    uint8_t defaultGateCode;      // Default gate code for newly added events (1..63, default 3)
    uint8_t family;               // Active SeqFamily (0..4: PERF, STEP, CC, SCENE, GEN)
    uint8_t subPage[SEQ_FAM_COUNT]; // Remembered sub-page index per family
    uint8_t seqShiftHeld;         // 1 while BUTTON_PFM3_SEQUENCER is held
    uint8_t mixerShiftHeld;       // 1 while BUTTON_PFM3_MIXER is held
    uint8_t sceneClipEditScene;   // 0..3 selected scene row in Scene Clips Matrix
    uint8_t genInitialized;       // 1 after seqGenOnEnterMenu has been called
    float   lastVolume[NUMBER_OF_TIMBRES];
    float   lastGainReduction[NUMBER_OF_TIMBRES];
};

extern SeqUiState seqUi;
extern const char * const seqNoteNames[12];
extern const char * const seqScaleNames[SEQ_SCALE_COUNT];
extern const char* cptPartDisplay[];
extern const char* cptRuleDisplay[];

static inline uint8_t seqGetCCLayerFilter(SynthState *synthState, uint8_t layer) {
    switch (layer) {
        case 0: return 1; // ModW (CC1)
        case 1: return synthState->mixerState.userCC_[0];
        case 2: return synthState->mixerState.userCC_[1];
        case 3: return SEQ_CC_VOICE_ROLE;
        case 4: return SEQ_CC_VOICE_RULE;
        default: return 0xFF; // All CC
    }
}

static inline void seqSyncModWheelTarget(Sequencer *seq, SynthState *synthState, bool inCCScreen) {
    if (!inCCScreen || seqUi.ccSelectedLayer >= 5) {
        seq->setModWheelTargetCC(1);
    } else {
        seq->setModWheelTargetCC(seqGetCCLayerFilter(synthState, seqUi.ccSelectedLayer));
    }
}

static inline bool seqIsHyperstep(uint8_t v3) {
    return (v3 >= SEQ_STEP_SUB_BASE && v3 < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT));
}

static inline void seqDrawMuteButton(TftDisplay *tft, Sequencer *seq, int instrument) {
    bool muted = seq->isMuted(instrument);
    tft->drawSimpleButton("Mute", 270, 29, 3,
        muted ? COLOR_GRAY : COLOR_GREEN, COLOR_DARK_YELLOW);
}

static inline void seqDrawRecButton(TftDisplay *tft, Sequencer *seq, int instrument, uint8_t btn = 3) {
    bool rec = seq->isRecording(instrument);
    tft->drawSimpleButton("RecCC", 270, 29, btn,
        rec ? COLOR_WHITE : COLOR_RED,
        rec ? COLOR_RED : COLOR_DARK_YELLOW);
}

static inline uint8_t seqGetMotionVisualState(Sequencer *seq, uint8_t inst) {
    if (seq->isMotionCapturing(inst)) {
        return 2;
    }
    return seq->hasMotion(inst) ? 1 : 0;
}

static inline void seqDrawMotionBadge(TftDisplay *tft, uint8_t inst, uint8_t state) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(X_PERF_CC, Y_START_SEQ + 9 + inst * 27);
    if (state == 2) {
        tft->setCharColor(COLOR_RED);
    } else if (state == 1) {
        tft->setCharColor(COLOR_CYAN);
    } else {
        tft->setCharColor(COLOR_DARK_GRAY);
    }
    tft->printSmallChar('C');
    tft->printSmallChar('C');
}

static inline void seqDrawPerfStateDisc(TftDisplay *tft, int yRow, TFT_COLOR discCol, TFT_COLOR iconCol) {
    int cx = X_PERF_STATE + 5;
    int cy = yRow + 8;
    // Filled circle (radius 9, 11 horizontal DMA2D spans)
    tft->fillArea(cx - 3, cy - 9, 7, 1, discCol);
    tft->fillArea(cx - 5, cy - 8, 11, 1, discCol);
    tft->fillArea(cx - 6, cy - 7, 13, 1, discCol);
    tft->fillArea(cx - 7, cy - 6, 15, 1, discCol);
    tft->fillArea(cx - 8, cy - 5, 17, 3, discCol);
    tft->fillArea(cx - 9, cy - 2, 19, 5, discCol);
    tft->fillArea(cx - 8, cy + 3, 17, 3, discCol);
    tft->fillArea(cx - 7, cy + 6, 15, 1, discCol);
    tft->fillArea(cx - 6, cy + 7, 13, 1, discCol);
    tft->fillArea(cx - 5, cy + 8, 11, 1, discCol);
    tft->fillArea(cx - 3, cy + 9, 7, 1, discCol);
    tft->setCharBackgroundColor(discCol);
    tft->setCharColor(iconCol);
    tft->setCursorInPixel(X_PERF_STATE, yRow);
    tft->print((char) 144);
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static inline void seqFormatCCNumber(char *buf, uint8_t cc) {
    buf[0] = 'C';
    buf[1] = 'C';
    int p = 2;
    if (cc >= 100) buf[p++] = (char) ('0' + (cc / 100));
    if (cc >= 10)  buf[p++] = (char) ('0' + ((cc / 10) % 10));
    buf[p++] = (char) ('0' + (cc % 10));
    buf[p] = '\0';
}

static inline void seqPrintSmallStr(TftDisplay *tft, const char *s) {
    while (*s) {
        tft->printSmallChar(*s++);
    }
}

static inline void seqPrintPerfName(TftDisplay *tft, const char *name) {
    for (int c = 0; c < 10 && name[c] != '\0'; ++c) {
        tft->printSmallChar(name[c]);
    }
}

static inline void seqPrintSmallInt(TftDisplay *tft, int v) {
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

static inline void seqDrawEncoderHintRow(TftDisplay *tft, int y, const char *c1, const char *c2, const char *c3) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(6, y);
    seqPrintSmallStr(tft, c1);
    tft->setCursorInPixel(86, y);
    seqPrintSmallStr(tft, c2);
    tft->setCursorInPixel(166, y);
    seqPrintSmallStr(tft, c3);
}

static inline void seqPrintMidiChannel(TftDisplay *tft, uint8_t ch, bool compact) {
    if (ch == 0) {
        tft->setCharColor(COLOR_GRAY);
        seqPrintSmallStr(tft, compact ? "Om" : "Omni");
    } else {
        tft->setCharColor(COLOR_CYAN);
        seqPrintSmallStr(tft, compact ? "C" : "Ch");
        seqPrintSmallInt(tft, (int) ch);
    }
}

static inline void seqDrawHeaderScale(TftDisplay *tft, Sequencer *seq, int trackCtx = -1) {
    tft->fillArea(6, 24, 228, 12, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(6, 25);
    if (seq->isLiveChordActive()) {
        char chdBuf[10];
        seq->getLiveChordLabel(chdBuf);
        tft->setCharColor(COLOR_LIGHT_GRAY);
        seqPrintSmallStr(tft, "Live:");
        tft->setCharColor(COLOR_CYAN);
        seqPrintSmallStr(tft, chdBuf);
    } else {
        tft->setCharColor(COLOR_LIGHT_GRAY);
        seqPrintSmallStr(tft, "Scale:");
        uint8_t st = seq->getScaleType();
        uint8_t rt = seq->getScaleRoot() % 12;
        tft->setCharColor(st == 0 ? COLOR_GRAY : COLOR_YELLOW);
        seqPrintSmallStr(tft, seqNoteNames[rt]);
        tft->printSmallChar(' ');
        if (st == 0 || st >= SEQ_SCALE_COUNT) {
            tft->setCharColor(COLOR_GRAY);
            seqPrintSmallStr(tft, "Off");
        } else {
            tft->setCharColor(COLOR_GOLD);
            seqPrintSmallStr(tft, seqScaleNames[st]);
        }
    }
    int8_t gTrp = seq->getGlobalTranspose();
    if (gTrp != 0) {
        tft->printSmallChar(' ');
        tft->setCharColor(COLOR_YELLOW);
        if (gTrp > 0) tft->printSmallChar('+');
        seqPrintSmallInt(tft, (int) gTrp);
    }
    if (trackCtx >= 0 && trackCtx < NUMBER_OF_TIMBRES) {
        uint8_t nLen = seq->getNoteSteps(trackCtx);
        uint8_t nDiv = seq->getNoteClockDiv(trackCtx);
        tft->setCursorInPixel(164, 25);
        tft->setCharColor(COLOR_LIGHT_GRAY);
        seqPrintSmallStr(tft, "L");
        tft->setCharColor(COLOR_YELLOW);
        seqPrintSmallInt(tft, (int) nLen);
        tft->setCharColor(COLOR_LIGHT_GRAY);
        seqPrintSmallStr(tft, " /");
        tft->setCharColor(nDiv > 1u ? COLOR_GOLD : COLOR_GRAY);
        seqPrintSmallInt(tft, (int) nDiv);
    } else {
        uint8_t swg = seq->getGlobalSwing();
        tft->setCursorInPixel(172, 25);
        tft->setCharColor(COLOR_LIGHT_GRAY);
        seqPrintSmallStr(tft, "Swg:");
        tft->setCharColor(swg == 50u ? COLOR_GRAY : COLOR_GOLD);
        seqPrintSmallInt(tft, (int) swg);
        tft->printSmallChar('%');
    }
}

#endif /* FMDISPLAY_SEQUENCER_INTERNAL_H_ */
