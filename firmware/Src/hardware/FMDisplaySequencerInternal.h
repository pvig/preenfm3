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
#define X_PERF_NAME   42
#define X_PERF_REC    100
#define X_PERF_MUTE   115
#define X_PERF_NOTE   213
#define X_PERF_CC     222

struct SeqUiState {
    uint8_t motionStatusCache[NUMBER_OF_TIMBRES];
    uint8_t activatedCache[NUMBER_OF_TIMBRES];
    uint8_t memoryCache;
    uint8_t ccSelectedLayer;      // 0=ModW, 1..4=UserCC1..4, 5=All
    uint8_t stepClearAllConfirm;  // 2-click confirmation on B5 in Step screen
    int8_t  editingSub;           // -1 = normal track Step screen, 0..5 = editing Hyperstep Sub1..Sub6
    uint8_t editingStep;          // 0 = Step grid, 1 = Step Detail (5 notes + Velocity)
    uint8_t cursorOnSubCache;     // Cached flag so B2 flips smoothly between Edit and Sub>
    int     parentStepCursor;     // Saved cursor position when entering Sub editor
    uint8_t lastSelectedInstrument;
    float   lastVolume[NUMBER_OF_TIMBRES];
    float   lastGainReduction[NUMBER_OF_TIMBRES];
};

extern SeqUiState seqUi;
extern const char * const seqNoteNames[12];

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

#endif /* FMDISPLAY_SEQUENCER_INTERNAL_H_ */
