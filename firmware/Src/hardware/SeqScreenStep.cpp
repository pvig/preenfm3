/*
 * SeqScreenStep.cpp — Dual NOTE / KIT 64-step sequencer grid, Step Detail (Micro/Gate/Cond/Ratchet),
 * Hyperstep SUB editor, & Step Tools (Rotate/Quantize/Clip A..D).
 *
 * V3 architecture:
 *   - stepCursor_ is a 1/16th-note step index (0..63)
 *   - KIT mode is strictly a UI view filtered by ev.note == getKitVoiceMidiNote(track, voice)
 *   - 0 bytes DTCMRAM: all UI cache state lives in seqUi (.ram_d3)
 */

#include "FMDisplaySequencerInternal.h"

extern SeqEvent seqEvents[SEQ_EVENT_POOL_SIZE];

static inline bool isEditingSub() {
    return (seqUi.editingSub >= 0 && seqUi.editingSub < SEQ_SUB_COUNT);
}

static inline uint8_t getActiveSeqId(Sequencer *seq, int instrument) {
    return isEditingSub()
        ? (uint8_t) (SEQ_SUB_SEQ_BASE + seqUi.editingSub)
        : seq->getInstrumentStepSeq(instrument);
}

static inline int getActiveStepCount(Sequencer *seq, int instrument) {
    return isEditingSub()
        ? (int) seq->getSubSteps(seqUi.editingSub)
        : (int) seq->getNoteSteps(instrument);
}

static inline bool isKitView(Sequencer *seq, int instrument) {
    return (!isEditingSub() && seq->isTimbreKitEngine((uint8_t) instrument));
}

static inline uint8_t getSelectedKitNote(Sequencer *seq, int instrument) {
    int cnt = seq->getKitVoiceCount((uint8_t) instrument);
    if (cnt <= 0) return 36u;
    if (seqUi.kitSelectedVoice >= (uint8_t) cnt) {
        seqUi.kitSelectedVoice = 0u;
    }
    return seq->getKitVoiceMidiNote((uint8_t) instrument, seqUi.kitSelectedVoice);
}

static inline const char* getSelectedKitLabel(Sequencer *seq, int instrument) {
    int cnt = seq->getKitVoiceCount((uint8_t) instrument);
    if (cnt <= 0) return "BD";
    if (seqUi.kitSelectedVoice >= (uint8_t) cnt) {
        seqUi.kitSelectedVoice = 0u;
    }
    return seq->getKitVoiceLabel((uint8_t) instrument, seqUi.kitSelectedVoice);
}

static inline int clampStepInt(int v, int lo, int hi) {
    return (v < lo) ? lo : ((v > hi) ? hi : v);
}

// ---------------------------------------------------------------------------
// Curated 18-entry Trig Condition Preset Table (matches SequencerStep::kABTable)
// ---------------------------------------------------------------------------
#define SEQ_COND_PRESET_COUNT 18
static const uint8_t kCondPresets[SEQ_COND_PRESET_COUNT] = {
    0, 25, 33, 50, 67, 75, 100, 101, 102, 103, 104, 105, 106, 107, 108, 111, 114, 115
};
static const char * const kCondLabels[SEQ_COND_PRESET_COUNT] = {
    "Alw", "25%", "33%", "50%", "67%", "75%",
    "FILL", "!FIL", "1ST", "!1ST", "PRE", "!PRE",
    "1:2", "2:2", "1:3", "1:4", "4:4", "1:8"
};
static const uint8_t kABDisp[16][2] = {
    {1, 2}, {2, 2}, {1, 3}, {2, 3}, {3, 3},
    {1, 4}, {2, 4}, {3, 4}, {4, 4},
    {1, 8}, {2, 8}, {3, 8}, {4, 8}, {5, 8}, {6, 8}, {8, 8}
};

static void formatCondLabel(uint8_t cond, char *buf) {
    for (int i = 0; i < SEQ_COND_PRESET_COUNT; ++i) {
        if (kCondPresets[i] == cond) {
            int k = 0;
            while (kCondLabels[i][k] != '\0' && k < 6) {
                buf[k] = kCondLabels[i][k];
                ++k;
            }
            buf[k] = '\0';
            return;
        }
    }
    if (cond <= 99u) {
        int p = 0;
        if (cond >= 10u) buf[p++] = (char) ('0' + (cond / 10u));
        buf[p++] = (char) ('0' + (cond % 10u));
        buf[p++] = '%';
        buf[p] = '\0';
        return;
    }
    if (cond >= 106u && cond <= 121u) {
        uint8_t idx = (uint8_t) (cond - 106u);
        buf[0] = (char) ('0' + kABDisp[idx][0]);
        buf[1] = ':';
        buf[2] = (char) ('0' + kABDisp[idx][1]);
        buf[3] = '\0';
        return;
    }
    buf[0] = '?';
    buf[1] = '\0';
}

static uint8_t stepCondPreset(uint8_t curCond, int dir) {
    int best = 0;
    int bestDist = 256;
    for (int i = 0; i < SEQ_COND_PRESET_COUNT; ++i) {
        if (kCondPresets[i] == curCond) {
            best = i;
            break;
        }
        int d = (int) kCondPresets[i] - (int) curCond;
        if (d < 0) d = -d;
        if (d < bestDist) {
            bestDist = d;
            best = i;
        }
    }
    int next = clampStepInt(best + (dir > 0 ? 1 : -1), 0, SEQ_COND_PRESET_COUNT - 1);
    return kCondPresets[next];
}

static void formatGateShort(uint8_t gateCode, char *buf) {
    uint8_t g = gateCode & 0x3Fu;
    if (g >= SEQ_GATE_TIE) {
        buf[0] = 'T'; buf[1] = 'I'; buf[2] = 'E'; buf[3] = '\0';
        return;
    }
    if (g <= 8u) {
        // 1..8 -> quarter-step units (g/4 step)
        static const char * const kShort[9] = {
            "1/64", "1/64", "1/32", "3/64", "1/16", "5/64", "3/32", "7/64", "1/8"
        };
        int i = 0;
        while (kShort[g][i] != '\0') { buf[i] = kShort[g][i]; ++i; }
        buf[i] = '\0';
        return;
    }
    int steps = (int) g - 6;
    int p = 0;
    if (steps >= 10) buf[p++] = (char) ('0' + (steps / 10));
    buf[p++] = (char) ('0' + (steps % 10));
    buf[p++] = 's';
    buf[p] = '\0';
}

// ---------------------------------------------------------------------------
// Header & Grid Drawing Helpers
// ---------------------------------------------------------------------------
static void drawClipSuffix(TftDisplay *tft, Sequencer *seq, int instrument) {
    uint8_t seqId = seq->getInstrumentStepSeq(instrument);
    if (seqId < SEQ_TRACK_SEQ_COUNT && (seqId % NUMBER_OF_TIMBRES) == (uint8_t) instrument) {
        tft->setCharColor(COLOR_CYAN);
        tft->printSmallChar((char) ('A' + (seqId / NUMBER_OF_TIMBRES)));
    } else {
        tft->setCharColor(COLOR_CYAN);
        seqPrintSmallStr(tft, ":P");
        int p = (int) seqId + 1;
        if (p < 10) tft->printSmallChar('0');
        seqPrintSmallInt(tft, p);
    }
}

static void drawStepHeaderTitle(TftDisplay *tft, Sequencer *seq, SynthState *synthState, int instrument, bool subMode, bool showExtra) {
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
    drawClipSuffix(tft, seq, instrument);

    if (seq->isTimbreKitEngine((uint8_t) instrument)) {
        tft->setCharColor(COLOR_GOLD);
        seqPrintSmallStr(tft, " KIT:");
        tft->setCharColor(COLOR_YELLOW);
        seqPrintSmallStr(tft, getSelectedKitLabel(seq, instrument));
        uint16_t mm = seq->getKitVoiceMuteMask((uint8_t) instrument);
        if ((mm & (1u << seqUi.kitSelectedVoice)) != 0u) {
            tft->setCharColor(COLOR_RED);
            seqPrintSmallStr(tft, "(M)");
        }
        if (showExtra) {
            uint16_t pct = (uint16_t) (((uint32_t) seq->seqGetActiveEventCount() * 100u) / (uint32_t) SEQ_EVENT_MAX);
            tft->setCursorInPixel(176, Y_START_SEQ + 4);
            tft->setCharColor(pct >= 85u ? COLOR_RED : COLOR_GRAY);
            seqPrintSmallStr(tft, "P:");
            seqPrintSmallInt(tft, (int) pct);
            tft->printSmallChar('%');
        }
        return;
    }

    uint8_t srcCh = synthState->mixerState.instrumentState_[instrument].midiChannel;
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, "->");
    seqPrintMidiChannel(tft, srcCh, false);

    if (showExtra) {
        uint16_t pct = (uint16_t) (((uint32_t) seq->seqGetActiveEventCount() * 100u) / (uint32_t) SEQ_EVENT_MAX);
        tft->setCursorInPixel(176, Y_START_SEQ + 4);
        tft->setCharColor(pct >= 85u ? COLOR_RED : COLOR_GRAY);
        seqPrintSmallStr(tft, "P:");
        seqPrintSmallInt(tft, (int) pct);
        tft->printSmallChar('%');
    }
}

static void drawStepGridBars(TftDisplay *tft, int totalSteps, bool subMode) {
    uint8_t activeColor = subMode ? COLOR_GOLD : COLOR_WHITE;
    for (int m = 0; m < 4; m++) {
        uint8_t x = X_START_STEP;
        uint16_t y = Y_START_STEP + m * Y_HEIGHT;
        int activeInBar = totalSteps - m * 16;
        if (activeInBar < 0) activeInBar = 0;
        if (activeInBar > 16) activeInBar = 16;

        tft->fillArea(X_START_STEP, y, 192, 2, COLOR_DARK_GRAY);
        if (activeInBar > 0) {
            tft->fillArea(X_START_STEP, y, (uint8_t) (activeInBar * 12), 2, activeColor);
        }
        for (int b = 0; b < 4; b++) {
            int x2 = x + b * 48;
            uint8_t tickColor = ((b * 4) < activeInBar) ? activeColor : COLOR_DARK_GRAY;
            tft->fillArea(x2, y + 2, 2, 4, tickColor);
        }
    }
}

static void drawSingleStepCell(TftDisplay *tft, Sequencer *seq, int instrument, int step) {
    if (step < 0 || step >= 64) return;
    bool subMode = isEditingSub();
    bool kitMode = isKitView(seq, instrument);
    uint8_t seqId = getActiveSeqId(seq, instrument);
    int activeSteps = getActiveStepCount(seq, instrument);
    uint8_t selKitNote = kitMode ? getSelectedKitNote(seq, instrument) : 0u;
    uint16_t voiceMute = kitMode ? seq->getKitVoiceMuteMask((uint8_t) instrument) : 0u;

    int row = step / 16;
    int col = step % 16;
    int cellX = X_START_STEP + col * 12;
    int cellY = Y_START_STEP + row * Y_HEIGHT - 11;
    tft->fillArea(cellX, cellY, 12, 11, COLOR_BLACK);

    SeqEvent evs[8];
    int n = seq->seqCollectStepEvents(seqId, (uint8_t) step, evs, 0, 8);
    if (n <= 0) return;

    if (kitMode) {
        bool hasOther = false;
        int selIdx = -1;
        for (int i = 0; i < n; ++i) {
            if (evs[i].note == selKitNote) {
                selIdx = i;
            } else {
                hasOther = true;
            }
        }
        if (hasOther) {
            tft->fillArea(cellX + 3, cellY + 9, 6, 2, COLOR_DARK_GRAY);
        }
        if (selIdx >= 0) {
            const SeqEvent &ev = evs[selIdx];
            int microPx = ((int) ev.microOffset * 4) / 32;
            int dx = cellX + 1 + microPx;
            if (dx < X_START_STEP) dx = X_START_STEP;
            if (dx > X_START_STEP + 183) dx = X_START_STEP + 183;
            bool muted = ((ev.flags & SEQ_EVT_FLAG_MUTED) != 0u)
                || ((voiceMute & (1u << seqUi.kitSelectedVoice)) != 0u)
                || (step >= activeSteps);
            uint8_t ratch = (uint8_t) ((ev.gateFlags >> 6) & 0x03u);
            uint8_t colBar = muted ? COLOR_GRAY : (ratch > 0u ? COLOR_CYAN : COLOR_BLUE);
            int h = 3 + ((int) ev.vel * 7) / 127;
            if (h > 10) h = 10;
            tft->fillArea(dx, cellY + (11 - h), 8, h, colBar);
            if (ev.cond != 0u) {
                tft->fillArea(dx, cellY + (11 - h), 8, 2, COLOR_YELLOW);
            }
        }
        return;
    }

    // NOTE / SUB view
    const SeqEvent &ev = evs[0];
    bool isHyper = (!subMode && seqIsHyperstep(ev.note));
    uint8_t gCode = ev.gateFlags & 0x3Fu;
    uint8_t ratch = (uint8_t) ((ev.gateFlags >> 6) & 0x03u);
    int w;
    if (gCode >= SEQ_GATE_TIE || isHyper) {
        w = 11;
    } else if (gCode <= 4u) {
        w = 2 + (int) gCode * 2; // 4..10 px
    } else {
        w = 10;
    }
    int microPx = ((int) ev.microOffset * 4) / 32;
    int dx = cellX + 1 + microPx;
    if (dx < X_START_STEP) dx = X_START_STEP;
    if (dx + w > X_START_STEP + 192) dx = X_START_STEP + 192 - w;

    bool muted = ((ev.flags & SEQ_EVT_FLAG_MUTED) != 0u) || (step >= activeSteps);
    uint8_t colBar;
    if (muted) {
        colBar = COLOR_GRAY;
    } else if (isHyper) {
        colBar = COLOR_GOLD;
    } else if (n > 1 || gCode >= SEQ_GATE_TIE || ratch > 0u) {
        colBar = COLOR_CYAN;
    } else {
        colBar = COLOR_BLUE;
    }
    tft->fillArea(dx, cellY + 1, w, 10, colBar);
    if (ev.cond != 0u) {
        tft->fillArea(dx, cellY + 1, w, 2, COLOR_YELLOW);
    }
}

static void drawStepDetailCell(TftDisplay *tft, int x, int y, const char *label, const char *valStr, TFT_COLOR valCol) {
    tft->fillArea(x, y, 74, 38, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(x, y);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, label);
    tft->setCursorInPixel(x, y + 14);
    tft->setCharColor(valCol);
    tft->print(valStr);
}

static void drawStepDetailIntCell(TftDisplay *tft, int x, int y, const char *label, int val, const char *suffix, bool showSign, TFT_COLOR valCol) {
    tft->fillArea(x, y, 74, 38, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCursorInPixel(x, y);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    seqPrintSmallStr(tft, label);
    tft->setCursorInPixel(x, y + 14);
    tft->setCharColor(valCol);
    if (showSign && val > 0) tft->print('+');
    tft->print(val);
    if (suffix != 0 && suffix[0] != '\0') tft->print(suffix);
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

// Find event matching current filter (selected voice in KIT mode, or first event in NOTE mode)
static bool getPrimaryEventAtStep(Sequencer *seq, int instrument, int step, SeqEvent &outEv, uint16_t &outIdx, int &noteFilterOut) {
    uint8_t seqId = getActiveSeqId(seq, instrument);
    SeqEvent evs[8];
    uint16_t idxs[8];
    int n = seq->seqCollectStepEvents(seqId, (uint8_t) clampStepInt(step, 0, 63), evs, idxs, 8);
    if (isKitView(seq, instrument)) {
        uint8_t kn = getSelectedKitNote(seq, instrument);
        noteFilterOut = (int) kn;
        for (int i = 0; i < n; ++i) {
            if (evs[i].note == kn) {
                outEv = evs[i];
                outIdx = idxs[i];
                return true;
            }
        }
        return false;
    }
    noteFilterOut = -1;
    if (n > 0) {
        outEv = evs[0];
        outIdx = idxs[0];
        return true;
    }
    return false;
}

// ---------------------------------------------------------------------------
// Step Detail Screen (KIT: 1 page | NOTE: 2 pages toggled by B3: More)
// ---------------------------------------------------------------------------
void FMDisplaySequencer::refreshStepDetailByStep(int instrument, int &refreshStatus, int &endRefreshStatus) {
    bool subMode = isEditingSub();
    bool kitMode = isKitView(sequencer_, instrument);

    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            seqUi.stepPlayheadCache = 0xFF;
            tft_->fillArea(6, Y_START_SEQ + 20, 228, 1, subMode ? COLOR_GOLD : (kitMode ? COLOR_CYAN : COLOR_YELLOW));
            break;
        case 15:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 16, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            drawStepHeaderTitle(tft_, sequencer_, synthState_, instrument, subMode, false);
            stepCurrentInstrument_ = instrument;

            tft_->setCursorInPixel(126, Y_START_SEQ + 4);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "S:");
            tft_->setCharColor(COLOR_YELLOW);
            seqPrintSmallInt(tft_, stepCursor_ + 1);

            if (!kitMode) {
                tft_->setCursorInPixel(184, Y_START_SEQ + 4);
                tft_->setCharColor(COLOR_CYAN);
                seqPrintSmallStr(tft_, seqUi.stepDetailPage ? "P2/2" : "P1/2");
            }
            break;
        case 14:
            updateCurrentData();
            break;
        case 13: {
            if (kitMode || seqUi.stepDetailPage != 0u) {
                SeqEvent ev;
                uint16_t idx = 0;
                int nf = -1;
                bool has = getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf);
                if (kitMode) {
                    drawStepDetailCell(tft_, 6, Y_START_SEQ + 32, "Voice", getSelectedKitLabel(sequencer_, instrument), COLOR_YELLOW);
                    if (has) {
                        drawStepDetailIntCell(tft_, 86, Y_START_SEQ + 32, "Velo", (int) ev.vel, "", false, COLOR_CYAN);
                        drawStepDetailIntCell(tft_, 166, Y_START_SEQ + 32, "Micro", (int) ev.microOffset, "", true,
                            ev.microOffset != 0 ? COLOR_GOLD : COLOR_WHITE);
                    } else {
                        drawStepDetailCell(tft_, 86, Y_START_SEQ + 32, "Velo", "---", COLOR_GRAY);
                        drawStepDetailCell(tft_, 166, Y_START_SEQ + 32, "Micro", "---", COLOR_GRAY);
                    }
                } else {
                    if (has) {
                        char gBuf[8];
                        char cBuf[8];
                        formatGateShort(ev.gateFlags, gBuf);
                        formatCondLabel(ev.cond, cBuf);
                        drawStepDetailIntCell(tft_, 6, Y_START_SEQ + 32, "Micro", (int) ev.microOffset, "", true,
                            ev.microOffset != 0 ? COLOR_GOLD : COLOR_WHITE);
                        drawStepDetailCell(tft_, 86, Y_START_SEQ + 32, "Gate", gBuf,
                            (ev.gateFlags & 0x3Fu) >= SEQ_GATE_TIE ? COLOR_CYAN : COLOR_YELLOW);
                        drawStepDetailCell(tft_, 166, Y_START_SEQ + 32, "Cond", cBuf,
                            ev.cond != 0u ? COLOR_GOLD : COLOR_WHITE);
                    } else {
                        drawStepDetailCell(tft_, 6, Y_START_SEQ + 32, "Micro", "---", COLOR_GRAY);
                        drawStepDetailCell(tft_, 86, Y_START_SEQ + 32, "Gate", "---", COLOR_GRAY);
                        drawStepDetailCell(tft_, 166, Y_START_SEQ + 32, "Cond", "---", COLOR_GRAY);
                    }
                }
            } else {
                const uint8_t *v = (const uint8_t *) &stepCurrentData_;
                drawStepDetailNoteCell(tft_, 6,   Y_START_SEQ + 32, "Note 1", v[3]);
                drawStepDetailNoteCell(tft_, 86,  Y_START_SEQ + 32, "Note 2", v[4]);
                drawStepDetailNoteCell(tft_, 166, Y_START_SEQ + 32, "Note 3", v[5]);
            }
            break;
        }
        case 12: {
            if (kitMode || seqUi.stepDetailPage != 0u) {
                SeqEvent ev;
                uint16_t idx = 0;
                int nf = -1;
                bool has = getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf);
                if (kitMode) {
                    if (has) {
                        char gBuf[8];
                        char cBuf[8];
                        char rBuf[4];
                        formatGateShort(ev.gateFlags, gBuf);
                        formatCondLabel(ev.cond, cBuf);
                        rBuf[0] = 'x'; rBuf[1] = (char) ('1' + ((ev.gateFlags >> 6) & 0x03u)); rBuf[2] = '\0';
                        drawStepDetailCell(tft_, 6, Y_START_SEQ + 90, "Gate", gBuf, COLOR_YELLOW);
                        drawStepDetailCell(tft_, 86, Y_START_SEQ + 90, "Cond", cBuf,
                            ev.cond != 0u ? COLOR_GOLD : COLOR_WHITE);
                        drawStepDetailCell(tft_, 166, Y_START_SEQ + 90, "Ratch", rBuf,
                            ((ev.gateFlags >> 6) & 0x03u) > 0u ? COLOR_CYAN : COLOR_WHITE);
                    } else {
                        drawStepDetailCell(tft_, 6, Y_START_SEQ + 90, "Gate", "---", COLOR_GRAY);
                        drawStepDetailCell(tft_, 86, Y_START_SEQ + 90, "Cond", "---", COLOR_GRAY);
                        drawStepDetailCell(tft_, 166, Y_START_SEQ + 90, "Ratch", "---", COLOR_GRAY);
                    }
                } else {
                    if (has) {
                        char rBuf[4];
                        rBuf[0] = 'x'; rBuf[1] = (char) ('1' + ((ev.gateFlags >> 6) & 0x03u)); rBuf[2] = '\0';
                        bool muted = ((ev.flags & SEQ_EVT_FLAG_MUTED) != 0u);
                        drawStepDetailCell(tft_, 6, Y_START_SEQ + 90, "Ratch", rBuf,
                            ((ev.gateFlags >> 6) & 0x03u) > 0u ? COLOR_CYAN : COLOR_WHITE);
                        drawStepDetailIntCell(tft_, 86, Y_START_SEQ + 90, "Velo", (int) ev.vel, "", false, COLOR_CYAN);
                        drawStepDetailCell(tft_, 166, Y_START_SEQ + 90, "State", muted ? "Mute" : "On",
                            muted ? COLOR_RED : COLOR_GREEN);
                    } else {
                        drawStepDetailCell(tft_, 6, Y_START_SEQ + 90, "Ratch", "---", COLOR_GRAY);
                        drawStepDetailCell(tft_, 86, Y_START_SEQ + 90, "Velo", "---", COLOR_GRAY);
                        drawStepDetailCell(tft_, 166, Y_START_SEQ + 90, "State", "---", COLOR_GRAY);
                    }
                }
            } else {
                const uint8_t *v = (const uint8_t *) &stepCurrentData_;
                drawStepDetailNoteCell(tft_, 6,   Y_START_SEQ + 90, "Note 4", v[6]);
                drawStepDetailNoteCell(tft_, 86,  Y_START_SEQ + 90, "Note 5", v[7]);
                if (v[2] > 0 && v[3] > 0 && !seqIsHyperstep(v[3])) {
                    drawStepDetailIntCell(tft_, 166, Y_START_SEQ + 90, "Velo", (int) v[2], "", false, COLOR_CYAN);
                } else {
                    drawStepDetailCell(tft_, 166, Y_START_SEQ + 90, "Velo", "---", COLOR_GRAY);
                }
            }
            break;
        }
        case 11: {
            tft_->fillArea(6, Y_START_SEQ + 148, 228, 14, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 150);
            if (kitMode) {
                uint16_t mm = sequencer_->getKitVoiceMuteMask((uint8_t) instrument);
                bool vm = ((mm & (1u << seqUi.kitSelectedVoice)) != 0u);
                tft_->setCharColor(vm ? COLOR_RED : COLOR_GREEN);
                seqPrintSmallStr(tft_, vm ? "Voice MUTED" : "Voice ON");
                tft_->setCursorInPixel(108, Y_START_SEQ + 150);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "B2:Tls SEQ+5:VMut");
            } else {
                const uint8_t *v = (const uint8_t *) &stepCurrentData_;
                if (seqIsHyperstep(v[3])) {
                    tft_->setCharColor(COLOR_GOLD);
                    seqPrintSmallStr(tft_, "Hyperstep");
                } else if (v[3] > 0) {
                    tft_->setCharColor(COLOR_CYAN);
                    seqPrintSmallStr(tft_, "Active");
                } else {
                    tft_->setCharColor(COLOR_GRAY);
                    seqPrintSmallStr(tft_, "Empty step");
                }
                tft_->setCursorInPixel(118, Y_START_SEQ + 150);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "B2:Next SEQ:Grd");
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

// ---------------------------------------------------------------------------
// Step Tools Screen (Quantize, Rotate, Transpose, Swing, Mode Pat A..D / Sub 1..6)
// ---------------------------------------------------------------------------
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
    if (showSign && val > 0) tft->print('+');
    tft->print(val);
    if (suffix != 0 && suffix[0] != '\0') tft->print(suffix);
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
            drawStepHeaderTitle(tft_, sequencer_, synthState_, instrument, subMode, false);
            stepCurrentInstrument_ = instrument;

            tft_->setCursorInPixel(122, Y_START_SEQ + 4);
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
            drawToolsIntCell(tft_, 166, Y_START_SEQ + 32, "Rotate", (int) seqUi.toolsShiftAcc, "", true,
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
                uint8_t seqId = sequencer_->getInstrumentStepSeq(instrument);
                if (seqId < SEQ_TRACK_SEQ_COUNT && (seqId % NUMBER_OF_TIMBRES) == (uint8_t) instrument) {
                    modeLbl[0] = 'P'; modeLbl[1] = 'a'; modeLbl[2] = 't'; modeLbl[3] = ' ';
                    modeLbl[4] = (char) ('A' + (seqId / NUMBER_OF_TIMBRES));
                    modeLbl[5] = '\0';
                } else {
                    modeLbl[0] = 'P';
                    int p = (int) seqId + 1;
                    int k = 1;
                    if (p >= 10) modeLbl[k++] = (char) ('0' + (p / 10));
                    modeLbl[k++] = (char) ('0' + (p % 10));
                    modeLbl[k] = '\0';
                }
            }
            drawToolsCell(tft_, 166, Y_START_SEQ + 90, "Mode",
                modeLbl, subMode ? COLOR_GOLD : COLOR_CYAN);
            break;
        }
        case 11: {
            tft_->fillArea(6, Y_START_SEQ + 148, 228, 14, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 150);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "SEQ+ 1:Cmt 2:Scl 3:Hum 4:Und");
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

// ---------------------------------------------------------------------------
// Main 64-Step Grid Screen (NOTE / KIT / SUB)
// ---------------------------------------------------------------------------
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
    bool kitMode = isKitView(sequencer_, instrument);

    switch (refreshStatus) {
        case 16:
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 166, COLOR_BLACK);
            seqUi.stepPlayheadCache = 0xFF;
            alignStepCursor(instrument);
            drawStepGridBars(tft_, getActiveStepCount(sequencer_, instrument), subMode);
            break;
        case 15: {
            tft_->fillArea(2, Y_START_SEQ + 2, 236, 15, COLOR_BLACK);
            tft_->fillArea(166, Y_START_SEQ + 18, 68, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);

            drawStepHeaderTitle(tft_, sequencer_, synthState_, instrument, subMode, true);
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

            tft_->fillArea(6, Y_START_SEQ + 42, 228, 1, subMode ? COLOR_GOLD : (kitMode ? COLOR_CYAN : COLOR_DARK_YELLOW));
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
            // Draw 1/16th cursor bar above the active step (12px wide)
            for (int m = 0; m < 4; m++) {
                tft_->fillArea(X_START_STEP, Y_START_STEP + m * Y_HEIGHT - 17, 194, 3, COLOR_BLACK);
            }
            int cx = X_START_STEP + (stepCursor_ % 16) * 12 + 1;
            int cy = Y_START_STEP + (stepCursor_ / 16) * Y_HEIGHT;
            tft_->fillArea(cx, cy - 17, 10, 3, COLOR_YELLOW);

            // Enc 1 (Curs) & Enc 2 (Voic / Gate)
            tft_->fillArea(6, Y_START_SEQ + 18, 158, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 18);
            tft_->setCharColor(COLOR_LIGHT_GRAY);
            seqPrintSmallStr(tft_, "Curs:");
            tft_->setCharColor(COLOR_YELLOW);
            seqPrintSmallInt(tft_, stepCursor_ + 1);

            tft_->setCursorInPixel(86, Y_START_SEQ + 18);
            if (kitMode) {
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Voic:");
                tft_->setCharColor(COLOR_GOLD);
                seqPrintSmallStr(tft_, getSelectedKitLabel(sequencer_, instrument));
            } else {
                SeqEvent ev;
                uint16_t idx = 0;
                int nf = -1;
                bool has = getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf);
                char gBuf[8];
                formatGateShort(has ? ev.gateFlags : seqUi.defaultGateCode, gBuf);
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Gate:");
                tft_->setCharColor(has ? (((ev.gateFlags & 0x3Fu) >= SEQ_GATE_TIE) ? COLOR_CYAN : COLOR_WHITE) : COLOR_GRAY);
                seqPrintSmallStr(tft_, gBuf);
            }
            break;
        }
        case 12: {
            // Enc 4: Trig (KIT) or Note / Sub (NOTE)
            tft_->fillArea(6, Y_START_SEQ + 30, 78, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            tft_->setCursorInPixel(6, Y_START_SEQ + 30);
            SeqEvent ev;
            uint16_t idx = 0;
            int nf = -1;
            bool has = getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf);
            if (kitMode) {
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Trig:");
                tft_->setCharColor(has ? COLOR_GREEN : COLOR_GRAY);
                seqPrintSmallStr(tft_, has ? "ON" : "---");
            } else {
                tft_->setCharColor(COLOR_LIGHT_GRAY);
                seqPrintSmallStr(tft_, "Note:");
                bool onSub = (!subMode && has && seqIsHyperstep(ev.note));
                if (onSub) {
                    tft_->setCharColor(COLOR_GOLD);
                    seqPrintSmallStr(tft_, "Sub");
                    seqPrintSmallInt(tft_, (int) (ev.note - SEQ_STEP_SUB_BASE) + 1);
                } else if (has) {
                    int octave = ((int) ev.note / 12) - 1;
                    int noteIndex = (int) ev.note % 12;
                    tft_->setCharColor(COLOR_YELLOW);
                    seqPrintSmallStr(tft_, seqNoteNames[noteIndex]);
                    seqPrintSmallInt(tft_, octave);
                } else {
                    tft_->setCharColor(COLOR_GRAY);
                    seqPrintSmallStr(tft_, "---");
                }
                if (!subMode && (onSub ? 1 : 0) != seqUi.cursorOnSubCache) {
                    seqUi.cursorOnSubCache = onSub ? 1 : 0;
                    tft_->drawSimpleButton(onSub ? "Sub>" : "Edit", 270, 29, 0, COLOR_BLACK, COLOR_GOLD);
                }
            }
            break;
        }
        case 11: {
            // Enc 5: Velo / Trp & Enc 6: Len
            tft_->fillArea(84, Y_START_SEQ + 30, 80, 12, COLOR_BLACK);
            tft_->setCharBackgroundColor(COLOR_BLACK);
            SeqEvent ev;
            uint16_t idx = 0;
            int nf = -1;
            bool has = getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf);
            if (!subMode && !kitMode && has && seqIsHyperstep(ev.note)) {
                int trp = (int) ev.vel - (int) SEQ_SUB_TRANSP_ZERO;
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
                if (has) {
                    tft_->setCharColor(COLOR_WHITE);
                    seqPrintSmallInt(tft_, (int) ev.vel);
                } else {
                    tft_->setCharColor(COLOR_GRAY);
                    seqPrintSmallStr(tft_, "---");
                }
            }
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
    int count = 0;
    while (stepRedrawSequenceIndex_ < 64 && count < 8) {
        drawSingleStepCell(tft_, sequencer_, instrument, stepRedrawSequenceIndex_);
        stepRedrawSequenceIndex_++;
        count++;
    }
    return (stepRedrawSequenceIndex_ >= 64);
}

void FMDisplaySequencer::newNoteInSequence(int instrument, int start, int end, bool moreThanOneNote) {
    (void) end;
    (void) moreThanOneNote;
    drawSingleStepCell(tft_, sequencer_, instrument, start);
}

void FMDisplaySequencer::clearSequence(int start, int end) {
    (void) end;
    drawSingleStepCell(tft_, sequencer_, stepCurrentInstrument_, start);
}

int FMDisplaySequencer::getActiveMaxSubSteps(int instrument) const {
    return getActiveStepCount(sequencer_, instrument);
}

void FMDisplaySequencer::alignStepCursor(int instrument) {
    int maxSteps = getActiveStepCount(sequencer_, instrument);
    if (maxSteps < 1) maxSteps = 1;
    stepSize_ = 1;
    if (stepCursor_ < 0) stepCursor_ = 0;
    if (stepCursor_ >= maxSteps) stepCursor_ = maxSteps - 1;
}

void FMDisplaySequencer::moveStepCursor(int instrument, int stepDelta) {
    int maxSteps = getActiveStepCount(sequencer_, instrument);
    if (maxSteps < 1) maxSteps = 1;
    stepCursor_ += stepDelta;
    while (stepCursor_ < 0) stepCursor_ += maxSteps;
    while (stepCursor_ >= maxSteps) stepCursor_ -= maxSteps;
}

bool FMDisplaySequencer::resizeStepCursor(int instrument, int ticks) {
    (void) instrument;
    int g = clampStepInt((int) seqUi.defaultGateCode + ticks, 1, 63);
    seqUi.defaultGateCode = (uint8_t) g;
    return true;
}

void FMDisplaySequencer::encoderTurnedStep(int instrument, int encoder, int ticks) {
    if (seqUi.editingTools) {
        if (encoder == 0) {
            int g = clampStepInt((int) sequencer_->getTrackQuantGrid((uint8_t) instrument) + (ticks > 0 ? 1 : -1), 0, 6);
            sequencer_->setTrackQuantGrid((uint8_t) instrument, (uint8_t) g);
            refresh(15, 13);
            refresh(5, 4);
        } else if (encoder == 1) {
            int s = clampStepInt((int) sequencer_->getTrackQuantStrength((uint8_t) instrument) + ticks * 5, 0, 100);
            sequencer_->setTrackQuantStrength((uint8_t) instrument, (uint8_t) s);
            refresh(13, 13);
            refresh(5, 4);
        } else if (encoder == 2) {
            sequencer_->rotateStepSequence(instrument, seqUi.editingSub, ticks);
            seqUi.toolsShiftAcc = (int8_t) clampStepInt((int) seqUi.toolsShiftAcc + ticks, -64, 64);
            refresh(13, 13);
        } else if (encoder == 3) {
            sequencer_->transposeStepSequence(instrument, seqUi.editingSub, ticks);
            seqUi.toolsTrpAcc = (int8_t) clampStepInt((int) seqUi.toolsTrpAcc + ticks, -48, 48);
            refresh(12, 12);
        } else if (encoder == 4) {
            int sw = clampStepInt((int) sequencer_->getGlobalSwing() + ticks, 50, 75);
            sequencer_->setGlobalSwing((uint8_t) sw);
            refresh(12, 12);
        } else if (encoder == 5) {
            // Cycle: Pat A (0), Pat B (1), Pat C (2), Pat D (3), Sub 1..6 (4..9)
            int curMode;
            if (seqUi.editingSub >= 0) {
                curMode = 4 + (int) seqUi.editingSub;
            } else {
                uint8_t seqId = sequencer_->getInstrumentStepSeq(instrument);
                curMode = (seqId < SEQ_TRACK_SEQ_COUNT && (seqId % NUMBER_OF_TIMBRES) == (uint8_t) instrument)
                    ? (int) (seqId / NUMBER_OF_TIMBRES) : 0;
            }
            int nextMode = clampStepInt(curMode + (ticks > 0 ? 1 : -1), 0, 9);
            if (nextMode != curMode) {
                if (nextMode < 4) {
                    seqUi.editingSub = -1;
                    sequencer_->setInstrumentStepSeq(instrument, nextMode * NUMBER_OF_TIMBRES + instrument);
                } else {
                    seqUi.editingSub = (int8_t) (nextMode - 4);
                }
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
        bool kitMode = isKitView(sequencer_, instrument);
        uint8_t seqId = getActiveSeqId(sequencer_, instrument);
        SeqEvent ev;
        uint16_t idx = 0;
        int nf = -1;
        bool has = getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf);

        if (kitMode) {
            if (encoder == 0) { // Voice
                int cnt = sequencer_->getKitVoiceCount((uint8_t) instrument);
                if (cnt > 0) {
                    int v = clampStepInt((int) seqUi.kitSelectedVoice + (ticks > 0 ? 1 : -1), 0, cnt - 1);
                    seqUi.kitSelectedVoice = (uint8_t) v;
                    refresh(15, 11);
                    refresh(3, 3);
                }
            } else if (encoder == 1) { // Velo
                if (has) {
                    int nv = clampStepInt((int) ev.vel + ticks, 1, 127);
                    sequencer_->stepSetEventVel(seqId, stepCursor_, nf, (uint8_t) nv);
                    refresh(13, 11);
                } else if (ticks > 0) {
                    sequencer_->kitToggleOrSetHit(instrument, stepCursor_, (uint8_t) nf, 100u, seqUi.defaultGateCode);
                    refresh(13, 11);
                }
            } else if (encoder == 2 && has) { // Micro
                int nm = clampStepInt((int) ev.microOffset + ticks, -32, 32);
                sequencer_->stepSetMicroOffset(seqId, stepCursor_, nf, (int8_t) nm);
                refresh(13, 13);
            } else if (encoder == 3 && has) { // Gate
                int g = clampStepInt((int) (ev.gateFlags & 0x3Fu) + ticks, 1, 63);
                sequencer_->stepSetGateFlags(seqId, stepCursor_, nf, (uint8_t) ((ev.gateFlags & 0xC0u) | (uint8_t) g));
                refresh(12, 12);
            } else if (encoder == 4 && has) { // Cond
                uint8_t nc = stepCondPreset(ev.cond, ticks);
                sequencer_->stepSetCond(seqId, stepCursor_, nf, nc);
                refresh(12, 12);
            } else if (encoder == 5 && has) { // Ratchet
                int r = clampStepInt((int) ((ev.gateFlags >> 6) & 0x03u) + (ticks > 0 ? 1 : -1), 0, 3);
                sequencer_->stepSetGateFlags(seqId, stepCursor_, nf, (uint8_t) ((ev.gateFlags & 0x3Fu) | (uint8_t) (r << 6)));
                refresh(12, 12);
            }
            return;
        }

        if (seqUi.stepDetailPage == 0u) {
            if (encoder >= 0 && encoder <= 4) {
                sequencer_->changeStepNoteSlot(instrument, seqUi.editingSub, stepCursor_, 1, encoder, ticks);
                refresh(14, 11);
            } else if (encoder == 5) {
                sequencer_->changeStepVelocity(instrument, seqUi.editingSub, stepCursor_, 1, ticks);
                refresh(14, 11);
            }
        } else {
            if (!has) return;
            if (encoder == 0) { // Micro
                int nm = clampStepInt((int) ev.microOffset + ticks, -32, 32);
                sequencer_->stepSetMicroOffset(seqId, stepCursor_, -1, (int8_t) nm);
                refresh(13, 13);
            } else if (encoder == 1) { // Gate
                int g = clampStepInt((int) (ev.gateFlags & 0x3Fu) + ticks, 1, 63);
                sequencer_->stepSetGateFlags(seqId, stepCursor_, -1, (uint8_t) ((ev.gateFlags & 0xC0u) | (uint8_t) g));
                refresh(13, 13);
            } else if (encoder == 2) { // Cond
                uint8_t nc = stepCondPreset(ev.cond, ticks);
                sequencer_->stepSetCond(seqId, stepCursor_, -1, nc);
                refresh(13, 13);
            } else if (encoder == 3) { // Ratchet
                int r = clampStepInt((int) ((ev.gateFlags >> 6) & 0x03u) + (ticks > 0 ? 1 : -1), 0, 3);
                sequencer_->stepSetGateFlags(seqId, stepCursor_, -1, (uint8_t) ((ev.gateFlags & 0x3Fu) | (uint8_t) (r << 6)));
                refresh(12, 12);
            } else if (encoder == 4) { // Velo
                int nv = clampStepInt((int) ev.vel + ticks, 1, 127);
                sequencer_->stepSetEventVel(seqId, stepCursor_, -1, (uint8_t) nv);
                refresh(12, 12);
            } else if (encoder == 5) { // Mute/On flag
                uint8_t nextFlags = (ticks > 0)
                    ? (uint8_t) (ev.flags & ~SEQ_EVT_FLAG_MUTED)
                    : (uint8_t) (ev.flags | SEQ_EVT_FLAG_MUTED);
                SeqEvent evs[8];
                uint16_t idxs[8];
                int n = sequencer_->seqCollectStepEvents(seqId, (uint8_t) stepCursor_, evs, idxs, 8);
                for (int i = 0; i < n; ++i) {
                    seqEvents[idxs[i]].flags = nextFlags;
                }
                refresh(12, 12);
            }
        }
        return;
    }

    // Main 64-step grid encoders
    bool subMode = isEditingSub();
    bool kitMode = isKitView(sequencer_, instrument);

    switch (encoder) {
        case 0: // Enc 1: Cursor (0..len-1)
            moveStepCursor(instrument, ticks);
            refreshStepCursor();
            break;
        case 1: // Enc 2: Voice (KIT) / Gate (NOTE)
            if (kitMode) {
                int cnt = sequencer_->getKitVoiceCount((uint8_t) instrument);
                if (cnt > 0) {
                    int v = clampStepInt((int) seqUi.kitSelectedVoice + (ticks > 0 ? 1 : -1), 0, cnt - 1);
                    if (v != (int) seqUi.kitSelectedVoice) {
                        seqUi.kitSelectedVoice = (uint8_t) v;
                        stepRedrawSequenceIndex_ = 0;
                        refresh(15, 11);
                    }
                }
            } else {
                uint8_t seqId = getActiveSeqId(sequencer_, instrument);
                SeqEvent ev;
                uint16_t idx = 0;
                int nf = -1;
                if (getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf)) {
                    int g = clampStepInt((int) (ev.gateFlags & 0x3Fu) + ticks, 1, 63);
                    sequencer_->stepSetGateFlags(seqId, stepCursor_, -1, (uint8_t) ((ev.gateFlags & 0xC0u) | (uint8_t) g));
                    seqUi.defaultGateCode = (uint8_t) g;
                } else {
                    resizeStepCursor(instrument, ticks);
                }
                drawSingleStepCell(tft_, sequencer_, instrument, stepCursor_);
                refreshStepCursor();
            }
            break;
        case 3: // Enc 4: Trig (KIT) / Note or Sub (NOTE)
            if (kitMode) {
                uint8_t kn = getSelectedKitNote(sequencer_, instrument);
                sequencer_->kitToggleOrSetHit(instrument, stepCursor_, kn, (ticks > 0) ? 100u : 0u, seqUi.defaultGateCode);
                drawSingleStepCell(tft_, sequencer_, instrument, stepCursor_);
                refreshStepCursor();
            } else if (subMode) {
                sequencer_->subChangeCurrentNote(seqUi.editingSub, stepCursor_, 1, ticks);
                drawSingleStepCell(tft_, sequencer_, instrument, stepCursor_);
                refreshStepCursor();
            } else {
                sequencer_->changeCurrentNote(instrument, stepCursor_, 1, ticks);
                drawSingleStepCell(tft_, sequencer_, instrument, stepCursor_);
                refreshStepCursor();
            }
            break;
        case 4: // Enc 5: Velo (KIT / NOTE) or Sub Trp
            if (kitMode) {
                uint8_t seqId = getActiveSeqId(sequencer_, instrument);
                SeqEvent ev;
                uint16_t idx = 0;
                int nf = -1;
                if (getPrimaryEventAtStep(sequencer_, instrument, stepCursor_, ev, idx, nf)) {
                    int nv = (int) ev.vel + ticks;
                    if (nv <= 0) {
                        sequencer_->kitToggleOrSetHit(instrument, stepCursor_, (uint8_t) nf, 0u, seqUi.defaultGateCode);
                    } else {
                        sequencer_->stepSetEventVel(seqId, stepCursor_, nf, (uint8_t) clampStepInt(nv, 1, 127));
                    }
                } else if (ticks > 0) {
                    sequencer_->kitToggleOrSetHit(instrument, stepCursor_, (uint8_t) nf, 100u, seqUi.defaultGateCode);
                }
                drawSingleStepCell(tft_, sequencer_, instrument, stepCursor_);
                refreshStepCursor();
            } else if (subMode) {
                sequencer_->subChangeCurrentVelocity(seqUi.editingSub, stepCursor_, 1, ticks);
                refreshStepCursor();
            } else {
                sequencer_->changeCurrentVelocity(instrument, stepCursor_, 1, ticks);
                refreshStepCursor();
            }
            break;
        case 5: { // Enc 6: Len (1..64)
            int curSteps = getActiveStepCount(sequencer_, instrument);
            int steps = clampStepInt(curSteps + ticks, 1, 64);
            if (steps != curSteps) {
                if (subMode) {
                    sequencer_->setSubSteps(seqUi.editingSub, (uint8_t) steps);
                } else {
                    sequencer_->setNoteSteps(instrument, (uint8_t) steps);
                }
                alignStepCursor(instrument);
                drawStepGridBars(tft_, getActiveStepCount(sequencer_, instrument), subMode);
                refresh(15, 11);
            }
            break;
        }
    }
}

void FMDisplaySequencer::encoderTurnedWhileButtonPressed(int encoder6, int ticks, int button) {
    (void) encoder6;
    if (seqUi.family == SEQ_FAM_SCENE && seqUi.subPage[SEQ_FAM_SCENE] == 2u && button == BUTTON_PFM3_SEQUENCER) {
        int sc = ((int) seqUi.sceneClipEditScene + (ticks > 0 ? 1 : -1) + SEQ_SCENE_COUNT) % SEQ_SCENE_COUNT;
        seqUi.sceneClipEditScene = (uint8_t) sc;
        refresh(13, 11);
        return;
    }
    if (seqMode_ == SEQ_MODE_STEP && !isEditingSub() && !seqUi.editingStep) {
        if (button == BUTTON_PFM3_1) {
            sequencer_->changeCurrentNote(stepCurrentInstrument_, stepCursor_, 1, ticks);
            drawSingleStepCell(tft_, sequencer_, stepCurrentInstrument_, stepCursor_);
        } else if (button == BUTTON_PFM3_5) {
            sequencer_->changeCurrentVelocity(stepCurrentInstrument_, stepCursor_, 1, ticks);
            drawSingleStepCell(tft_, sequencer_, stepCurrentInstrument_, stepCursor_);
        }
    }
}

void FMDisplaySequencer::newNoteEntered(int instrumentNO) {
    (void) instrumentNO;
    bool subMode = isEditingSub();
    bool moreThanOneNote = subMode
        ? sequencer_->subRecordNotes(seqUi.editingSub, stepCursor_, 1)
        : sequencer_->stepRecordNotes(stepCurrentInstrument_, stepCursor_, 1);
    if (seqUi.editingStep) {
        refresh(14, 11);
        return;
    }
    newNoteInSequence(stepCurrentInstrument_, stepCursor_, stepCursor_ + 1, moreThanOneNote);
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
    uint8_t rawIdx = sequencer_->getLivePlayheadIndex((uint8_t) instrument);
    uint8_t curStep = (rawIdx < 255u) ? (uint8_t) (rawIdx >> 2) : 0xFFu;
    if (curStep != seqUi.stepPlayheadCache) {
        if (seqUi.stepPlayheadCache < 64u) {
            int ox = X_START_STEP + (seqUi.stepPlayheadCache % 16) * 12 + 1;
            int oy = Y_START_STEP + (seqUi.stepPlayheadCache / 16) * Y_HEIGHT - 13;
            tft_->fillArea(ox, oy, 10, 2, COLOR_BLACK);
        }
        seqUi.stepPlayheadCache = curStep;
        if (curStep < 64u) {
            int nx = X_START_STEP + (curStep % 16) * 12 + 1;
            int ny = Y_START_STEP + (curStep / 16) * Y_HEIGHT - 13;
            tft_->fillArea(nx, ny, 10, 2, sequencer_->isLiveStepRecording() ? COLOR_RED : COLOR_GREEN);
        }
    }
}

bool FMDisplaySequencer::buttonPressedStep(int instrument, int button) {
    if (seqUi.editingTools) {
        switch (button) {
            case BUTTON_PFM3_1:
                seqUi.editingTools = 0;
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
                    seqUi.stepDetailPage = 0;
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
                seqUi.stepDetailPage = 0;
                refresh(16, 0);
            } else {
                enterScreen(SEQ_MODE_NORMAL);
            }
            return true;
        case BUTTON_PFM3_3:
            if (seqUi.editingStep) {
                if (isKitView(sequencer_, instrument)) {
                    sequencer_->toggleKitVoiceMute((uint8_t) instrument, seqUi.kitSelectedVoice);
                    refresh(15, 11);
                    refresh(3, 3);
                } else {
                    seqUi.stepDetailPage ^= 1u;
                    refresh(15, 11);
                    refresh(3, 3);
                }
                return true;
            }
            if (seqUi.editingSub >= 0) {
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
                sequencer_->subClearPart(seqUi.editingSub, stepCursor_, 1);
            } else if (isKitView(sequencer_, instrument)) {
                sequencer_->kitToggleOrSetHit(instrument, stepCursor_, getSelectedKitNote(sequencer_, instrument), 0u, seqUi.defaultGateCode);
            } else {
                sequencer_->stepClearPart(instrument, stepCursor_, 1);
            }
            if (seqUi.editingStep) {
                refresh(14, 11);
            } else {
                clearSequence(stepCursor_, stepCursor_ + 1);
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
