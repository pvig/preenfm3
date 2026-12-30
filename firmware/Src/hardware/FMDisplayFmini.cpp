/*
 * FMDisplayFmini.cpp — V2-aligned FMini (Felucca Minimoog VA) editor for preenfm3-Evo.
 * Pages & theme match preenfm3-2.00 EditorFmini (OSC / FLT / ENV + Arp/FX).
 * All UI state lives in .ram_d3 (0 bytes DTCMRAM).
 */
#include "FMDisplayFmini.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "FminiDsp.h"
#include "FminiTimbre.h"

struct FminiParamDesc {
    const char *name;
    int16_t     min;
    int16_t     max;
};

static const FminiParamDesc kFminiDesc[FMINI_P_COUNT] = {
    { "Wave", 0, 6 },    { "Detn", 0, 127 }, { "Mix",  0, 127 }, { "Nois", 0, 127 },
    { "Cut",  0, 127 },  { "Res",  0, 127 }, { "Drv",  0, 127 }, { "KTrk", 0, 127 },
    { "Type", 0, 2 },    { "EnvA", -64, 63 },
    { "Att",  0, 127 },  { "Dec",  0, 127 }, { "Sus",  0, 127 }, { "Rel",  0, 127 },
    { "Shpe", 0, 127 },  { "Glid", 0, 127 },
    { "LfoR", 0, 127 },  { "LfoD", 0, 127 }, { "LfoT", 0, 4 },   { "VelC", 0, 127 }
};

static const char *const kFminiWaveNames[7]    = { "Saw  ", "Squ  ", "Tri  ", "Sin  ", "PWM  ", "Syn  ", "Sub  " };
static const char *const kFminiFilterNames[3]  = { "LP   ", "BP   ", "HP   " };
static const char *const kFminiLfoDestNames[5] = { "Off  ", "Ptch ", "PWM  ", "Cut  ", "All  " };

struct FminiPageDef {
    const char *label;
    int8_t      params[6]; // FminiParamIndex or -1
};

static const FminiPageDef kFminiPages[4] = {
    { "OSC", { FMINI_P_WAVE, FMINI_P_DTN, FMINI_P_MIX, FMINI_P_NOIS, FMINI_P_SHAPE, FMINI_P_GLIDE } },
    { "FLT", { FMINI_P_FTYPE, FMINI_P_CUT, FMINI_P_RES, FMINI_P_DRV, FMINI_P_KTR, FMINI_P_FENV } },
    { "ENV", { FMINI_P_ATK, FMINI_P_DEC, FMINI_P_SUS, FMINI_P_REL, FMINI_P_VEL_CUT, -1 } },
    { "MOD", { FMINI_P_LFO_RATE, FMINI_P_LFO_DEPTH, FMINI_P_LFO_DEST, -1, -1, -1 } }
};

static const char *const kFminiRootLabels[6] = {
    "FMini", "Arp/FX", "", "", "", ""
};

static uint8_t fminiCurPage __attribute__((section(".ram_d3"))) = 0u;

static void drawFminiButton(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
                            bool isSelected, bool isMenuButton, bool enabled) {
    const uint8_t buttonWidth = 76;
    uint8_t x = (uint8_t) ((buttonNumber % 3) * 80 + 40);
    uint16_t y = (uint16_t) (270 + (buttonNumber > 2 ? 29 : 0));
    int left = x - buttonWidth / 2;

    if (!enabled || label[0] == '\0') {
        tft->fillArea(left, y, buttonWidth, 21, COLOR_BLACK);
        return;
    }

    TFT_COLOR bg = (isSelected || isMenuButton) ? COLOR_GOLD : COLOR_DARK_YELLOW;
    TFT_COLOR fg = (isSelected || isMenuButton) ? COLOR_BLACK : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    if (!isMenuButton) {
        tft->fillArea(left, y + 19, buttonWidth, 2, isSelected ? COLOR_WHITE : COLOR_GOLD);
    }

    int len = (int) strlen(label);
    int tx = x - (len * TFT_BIG_CHAR_WIDTH) / 2;
    if (tx < left + 1) tx = left + 1;

    tft->setCharColor(fg);
    tft->setCharBackgroundColor(bg);
    tft->setCursorInPixel((uint8_t) tx, y + 1);
    tft->print(label);
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawFminiHeader(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->fillArea(0, 0, 240, 21, COLOR_DARK_YELLOW);
    tft->setCharBackgroundColor(COLOR_DARK_YELLOW);
    tft->setCharColor(COLOR_WHITE);
    tft->setCursorInPixel(4, 1);
    tft->print(timbre + 1);
    tft->print(":FMini ");
    if (synthState != 0 && synthState->params != 0) {
        const char *name = synthState->params->presetName;
        for (int i = 0; i < 12 && name[i] != '\0'; ++i) {
            tft->print(name[i]);
        }
    }
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawFminiBadge(FirmwareTftDisplay *tft) {
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_GOLD);
    tft->setCursorInPixel(174, 198);
    tft->print("FMini");
}

static void drawFminiCell(FirmwareTftDisplay *tft, int timbre, int pageIdx, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;
    int width = (col == 2) ? 5 : 6;

    int8_t paramId = kFminiPages[pageIdx].params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCharColor(COLOR_GOLD);
    tft->setCursorInPixel(x, nameY);
    if (paramId >= 0 && paramId < FMINI_P_COUNT) {
        const char *name = kFminiDesc[paramId].name;
        int len = (int) strlen(name);
        if (len > width) len = width;
        for (int i = 0; i < len; ++i) tft->print(name[i]);
        for (int i = len; i < width; ++i) tft->print(' ');
    } else {
        for (int i = 0; i < width; ++i) tft->print(' ');
    }

    tft->setCharColor(changed ? COLOR_ORANGE : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId >= 0 && paramId < FMINI_P_COUNT) {
        int val = (int) fminiGetParam(timbre, paramId);
        if (paramId == FMINI_P_WAVE) {
            int idx = (val < 0) ? 0 : ((val > 6) ? 6 : val);
            tft->print(kFminiWaveNames[idx]);
        } else if (paramId == FMINI_P_FTYPE) {
            int idx = (val < 0) ? 0 : ((val > 2) ? 2 : val);
            tft->print(kFminiFilterNames[idx]);
        } else if (paramId == FMINI_P_LFO_DEST) {
            int idx = (val < 0) ? 0 : ((val > 4) ? 4 : val);
            tft->print(kFminiLfoDestNames[idx]);
        } else {
            tft->print(val);
            int chars = (val < 0) ? 2 : 1;
            int av = (val < 0) ? -val : val;
            for (int v = av; v >= 10; v /= 10) ++chars;
            for (int i = chars; i < 5; ++i) tft->print(' ');
        }
    } else {
        tft->print("     ");
    }
}

void fminiEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
    int mainPage = synthState->fullState.mainPage;
    if (mainPage != -1 && mainPage != 0) {
        mainPage = -1;
        synthState->fullState.mainPage = -1;
    }

    if (mainPage == -1) {
        switch (refreshStatus) {
        case 21:
        case 20:
            tft->pauseRefresh();
            tft->clear();
            drawFminiHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawFminiButton(tft, kFminiRootLabels[btn], (uint8_t) btn, false, true, kFminiRootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            tft->fillArea(32, 66, 176, 40, COLOR_DARK_YELLOW);
            tft->setCharBackgroundColor(COLOR_DARK_YELLOW);
            tft->setCharColor(COLOR_WHITE);
            tft->setCursorInPixel(62, 76);
            tft->print("F M i n i");
            tft->setCharBackgroundColor(COLOR_BLACK);
            break;
        case 11:
            drawFminiBadge(tft);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    } else {
        uint8_t pg = (fminiCurPage < 4u) ? fminiCurPage : 0u;
        switch (refreshStatus) {
        case 21:
            tft->pauseRefresh();
            tft->clear();
            drawFminiHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            drawFminiBadge(tft);
            break;
        case 20:
            tft->pauseRefresh();
            tft->fillArea(0, 21, 240, 134, COLOR_BLACK);
            tft->fillArea(0, 270, 240, 50, COLOR_BLACK);
            drawFminiHeader(tft, synthState, timbre);
            tft->fillArea(0, 26, 240, 21, COLOR_GOLD);
            tft->setCharBackgroundColor(COLOR_GOLD);
            tft->setCharColor(COLOR_BLACK);
            tft->setCursorInPixel(4, 27);
            tft->print(kFminiPages[pg].label);
            tft->setCharBackgroundColor(COLOR_BLACK);
            break;
        case 18:
        case 17:
        case 16:
        case 15:
        case 14:
        case 13: {
            int btn = 18 - refreshStatus;
            if (btn < 4) {
                drawFminiButton(tft, kFminiPages[btn].label, (uint8_t) btn, (btn == (int) pg), false, true);
            } else {
                drawFminiButton(tft, "", (uint8_t) btn, false, false, false);
            }
            break;
        }
        case 12:
            drawFminiCell(tft, timbre, (int) pg, 0, false);
            drawFminiCell(tft, timbre, (int) pg, 1, false);
            drawFminiCell(tft, timbre, (int) pg, 2, false);
            break;
        case 11:
            drawFminiCell(tft, timbre, (int) pg, 3, false);
            drawFminiCell(tft, timbre, (int) pg, 4, false);
            drawFminiCell(tft, timbre, (int) pg, 5, false);
            drawFminiBadge(tft);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    }

    if (refreshStatus == endRefreshStatus) {
        endRefreshStatus = 0;
        refreshStatus = 0;
    }
}

void fminiEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (encoder6 < 0 || encoder6 >= 6) return;
    if (synthState->fullState.mainPage != 0) return;

    uint8_t pg = (fminiCurPage < 4u) ? fminiCurPage : 0u;
    int8_t paramId = kFminiPages[pg].params[encoder6];
    if (paramId < 0 || paramId >= FMINI_P_COUNT) return;

    const FminiParamDesc &desc = kFminiDesc[paramId];
    int cur = (int) fminiGetParam(timbre, paramId);
    int next = cur + ticks;
    if (next < desc.min) next = desc.min;
    if (next > desc.max) next = desc.max;
    if (next != cur) {
        fminiSetParam(timbre, paramId, (int16_t) next);
        drawFminiCell(tft, timbre, (int) pg, encoder6, true);
    }
}

void fminiEditorButton(SynthState *synthState, int timbre, int button) {
    int mainPage = synthState->fullState.mainPage;

    if (mainPage == -1) {
        if (button == BUTTON_PFM3_1) {
            synthState->fullState.mainPage = 0; // FMini
        } else if (button == BUTTON_PFM3_2) {
            synthState->fullState.mainPage = 4; // Arp/FX (native FMDisplayEditor)
            synthState->fullState.editPage = 0;
        } else {
            return;
        }
        synthState->propagateNewPfm3Page();
        return;
    }

    if (button == BUTTON_PFM3_EDIT || button == BUTTON_PFM3_MENU) {
        fminiAllNotesOff(timbre);
        synthState->fullState.mainPage = -1;
        synthState->propagateNewPfm3Page();
        return;
    }

    if (mainPage == 0 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_4) {
        fminiCurPage = (uint8_t) (button - BUTTON_PFM3_1);
        synthState->propagateNewPfm3Page();
    }
}

void fminiEditorButtonLong(SynthState *synthState, int timbre, int button) {
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_3) return;
    uint8_t maxV = synthState->mixerState.instrumentState_[timbre].numberOfVoices;
    if (maxV == 0u) maxV = 4u;
    // Live audition: C3 / F3 / G3 short tap
    static const uint8_t kAudition[3] = { 48u, 53u, 55u };
    uint8_t note = kAudition[button - BUTTON_PFM3_1];
    fminiNoteOn(timbre, note, 100u, maxV);
    fminiNoteOff(timbre, note);
}
