/*
 * FMDisplaySh101.cpp — SH-101 mono synthesizer editor for preenfm3-Evo.
 * 4 pages (VCO / VCF / ENV / MOD) + Arp/FX, all UI state in .ram_d3.
 */
#include "FMDisplaySh101.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "Sh101Params.h"
#include "Sh101Timbre.h"

struct Sh101ParamDesc {
    const char *name;
    int16_t     min;
    int16_t     max;
};

static const Sh101ParamDesc kSh101Desc[SH101_P_COUNT] = {
    { "Saw ", 0, 127 }, { "Puls", 0, 127 }, { "PW  ", 0, 127 }, { "SubL", 0, 127 }, { "SubM", 0, 2 },   { "Nois", 0, 127 },
    { "Cut ", 0, 127 }, { "Res ", 0, 127 }, { "EnvM", 0, 127 }, { "LfoM", 0, 127 }, { "KTrk", 0, 127 }, { "Drv ", 0, 127 },
    { "Att ", 0, 127 }, { "Dec ", 0, 127 }, { "Sus ", 0, 127 }, { "Rel ", 0, 127 }, { "VCA ", 0, 1 },   { "Vel ", 0, 127 },
    { "LfoR", 0, 127 }, { "LfoT", 0, 3 },   { "LfoP", 0, 127 }, { "LfoW", 0, 127 }, { "Glid", 0, 127 }, { "Vol ", 0, 127 },
    { "EnvW", 0, 127 }, { "Sqch", 0, 127 }, { "Qual", 0, 2 }
};

static const char *const kSh101SubModeNames[3] = { "-1Sq ", "-2Sq ", "-2Pl " };
static const char *const kSh101VcaNames[2]     = { "Env  ", "Gate " };
static const char *const kSh101LfoWaveNames[4] = { "Tri  ", "Sqr  ", "S&H  ", "Nois " };
static const char *const kSh101QualNames[3]    = { "Auto ", "1x   ", "2x   " };

struct Sh101PageDef {
    const char *label;
    int8_t      params[6];
};

static const Sh101PageDef kSh101Pages[5] = {
    { "VCO", { SH101_P_SAW,      SH101_P_PULSE,    SH101_P_PW,        SH101_P_SUB_LVL,  SH101_P_SUB_MODE, SH101_P_NOISE } },
    { "VCF", { SH101_P_CUTOFF,   SH101_P_RESO,     SH101_P_ENV_MOD,   SH101_P_LFO_MOD,  SH101_P_KEYTRACK, SH101_P_DRIVE } },
    { "ENV", { SH101_P_ATTACK,   SH101_P_DECAY,    SH101_P_SUSTAIN,   SH101_P_RELEASE,  SH101_P_VCA_MODE, SH101_P_VEL_ACCENT } },
    { "MOD", { SH101_P_LFO_RATE, SH101_P_LFO_WAVE, SH101_P_LFO_PITCH, SH101_P_LFO_PWM,  SH101_P_GLIDE,    SH101_P_VOLUME } },
    { "OPT", { SH101_P_ENV_PWM,  SH101_P_FLT_SLEW, SH101_P_OVERSAMPLE, -1,             -1,               -1 } }
};

static const char *const kSh101RootLabels[6] = {
    "SH101", "Arp/FX", "", "", "", ""
};

static uint8_t sh101CurPage __attribute__((section(".ram_d3"))) = 0u;

static void drawSh101Button(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
                             bool isSelected, bool isMenuButton, bool enabled) {
    const uint8_t buttonWidth = 76;
    uint8_t x = (uint8_t)((buttonNumber % 3) * 80 + 40);
    uint16_t y = (uint16_t)(270 + (buttonNumber > 2 ? 29 : 0));
    int left = x - buttonWidth / 2;

    if (!enabled || label[0] == '\0') {
        tft->fillArea(left, y, buttonWidth, 21, COLOR_BLACK);
        return;
    }

    TFT_COLOR bg = (isSelected || isMenuButton) ? COLOR_RED : COLOR_DARK_GRAY;
    TFT_COLOR fg = (isSelected || isMenuButton) ? COLOR_WHITE : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    if (!isMenuButton) {
        tft->fillArea(left, y + 19, buttonWidth, 2, isSelected ? COLOR_WHITE : COLOR_RED);
    }

    int len = (int)strlen(label);
    int tx = x - (len * TFT_BIG_CHAR_WIDTH) / 2;
    if (tx < left + 1) tx = left + 1;

    tft->setCharColor(fg);
    tft->setCharBackgroundColor(bg);
    tft->setCursorInPixel((uint8_t)tx, y + 1);
    tft->print(label);
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawSh101Header(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_WHITE);
    tft->setCursorInPixel(4, 2);
    tft->print("T");
    tft->print(timbre + 1);
    tft->print(":");
    tft->print(synthState->params->presetName);

    tft->setCharColor(COLOR_RED);
    tft->setCursorInPixel(4, 27);
    tft->print("SH101");
}

static void drawSh101Badge(FirmwareTftDisplay *tft) {
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(174, 198);
    tft->print("SH101");
    tft->fillArea(174, 220, 55, 2, COLOR_RED);
}

static void drawSh101Cell(FirmwareTftDisplay *tft, int timbre, int pageIdx, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;

    int8_t paramId = kSh101Pages[pageIdx].params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(x, nameY);
    if (paramId >= 0 && paramId < SH101_P_COUNT) {
        tft->print(kSh101Desc[paramId].name);
    } else {
        tft->print("     ");
    }

    tft->setCharColor(changed ? COLOR_RED : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId >= 0 && paramId < SH101_P_COUNT) {
        int val = (int)sh101GetParam(timbre, paramId);
        if (paramId == SH101_P_SUB_MODE) {
            tft->print(kSh101SubModeNames[(val >= 0 && val <= 2) ? val : 0]);
        } else if (paramId == SH101_P_VCA_MODE) {
            tft->print(kSh101VcaNames[(val == 1) ? 1 : 0]);
        } else if (paramId == SH101_P_LFO_WAVE) {
            tft->print(kSh101LfoWaveNames[(val >= 0 && val <= 3) ? val : 0]);
        } else if (paramId == SH101_P_OVERSAMPLE) {
            tft->print(kSh101QualNames[(val >= 0 && val <= 2) ? val : 0]);
        } else {
            tft->print(val);
            int chars = 1;
            for (int v = val; v >= 10; v /= 10) ++chars;
            for (int i = chars; i < 5; ++i) tft->print(' ');
        }
    } else {
        tft->print("     ");
    }
}

void sh101EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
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
            drawSh101Header(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawSh101Button(tft, kSh101RootLabels[btn], (uint8_t)btn, false, false, kSh101RootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            drawSh101Badge(tft);
            tft->restartRefreshTft();
            endRefreshStatus = refreshStatus;
            break;
        default:
            break;
        }
        return;
    }

    uint8_t pg = (sh101CurPage < 5u) ? sh101CurPage : 0u;
    switch (refreshStatus) {
    case 21:
    case 20:
        tft->pauseRefresh();
        tft->clear();
        drawSh101Header(tft, synthState, timbre);
        tft->oscilloForceNextDisplay();
        break;
    case 19:
        tft->setCharBackgroundColor(COLOR_RED);
        tft->setCharColor(COLOR_WHITE);
        tft->setCursorInPixel(4, 27);
        tft->print(kSh101Pages[pg].label);
        tft->setCharBackgroundColor(COLOR_BLACK);
        break;
    case 18:
    case 17:
    case 16:
    case 15:
    case 14:
    case 13: {
        int btn = 18 - refreshStatus;
        if (btn < 5) {
            drawSh101Button(tft, kSh101Pages[btn].label, (uint8_t)btn, (btn == (int)pg), false, true);
        } else {
            drawSh101Button(tft, "", (uint8_t)btn, false, false, false);
        }
        break;
    }
    case 12:
        drawSh101Cell(tft, timbre, (int)pg, 0, false);
        drawSh101Cell(tft, timbre, (int)pg, 1, false);
        drawSh101Cell(tft, timbre, (int)pg, 2, false);
        break;
    case 11:
        drawSh101Cell(tft, timbre, (int)pg, 3, false);
        drawSh101Cell(tft, timbre, (int)pg, 4, false);
        drawSh101Cell(tft, timbre, (int)pg, 5, false);
        drawSh101Badge(tft);
        tft->restartRefreshTft();
        endRefreshStatus = refreshStatus;
        break;
    default:
        break;
    }
}

void sh101EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (synthState->fullState.mainPage != 0 || encoder6 < 0 || encoder6 >= 6 || ticks == 0) return;

    uint8_t pg = (sh101CurPage < 5u) ? sh101CurPage : 0u;
    int8_t paramId = kSh101Pages[pg].params[encoder6];
    if (paramId < 0 || paramId >= SH101_P_COUNT) return;

    int cur = (int)sh101GetParam(timbre, paramId);
    int nxt = cur + ticks;
    int lo = kSh101Desc[paramId].min;
    int hi = kSh101Desc[paramId].max;
    if (nxt < lo) nxt = lo;
    if (nxt > hi) nxt = hi;
    if (nxt == cur) return;

    sh101SetParam(timbre, paramId, (uint8_t)nxt);
    drawSh101Cell(tft, timbre, (int)pg, encoder6, true);
}

void sh101EditorButton(SynthState *synthState, int timbre, int button) {
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == -1) {
        if (button == BUTTON_PFM3_1) {
            synthState->fullState.mainPage = 0;
        } else if (button == BUTTON_PFM3_2) {
            synthState->fullState.mainPage = 4;
            synthState->fullState.editPage = 0;
        } else {
            return;
        }
        synthState->propagateNewPfm3Page();
        return;
    }

    if (button == BUTTON_PFM3_EDIT || button == BUTTON_PFM3_MENU) {
        sh101AllNotesOff(timbre);
        synthState->fullState.mainPage = -1;
        synthState->propagateNewPfm3Page();
        return;
    }

    if (mainPage == 0 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_5) {
        sh101CurPage = (uint8_t)(button - BUTTON_PFM3_1);
        synthState->propagateNewPfm3Page();
    }
}

void sh101EditorButtonLong(SynthState *synthState, int timbre, int button) {
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_4) return;
    static const uint8_t kAudition[4] = { 36u, 43u, 48u, 55u };
    uint8_t note = kAudition[button - BUTTON_PFM3_1];
    uint8_t maxV = synthState->mixerState.instrumentState_[timbre].numberOfVoices;
    if (maxV == 0u) maxV = 1u;
    sh101NoteOn(timbre, note, 110u, maxV);
    sh101NoteOff(timbre, note);
}
