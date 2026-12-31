/*
 * FMDisplayTb303.cpp — TB-303 (Open303 Lite) TFT editor for preenfm3-Evo.
 * Mirrors the incremental refresh/navigation pattern of FMDisplaySh101.cpp.
 * 2 pages: Core (Cutoff, Reso, EnvMod, Decay, Accent, Volume)
 *          Drv  (Wave, Tune, Slide, Drive, Tone, DrvMix) + Arp/FX.
 * All UI state lives in .ram_d3 (0 B DTCMRAM).
 */
#include "FMDisplayTb303.h"

#include <math.h>
#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "Tb303Timbre.h"

struct Tb303PageDef {
    const char *label;
    int8_t      params[6];
};

static const char *const kTb303ParamNames[TB303_PARAM_COUNT] = {
    "Cut ", "Res ", "EnvM", "Dec ", "Acc ", "Vol ",
    "Wave", "Tune", "Slid", "Drv ", "Tone", "Mix ",
    "AccD", "FbHp", "Diod", "SAtk", "FM  ", "Sub "
};

static const Tb303PageDef kTb303Pages[3] = {
    { "Core",  { TB303_CUTOFF,       TB303_RESONANCE,    TB303_ENV_MOD,     TB303_DECAY,       TB303_ACCENT,     TB303_VOLUME } },
    { "Drv",   { TB303_WAVEFORM,     TB303_TUNING,       TB303_SLIDE_TIME,  TB303_DRIVE,       TB303_DRIVE_TONE, TB303_DRIVE_MIX } },
    { "DFish", { TB303_ACCENT_DECAY, TB303_FEEDBACK_HPF, TB303_DIODE_DRIVE, TB303_SOFT_ATTACK, TB303_FILTER_FM,  TB303_SUB_OSC } }
};

static const char *const kTb303RootLabels[6] = {
    "TB303", "Arp/FX", "", "", "", ""
};

static uint8_t tb303CurPage __attribute__((section(".ram_d3"))) = 0u;

static void drawTb303Button(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
                            bool isSelected, bool enabled) {
    const uint8_t buttonWidth = 76;
    uint8_t x = (uint8_t) ((buttonNumber % 3) * 80 + 40);
    uint16_t y = (uint16_t) (270 + (buttonNumber > 2 ? 29 : 0));
    int left = x - buttonWidth / 2;

    if (!enabled || label[0] == '\0') {
        tft->fillArea(left, y, buttonWidth, 21, COLOR_BLACK);
        return;
    }

    TFT_COLOR bg = isSelected ? COLOR_YELLOW : COLOR_DARK_GRAY;
    TFT_COLOR fg = isSelected ? COLOR_BLACK  : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    tft->fillArea(left, y + 19, buttonWidth, 2, isSelected ? COLOR_WHITE : COLOR_YELLOW);

    int len = (int) strlen(label);
    int tx = x - (len * TFT_BIG_CHAR_WIDTH) / 2;
    if (tx < left + 1) tx = left + 1;

    tft->setCharColor(fg);
    tft->setCharBackgroundColor(bg);
    tft->setCursorInPixel((uint8_t) tx, y + 1);
    tft->print(label);
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawTb303Header(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_WHITE);
    tft->setCursorInPixel(4, 2);
    tft->print("T");
    tft->print(timbre + 1);
    tft->print(":");
    tft->print(synthState->params->presetName);

    tft->setCharColor(COLOR_YELLOW);
    tft->setCursorInPixel(4, 27);
    tft->print("TB303");
}

static void drawTb303Badge(FirmwareTftDisplay *tft) {
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(174, 198);
    tft->print("TB303");
    tft->fillArea(174, 220, 55, 2, COLOR_YELLOW);
}

static void printPaddedInt(FirmwareTftDisplay *tft, int val, const char *suffix) {
    tft->print(val);
    int chars = 0;
    if (val < 0) {
        ++chars;
        val = -val;
    }
    int digits = 1;
    for (int v = val; v >= 10; v /= 10) ++digits;
    chars += digits;
    if (suffix != nullptr) {
        tft->print(suffix);
        chars += (int) strlen(suffix);
    }
    for (int i = chars; i < 5; ++i) tft->print(' ');
}

static void drawTb303Cell(FirmwareTftDisplay *tft, int timbre, int pageIdx, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;

    int8_t paramId = kTb303Pages[pageIdx].params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(x, nameY);
    if (paramId >= 0 && paramId < TB303_PARAM_COUNT) {
        tft->print(kTb303ParamNames[paramId]);
    } else {
        tft->print("     ");
    }

    tft->setCharColor(changed ? COLOR_YELLOW : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId >= 0 && paramId < TB303_PARAM_COUNT) {
        float val = tb303GetParam(timbre, paramId);
        if (paramId == TB303_WAVEFORM) {
            tft->print(val >= 0.5f ? "Sqr  " : "Saw  ");
        } else if (paramId == TB303_TUNING) {
            int hz = (int) (400.0f + val * 80.0f + 0.5f);
            printPaddedInt(tft, hz, "Hz");
        } else if (paramId == TB303_SLIDE_TIME) {
            int ms = (int) (10.0f + val * 190.0f + 0.5f);
            printPaddedInt(tft, ms, "ms");
        } else if (paramId == TB303_ACCENT_DECAY) {
            int ms = (int) (30.0f * powf(2000.0f / 30.0f, val) + 0.5f);
            printPaddedInt(tft, ms, "ms");
        } else if (paramId == TB303_FEEDBACK_HPF) {
            int hz = (int) (40.0f * powf(400.0f / 40.0f, val) + 0.5f);
            printPaddedInt(tft, hz, "Hz");
        } else if (paramId == TB303_SOFT_ATTACK) {
            int ms = (int) (0.3f * powf(150.0f / 0.3f, val) + 0.5f);
            printPaddedInt(tft, ms, "ms");
        } else {
            int v = (int) (val * 127.0f + 0.5f);
            printPaddedInt(tft, v, "");
        }
    } else {
        tft->print("     ");
    }
}

void tb303EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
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
            drawTb303Header(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawTb303Button(tft, kTb303RootLabels[btn], (uint8_t) btn, false, kTb303RootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            drawTb303Badge(tft);
            tft->restartRefreshTft();
            endRefreshStatus = refreshStatus;
            break;
        default:
            break;
        }
        return;
    }

    uint8_t pg = (tb303CurPage < 3u) ? tb303CurPage : 0u;
    switch (refreshStatus) {
    case 21:
    case 20:
        tft->pauseRefresh();
        tft->clear();
        drawTb303Header(tft, synthState, timbre);
        tft->oscilloForceNextDisplay();
        break;
    case 19:
        tft->setCharBackgroundColor(COLOR_YELLOW);
        tft->setCharColor(COLOR_BLACK);
        tft->setCursorInPixel(4, 27);
        tft->print(kTb303Pages[pg].label);
        tft->setCharBackgroundColor(COLOR_BLACK);
        break;
    case 18:
    case 17:
    case 16:
    case 15:
    case 14:
    case 13: {
        int btn = 18 - refreshStatus;
        if (btn < 3) {
            drawTb303Button(tft, kTb303Pages[btn].label, (uint8_t) btn, (btn == (int) pg), true);
        } else {
            drawTb303Button(tft, "", (uint8_t) btn, false, false);
        }
        break;
    }
    case 12:
        drawTb303Cell(tft, timbre, (int) pg, 0, false);
        drawTb303Cell(tft, timbre, (int) pg, 1, false);
        drawTb303Cell(tft, timbre, (int) pg, 2, false);
        break;
    case 11:
        drawTb303Cell(tft, timbre, (int) pg, 3, false);
        drawTb303Cell(tft, timbre, (int) pg, 4, false);
        drawTb303Cell(tft, timbre, (int) pg, 5, false);
        drawTb303Badge(tft);
        tft->restartRefreshTft();
        endRefreshStatus = refreshStatus;
        break;
    default:
        break;
    }
}

void tb303EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (synthState->fullState.mainPage != 0 || encoder6 < 0 || encoder6 >= 6 || ticks == 0) return;

    uint8_t pg = (tb303CurPage < 3u) ? tb303CurPage : 0u;
    int8_t paramId = kTb303Pages[pg].params[encoder6];
    if (paramId < 0 || paramId >= TB303_PARAM_COUNT) return;

    float cur = tb303GetParam(timbre, paramId);
    float nxt;
    if (paramId == TB303_WAVEFORM) {
        nxt = (ticks > 0) ? 1.0f : 0.0f;
    } else {
        nxt = cur + (float) ticks * (1.0f / 127.0f);
        if (nxt < 0.0f) nxt = 0.0f;
        if (nxt > 1.0f) nxt = 1.0f;
    }
    if (nxt == cur) return;

    tb303SetParam(timbre, paramId, nxt);
    drawTb303Cell(tft, timbre, (int) pg, encoder6, true);
}

void tb303EditorButton(SynthState *synthState, int timbre, int button) {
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
        tb303AllNotesOff(timbre);
        synthState->fullState.mainPage = -1;
        synthState->propagateNewPfm3Page();
        return;
    }

    if (mainPage == 0 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_3) {
        tb303CurPage = (uint8_t) (button - BUTTON_PFM3_1);
        synthState->propagateNewPfm3Page();
    }
}

void tb303EditorButtonLong(SynthState *synthState, int timbre, int button) {
    (void) synthState;
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_4) return;
    static const uint8_t kAudition[4] = { 36u, 43u, 48u, 55u };
    uint8_t note = kAudition[button - BUTTON_PFM3_1];
    tb303NoteOn(timbre, note, 110u);
    tb303NoteOff(timbre, note);
}
