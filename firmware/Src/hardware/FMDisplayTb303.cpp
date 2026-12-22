/*
 * FMDisplayTb303.cpp — V2-aligned TB-303 (Open303 + Devilfish + RAT) editor for preenfm3-Evo.
 * Theme, menu layout, and AcidLogo match preenfm3-2.00 EditorTb303.
 * All UI state lives in .ram_d3 (0 bytes DTCMRAM).
 */
#include "FMDisplayTb303.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "Tb303Params.h"
#include "Tb303Timbre.h"
#include "AcidLogo.h"

static const char *const kTb303ParamNames[TB303_PARAM_COUNT] = {
    "Cutoff", "Reso", "EnvMd", "Decay",  "Accent", "Volum",
    "Wave",   "Tuning",
    "Devil",  "NDecay", "ADec", "FbHpf", "Attack", "Slide",
    "Model",  "Drive", "Mix",
    "OvSmp"
};

struct Tb303PageDef {
    const char *label;
    int8_t      params[6]; // Tb303ParamId or -1
};

static const Tb303PageDef kTb303Pages[4] = {
    { "303",    { TB303_CUTOFF, TB303_RESONANCE, TB303_ENV_MOD, TB303_DECAY, TB303_ACCENT, TB303_VOLUME } },
    { "DEVIL",  { TB303_DEVIL, TB303_NORMAL_DECAY, TB303_ACCENT_DECAY, TB303_FEEDBACK_HPF, TB303_SOFT_ATTACK, TB303_SLIDE_TIME } },
    { "DRIVE",  { TB303_DRIVE_MODEL, TB303_DRIVE, TB303_DRIVE_MIX, -1, -1, -1 } },
    { "GLOBAL", { TB303_WAVEFORM, TB303_TUNING, TB303_OVERSAMPLING, -1, -1, -1 } }
};

static const char *const kTb303RootLabels[6] = {
    "303", "Arp/FX", "", "", "", ""
};

static uint8_t tb303CurPage __attribute__((section(".ram_d3"))) = 0u;

static void drawTb303Button(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
                            bool isSelected, bool isMenuButton, bool enabled) {
    const uint8_t buttonWidth = 76;
    uint8_t x = (uint8_t) ((buttonNumber % 3) * 80 + 40);
    uint16_t y = (uint16_t) (270 + (buttonNumber > 2 ? 29 : 0));
    int left = x - buttonWidth / 2;

    if (!enabled || label[0] == '\0') {
        tft->fillArea(left, y, buttonWidth, 21, COLOR_BLACK);
        return;
    }

    TFT_COLOR bg = (isSelected || isMenuButton) ? COLOR_YELLOW : COLOR_DARK_YELLOW;
    TFT_COLOR fg = (isSelected || isMenuButton) ? COLOR_BLACK : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    if (!isMenuButton) {
        tft->fillArea(left, y + 19, buttonWidth, 2, isSelected ? COLOR_WHITE : COLOR_YELLOW);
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

static void drawTb303Header(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->fillArea(0, 0, 240, 21, COLOR_YELLOW);
    tft->setCharBackgroundColor(COLOR_YELLOW);
    tft->setCharColor(COLOR_BLACK);
    tft->setCursorInPixel(4, 1);
    tft->print(timbre + 1);
    tft->print(":TB-303 ");
    if (synthState != 0 && synthState->params != 0) {
        const char *name = synthState->params->presetName;
        for (int i = 0; i < 11 && name[i] != '\0'; ++i) {
            tft->print(name[i]);
        }
    }
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawTb303Badge(FirmwareTftDisplay *tft) {
    // Right side next to the 160x100 live oscilloscope (x=160..239, y=160..259)
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_YELLOW);
    tft->setCursorInPixel(182, 198);
    tft->print("303");
}

static void drawTb303Cell(FirmwareTftDisplay *tft, int timbre, int pageIdx, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;
    int width = (col == 2) ? 5 : 6;

    int8_t paramId = kTb303Pages[pageIdx].params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    // Parameter name
    tft->setCharColor(COLOR_YELLOW);
    tft->setCursorInPixel(x, nameY);
    if (paramId >= 0 && paramId < TB303_PARAM_COUNT) {
        const char *name = kTb303ParamNames[paramId];
        int len = (int) strlen(name);
        if (len > width) len = width;
        for (int i = 0; i < len; ++i) tft->print(name[i]);
        for (int i = len; i < width; ++i) tft->print(' ');
    } else {
        for (int i = 0; i < width; ++i) tft->print(' ');
    }

    // Parameter value (yellow or red when edited, matching V2 EditorTb303)
    tft->setCharColor(changed ? COLOR_RED : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId >= 0 && paramId < TB303_PARAM_COUNT) {
        float val = tb303GetParam(timbre, paramId);
        const char *str = 0;
        switch (paramId) {
        case TB303_WAVEFORM:
            str = (val >= 0.5f) ? "Sqr  " : "Saw  ";
            break;
        case TB303_DEVIL:
            str = (val >= 0.5f) ? "On   " : "Off  ";
            break;
        case TB303_DRIVE_MODEL:
            str = (val >= 0.5f) ? "RAT  " : "Soft ";
            break;
        case TB303_OVERSAMPLING:
            str = (val < -1.5f) ? "/4   " : ((val < -0.5f) ? "/2   " : ((val < 0.5f) ? "Off  " : (val < 1.5f ? "2x   " : "4x   ")));
            break;
        default:
            break;
        }
        if (str != 0) {
            tft->print(str);
        } else {
            int iv = (int) (val * 100.0f + 0.5f);
            tft->print(iv);
            int digits = 1;
            for (int v = iv; v >= 10; v /= 10) ++digits;
            for (int i = digits; i < 5; ++i) tft->print(' ');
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
        // V2 Title screen: Yellow header + AcidLogo (70x70) + live oscillo + "303" badge + 303/Arp/FX buttons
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
            drawTb303Button(tft, kTb303RootLabels[btn], (uint8_t) btn, false, true, kTb303RootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            tft->drawLogoAt(&acidLogo, (240 - acidLogo.width) / 2, 55);
            break;
        case 11:
            drawTb303Badge(tft);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    } else {
        // V2 303 parameter editor (4 pages: 303 / DEVIL / DRIVE / GLOBAL)
        uint8_t pg = (tb303CurPage < 4u) ? tb303CurPage : 0u;
        switch (refreshStatus) {
        case 21:
            tft->pauseRefresh();
            tft->clear();
            drawTb303Header(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            drawTb303Badge(tft);
            break;
        case 20:
            tft->pauseRefresh();
            tft->fillArea(0, 21, 240, 134, COLOR_BLACK);
            tft->fillArea(0, 270, 240, 50, COLOR_BLACK);
            drawTb303Header(tft, synthState, timbre);
            tft->fillArea(0, 26, 240, 21, COLOR_YELLOW);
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
            if (btn < 4) {
                drawTb303Button(tft, kTb303Pages[btn].label, (uint8_t) btn, (btn == (int) pg), false, true);
            } else {
                drawTb303Button(tft, "", (uint8_t) btn, false, false, false);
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

void tb303EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (encoder6 < 0 || encoder6 >= 6) return;
    if (synthState->fullState.mainPage != 0) return;

    uint8_t pg = (tb303CurPage < 4u) ? tb303CurPage : 0u;
    int8_t paramId = kTb303Pages[pg].params[encoder6];
    if (paramId < 0 || paramId >= TB303_PARAM_COUNT) return;

    float cur = tb303GetParam(timbre, paramId);
    float step = 0.02f;
    float minVal = 0.0f;
    float maxVal = 1.0f;
    switch (paramId) {
    case TB303_WAVEFORM:
    case TB303_DEVIL:
    case TB303_DRIVE_MODEL:
        step = 1.0f;
        break;
    case TB303_OVERSAMPLING:
        step = 1.0f;
        minVal = -2.0f;
        maxVal = 2.0f;
        break;
    default:
        break;
    }

    float next = cur + (float) ticks * step;
    if (next < minVal) next = minVal;
    if (next > maxVal) next = maxVal;
    if (next != cur) {
        tb303SetParam(timbre, paramId, next);
        drawTb303Cell(tft, timbre, (int) pg, encoder6, true);
    }
}

void tb303EditorButton(SynthState *synthState, int timbre, int button) {
    int mainPage = synthState->fullState.mainPage;

    if (mainPage == -1) {
        if (button == BUTTON_PFM3_1) {
            synthState->fullState.mainPage = 0; // 303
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
        tb303AllNotesOff(timbre);
        synthState->fullState.mainPage = -1;
        synthState->propagateNewPfm3Page();
        return;
    }

    if (mainPage == 0 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_4) {
        tb303CurPage = (uint8_t) (button - BUTTON_PFM3_1);
        synthState->propagateNewPfm3Page();
    }
}

void tb303EditorButtonLong(SynthState *synthState, int timbre, int button) {
    (void) synthState;
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_4) return;
    // Live acid audition: C2, G2, C3, D#2 with accent (>= 100)
    static const uint8_t kAuditionNotes[4] = { 36u, 43u, 48u, 39u };
    uint8_t note = kAuditionNotes[button - BUTTON_PFM3_1];
    tb303NoteOn(timbre, note, 115u);
    tb303NoteOff(timbre, note);
}
