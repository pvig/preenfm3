/*
 * FMDisplaySyrinx.cpp — Bioacoustic Forest/Cyan editor for the Syrinx birdsong engine (SYR).
 * All UI state lives in .ram_d3 (0 bytes DTCMRAM, 0 bytes RAM_D2B).
 */
#include "FMDisplaySyrinx.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "SyrinxTimbre.h"

static const char *const kVoiceParamLabels[SYRINX_VP_COUNT] = {
    "Tune", "Gestur", "Pulse", "Feral", "Throat", "CavQ",
    "Breath", "FmRat", "FmDep", "Decay", "Pan", "Level"
};

static const char *const kGlobalParamLabels[8] = {
    "Scale", "Width", "Slew", "Mode", "Arch", "Drive", "Level", "Preset"
};

static const char *const kModeNames[2] = { "Kit", "Harm" };
static const char *const kPresetNames[SYRINX_NUM_PRESETS] = {
    "Lab", "Abyss", "Choir", "Starl"
};

struct SyrinxPageDef {
    const char *title;
    int16_t     params[6];
    uint8_t     auditionNote;
};

struct SyrinxBtnDef {
    const char          *label;
    uint8_t              numPages;
    const SyrinxPageDef *pages;
};

static constexpr int syrVp(int arch, int vp) {
    return arch * SYRINX_VP_COUNT + vp;
}

#define SYR_PHRASE_PARAMS(a) \
    { (int16_t)syrVp(a, SYRINX_VP_TUNE),   (int16_t)syrVp(a, SYRINX_VP_CONTOUR), \
      (int16_t)syrVp(a, SYRINX_VP_TRILL),  (int16_t)syrVp(a, SYRINX_VP_ROUGH), \
      (int16_t)syrVp(a, SYRINX_VP_PHRASE), (int16_t)syrVp(a, SYRINX_VP_GAP) }

#define SYR_TONE_PARAMS(a) \
    { (int16_t)syrVp(a, SYRINX_VP_BREATH),   (int16_t)syrVp(a, SYRINX_VP_FM_RATIO), \
      (int16_t)syrVp(a, SYRINX_VP_FM_DEPTH), (int16_t)syrVp(a, SYRINX_VP_DECAY), \
      (int16_t)syrVp(a, SYRINX_VP_PAN),      (int16_t)syrVp(a, SYRINX_VP_LEVEL) }

static const SyrinxPageDef kPagesSubWhl[4] = {
    { "GRW Cavity",  SYR_PHRASE_PARAMS(SYRINX_ARCH_GRW), 36 },
    { "GRW Tone",    SYR_TONE_PARAMS(SYRINX_ARCH_GRW),   36 },
    { "WHL Cavity",  SYR_PHRASE_PARAMS(SYRINX_ARCH_WHL), 37 },
    { "WHL Tone",    SYR_TONE_PARAMS(SYRINX_ARCH_WHL),   37 }
};
static const SyrinxPageDef kPagesVoxCrw[4] = {
    { "VOX Cavity",  SYR_PHRASE_PARAMS(SYRINX_ARCH_VOX), 38 },
    { "VOX Tone",    SYR_TONE_PARAMS(SYRINX_ARCH_VOX),   38 },
    { "CRW Cavity",  SYR_PHRASE_PARAMS(SYRINX_ARCH_CRW), 39 },
    { "CRW Tone",    SYR_TONE_PARAMS(SYRINX_ARCH_CRW),   39 }
};
static const SyrinxPageDef kPagesMrl[2] = {
    { "MRL Cavity",  SYR_PHRASE_PARAMS(SYRINX_ARCH_MRL), 40 },
    { "MRL Tone",    SYR_TONE_PARAMS(SYRINX_ARCH_MRL),   40 }
};
static const SyrinxPageDef kPagesGul[2] = {
    { "GUL Cavity",  SYR_PHRASE_PARAMS(SYRINX_ARCH_GUL), 41 },
    { "GUL Tone",    SYR_TONE_PARAMS(SYRINX_ARCH_GUL),   41 }
};
static const SyrinxPageDef kPagesIns[2] = {
    { "INS Sonar",   SYR_PHRASE_PARAMS(SYRINX_ARCH_INS), 42 },
    { "INS Tone",    SYR_TONE_PARAMS(SYRINX_ARCH_INS),   42 }
};
static const SyrinxPageDef kPagesStr[2] = {
    { "STR Bicameral", SYR_PHRASE_PARAMS(SYRINX_ARCH_STR), 43 },
    { "STR Tone/Mix",  SYR_TONE_PARAMS(SYRINX_ARCH_STR),   43 }
};

static const SyrinxPageDef kPageGlobal = {
    "Syrinx Global & Mode",
    { SYRINX_GP_PITCH, SYRINX_GP_WIDTH, SYRINX_GP_SLEW,
      SYRINX_GP_HARMONIC, SYRINX_GP_ARCH_SEL, SYRINX_GP_KIT_LEVEL },
    43
};

static const SyrinxPageDef kPageKit = {
    "Syrinx Kit & Drive",
    { SYRINX_GP_DRIVE, SYRINX_GP_PRESET_ID, SYRINX_GP_PITCH,
      SYRINX_GP_WIDTH, SYRINX_GP_HARMONIC, SYRINX_GP_KIT_LEVEL },
    43
};

static const SyrinxBtnDef kBirdsBtns[6] = {
    { "Grw/Wh", 4, kPagesSubWhl },
    { "Vox/Cr", 4, kPagesVoxCrw },
    { "Merle",  2, kPagesMrl    },
    { "Gull",   2, kPagesGul    },
    { "Insect", 2, kPagesIns    },
    { "Starl",  2, kPagesStr    }
};

static const char *const kRootLabels[6] = {
    "Voices", "Glob", "Kit", "Arp/FX", "", ""
};

static uint8_t syrCurBtn __attribute__((section(".ram_d3"))) = 0u;
static uint8_t syrSubPage[6] __attribute__((section(".ram_d3"))) = { 0, 0, 0, 0, 0, 0 };

static const SyrinxPageDef& currentPage(int mainPage) {
    if (mainPage == 1) return kPageGlobal;
    if (mainPage == 2) return kPageKit;
    uint8_t b = (syrCurBtn < 6u) ? syrCurBtn : 0u;
    uint8_t s = (syrSubPage[b] < kBirdsBtns[b].numPages) ? syrSubPage[b] : 0u;
    return kBirdsBtns[b].pages[s];
}

static const char* getParamLabel(int paramId) {
    if (paramId < 0 || paramId >= SYRINX_PARAM_COUNT) return "";
    if (paramId < SYRINX_GLOBAL_BASE) {
        return kVoiceParamLabels[paramId % SYRINX_VP_COUNT];
    }
    return kGlobalParamLabels[paramId - SYRINX_GLOBAL_BASE];
}

static int getParamMax(int paramId) {
    switch (paramId) {
    case SYRINX_GP_HARMONIC:  return 1;
    case SYRINX_GP_ARCH_SEL:  return SYRINX_NUM_VOICES - 1;
    case SYRINX_GP_PRESET_ID: return SYRINX_NUM_PRESETS - 1;
    default:                  return 127;
    }
}

static bool isBipolarParam(int paramId) {
    if (paramId == SYRINX_GP_PITCH) return true;
    if (paramId >= 0 && paramId < SYRINX_GLOBAL_BASE) {
        int vp = paramId % SYRINX_VP_COUNT;
        return (vp == SYRINX_VP_TUNE || vp == SYRINX_VP_CONTOUR || vp == SYRINX_VP_PAN);
    }
    return false;
}

static void drawSyrButton(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
                          uint8_t numberOfStates, uint8_t activeState, bool enabled) {
    const uint8_t buttonWidth = 76;
    uint8_t x = (uint8_t) ((buttonNumber % 3) * 80 + 40);
    uint16_t y = (uint16_t) (270 + (buttonNumber > 2 ? 29 : 0));
    int left = x - buttonWidth / 2;

    if (!enabled || label[0] == '\0') {
        tft->fillArea(left, y, buttonWidth, 21, COLOR_BLACK);
        return;
    }

    bool isMenu = (numberOfStates == 0);
    TFT_COLOR bg = (activeState > 0 || isMenu) ? COLOR_DARK_GREEN : COLOR_DARK_GRAY;
    TFT_COLOR fg = (activeState > 0 || isMenu) ? COLOR_CYAN : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    if (activeState > 0 && numberOfStates > 0) {
        if (numberOfStates == 1) {
            tft->fillArea(left, y + 19, buttonWidth, 2, COLOR_LIGHT_GREEN);
        } else {
            int segW = buttonWidth / numberOfStates;
            for (uint8_t s = 0; s < numberOfStates; ++s) {
                int sx = left + s * segW;
                int sw = (s == numberOfStates - 1) ? (left + buttonWidth - sx) : segW;
                tft->fillArea(sx, y + 19, sw, 2, (activeState == s + 1) ? COLOR_LIGHT_GREEN : COLOR_BLACK);
            }
        }
    } else if (numberOfStates > 0) {
        tft->fillArea(left, y + 20, buttonWidth, 1, COLOR_LIGHT_GREEN);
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

static void drawSyrHeader(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->fillArea(0, 0, 240, 21, COLOR_DARK_GREEN);
    tft->fillArea(0, 20, 240, 1, COLOR_LIGHT_GREEN);
    tft->setCharBackgroundColor(COLOR_DARK_GREEN);
    tft->setCharColor(COLOR_CYAN);
    tft->setCursorInPixel(4, 1);
    tft->print(timbre + 1);
    tft->print(":SYR ");
    if (synthState != 0 && synthState->params != 0) {
        const char *name = synthState->params->presetName;
        for (int i = 0; i < 12 && name[i] != '\0'; ++i) {
            tft->print(name[i]);
        }
    }
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawSyrBadge(FirmwareTftDisplay *tft) {
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GREEN);
    tft->setCursorInPixel(180, 192);
    tft->print("SYR");
    tft->fillArea(174, 214, 48, 2, COLOR_CYAN);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(172, 222);
    tft->printSmallChars("Bioac.");
}

static void printPaddedStr(FirmwareTftDisplay *tft, const char *s, int width) {
    int len = (int) strlen(s);
    if (len > width) len = width;
    for (int i = 0; i < len; ++i) tft->print(s[i]);
    for (int i = len; i < width; ++i) tft->print(' ');
}

static void drawSyrCell(FirmwareTftDisplay *tft, int timbre, const SyrinxPageDef &pg, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 84, 168 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;
    int width = 6;

    int paramId = pg.params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCharColor(COLOR_LIGHT_GREEN);
    tft->setCursorInPixel(x, nameY);
    printPaddedStr(tft, getParamLabel(paramId), width);

    tft->setCharColor(changed ? COLOR_YELLOW : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId < 0 || paramId >= SYRINX_PARAM_COUNT) {
        tft->print("      ");
        return;
    }

    int val = (int) syrinxGetParam(timbre, paramId);
    if (paramId == SYRINX_GP_HARMONIC) {
        printPaddedStr(tft, kModeNames[val ? 1 : 0], width);
    } else if (paramId == SYRINX_GP_ARCH_SEL) {
        printPaddedStr(tft, syrinxGetArchetypeName(val), width);
    } else if (paramId == SYRINX_GP_PRESET_ID) {
        printPaddedStr(tft, kPresetNames[val % SYRINX_NUM_PRESETS], width);
    } else if (isBipolarParam(paramId)) {
        int signedVal = val - 64;
        int chars = 0;
        if (signedVal > 0) {
            tft->print('+');
            ++chars;
        } else if (signedVal < 0) {
            tft->print('-');
            ++chars;
            signedVal = -signedVal;
        }
        tft->print(signedVal);
        ++chars;
        for (int v = signedVal; v >= 10; v /= 10) ++chars;
        for (int i = chars; i < width; ++i) tft->print(' ');
    } else {
        tft->print(val);
        int digits = 1;
        for (int v = val; v >= 10; v /= 10) ++digits;
        for (int i = digits; i < width; ++i) tft->print(' ');
    }
}

void syrinxEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
    int mainPage = synthState->fullState.mainPage;
    if (mainPage != -1 && mainPage != 0 && mainPage != 1 && mainPage != 2) {
        mainPage = -1;
        synthState->fullState.mainPage = -1;
    }

    if (mainPage == -1) {
        switch (refreshStatus) {
        case 21:
        case 20:
            tft->pauseRefresh();
            tft->clear();
            drawSyrHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawSyrButton(tft, kRootLabels[btn], (uint8_t) btn, 0, 0, kRootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            tft->fillArea(20, 60, 200, 48, COLOR_DARK_GREEN);
            tft->fillArea(20, 106, 200, 2, COLOR_LIGHT_GREEN);
            tft->setCharBackgroundColor(COLOR_DARK_GREEN);
            tft->setCharColor(COLOR_CYAN);
            tft->setCursorInPixel(44, 68);
            tft->print("S Y R I N X");
            tft->setCharColor(COLOR_WHITE);
            tft->setCursorInPixel(34, 90);
            tft->printSmallChars("Bioacoustic & Starling");
            tft->setCharBackgroundColor(COLOR_BLACK);
            break;
        case 11:
            drawSyrBadge(tft);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    } else {
        const SyrinxPageDef &pg = currentPage(mainPage);
        switch (refreshStatus) {
        case 21:
            tft->pauseRefresh();
            tft->clear();
            drawSyrHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            drawSyrBadge(tft);
            break;
        case 20:
            tft->pauseRefresh();
            tft->fillArea(0, 21, 240, 134, COLOR_BLACK);
            tft->fillArea(0, 270, 240, 50, COLOR_BLACK);
            drawSyrHeader(tft, synthState, timbre);
            tft->fillArea(0, 26, 240, 21, COLOR_DARK_GREEN);
            tft->fillArea(0, 46, 240, 1, COLOR_LIGHT_GREEN);
            tft->setCharBackgroundColor(COLOR_DARK_GREEN);
            tft->setCharColor(COLOR_WHITE);
            tft->setCursorInPixel(4, 27);
            tft->print(pg.title);
            tft->setCharBackgroundColor(COLOR_BLACK);
            break;
        case 18:
        case 17:
        case 16:
        case 15:
        case 14:
        case 13: {
            int btn = 18 - refreshStatus;
            if (mainPage == 0) {
                uint8_t numPages = kBirdsBtns[btn].numPages;
                uint8_t curSub = (syrSubPage[btn] < numPages) ? syrSubPage[btn] : 0u;
                bool isSelected = (btn == (int) syrCurBtn);
                drawSyrButton(tft, kBirdsBtns[btn].label, (uint8_t) btn,
                              numPages, isSelected ? (uint8_t) (curSub + 1u) : 0u, true);
            } else {
                const char *lbl = (btn == 0) ? "Voices" : ((btn == 1) ? "Glob" : ((btn == 2) ? "Kit" : ""));
                bool active = (btn == mainPage);
                drawSyrButton(tft, lbl, (uint8_t) btn, (btn <= 2) ? 1u : 0u, active ? 1u : 0u, btn <= 2);
            }
            break;
        }
        case 12:
            drawSyrCell(tft, timbre, pg, 0, false);
            drawSyrCell(tft, timbre, pg, 1, false);
            drawSyrCell(tft, timbre, pg, 2, false);
            break;
        case 11:
            drawSyrCell(tft, timbre, pg, 3, false);
            drawSyrCell(tft, timbre, pg, 4, false);
            drawSyrCell(tft, timbre, pg, 5, false);
            drawSyrBadge(tft);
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

void syrinxEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (encoder6 < 0 || encoder6 >= 6 || ticks == 0) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage != 0 && mainPage != 1 && mainPage != 2) return;

    const SyrinxPageDef &pg = currentPage(mainPage);
    int paramId = pg.params[encoder6];
    if (paramId < 0 || paramId >= SYRINX_PARAM_COUNT) return;

    int maxVal = getParamMax(paramId);
    int absTicks = (ticks < 0) ? -ticks : ticks;
    int step = (maxVal <= 10 || absTicks == 1) ? 1 : 2;
    int cur = (int) syrinxGetParam(timbre, paramId);
    int next = cur + ticks * step;
    if (next < 0) next = 0;
    if (next > maxVal) next = maxVal;
    if (next != cur) {
        syrinxSetParam(timbre, paramId, (uint8_t) next);
        if (paramId == SYRINX_GP_PRESET_ID) {
            for (int i = 0; i < 6; ++i) {
                drawSyrCell(tft, timbre, pg, i, i == encoder6);
            }
        } else {
            drawSyrCell(tft, timbre, pg, encoder6, true);
        }
    }
}

void syrinxEditorButton(SynthState *synthState, int timbre, int button) {
    (void) timbre;
    int mainPage = synthState->fullState.mainPage;

    if (mainPage == -1) {
        if (button == BUTTON_PFM3_1) {
            synthState->fullState.mainPage = 0;
        } else if (button == BUTTON_PFM3_2) {
            synthState->fullState.mainPage = 1;
        } else if (button == BUTTON_PFM3_3) {
            synthState->fullState.mainPage = 2;
        } else if (button == BUTTON_PFM3_4) {
            synthState->fullState.mainPage = 4;
            synthState->fullState.editPage = 0;
        } else {
            return;
        }
        synthState->propagateNewPfm3Page();
        return;
    }

    if (button == BUTTON_PFM3_EDIT || button == BUTTON_PFM3_MENU) {
        synthState->fullState.mainPage = -1;
        synthState->propagateNewPfm3Page();
        return;
    }

    if (mainPage == 0 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_6) {
        uint8_t b = (uint8_t) (button - BUTTON_PFM3_1);
        if (syrCurBtn == b) {
            syrSubPage[b] = (uint8_t) ((syrSubPage[b] + 1u) % kBirdsBtns[b].numPages);
        } else {
            syrCurBtn = b;
        }
        synthState->propagateNewPfm3Page();
    } else if ((mainPage == 1 || mainPage == 2) && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_3) {
        synthState->fullState.mainPage = button - BUTTON_PFM3_1;
        synthState->propagateNewPfm3Page();
    }
}

void syrinxEditorButtonLong(SynthState *synthState, int timbre, int button) {
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_6) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == 0) {
        uint8_t b = (uint8_t) (button - BUTTON_PFM3_1);
        uint8_t s = (syrSubPage[b] < kBirdsBtns[b].numPages) ? syrSubPage[b] : 0u;
        uint8_t note = kBirdsBtns[b].pages[s].auditionNote;
        if (note > 0u) {
            syrinxNoteOn(timbre, note, 115u);
        }
    } else if (mainPage == 1 || mainPage == 2) {
        static const uint8_t kAudNotes[3] = { 36, 38, 43 };
        int idx = button - BUTTON_PFM3_1;
        if (idx >= 0 && idx < 3) {
            syrinxNoteOn(timbre, kAudNotes[idx], 115u);
        }
    }
}
