/*
 * FMDisplayOrg.cpp — Warm Amber/Earth editor for the 8-piece Acoustic/Modal Percussion Kit (ORG).
 * All UI state lives in .ram_d3 (0 bytes DTCMRAM).
 */
#include "FMDisplayOrg.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "OrgTimbre.h"

static const char *const kLfoDestNames[5] = { "Tune", "Rate", "Damp", "Cut", "All" };

static const char *const kVoiceParamLabels[ORG_VP_COUNT] = {
    "Tune", "Rate", "Human", "Length", "Curve", "Malet",
    "Damp", "Spread", "Body", "Tone", "Pan", "Level"
};

static const char *const kGlobalParamLabels[11] = {
    "Drive", "Width", "Human",
    "Rate", "Depth", "Dest",
    "Slew", "Level", "Kit",
    "Cut", "Reso"
};

struct OrgPageDef {
    const char *title;
    int16_t     params[6];
    uint8_t     auditionNote;
};

struct OrgBtnDef {
    const char       *label;
    uint8_t           numPages;
    const OrgPageDef *pages;
};

#define ORG_EXC_PARAMS(v) \
    { (int16_t)orgVoiceParamId(v, ORG_VP_TUNE),   (int16_t)orgVoiceParamId(v, ORG_VP_RATE), \
      (int16_t)orgVoiceParamId(v, ORG_VP_HUMAN),  (int16_t)orgVoiceParamId(v, ORG_VP_LENGTH), \
      (int16_t)orgVoiceParamId(v, ORG_VP_CURVE),  (int16_t)orgVoiceParamId(v, ORG_VP_SYLRATE) }

#define ORG_RESO_PARAMS(v) \
    { (int16_t)orgVoiceParamId(v, ORG_VP_DAMP),   (int16_t)orgVoiceParamId(v, ORG_VP_SPREAD), \
      (int16_t)orgVoiceParamId(v, ORG_VP_BODY),   (int16_t)orgVoiceParamId(v, ORG_VP_TONE), \
      (int16_t)orgVoiceParamId(v, ORG_VP_PAN),    (int16_t)orgVoiceParamId(v, ORG_VP_LEVEL) }

static const OrgPageDef kPagesKick[2] = {
    { "Kick Strike", ORG_EXC_PARAMS(ORG_VOICE_KICK),  36 },
    { "Kick Modal",  ORG_RESO_PARAMS(ORG_VOICE_KICK), 36 }
};
static const OrgPageDef kPagesHand[4] = {
    { "Wood/Clap",    ORG_EXC_PARAMS(ORG_VOICE_WOOD),  38 },
    { "Wood Modal",   ORG_RESO_PARAMS(ORG_VOICE_WOOD), 38 },
    { "Tabla Strike", ORG_EXC_PARAMS(ORG_VOICE_TABLA), 37 },
    { "Tabla Modal",  ORG_RESO_PARAMS(ORG_VOICE_TABLA),37 }
};
static const OrgPageDef kPagesTuned[4] = {
    { "LogDr Strike", ORG_EXC_PARAMS(ORG_VOICE_LOGDR), 43 },
    { "LogDr Modal",  ORG_RESO_PARAMS(ORG_VOICE_LOGDR),43 },
    { "Bongo/Guiro",  ORG_EXC_PARAMS(ORG_VOICE_BONGO), 48 },
    { "Bongo Modal",  ORG_RESO_PARAMS(ORG_VOICE_BONGO),48 }
};
static const OrgPageDef kPagesShakr[2] = {
    { "Shakr Grain",  ORG_EXC_PARAMS(ORG_VOICE_SHAKR), 42 },
    { "Shakr Modal",  ORG_RESO_PARAMS(ORG_VOICE_SHAKR),42 }
};
static const OrgPageDef kPagesTamb[2] = {
    { "Tamb Strike",  ORG_EXC_PARAMS(ORG_VOICE_TAMB),  46 },
    { "Tamb Modal",   ORG_RESO_PARAMS(ORG_VOICE_TAMB), 46 }
};
static const OrgPageDef kPagesBells[2] = {
    { "Bells Strike", ORG_EXC_PARAMS(ORG_VOICE_BELLS), 51 },
    { "Bells Modal",  ORG_RESO_PARAMS(ORG_VOICE_BELLS),51 }
};

static const OrgPageDef kPageMod = {
    "Organic LFO & Human",
    { ORG_GP_LFO_RATE, ORG_GP_LFO_DEPTH, ORG_GP_LFO_DEST,
      ORG_GP_SWARM, ORG_GP_SLEW, ORG_GP_KIT_LEVEL },
    36
};

static const OrgPageDef kPageKit = {
    "Kit Filter & Drive",
    { ORG_GP_CUTOFF, ORG_GP_RESO, ORG_GP_DRIVE,
      ORG_GP_WIDTH, ORG_GP_KIT_LEVEL, ORG_GP_PRESET_ID },
    36
};

static const OrgBtnDef kPartsBtns[6] = {
    { "Kick",  2, kPagesKick  },
    { "Hand",  4, kPagesHand  },
    { "Tuned", 4, kPagesTuned },
    { "Shakr", 2, kPagesShakr },
    { "Tamb",  2, kPagesTamb  },
    { "Bells", 2, kPagesBells }
};

static const char *const kRootLabels[6] = {
    "Parts", "Mod", "Kit", "Arp/FX", "", ""
};

static uint8_t orgCurBtn __attribute__((section(".ram_d3"))) = 0u;
static uint8_t orgSubPage[6] __attribute__((section(".ram_d3"))) = { 0, 0, 0, 0, 0, 0 };

static const OrgPageDef& currentPage(int mainPage) {
    if (mainPage == 1) return kPageMod;
    if (mainPage == 2) return kPageKit;
    uint8_t b = (orgCurBtn < 6u) ? orgCurBtn : 0u;
    uint8_t s = (orgSubPage[b] < kPartsBtns[b].numPages) ? orgSubPage[b] : 0u;
    return kPartsBtns[b].pages[s];
}

static const char* getParamLabel(int paramId) {
    if (paramId < 0 || paramId >= ORG_PARAM_COUNT) return "";
    if (paramId < ORG_GLOBAL_BASE) {
        int v  = paramId / ORG_VP_COUNT;
        int vp = paramId % ORG_VP_COUNT;
        uint8_t fam = orgGetVoiceFamily(v);
        if (vp == ORG_VP_RATE) {
            if (v == ORG_VOICE_WOOD)     return "Clap";
            if (fam == ORG_FAM_MEMBRANE) return "Sweep";
            if (fam == ORG_FAM_CYMBAL)   return "Shake";
            return "Rate";
        }
        if (vp == ORG_VP_SYLRATE) {
            if (fam == ORG_FAM_SHAKER) return "Grit";
            if (fam == ORG_FAM_CYMBAL) return "Bnce";
            return "Malet";
        }
        if (vp == ORG_VP_BODY && fam == ORG_FAM_SHAKER) {
            return "Air";
        }
        return kVoiceParamLabels[vp];
    }
    return kGlobalParamLabels[paramId - ORG_GLOBAL_BASE];
}

static int getParamMax(int paramId) {
    switch (paramId) {
    case ORG_GP_LFO_DEST:  return ORG_LFO_ALL;
    case ORG_GP_PRESET_ID: return ORG_NUM_PRESETS - 1;
    default:               return 127;
    }
}

static bool isBipolarParam(int paramId) {
    if (paramId == ORG_GP_CUTOFF) return true;
    if (paramId >= 0 && paramId < ORG_GLOBAL_BASE) {
        int vp = paramId % ORG_VP_COUNT;
        return (vp == ORG_VP_TUNE || vp == ORG_VP_CURVE || vp == ORG_VP_SPREAD
             || vp == ORG_VP_TONE || vp == ORG_VP_PAN);
    }
    return false;
}

static void drawOrgButton(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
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
    TFT_COLOR bg = (activeState > 0 || isMenu) ? COLOR_DARK_YELLOW : COLOR_DARK_GRAY;
    TFT_COLOR fg = (activeState > 0 || isMenu) ? COLOR_GOLD : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    if (activeState > 0 && numberOfStates > 0) {
        if (numberOfStates == 1) {
            tft->fillArea(left, y + 19, buttonWidth, 2, COLOR_ORANGE);
        } else {
            int segW = buttonWidth / numberOfStates;
            for (uint8_t s = 0; s < numberOfStates; ++s) {
                int sx = left + s * segW;
                int sw = (s == numberOfStates - 1) ? (left + buttonWidth - sx) : segW;
                tft->fillArea(sx, y + 19, sw, 2, (activeState == s + 1) ? COLOR_ORANGE : COLOR_BLACK);
            }
        }
    } else if (numberOfStates > 0) {
        tft->fillArea(left, y + 20, buttonWidth, 1, COLOR_ORANGE);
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

static void drawOrgHeader(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->fillArea(0, 0, 240, 21, COLOR_DARK_YELLOW);
    tft->fillArea(0, 20, 240, 1, COLOR_ORANGE);
    tft->setCharBackgroundColor(COLOR_DARK_YELLOW);
    tft->setCharColor(COLOR_GOLD);
    tft->setCursorInPixel(4, 1);
    tft->print(timbre + 1);
    tft->print(":ORG ");
    if (synthState != 0 && synthState->params != 0) {
        const char *name = synthState->params->presetName;
        for (int i = 0; i < 12 && name[i] != '\0'; ++i) {
            tft->print(name[i]);
        }
    }
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawOrgBadge(FirmwareTftDisplay *tft) {
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_ORANGE);
    tft->setCursorInPixel(180, 192);
    tft->print("ORG");
    tft->fillArea(174, 214, 48, 2, COLOR_ORANGE);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(174, 222);
    tft->printSmallChars("Modal");
}

static void printPaddedStr(FirmwareTftDisplay *tft, const char *s, int width) {
    int len = (int) strlen(s);
    if (len > width) len = width;
    for (int i = 0; i < len; ++i) tft->print(s[i]);
    for (int i = len; i < width; ++i) tft->print(' ');
}

static void drawOrgCell(FirmwareTftDisplay *tft, int timbre, const OrgPageDef &pg, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 84, 168 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;
    int width = 6;

    int paramId = pg.params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCharColor(COLOR_ORANGE);
    tft->setCursorInPixel(x, nameY);
    printPaddedStr(tft, getParamLabel(paramId), width);

    tft->setCharColor(changed ? COLOR_YELLOW : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId < 0 || paramId >= ORG_PARAM_COUNT) {
        tft->print("      ");
        return;
    }

    int val = (int) orgGetParam(timbre, paramId);
    if (paramId == ORG_GP_LFO_DEST) {
        printPaddedStr(tft, kLfoDestNames[(val <= ORG_LFO_ALL) ? val : 0], width);
    } else if (paramId == ORG_GP_PRESET_ID) {
        printPaddedStr(tft, orgGetPresetName(val), width);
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

void orgEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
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
            drawOrgHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawOrgButton(tft, kRootLabels[btn], (uint8_t) btn, 0, 0, kRootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            tft->fillArea(20, 60, 200, 48, COLOR_DARK_YELLOW);
            tft->fillArea(20, 106, 200, 2, COLOR_ORANGE);
            tft->setCharBackgroundColor(COLOR_DARK_YELLOW);
            tft->setCharColor(COLOR_GOLD);
            tft->setCursorInPixel(34, 68);
            tft->print("O R G A N I C");
            tft->setCharColor(COLOR_WHITE);
            tft->setCursorInPixel(34, 90);
            tft->printSmallChars("Acoustic & Modal Perc");
            tft->setCharBackgroundColor(COLOR_BLACK);
            break;
        case 11:
            drawOrgBadge(tft);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    } else {
        const OrgPageDef &pg = currentPage(mainPage);
        switch (refreshStatus) {
        case 21:
            tft->pauseRefresh();
            tft->clear();
            drawOrgHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            drawOrgBadge(tft);
            break;
        case 20:
            tft->pauseRefresh();
            tft->fillArea(0, 21, 240, 134, COLOR_BLACK);
            tft->fillArea(0, 270, 240, 50, COLOR_BLACK);
            drawOrgHeader(tft, synthState, timbre);
            tft->fillArea(0, 26, 240, 21, COLOR_DARK_YELLOW);
            tft->fillArea(0, 46, 240, 1, COLOR_ORANGE);
            tft->setCharBackgroundColor(COLOR_DARK_YELLOW);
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
                uint8_t numPages = kPartsBtns[btn].numPages;
                uint8_t curSub = (orgSubPage[btn] < numPages) ? orgSubPage[btn] : 0u;
                bool isSelected = (btn == (int) orgCurBtn);
                drawOrgButton(tft, kPartsBtns[btn].label, (uint8_t) btn,
                              numPages, isSelected ? (uint8_t) (curSub + 1u) : 0u, true);
            } else {
                const char *lbl = (btn == 0) ? "Parts" : ((btn == 1) ? "Mod" : ((btn == 2) ? "Kit" : ""));
                bool active = (btn == mainPage);
                drawOrgButton(tft, lbl, (uint8_t) btn, (btn <= 2) ? 1u : 0u, active ? 1u : 0u, btn <= 2);
            }
            break;
        }
        case 12:
            drawOrgCell(tft, timbre, pg, 0, false);
            drawOrgCell(tft, timbre, pg, 1, false);
            drawOrgCell(tft, timbre, pg, 2, false);
            break;
        case 11:
            drawOrgCell(tft, timbre, pg, 3, false);
            drawOrgCell(tft, timbre, pg, 4, false);
            drawOrgCell(tft, timbre, pg, 5, false);
            drawOrgBadge(tft);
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

void orgEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (encoder6 < 0 || encoder6 >= 6 || ticks == 0) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage != 0 && mainPage != 1 && mainPage != 2) return;

    const OrgPageDef &pg = currentPage(mainPage);
    int paramId = pg.params[encoder6];
    if (paramId < 0 || paramId >= ORG_PARAM_COUNT) return;

    int maxVal = getParamMax(paramId);
    int absTicks = (ticks < 0) ? -ticks : ticks;
    int step = (maxVal <= 10 || absTicks == 1) ? 1 : 2;
    int cur = (int) orgGetParam(timbre, paramId);
    int next = cur + ticks * step;
    if (next < 0) next = 0;
    if (next > maxVal) next = maxVal;
    if (next != cur) {
        orgSetParam(timbre, paramId, (uint8_t) next);
        if (paramId == ORG_GP_PRESET_ID) {
            for (int i = 0; i < 6; ++i) {
                drawOrgCell(tft, timbre, pg, i, i == encoder6);
            }
        } else {
            drawOrgCell(tft, timbre, pg, encoder6, true);
        }
    }
}

void orgEditorButton(SynthState *synthState, int timbre, int button) {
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
        if (orgCurBtn == b) {
            orgSubPage[b] = (uint8_t) ((orgSubPage[b] + 1u) % kPartsBtns[b].numPages);
        } else {
            orgCurBtn = b;
        }
        synthState->propagateNewPfm3Page();
    } else if ((mainPage == 1 || mainPage == 2) && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_3) {
        synthState->fullState.mainPage = button - BUTTON_PFM3_1;
        synthState->propagateNewPfm3Page();
    }
}

void orgEditorButtonLong(SynthState *synthState, int timbre, int button) {
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_6) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == 0) {
        uint8_t b = (uint8_t) (button - BUTTON_PFM3_1);
        uint8_t s = (orgSubPage[b] < kPartsBtns[b].numPages) ? orgSubPage[b] : 0u;
        uint8_t note = kPartsBtns[b].pages[s].auditionNote;
        if (note > 0u) {
            orgNoteOn(timbre, note, 115u);
        }
    } else if (mainPage == 1 || mainPage == 2) {
        static const uint8_t kAudNotes[3] = { 36, 38, 46 };
        int idx = button - BUTTON_PFM3_1;
        if (idx >= 0 && idx < 3) {
            orgNoteOn(timbre, kAudNotes[idx], 115u);
        }
    }
}
