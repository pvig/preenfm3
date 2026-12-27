/*
 * FMDisplayEfm.cpp — Cyan/Electric Blue editor for the 8-piece Liquid FM Drumkit (EFM).
 * All UI state lives in .ram_d3 (0 bytes DTCMRAM).
 */
#include "FMDisplayEfm.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "EfmTimbre.h"

static const char *const kPlayModeNames[3]  = { "Poly", "Tight", "Liqd" };
static const char *const kVoiceAlgoNames[4] = { "SinFM", "Holow", "Ring", "Fold" };
static const char *const kLfoDestNames[5]   = { "Pitch", "Ratio", "FM", "Cut", "All" };
static const char *const kLfoShapeNames[5]  = { "Sin", "Tri", "Drift", "Saw", "S&H" };

static const char *const kVoiceParamLabels[EFM_VP_COUNT] = {
    "Pitch", "Ratio", "FM", "Decay", "FMDec", "Algo",
    "Sweep", "SwpTm", "Glide", "Color", "Burst", "Tone", "Pan", "Level"
};

static const char *const kGlobalParamLabels[17] = {
    "Glide", "Mode", "Fold", "Decim", "Cut", "Reso", "BdAnc",
    "Rate", "Depth", "Dest", "Shape",
    "Drift", "Slew", "Level", "Kit",
    "NzMrp", "MtTun"
};

struct EfmPageDef {
    const char *title;
    int16_t     params[6];
    uint8_t     auditionNote;
};

struct EfmBtnDef {
    const char       *label;
    uint8_t           numPages;
    const EfmPageDef *pages;
};

#define EFM_CORE_PARAMS(v) \
    { (int16_t)efmVoiceParamId(v, EFM_VP_PITCH),  (int16_t)efmVoiceParamId(v, EFM_VP_RATIO), \
      (int16_t)efmVoiceParamId(v, EFM_VP_FM_AMT), (int16_t)efmVoiceParamId(v, EFM_VP_FM_DECAY), \
      (int16_t)efmVoiceParamId(v, EFM_VP_DECAY),  (int16_t)efmVoiceParamId(v, EFM_VP_ALGO) }

#define EFM_SLIDE_PARAMS(v) \
    { (int16_t)efmVoiceParamId(v, EFM_VP_SWEEP),  (int16_t)efmVoiceParamId(v, EFM_VP_SWEEP_TM), \
      (int16_t)efmVoiceParamId(v, EFM_VP_GLIDE),  (int16_t)efmVoiceParamId(v, EFM_VP_BURST), \
      (int16_t)efmVoiceParamId(v, EFM_VP_COLOR),  (int16_t)efmVoiceParamId(v, EFM_VP_LEVEL) }

#define EFM_MIX_PARAMS(v) \
    { (int16_t)efmVoiceParamId(v, EFM_VP_TONE),   (int16_t)efmVoiceParamId(v, EFM_VP_PAN), \
      (int16_t)efmVoiceParamId(v, EFM_VP_COLOR),  (int16_t)efmVoiceParamId(v, EFM_VP_FM_DECAY), \
      (int16_t)efmVoiceParamId(v, EFM_VP_DECAY),  (int16_t)efmVoiceParamId(v, EFM_VP_LEVEL) }

static const EfmPageDef kPagesBd[3] = {
    { "BD Core",  EFM_CORE_PARAMS(EFM_VOICE_BD),  36 },
    { "BD Slide", EFM_SLIDE_PARAMS(EFM_VOICE_BD), 36 },
    { "BD Mix",   EFM_MIX_PARAMS(EFM_VOICE_BD),   36 }
};
static const EfmPageDef kPagesSd[3] = {
    { "SD Core",  EFM_CORE_PARAMS(EFM_VOICE_SD),  38 },
    { "SD Slide", EFM_SLIDE_PARAMS(EFM_VOICE_SD), 38 },
    { "SD Mix",   EFM_MIX_PARAMS(EFM_VOICE_SD),   38 }
};
static const EfmPageDef kPagesRs[3] = {
    { "RS Core",  EFM_CORE_PARAMS(EFM_VOICE_RS),  37 },
    { "RS Slide", EFM_SLIDE_PARAMS(EFM_VOICE_RS), 37 },
    { "RS Mix",   EFM_MIX_PARAMS(EFM_VOICE_RS),   37 }
};
static const EfmPageDef kPagesToms[6] = {
    { "LT Core",  EFM_CORE_PARAMS(EFM_VOICE_LT),  43 },
    { "LT Slide", EFM_SLIDE_PARAMS(EFM_VOICE_LT), 43 },
    { "LT Mix",   EFM_MIX_PARAMS(EFM_VOICE_LT),   43 },
    { "HT Core",  EFM_CORE_PARAMS(EFM_VOICE_HT),  48 },
    { "HT Slide", EFM_SLIDE_PARAMS(EFM_VOICE_HT),  48 },
    { "HT Mix",   EFM_MIX_PARAMS(EFM_VOICE_HT),   48 }
};
static const EfmPageDef kPagesHats[6] = {
    { "CH Core",  EFM_CORE_PARAMS(EFM_VOICE_CH),  42 },
    { "CH Slide", EFM_SLIDE_PARAMS(EFM_VOICE_CH), 42 },
    { "CH Mix",   EFM_MIX_PARAMS(EFM_VOICE_CH),   42 },
    { "OH Core",  EFM_CORE_PARAMS(EFM_VOICE_OH),  46 },
    { "OH Slide", EFM_SLIDE_PARAMS(EFM_VOICE_OH), 46 },
    { "OH Mix",   EFM_MIX_PARAMS(EFM_VOICE_OH),   46 }
};
static const EfmPageDef kPagesCy[3] = {
    { "CY Core",  EFM_CORE_PARAMS(EFM_VOICE_CY),  49 },
    { "CY Slide", EFM_SLIDE_PARAMS(EFM_VOICE_CY), 49 },
    { "CY Mix",   EFM_MIX_PARAMS(EFM_VOICE_CY),   49 }
};

static const EfmPageDef kPageMod = {
    "Liquid Mod & LFO",
    { EFM_GP_LFO1_RATE, EFM_GP_LFO1_DEPTH, EFM_GP_LFO1_DEST,
      EFM_GP_LFO1_SHAPE, EFM_GP_DRIFT_AMT, EFM_GP_SLEW },
    36
};

static const EfmPageDef kPageKit[2] = {
    {
        "Kit Filter & Anchor",
        { EFM_GP_KIT_GLIDE, EFM_GP_PLAY_MODE, EFM_GP_CUTOFF,
          EFM_GP_RESO, EFM_GP_BD_PROT, EFM_GP_KIT_LEVEL },
        36
    },
    {
        "Kit Dirt & Metal",
        { EFM_GP_FOLD, EFM_GP_DECIM, EFM_GP_NOISE_MORPH,
          EFM_GP_METAL_TUNE, EFM_GP_KIT_LEVEL, EFM_GP_PRESET_ID },
        38
    }
};

static const EfmBtnDef kPartsBtns[6] = {
    { "BD",   3, kPagesBd   },
    { "SD",   3, kPagesSd   },
    { "RS",   3, kPagesRs   },
    { "Toms", 6, kPagesToms },
    { "Hats", 6, kPagesHats },
    { "CY",   3, kPagesCy   }
};

static const char *const kRootLabels[6] = {
    "Parts", "Mod", "Kit", "Arp/FX", "", ""
};

static uint8_t efmCurBtn __attribute__((section(".ram_d3"))) = 0u;
static uint8_t efmSubPage[6] __attribute__((section(".ram_d3"))) = { 0, 0, 0, 0, 0, 0 };
static uint8_t efmKitSub __attribute__((section(".ram_d3"))) = 0u;

static const EfmPageDef& currentPage(int mainPage) {
    if (mainPage == 1) return kPageMod;
    if (mainPage == 2) return kPageKit[efmKitSub & 1u];
    uint8_t b = (efmCurBtn < 6u) ? efmCurBtn : 0u;
    uint8_t s = (efmSubPage[b] < kPartsBtns[b].numPages) ? efmSubPage[b] : 0u;
    return kPartsBtns[b].pages[s];
}

static const char* getParamLabel(int paramId) {
    if (paramId < 0 || paramId >= EFM_PARAM_COUNT) return "";
    if (paramId < EFM_GLOBAL_BASE) {
        int v = paramId / EFM_VP_COUNT;
        int vp = paramId % EFM_VP_COUNT;
        if (vp == EFM_VP_COLOR) {
            if (v == EFM_VOICE_SD || v == EFM_VOICE_RS) return "Noise";
            if (v >= EFM_VOICE_CH) return "Metal";
            return "Fdbk";
        }
        return kVoiceParamLabels[vp];
    }
    return kGlobalParamLabels[paramId - EFM_GLOBAL_BASE];
}

static int getParamMax(int paramId) {
    if (paramId >= 0 && paramId < EFM_GLOBAL_BASE && (paramId % EFM_VP_COUNT) == EFM_VP_ALGO) {
        return EFM_ALGO_FOLDFM;
    }
    switch (paramId) {
    case EFM_GP_PLAY_MODE:  return EFM_MODE_LIQUID;
    case EFM_GP_LFO1_DEST:  return EFM_LFO_ALL;
    case EFM_GP_LFO1_SHAPE: return EFM_SHAPE_SH;
    case EFM_GP_PRESET_ID:  return EFM_NUM_PRESETS - 1;
    default:                return 127;
    }
}

static bool isBipolarParam(int paramId) {
    if (paramId == EFM_GP_CUTOFF || paramId == EFM_GP_METAL_TUNE) return true;
    if (paramId >= 0 && paramId < EFM_GLOBAL_BASE) {
        int vp = paramId % EFM_VP_COUNT;
        return (vp == EFM_VP_SWEEP || vp == EFM_VP_PAN || vp == EFM_VP_PITCH || vp == EFM_VP_TONE);
    }
    return false;
}

static void drawEfmButton(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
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
    TFT_COLOR bg = (activeState > 0 || isMenu) ? COLOR_DARK_BLUE : COLOR_DARK_GRAY;
    TFT_COLOR fg = (activeState > 0 || isMenu) ? COLOR_CYAN : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    if (activeState > 0 && numberOfStates > 0) {
        if (numberOfStates == 1) {
            tft->fillArea(left, y + 19, buttonWidth, 2, COLOR_CYAN);
        } else {
            int segW = buttonWidth / numberOfStates;
            for (uint8_t s = 0; s < numberOfStates; ++s) {
                int sx = left + s * segW;
                int sw = (s == numberOfStates - 1) ? (left + buttonWidth - sx) : segW;
                tft->fillArea(sx, y + 19, sw, 2, (activeState == s + 1) ? COLOR_CYAN : COLOR_BLACK);
            }
        }
    } else if (numberOfStates > 0) {
        tft->fillArea(left, y + 20, buttonWidth, 1, COLOR_BLUE);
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

static void drawEfmHeader(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->fillArea(0, 0, 240, 21, COLOR_DARK_BLUE);
    tft->fillArea(0, 20, 240, 1, COLOR_CYAN);
    tft->setCharBackgroundColor(COLOR_DARK_BLUE);
    tft->setCharColor(COLOR_CYAN);
    tft->setCursorInPixel(4, 1);
    tft->print(timbre + 1);
    tft->print(":EFM ");
    if (synthState != 0 && synthState->params != 0) {
        const char *name = synthState->params->presetName;
        for (int i = 0; i < 12 && name[i] != '\0'; ++i) {
            tft->print(name[i]);
        }
    }
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawEfmBadge(FirmwareTftDisplay *tft, int timbre) {
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_CYAN);
    tft->setCursorInPixel(180, 192);
    tft->print("EFM");
    tft->fillArea(174, 214, 48, 2, COLOR_CYAN);
    uint8_t mode = efmGetParam(timbre, EFM_GP_PLAY_MODE);
    if (mode > EFM_MODE_LIQUID) mode = 0;
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(176, 222);
    tft->printSmallChars(kPlayModeNames[mode]);
}

static void printPaddedStr(FirmwareTftDisplay *tft, const char *s, int width) {
    int len = (int) strlen(s);
    if (len > width) len = width;
    for (int i = 0; i < len; ++i) tft->print(s[i]);
    for (int i = len; i < width; ++i) tft->print(' ');
}

static void printRatioValue(FirmwareTftDisplay *tft, uint8_t rawVal, bool changed) {
    float r = efmParamToRatio(rawVal);
    bool harm = efmIsHarmonicRatio(rawVal);
    if (!changed && harm) {
        tft->setCharColor(COLOR_CYAN);
    }
    char buf[7];
    int pos = 0;
    if (r < 10.0f) {
        int centi = (int)(r * 100.0f + 0.5f);
        int whole = centi / 100;
        int frac  = centi % 100;
        buf[pos++] = (char)('0' + whole);
        buf[pos++] = '.';
        buf[pos++] = (char)('0' + (frac / 10));
        buf[pos++] = (char)('0' + (frac % 10));
    } else {
        int deci = (int)(r * 10.0f + 0.5f);
        int whole = deci / 10;
        int frac  = deci % 10;
        buf[pos++] = (char)('0' + (whole / 10));
        buf[pos++] = (char)('0' + (whole % 10));
        buf[pos++] = '.';
        buf[pos++] = (char)('0' + frac);
    }
    if (harm) {
        buf[pos++] = '*';
    }
    while (pos < 6) {
        buf[pos++] = ' ';
    }
    buf[6] = '\0';
    tft->print(buf);
}

static void drawEfmCell(FirmwareTftDisplay *tft, int timbre, const EfmPageDef &pg, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 84, 168 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;
    int width = 6;

    int paramId = pg.params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCharColor(COLOR_CYAN);
    tft->setCursorInPixel(x, nameY);
    printPaddedStr(tft, getParamLabel(paramId), width);

    tft->setCharColor(changed ? COLOR_YELLOW : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId < 0 || paramId >= EFM_PARAM_COUNT) {
        tft->print("      ");
        return;
    }

    int val = (int) efmGetParam(timbre, paramId);
    if (paramId < EFM_GLOBAL_BASE && (paramId % EFM_VP_COUNT) == EFM_VP_RATIO) {
        printRatioValue(tft, (uint8_t)val, changed);
    } else if (paramId < EFM_GLOBAL_BASE && (paramId % EFM_VP_COUNT) == EFM_VP_ALGO) {
        printPaddedStr(tft, kVoiceAlgoNames[(val <= EFM_ALGO_FOLDFM) ? val : 0], width);
    } else if (paramId == EFM_GP_PLAY_MODE) {
        printPaddedStr(tft, kPlayModeNames[(val <= EFM_MODE_LIQUID) ? val : 0], width);
    } else if (paramId == EFM_GP_LFO1_DEST) {
        printPaddedStr(tft, kLfoDestNames[(val <= EFM_LFO_ALL) ? val : 0], width);
    } else if (paramId == EFM_GP_LFO1_SHAPE) {
        printPaddedStr(tft, kLfoShapeNames[(val <= EFM_SHAPE_SH) ? val : 0], width);
    } else if (paramId == EFM_GP_PRESET_ID) {
        printPaddedStr(tft, efmGetPresetName(val), width);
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

void efmEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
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
            drawEfmHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawEfmButton(tft, kRootLabels[btn], (uint8_t) btn, 0, 0, kRootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            tft->fillArea(20, 60, 200, 48, COLOR_DARK_BLUE);
            tft->fillArea(20, 106, 200, 2, COLOR_CYAN);
            tft->setCharBackgroundColor(COLOR_DARK_BLUE);
            tft->setCharColor(COLOR_CYAN);
            tft->setCursorInPixel(40, 68);
            tft->print("E F M  D R U M");
            tft->setCharColor(COLOR_WHITE);
            tft->setCursorInPixel(46, 90);
            tft->printSmallChars("Liquid 8-Voice FM Kit");
            tft->setCharBackgroundColor(COLOR_BLACK);
            break;
        case 11:
            drawEfmBadge(tft, timbre);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    } else {
        const EfmPageDef &pg = currentPage(mainPage);
        switch (refreshStatus) {
        case 21:
            tft->pauseRefresh();
            tft->clear();
            drawEfmHeader(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            drawEfmBadge(tft, timbre);
            break;
        case 20:
            tft->pauseRefresh();
            tft->fillArea(0, 21, 240, 134, COLOR_BLACK);
            tft->fillArea(0, 270, 240, 50, COLOR_BLACK);
            drawEfmHeader(tft, synthState, timbre);
            tft->fillArea(0, 26, 240, 21, COLOR_DARK_BLUE);
            tft->fillArea(0, 46, 240, 1, COLOR_CYAN);
            tft->setCharBackgroundColor(COLOR_DARK_BLUE);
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
                uint8_t curSub = (efmSubPage[btn] < numPages) ? efmSubPage[btn] : 0u;
                bool isSelected = (btn == (int) efmCurBtn);
                drawEfmButton(tft, kPartsBtns[btn].label, (uint8_t) btn,
                              numPages, isSelected ? (uint8_t) (curSub + 1u) : 0u, true);
            } else {
                const char *lbl = (btn == 0) ? "Parts" : ((btn == 1) ? "Mod" : ((btn == 2) ? "Kit" : ""));
                bool active = (btn == mainPage);
                uint8_t nStates = (btn == 2) ? 2u : ((btn <= 2) ? 1u : 0u);
                uint8_t actState = active ? ((btn == 2) ? (uint8_t)((efmKitSub & 1u) + 1u) : 1u) : 0u;
                drawEfmButton(tft, lbl, (uint8_t) btn, nStates, actState, btn <= 2);
            }
            break;
        }
        case 12:
            drawEfmCell(tft, timbre, pg, 0, false);
            drawEfmCell(tft, timbre, pg, 1, false);
            drawEfmCell(tft, timbre, pg, 2, false);
            break;
        case 11:
            drawEfmCell(tft, timbre, pg, 3, false);
            drawEfmCell(tft, timbre, pg, 4, false);
            drawEfmCell(tft, timbre, pg, 5, false);
            drawEfmBadge(tft, timbre);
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

void efmEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (encoder6 < 0 || encoder6 >= 6 || ticks == 0) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage != 0 && mainPage != 1 && mainPage != 2) return;

    const EfmPageDef &pg = currentPage(mainPage);
    int paramId = pg.params[encoder6];
    if (paramId < 0 || paramId >= EFM_PARAM_COUNT) return;

    int maxVal = getParamMax(paramId);
    int absTicks = (ticks < 0) ? -ticks : ticks;
    // Fine 1-unit resolution on single clicks (so harmonic Ratio plateaus & 0-center are easy to hit),
    // accelerated 2x step on fast spins.
    int step = (maxVal <= 10 || absTicks == 1) ? 1 : 2;
    int cur = (int) efmGetParam(timbre, paramId);
    int next = cur + ticks * step;
    if (next < 0) next = 0;
    if (next > maxVal) next = maxVal;
    if (next != cur) {
        efmSetParam(timbre, paramId, (uint8_t) next);
        if (paramId == EFM_GP_PRESET_ID) {
            for (int i = 0; i < 6; ++i) {
                drawEfmCell(tft, timbre, pg, i, i == encoder6);
            }
            drawEfmBadge(tft, timbre);
        } else {
            drawEfmCell(tft, timbre, pg, encoder6, true);
            if (paramId == EFM_GP_PLAY_MODE) {
                drawEfmBadge(tft, timbre);
            }
        }
    }
}

void efmEditorButton(SynthState *synthState, int timbre, int button) {
    (void) timbre;
    int mainPage = synthState->fullState.mainPage;

    if (mainPage == -1) {
        if (button == BUTTON_PFM3_1) {
            synthState->fullState.mainPage = 0; // Parts
        } else if (button == BUTTON_PFM3_2) {
            synthState->fullState.mainPage = 1; // Mod
        } else if (button == BUTTON_PFM3_3) {
            synthState->fullState.mainPage = 2; // Kit
        } else if (button == BUTTON_PFM3_4) {
            synthState->fullState.mainPage = 4; // Arp/FX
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
        if (efmCurBtn == b) {
            efmSubPage[b] = (uint8_t) ((efmSubPage[b] + 1u) % kPartsBtns[b].numPages);
        } else {
            efmCurBtn = b;
        }
        synthState->propagateNewPfm3Page();
    } else if ((mainPage == 1 || mainPage == 2) && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_3) {
        int target = button - BUTTON_PFM3_1;
        if (target == 2 && mainPage == 2) {
            efmKitSub ^= 1u;
        } else {
            synthState->fullState.mainPage = target;
        }
        synthState->propagateNewPfm3Page();
    }
}

void efmEditorButtonLong(SynthState *synthState, int timbre, int button) {
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_6) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == 0) {
        uint8_t b = (uint8_t) (button - BUTTON_PFM3_1);
        uint8_t s = (efmSubPage[b] < kPartsBtns[b].numPages) ? efmSubPage[b] : 0u;
        uint8_t note = kPartsBtns[b].pages[s].auditionNote;
        if (note > 0u) {
            efmNoteOn(timbre, note, 115u);
        }
    } else if (mainPage == 1 || mainPage == 2) {
        static const uint8_t kAudNotes[3] = { 36, 38, 42 };
        int idx = button - BUTTON_PFM3_1;
        if (idx >= 0 && idx < 3) {
            efmNoteOn(timbre, kAudNotes[idx], 115u);
        }
    }
}
