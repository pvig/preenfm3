/*
 * FMDisplayDrum606.cpp — Silver/Red TR-606 (Drumatix) editor for preenfm3-Evo.
 * All UI state lives in .ram_d3 (0 bytes DTCMRAM).
 */
#include "FMDisplayDrum606.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "Drum606Timbre.h"

static const char *const kD606ParamNames[D606_PARAM_COUNT] = {
    "Level", "Tune", "Decay", "Click",
    "Level", "Tune", "Decay", "Snap",
    "Level", "Tune", "Decay",
    "Level", "Tune", "Decay",
    "Level", "Decay", "Tone", "Reso", "Noise",
    "Level", "Decay", "Tone", "Reso", "Noise",
    "Level", "Decay", "Tone", "Impct", "Mix", "Noise",
    "Accnt", "Metal", "Drive", "Sprd",
    "Level", "Tone", "Decay", "Sprd",
    "Bal"
};

struct D606PageDef {
    const char *title;
    int8_t      params[6];
    uint8_t     auditionNote;
};

struct D606BtnDef {
    const char        *label;
    uint8_t            numPages;
    const D606PageDef *pages;
};

static const D606PageDef kPagesBd[1]   = { { "Bass Drum",  { D606_BD_LEVEL, D606_BD_TUNE, D606_BD_DECAY, D606_BD_CLICK, -1, -1 }, 36 } };
static const D606PageDef kPagesSd[2]   = {
    { "Snare Drum", { D606_SD_LEVEL, D606_SD_TUNE, D606_SD_DECAY, D606_SD_SNAPPY, -1, -1 }, 38 },
    { "Hand Clap",  { D606_CP_LEVEL, D606_CP_TONE, D606_CP_DECAY, D606_CP_SPREAD, -1, -1 }, 39 }
};
static const D606PageDef kPagesToms[2] = {
    { "Low Tom",  { D606_LT_LEVEL, D606_LT_TUNE, D606_LT_DECAY, -1, -1, -1 }, 41 },
    { "High Tom", { D606_HT_LEVEL, D606_HT_TUNE, D606_HT_DECAY, -1, -1, -1 }, 48 }
};
static const D606PageDef kPagesHats[2] = {
    { "Closed Hat", { D606_CH_LEVEL, D606_CH_DECAY, D606_CH_TONE, D606_CH_RESO, D606_CH_NOISE, -1 }, 42 },
    { "Open Hat",   { D606_OH_LEVEL, D606_OH_DECAY, D606_OH_TONE, D606_OH_RESO, D606_OH_NOISE, -1 }, 46 }
};
static const D606PageDef kPagesCym[1]  = { { "Cymbal",     { D606_CY_LEVEL, D606_CY_DECAY, D606_CY_TONE, D606_CY_RESO, D606_CY_MIX, D606_CY_NOISE }, 49 } };
static const D606PageDef kPagesKit[1]  = { { "Kit Global", { D606_KIT_ACCENT, D606_KIT_METAL, D606_KIT_DRIVE, D606_KIT_SPREAD, D606_KIT_BALANCE, -1 }, 36 } };

static const D606BtnDef kPartsBtns[6] = {
    { "BD",   1, kPagesBd   },
    { "SD",   2, kPagesSd   },
    { "Toms", 2, kPagesToms },
    { "Hats", 2, kPagesHats },
    { "Cym",  1, kPagesCym  },
    { "Kit",  1, kPagesKit  }
};

static const char *const kRootLabels[6] = {
    "Parts", "Kit", "Mute", "Arp/FX", "", ""
};

static const char *const kMutePartLabels[6] = {
    "BD", "SD", "LT", "HT", "CH", "OH"
};
static const char *const kMuteBtnLabels[6] = {
    "BD", "SD", "Toms", "CH", "OH", "Cym"
};

static uint8_t  d606CurBtn __attribute__((section(".ram_d3"))) = 0u;
static uint8_t  d606SubPage[6] __attribute__((section(".ram_d3"))) = { 0, 0, 0, 0, 0, 0 };
static uint8_t  d606MuteComboAnchor __attribute__((section(".ram_d3"))) = 0xFFu;
static uint32_t d606MuteComboTick __attribute__((section(".ram_d3"))) = 0u;

static const D606PageDef& currentPage(int mainPage) {
    if (mainPage == 1) return kPagesKit[0];
    uint8_t b = (d606CurBtn < 6u) ? d606CurBtn : 0u;
    uint8_t s = (d606SubPage[b] < kPartsBtns[b].numPages) ? d606SubPage[b] : 0u;
    return kPartsBtns[b].pages[s];
}

static void drawD606Button(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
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
    TFT_COLOR bg = (activeState > 0 || isMenu) ? COLOR_LIGHT_GRAY : COLOR_DARK_GRAY;
    TFT_COLOR fg = (activeState > 0 || isMenu) ? COLOR_BLACK : COLOR_LIGHT_GRAY;

    tft->fillArea(left, y, buttonWidth, 21, bg);
    if (activeState > 0 && numberOfStates > 0) {
        if (numberOfStates == 1) {
            tft->fillArea(left, y + 19, buttonWidth, 2, COLOR_RED);
        } else {
            int segW = buttonWidth / numberOfStates;
            for (uint8_t s = 0; s < numberOfStates; ++s) {
                int sx = left + s * segW;
                int sw = (s == numberOfStates - 1) ? (left + buttonWidth - sx) : segW;
                tft->fillArea(sx, y + 19, sw, 2, (activeState == s + 1) ? COLOR_RED : COLOR_BLACK);
            }
        }
    } else if (numberOfStates > 0) {
        tft->fillArea(left, y + 20, buttonWidth, 1, COLOR_GRAY);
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

static void drawD606Header(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->fillArea(0, 0, 240, 21, COLOR_LIGHT_GRAY);
    tft->fillArea(0, 20, 240, 1, COLOR_RED);
    tft->setCharBackgroundColor(COLOR_LIGHT_GRAY);
    tft->setCharColor(COLOR_BLACK);
    tft->setCursorInPixel(4, 1);
    tft->print(timbre + 1);
    tft->print(":TR-606 ");
    if (synthState != 0 && synthState->params != 0) {
        const char *name = synthState->params->presetName;
        for (int i = 0; i < 11 && name[i] != '\0'; ++i) {
            tft->print(name[i]);
        }
    }
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawD606Badge(FirmwareTftDisplay *tft) {
    tft->fillArea(164, 162, 72, 96, COLOR_BLACK);
    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(182, 198);
    tft->print("606");
    tft->fillArea(176, 222, 46, 2, COLOR_RED);
}

static void drawD606Cell(FirmwareTftDisplay *tft, int timbre, const D606PageDef &pg, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;
    int width = (col == 2) ? 5 : 6;

    int8_t paramId = pg.params[enc];
    tft->setCharBackgroundColor(COLOR_BLACK);

    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(x, nameY);
    if (paramId >= 0 && paramId < D606_PARAM_COUNT) {
        const char *name = kD606ParamNames[paramId];
        int len = (int) strlen(name);
        if (len > width) len = width;
        for (int i = 0; i < len; ++i) tft->print(name[i]);
        for (int i = len; i < width; ++i) tft->print(' ');
    } else {
        for (int i = 0; i < width; ++i) tft->print(' ');
    }

    tft->setCharColor(changed ? COLOR_RED : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramId >= 0 && paramId < D606_PARAM_COUNT) {
        int val = (int) drum606GetParam(timbre, paramId);
        if (paramId == D606_KIT_BALANCE || paramId == D606_CY_RESO) {
            int b = val - 64;
            int printed = 0;
            if (b > 0) {
                tft->print('+');
                ++printed;
            } else if (b < 0) {
                tft->print('-');
                ++printed;
                b = -b;
            }
            tft->print(b);
            int digits = 1;
            for (int v = b; v >= 10; v /= 10) ++digits;
            printed += digits;
            for (int i = printed; i < 5; ++i) tft->print(' ');
        } else {
            tft->print(val);
            int digits = 1;
            for (int v = val; v >= 10; v /= 10) ++digits;
            for (int i = digits; i < 5; ++i) tft->print(' ');
        }
    } else {
        tft->print("     ");
    }
}

static void drawD606MuteCell(FirmwareTftDisplay *tft, int timbre, int enc) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;

    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_LIGHT_GRAY);
    tft->setCursorInPixel(x, nameY);
    tft->print(kMutePartLabels[enc]);
    tft->print("   ");

    bool on = drum606IsPartEnabled(timbre, enc);
    tft->setCharColor(on ? COLOR_GREEN : COLOR_RED);
    tft->setCursorInPixel(x, valY);
    tft->print(on ? "ON   " : "OFF  ");
}

void drum606EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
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
            drawD606Header(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawD606Button(tft, kRootLabels[btn], (uint8_t) btn, 0, 0, kRootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            tft->fillArea(24, 62, 192, 46, COLOR_LIGHT_GRAY);
            tft->fillArea(24, 106, 192, 3, COLOR_RED);
            tft->setCharBackgroundColor(COLOR_LIGHT_GRAY);
            tft->setCharColor(COLOR_BLACK);
            tft->setCursorInPixel(52, 74);
            tft->print("T R - 6 0 6");
            tft->setCharBackgroundColor(COLOR_BLACK);
            break;
        case 11:
            drawD606Badge(tft);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    } else {
        const D606PageDef &pg = currentPage(mainPage);
        switch (refreshStatus) {
        case 21:
            tft->pauseRefresh();
            tft->clear();
            drawD606Header(tft, synthState, timbre);
            tft->oscilloForceNextDisplay();
            drawD606Badge(tft);
            break;
        case 20:
            tft->pauseRefresh();
            tft->fillArea(0, 21, 240, 134, COLOR_BLACK);
            tft->fillArea(0, 270, 240, 50, COLOR_BLACK);
            drawD606Header(tft, synthState, timbre);
            tft->fillArea(0, 26, 240, 21, COLOR_DARK_GRAY);
            tft->fillArea(0, 46, 240, 1, COLOR_RED);
            tft->setCharBackgroundColor(COLOR_DARK_GRAY);
            tft->setCharColor(COLOR_WHITE);
            tft->setCursorInPixel(4, 27);
            if (mainPage == 2) {
                tft->print("Parts On/Off  Cym:");
                tft->setCharColor(drum606IsPartEnabled(timbre, D606_PART_CY) ? COLOR_GREEN : COLOR_RED);
                tft->print(drum606IsPartEnabled(timbre, D606_PART_CY) ? "ON " : "OFF");
            } else {
                tft->print(pg.title);
            }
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
                uint8_t curSub = (d606SubPage[btn] < numPages) ? d606SubPage[btn] : 0u;
                bool isSelected = (btn == (int) d606CurBtn);
                drawD606Button(tft, kPartsBtns[btn].label, (uint8_t) btn,
                               numPages, isSelected ? (uint8_t) (curSub + 1u) : 0u, true);
            } else if (mainPage == 2) {
                bool on = true;
                if (btn == 0) on = drum606IsPartEnabled(timbre, D606_PART_BD);
                else if (btn == 1) on = drum606IsPartEnabled(timbre, D606_PART_SD);
                else if (btn == 2) on = drum606IsPartEnabled(timbre, D606_PART_LT) || drum606IsPartEnabled(timbre, D606_PART_HT);
                else if (btn == 3) on = drum606IsPartEnabled(timbre, D606_PART_CH);
                else if (btn == 4) on = drum606IsPartEnabled(timbre, D606_PART_OH);
                else if (btn == 5) on = drum606IsPartEnabled(timbre, D606_PART_CY);
                drawD606Button(tft, kMuteBtnLabels[btn], (uint8_t) btn, 1u, on ? 1u : 0u, true);
            } else {
                const char *lbl = (btn == 0) ? "Parts" : ((btn == 1) ? "Kit" : ((btn == 2) ? "Mute" : ""));
                drawD606Button(tft, lbl, (uint8_t) btn, (btn <= 2) ? 1u : 0u, (btn == mainPage) ? 1u : 0u, btn <= 2);
            }
            break;
        }
        case 12:
            if (mainPage == 2) {
                drawD606MuteCell(tft, timbre, 0);
                drawD606MuteCell(tft, timbre, 1);
                drawD606MuteCell(tft, timbre, 2);
            } else {
                drawD606Cell(tft, timbre, pg, 0, false);
                drawD606Cell(tft, timbre, pg, 1, false);
                drawD606Cell(tft, timbre, pg, 2, false);
            }
            break;
        case 11:
            if (mainPage == 2) {
                drawD606MuteCell(tft, timbre, 3);
                drawD606MuteCell(tft, timbre, 4);
                drawD606MuteCell(tft, timbre, 5);
            } else {
                drawD606Cell(tft, timbre, pg, 3, false);
                drawD606Cell(tft, timbre, pg, 4, false);
                drawD606Cell(tft, timbre, pg, 5, false);
            }
            drawD606Badge(tft);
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

void drum606EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (encoder6 < 0 || encoder6 >= 6 || ticks == 0) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == 2) {
        bool targetOn = (ticks > 0);
        if (drum606IsPartEnabled(timbre, encoder6) != targetOn) {
            drum606SetPartEnabled(timbre, encoder6, targetOn);
            drawD606MuteCell(tft, timbre, encoder6);
        }
        return;
    }
    if (mainPage != 0 && mainPage != 1) return;

    const D606PageDef &pg = currentPage(mainPage);
    int8_t paramId = pg.params[encoder6];
    if (paramId < 0 || paramId >= D606_PARAM_COUNT) return;

    int cur = (int) drum606GetParam(timbre, paramId);
    int next = cur + ticks * 2;
    if (next < 0) next = 0;
    if (next > 127) next = 127;
    if (next != cur) {
        drum606SetParam(timbre, paramId, (uint8_t) next);
        drawD606Cell(tft, timbre, pg, encoder6, true);
    }
}

static void toggleD606MuteButton(int timbre, uint8_t idx) {
    switch (idx) {
    case 0: drum606SetPartEnabled(timbre, D606_PART_BD, !drum606IsPartEnabled(timbre, D606_PART_BD)); break;
    case 1: drum606SetPartEnabled(timbre, D606_PART_SD, !drum606IsPartEnabled(timbre, D606_PART_SD)); break;
    case 2: {
        bool on = !(drum606IsPartEnabled(timbre, D606_PART_LT) || drum606IsPartEnabled(timbre, D606_PART_HT));
        drum606SetPartEnabled(timbre, D606_PART_LT, on);
        drum606SetPartEnabled(timbre, D606_PART_HT, on);
        break;
    }
    case 3: drum606SetPartEnabled(timbre, D606_PART_CH, !drum606IsPartEnabled(timbre, D606_PART_CH)); break;
    case 4: drum606SetPartEnabled(timbre, D606_PART_OH, !drum606IsPartEnabled(timbre, D606_PART_OH)); break;
    case 5: drum606SetPartEnabled(timbre, D606_PART_CY, !drum606IsPartEnabled(timbre, D606_PART_CY)); break;
    default: break;
    }
}

void drum606EditorButton(SynthState *synthState, int timbre, int button) {
    int mainPage = synthState->fullState.mainPage;

    if (mainPage == -1) {
        if (button == BUTTON_PFM3_1) {
            synthState->fullState.mainPage = 0; // Parts
        } else if (button == BUTTON_PFM3_2) {
            synthState->fullState.mainPage = 1; // Kit
        } else if (button == BUTTON_PFM3_3) {
            synthState->fullState.mainPage = 2; // Mute (Parts On/Off)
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
        if (d606CurBtn == b) {
            d606SubPage[b] = (uint8_t) ((d606SubPage[b] + 1u) % kPartsBtns[b].numPages);
        } else {
            d606CurBtn = b;
        }
        synthState->propagateNewPfm3Page();
    } else if (mainPage == 1 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_3) {
        synthState->fullState.mainPage = button - BUTTON_PFM3_1;
        synthState->propagateNewPfm3Page();
    } else if (mainPage == 2 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_6) {
        toggleD606MuteButton(timbre, (uint8_t) (button - BUTTON_PFM3_1));
        synthState->propagateNewPfm3Page();
    }
}

void drum606EditorTwoButtons(SynthState *synthState, int timbre, int button1, int button2) {
    if (synthState == 0 || synthState->fullState.mainPage != 2) return;
    if (button1 < BUTTON_PFM3_1 || button1 > BUTTON_PFM3_6
            || button2 < BUTTON_PFM3_1 || button2 > BUTTON_PFM3_6
            || button1 == button2) {
        return;
    }
    uint8_t b1 = (uint8_t) (button1 - BUTTON_PFM3_1);
    uint8_t b2 = (uint8_t) (button2 - BUTTON_PFM3_1);
    uint32_t now = HAL_GetTick();
    // Encoders emits (B1,B2), (B1,B3)... for 3..6 simultaneous buttons: toggle anchor b1 once per chord
    if (b1 != d606MuteComboAnchor || (now - d606MuteComboTick) >= 350u) {
        toggleD606MuteButton(timbre, b1);
        d606MuteComboAnchor = b1;
    }
    toggleD606MuteButton(timbre, b2);
    d606MuteComboTick = now;
    synthState->propagateNewPfm3Page();
}

void drum606EditorButtonLong(SynthState *synthState, int timbre, int button) {
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_6) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == 0) {
        uint8_t b = (uint8_t) (button - BUTTON_PFM3_1);
        uint8_t s = (d606SubPage[b] < kPartsBtns[b].numPages) ? d606SubPage[b] : 0u;
        uint8_t note = kPartsBtns[b].pages[s].auditionNote;
        if (note > 0u) {
            drum606NoteOn(timbre, note, 115u);
        }
    } else if (mainPage == 1 && button == BUTTON_PFM3_1) {
        drum606NoteOn(timbre, 36u, 115u);
    } else if (mainPage == 2) {
        static const uint8_t kMuteAudNotes[6] = { 36, 38, 41, 42, 46, 49 };
        drum606NoteOn(timbre, kMuteAudNotes[button - BUTTON_PFM3_1], 115u);
    }
}
