/*
 * FMDisplayDrum909.cpp — V2-aligned TR-909 (9W9) editor for preenfm3-Evo.
 * Theme, menu layout, and L4 DMA2D logos match preenfm3-2.00 EditorDrum909.
 * All UI state lives in .ram_d3 (0 bytes DTCMRAM).
 */
#include "FMDisplayDrum909.h"

#include <string.h>
#include "FirmwareTftDisplay.h"
#include "SynthState.h"
#include "Drum909Timbre.h"
#include "Drum909Logo.h"
#include "Drum909TitleLogo.h"

extern "C" {
#include "drum909.h"
}

struct Drum909PageDef {
    const char *title;
    uint8_t     voice;        // DR_BD .. DR_KIT
    uint8_t     firstParam;   // 0 or 6
    uint8_t     auditionNote; // GM MIDI note for Hold-button audition (0 = none)
};

struct Drum909BtnDef {
    const char           *label;
    uint8_t               numPages;
    const Drum909PageDef *pages;
};

// Exact V2 EditorDrum909 page & button hierarchy
static const Drum909PageDef kPagesBd[2] = {
    { "Bass Drum 1/2", DR_BD, 0, 36 },
    { "Bass Drum 2/2", DR_BD, 6, 36 }
};

static const Drum909PageDef kPagesSd[2] = {
    { "Snare Drum 1/2", DR_SD, 0, 38 },
    { "Snare Drum 2/2", DR_SD, 6, 38 }
};

static const Drum909PageDef kPagesTom[3] = {
    { "Low Tom",  DR_LT, 0, 41 },
    { "Mid Tom",  DR_MT, 0, 45 },
    { "High Tom", DR_HT, 0, 48 }
};

static const Drum909PageDef kPagesPerc[2] = {
    { "Rimshot", DR_RS, 0, 37 },
    { "Clap",    DR_CP, 0, 39 }
};

static const Drum909PageDef kPagesHat[2] = {
    { "Closed Hat", DR_CH, 0, 42 },
    { "Open Hat",   DR_OH, 0, 46 }
};

static const Drum909PageDef kPagesRide[2] = {
    { "Crash", DR_CR, 0, 49 },
    { "Ride",  DR_RD, 0, 51 }
};

static const Drum909PageDef kPagesKit[1] = {
    { "Kit properties", DR_KIT, 0, 36 }
};

static const Drum909BtnDef kPartsButtons[6] = {
    { "BD",    2, kPagesBd   },
    { "Snare", 2, kPagesSd   },
    { "Tom",   3, kPagesTom  },
    { "Perc",  2, kPagesPerc },
    { "Hat",   2, kPagesHat  },
    { "Ride",  2, kPagesRide }
};

static const char *const kRootLabels[6] = {
    "Parts", "Kit", "Mute", "Arp/FX", "", ""
};

static const char *const kMuteGroupLabels[6] = {
    "BD", "Snare", "Toms", "Perc", "Hats", "Cym"
};

static uint8_t  d909CurBtn __attribute__((section(".ram_d3"))) = 0u;
static uint8_t  d909SubPage[6] __attribute__((section(".ram_d3"))) = { 0, 0, 0, 0, 0, 0 };
static uint8_t  d909MuteComboAnchor __attribute__((section(".ram_d3"))) = 0xFFu;
static uint32_t d909MuteComboTick __attribute__((section(".ram_d3"))) = 0u;

static bool isD909MuteGroupOn(int timbre, int grp) {
    switch (grp) {
    case 0: return drum909IsPartEnabled(timbre, DR_BD);
    case 1: return drum909IsPartEnabled(timbre, DR_SD);
    case 2: return drum909IsPartEnabled(timbre, DR_LT) || drum909IsPartEnabled(timbre, DR_MT) || drum909IsPartEnabled(timbre, DR_HT);
    case 3: return drum909IsPartEnabled(timbre, DR_RS) || drum909IsPartEnabled(timbre, DR_CP);
    case 4: return drum909IsPartEnabled(timbre, DR_CH) || drum909IsPartEnabled(timbre, DR_OH);
    case 5: return drum909IsPartEnabled(timbre, DR_CR) || drum909IsPartEnabled(timbre, DR_RD);
    default: return false;
    }
}

static void setD909MuteGroup(int timbre, int grp, bool on) {
    switch (grp) {
    case 0: drum909SetPartEnabled(timbre, DR_BD, on); break;
    case 1: drum909SetPartEnabled(timbre, DR_SD, on); break;
    case 2:
        drum909SetPartEnabled(timbre, DR_LT, on);
        drum909SetPartEnabled(timbre, DR_MT, on);
        drum909SetPartEnabled(timbre, DR_HT, on);
        break;
    case 3:
        drum909SetPartEnabled(timbre, DR_RS, on);
        drum909SetPartEnabled(timbre, DR_CP, on);
        break;
    case 4:
        drum909SetPartEnabled(timbre, DR_CH, on);
        drum909SetPartEnabled(timbre, DR_OH, on);
        break;
    case 5:
        drum909SetPartEnabled(timbre, DR_CR, on);
        drum909SetPartEnabled(timbre, DR_RD, on);
        break;
    default: break;
    }
}

static void drawDrum909MuteCell(FirmwareTftDisplay *tft, int timbre, int enc) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;

    tft->setCharBackgroundColor(COLOR_BLACK);
    tft->setCharColor(COLOR_ORANGE);
    tft->setCursorInPixel(x, nameY);
    tft->print(kMuteGroupLabels[enc]);
    int len = (int) strlen(kMuteGroupLabels[enc]);
    for (int i = len; i < 6; ++i) tft->print(' ');

    bool on = isD909MuteGroupOn(timbre, enc);
    tft->setCharColor(on ? COLOR_GREEN : COLOR_RED);
    tft->setCursorInPixel(x, valY);
    tft->print(on ? "ON   " : "OFF  ");
}

static const Drum909PageDef& currentPage(int mainPage) {
    if (mainPage == 1) {
        return kPagesKit[0];
    }
    uint8_t b = (d909CurBtn < 6u) ? d909CurBtn : 0u;
    uint8_t s = d909SubPage[b];
    if (s >= kPartsButtons[b].numPages) {
        s = 0u;
    }
    return kPartsButtons[b].pages[s];
}

// V2 Orange TR-909 button style: COLOR_ORANGE bg, black/dark-gray text, white/black sub-page bar
static void drawDrum909Button(FirmwareTftDisplay *tft, const char *label, uint8_t buttonNumber,
                              uint8_t numberOfStates, uint8_t activeState, bool enabled) {
    const uint8_t buttonWidth = 76;
    uint8_t x = (uint8_t) ((buttonNumber % 3) * 80 + 40);
    uint16_t y = (uint16_t) (270 + (buttonNumber > 2 ? 29 : 0));
    int left = x - buttonWidth / 2;

    if (!enabled || label[0] == '\0') {
        tft->fillArea(left, y, buttonWidth, 21, COLOR_BLACK);
        return;
    }

    tft->fillArea(left, y, buttonWidth, 21, COLOR_ORANGE);

    if (activeState > 0 && numberOfStates > 0) {
        if (numberOfStates == 1) {
            tft->fillArea(left, y + 19, buttonWidth, 2, COLOR_WHITE);
        } else {
            int segW = buttonWidth / numberOfStates;
            for (uint8_t s = 0; s < numberOfStates; ++s) {
                int sx = left + s * segW;
                int sw = (s == numberOfStates - 1) ? (left + buttonWidth - sx) : segW;
                tft->fillArea(sx, y + 19, sw, 2, (activeState == s + 1) ? COLOR_WHITE : COLOR_BLACK);
            }
        }
    } else if (numberOfStates > 0) {
        tft->fillArea(left, y + 20, buttonWidth, 1, COLOR_BLACK);
    }

    int len = (int) strlen(label);
    int tx = x - (len * TFT_BIG_CHAR_WIDTH) / 2;
    if (tx < left + 1) tx = left + 1;

    TFT_COLOR txtColor = (numberOfStates > 0 && activeState == 0) ? COLOR_DARK_GRAY : COLOR_BLACK;
    tft->setCharColor(txtColor);
    tft->setCharBackgroundColor(COLOR_ORANGE);
    tft->setCursorInPixel((uint8_t) tx, y + 1);
    tft->print(label);
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawDrum909Header(FirmwareTftDisplay *tft, SynthState *synthState, int timbre) {
    tft->fillArea(0, 0, 240, 21, COLOR_ORANGE);
    tft->setCharBackgroundColor(COLOR_ORANGE);
    tft->setCharColor(COLOR_BLACK);
    tft->setCursorInPixel(4, 1);
    tft->print(timbre + 1);
    tft->print(":TR-909 ");
    if (synthState != 0 && synthState->params != 0) {
        const char *name = synthState->params->presetName;
        for (int i = 0; i < 11 && name[i] != '\0'; ++i) {
            tft->print(name[i]);
        }
    }
    tft->setCharBackgroundColor(COLOR_BLACK);
}

static void drawDrum909Cell(FirmwareTftDisplay *tft, int timbre, const Drum909PageDef &pg, int enc, bool changed) {
    static const uint8_t kColX[3] = { 2, 88, 176 };
    int col = enc % 3;
    int row = enc / 3;
    uint8_t x = kColX[col];
    uint16_t nameY = (row == 0) ? 56 : 100;
    uint16_t valY  = (row == 0) ? 74 : 118;
    int width = (col == 2) ? 5 : 7;

    int paramIdx = (int) pg.firstParam + enc;
    int total = drum909_nparams((int) pg.voice);

    tft->setCharBackgroundColor(COLOR_BLACK);

    // Parameter name (big font, matching V2 EditorDrum909)
    tft->setCharColor(COLOR_MEDIUM_GRAY);
    tft->setCursorInPixel(x, nameY);
    if (paramIdx < total) {
        const x0x_param_t *desc = drum909_param((int) pg.voice, paramIdx);
        const char *name = desc->name;
        int len = (int) strlen(name);
        if (len > width) len = width;
        for (int i = 0; i < len; ++i) tft->print(name[i]);
        for (int i = len; i < width; ++i) tft->print(' ');
    } else {
        for (int i = 0; i < width; ++i) tft->print(' ');
    }

    // Parameter value (big font, white or orange when edited)
    tft->setCharColor(changed ? COLOR_ORANGE : COLOR_WHITE);
    tft->setCursorInPixel(x, valY);
    if (paramIdx < total) {
        const x0x_param_t *desc = drum909_param((int) pg.voice, paramIdx);
        int val = drum909GetParam(timbre, (int) pg.voice, paramIdx);
        if (desc->names != 0 && val >= 0 && val <= desc->max) {
            const char *s = desc->names[val];
            int len = (int) strlen(s);
            if (len > 5) len = 5;
            for (int i = 0; i < len; ++i) tft->print(s[i]);
            for (int i = len; i < 5; ++i) tft->print(' ');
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

void drum909EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus) {
    int mainPage = synthState->fullState.mainPage;
    if (mainPage != -1 && mainPage != 0 && mainPage != 1 && mainPage != 2) {
        mainPage = -1;
        synthState->fullState.mainPage = -1;
    }

    if (mainPage == -1) {
        // V2 Title screen: Orange header + 909 title logo + 909 bg panel + Parts/Kit/Arp/FX buttons
        switch (refreshStatus) {
        case 21:
        case 20:
            tft->pauseRefresh();
            tft->clear();
            drawDrum909Header(tft, synthState, timbre);
            break;
        case 19:
        case 18:
        case 17:
        case 16:
        case 15:
        case 14: {
            int btn = 19 - refreshStatus;
            drawDrum909Button(tft, kRootLabels[btn], (uint8_t) btn, 0, 0, kRootLabels[btn][0] != '\0');
            break;
        }
        case 13:
            tft->drawLogoAt(&drum909TitleLogo, 0, 58);
            break;
        case 11:
            tft->drawLogoAt(&drum909BgLogo, 17, 145);
            tft->restartRefreshTft();
            break;
        default:
            break;
        }
    } else {
        // V2 Parts (mainPage == 0) or Kit (mainPage == 1)
        const Drum909PageDef &pg = currentPage(mainPage);
        switch (refreshStatus) {
        case 21:
            tft->pauseRefresh();
            tft->clear();
            drawDrum909Header(tft, synthState, timbre);
            tft->drawLogoAt(&drum909BgLogo, 17, 145);
            break;
        case 20:
            tft->pauseRefresh();
            tft->fillArea(0, 21, 240, 124, COLOR_BLACK);
            tft->fillArea(0, 270, 240, 50, COLOR_BLACK);
            drawDrum909Header(tft, synthState, timbre);
            tft->setCharBackgroundColor(COLOR_BLACK);
            tft->setCharColor(COLOR_ORANGE);
            tft->setCursorInPixel(2, 28);
            tft->print((mainPage == 2) ? "Parts On/Off" : pg.title);
            break;
        case 19:
            tft->drawLogoAt(&drum909BgLogo, 17, 145);
            break;
        case 18:
        case 17:
        case 16:
        case 15:
        case 14:
        case 13: {
            int btn = 18 - refreshStatus;
            if (mainPage == 0) {
                uint8_t numPages = kPartsButtons[btn].numPages;
                uint8_t curSub = (d909SubPage[btn] < numPages) ? d909SubPage[btn] : 0u;
                bool isSelected = (btn == (int) d909CurBtn);
                drawDrum909Button(tft, kPartsButtons[btn].label, (uint8_t) btn,
                                  numPages, isSelected ? (uint8_t) (curSub + 1u) : 0u, true);
            } else if (mainPage == 2) {
                bool on = isD909MuteGroupOn(timbre, btn);
                drawDrum909Button(tft, kMuteGroupLabels[btn], (uint8_t) btn, 1u, on ? 1u : 0u, true);
            } else {
                const char *lbl = (btn == 0) ? "Parts" : ((btn == 1) ? "Kit" : ((btn == 2) ? "Mute" : ""));
                drawDrum909Button(tft, lbl, (uint8_t) btn, (btn <= 2) ? 1u : 0u, (btn == mainPage) ? 1u : 0u, btn <= 2);
            }
            break;
        }
        case 12:
            if (mainPage == 2) {
                drawDrum909MuteCell(tft, timbre, 0);
                drawDrum909MuteCell(tft, timbre, 1);
                drawDrum909MuteCell(tft, timbre, 2);
            } else {
                drawDrum909Cell(tft, timbre, pg, 0, false);
                drawDrum909Cell(tft, timbre, pg, 1, false);
                drawDrum909Cell(tft, timbre, pg, 2, false);
            }
            break;
        case 11:
            if (mainPage == 2) {
                drawDrum909MuteCell(tft, timbre, 3);
                drawDrum909MuteCell(tft, timbre, 4);
                drawDrum909MuteCell(tft, timbre, 5);
            } else {
                drawDrum909Cell(tft, timbre, pg, 3, false);
                drawDrum909Cell(tft, timbre, pg, 4, false);
                drawDrum909Cell(tft, timbre, pg, 5, false);
            }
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

void drum909EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks) {
    if (encoder6 < 0 || encoder6 >= 6 || ticks == 0) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == 2) {
        bool targetOn = (ticks > 0);
        if (isD909MuteGroupOn(timbre, encoder6) != targetOn) {
            setD909MuteGroup(timbre, encoder6, targetOn);
            drawDrum909MuteCell(tft, timbre, encoder6);
        }
        return;
    }
    if (mainPage != 0 && mainPage != 1) return;

    const Drum909PageDef &pg = currentPage(mainPage);
    int paramIdx = (int) pg.firstParam + encoder6;
    int total = drum909_nparams((int) pg.voice);
    if (paramIdx >= total) return;

    const x0x_param_t *desc = drum909_param((int) pg.voice, paramIdx);
    int cur = drum909GetParam(timbre, (int) pg.voice, paramIdx);
    int next = cur + ticks;
    if (next < 0) next = 0;
    if (next > desc->max) next = desc->max;
    if (next != cur) {
        drum909SetParam(timbre, (int) pg.voice, paramIdx, next);
        drawDrum909Cell(tft, timbre, pg, encoder6, true);
    }
}

void drum909EditorButton(SynthState *synthState, int timbre, int button) {
    int mainPage = synthState->fullState.mainPage;

    if (mainPage == -1) {
        if (button == BUTTON_PFM3_1) {
            synthState->fullState.mainPage = 0; // Parts
        } else if (button == BUTTON_PFM3_2) {
            synthState->fullState.mainPage = 1; // Kit
        } else if (button == BUTTON_PFM3_3) {
            synthState->fullState.mainPage = 2; // Mute (Parts On/Off)
        } else if (button == BUTTON_PFM3_4) {
            synthState->fullState.mainPage = 4; // Arp/FX (native FMDisplayEditor)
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
        if (d909CurBtn == b) {
            d909SubPage[b] = (uint8_t) ((d909SubPage[b] + 1u) % kPartsButtons[b].numPages);
        } else {
            d909CurBtn = b;
        }
        synthState->propagateNewPfm3Page();
    } else if (mainPage == 1 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_3) {
        synthState->fullState.mainPage = button - BUTTON_PFM3_1;
        synthState->propagateNewPfm3Page();
    } else if (mainPage == 2 && button >= BUTTON_PFM3_1 && button <= BUTTON_PFM3_6) {
        int grp = button - BUTTON_PFM3_1;
        setD909MuteGroup(timbre, grp, !isD909MuteGroupOn(timbre, grp));
        synthState->propagateNewPfm3Page();
    }
}

void drum909EditorTwoButtons(SynthState *synthState, int timbre, int button1, int button2) {
    if (synthState == 0 || synthState->fullState.mainPage != 2) return;
    if (button1 < BUTTON_PFM3_1 || button1 > BUTTON_PFM3_6
            || button2 < BUTTON_PFM3_1 || button2 > BUTTON_PFM3_6
            || button1 == button2) {
        return;
    }
    uint8_t b1 = (uint8_t) (button1 - BUTTON_PFM3_1);
    uint8_t b2 = (uint8_t) (button2 - BUTTON_PFM3_1);
    uint32_t now = HAL_GetTick();
    if (b1 != d909MuteComboAnchor || (now - d909MuteComboTick) >= 350u) {
        setD909MuteGroup(timbre, b1, !isD909MuteGroupOn(timbre, b1));
        d909MuteComboAnchor = b1;
    }
    setD909MuteGroup(timbre, b2, !isD909MuteGroupOn(timbre, b2));
    d909MuteComboTick = now;
    synthState->propagateNewPfm3Page();
}

void drum909EditorButtonLong(SynthState *synthState, int timbre, int button) {
    if (button < BUTTON_PFM3_1 || button > BUTTON_PFM3_6) return;
    int mainPage = synthState->fullState.mainPage;
    if (mainPage == 0) {
        uint8_t b = (uint8_t) (button - BUTTON_PFM3_1);
        uint8_t s = (d909SubPage[b] < kPartsButtons[b].numPages) ? d909SubPage[b] : 0u;
        uint8_t note = kPartsButtons[b].pages[s].auditionNote;
        if (note > 0u) {
            drum909NoteOn(timbre, note, 115u);
        }
    } else if (mainPage == 1 && button == BUTTON_PFM3_1) {
        drum909NoteOn(timbre, 36u, 115u);
    } else if (mainPage == 2) {
        static const uint8_t kMuteAudNotes[6] = { 36, 38, 41, 39, 42, 49 };
        drum909NoteOn(timbre, kMuteAudNotes[button - BUTTON_PFM3_1], 115u);
    }
}
