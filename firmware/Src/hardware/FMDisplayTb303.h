/*
 * FMDisplayTb303.h — TFT UI editor for the TB-303 Lite engine.
 */
#ifndef HARDWARE_FMDISPLAY_TB303_H_
#define HARDWARE_FMDISPLAY_TB303_H_

#include "FirmwareTftDisplay.h"
#include "SynthState.h"

void tb303EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void tb303EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void tb303EditorButton(SynthState *synthState, int timbre, int button);
void tb303EditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_TB303_H_ */
