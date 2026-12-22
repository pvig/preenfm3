/*
 * FMDisplayEfm.h — Cyan/Electric Blue editor for the 8-piece Liquid FM Drumkit (EFM).
 */
#ifndef HARDWARE_FMDISPLAY_EFM_H_
#define HARDWARE_FMDISPLAY_EFM_H_

class FirmwareTftDisplay;
class SynthState;

void efmEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void efmEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void efmEditorButton(SynthState *synthState, int timbre, int button);
void efmEditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_EFM_H_ */
