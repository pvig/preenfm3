/*
 * FMDisplayFmini.h — V2-aligned FMini (Minimoog VA) editor for preenfm3-Evo.
 */
#ifndef HARDWARE_FMDISPLAY_FMINI_H_
#define HARDWARE_FMDISPLAY_FMINI_H_

class FirmwareTftDisplay;
class SynthState;

void fminiEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void fminiEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void fminiEditorButton(SynthState *synthState, int timbre, int button);
void fminiEditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_FMINI_H_ */
