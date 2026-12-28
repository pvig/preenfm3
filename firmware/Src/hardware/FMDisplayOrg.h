/*
 * FMDisplayOrg.h — Warm Amber/Earth editor for the 8-piece Organic Percussion engine (ORG).
 */
#ifndef HARDWARE_FMDISPLAY_ORG_H_
#define HARDWARE_FMDISPLAY_ORG_H_

class FirmwareTftDisplay;
class SynthState;

void orgEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void orgEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void orgEditorButton(SynthState *synthState, int timbre, int button);
void orgEditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_ORG_H_ */
