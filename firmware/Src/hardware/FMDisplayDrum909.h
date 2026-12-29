/*
 * FMDisplayDrum909.h — 6-button TR-909 (9W9) parameter editor hooked into FMDisplayEditor.
 */
#ifndef HARDWARE_FMDISPLAY_DRUM909_H_
#define HARDWARE_FMDISPLAY_DRUM909_H_

class FirmwareTftDisplay;
class SynthState;

void drum909EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void drum909EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void drum909EditorButton(SynthState *synthState, int timbre, int button);
void drum909EditorTwoButtons(SynthState *synthState, int timbre, int button1, int button2);
void drum909EditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_DRUM909_H_ */
