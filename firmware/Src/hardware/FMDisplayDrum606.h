/*
 * FMDisplayDrum606.h — Silver/Red TR-606 (Drumatix) editor for preenfm3-Evo.
 */
#ifndef HARDWARE_FMDISPLAY_DRUM606_H_
#define HARDWARE_FMDISPLAY_DRUM606_H_

class FirmwareTftDisplay;
class SynthState;

void drum606EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void drum606EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void drum606EditorButton(SynthState *synthState, int timbre, int button);
void drum606EditorTwoButtons(SynthState *synthState, int timbre, int button1, int button2);
void drum606EditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_DRUM606_H_ */
