/*
 * FMDisplayTb303.h — V2-aligned TB-303 (Open303 + Devilfish + RAT) editor for preenfm3-Evo.
 */
#ifndef HARDWARE_FMDISPLAY_TB303_H_
#define HARDWARE_FMDISPLAY_TB303_H_

class FirmwareTftDisplay;
class SynthState;

void tb303EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void tb303EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void tb303EditorButton(SynthState *synthState, int timbre, int button);
void tb303EditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_TB303_H_ */
