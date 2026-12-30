/*
 * FMDisplaySh101.h — SH-101 mono synthesizer editor for preenfm3-Evo.
 */
#ifndef HARDWARE_FMDISPLAY_SH101_H_
#define HARDWARE_FMDISPLAY_SH101_H_

#include <stdint.h>

class FirmwareTftDisplay;
class SynthState;

void sh101EditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void sh101EditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void sh101EditorButton(SynthState *synthState, int timbre, int button);
void sh101EditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_SH101_H_ */
