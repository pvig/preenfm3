/*
 * FMDisplaySyrinx.h — Forest/Bioacoustic editor for the Syrinx birdsong engine (SYR).
 */
#ifndef HARDWARE_FMDISPLAY_SYRINX_H_
#define HARDWARE_FMDISPLAY_SYRINX_H_

class FirmwareTftDisplay;
class SynthState;

void syrinxEditorRefresh(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int &refreshStatus, int &endRefreshStatus);
void syrinxEditorEncoder(FirmwareTftDisplay *tft, SynthState *synthState, int timbre, int encoder6, int ticks);
void syrinxEditorButton(SynthState *synthState, int timbre, int button);
void syrinxEditorButtonLong(SynthState *synthState, int timbre, int button);

#endif /* HARDWARE_FMDISPLAY_SYRINX_H_ */
