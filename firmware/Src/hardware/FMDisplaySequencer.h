/*
 * Copyright 2019 Xavier Hosxe
 *
 * Author: Xavier Hosxe (xavier . hosxe (at) gmail . com)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#ifndef FMDISPLAY_SEQUENCER
#define FMDISPLAY_SEQUENCER

#include "Common.h"
#include "FMDisplay.h"

class SynthState;
class TftDisplay;
class Sequencer;

enum SequencerButtonMode {
    SEQ_MODE_NORMAL = 0, // Perf (6-track overview)
    SEQ_MODE_MUTE,       // Quick Mute 1..6 overlay (long press B1)
    SEQ_MODE_STEP,       // Step sequencer
    SEQ_MODE_CC,         // Motion CC & dephasing
    SEQ_MODE_SCENE,      // Global performance modifiers & 4 Scenes (S1..S4)
    SEQ_MOD_LAST
};

class FMDisplaySequencer {
public:
    FMDisplaySequencer();

    void init(SynthState *synthState, TftDisplay *tft) {
        synthState_ = synthState;
        tft_ = tft;
    }
    void newTimbre(int instrument, int &refreshStatus, int &endRefreshStatus);
    void setSequencer(Sequencer *sequencer);
    void refreshSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus);
    void displayBeat();
    void tempoClick();
    void noteOn(int instrument, bool show);
    void encoderTurned(int instrument, int encoder, int ticks);
    void buttonPressed(int instrument, int button);
    void buttonLongPressed(int instrument, int button);
    void twoButtonsPressed(int button1, int button2);
    void encoderTurnedWhileButtonPressed(int encoder6, int ticks, int button);
    void* getValuePointer(int valueType, int encoder);
    void setRefreshStatusPointer(int *refreshStatus, int *endRefreshStatus) {
        refreshStatusP_ = refreshStatus;
        endRefreshStatusP_ = endRefreshStatus;
    }
    void refresh(int startRefreshStatus, int endRefreshStatus) {
        // Merge ranges safely so a small update never truncates an active screen redraw
        int rs = *refreshStatusP_;
        int ers = *endRefreshStatusP_;
        if (unlikely(rs != 0)) {
            *refreshStatusP_ = (rs > startRefreshStatus) ? rs : startRefreshStatus;
            *endRefreshStatusP_ = (ers < endRefreshStatus) ? ers : endRefreshStatus;
        } else {
            *refreshStatusP_ = startRefreshStatus;
            *endRefreshStatusP_ = endRefreshStatus;
        }
    }

    void updateCurrentData();

    void refreshAllInstruments() {
        refresh(14, 7);
    }


    void refreshInstrument(int instrument);

    void refreshActivated() {
        if (seqMode_ == SEQ_MODE_NORMAL || seqMode_ == SEQ_MODE_MUTE) {
            refresh(15, 15);
        }
    }

    void refreshMemory() {
        refresh(18, 18);
    }

    void refreshStepSeq() {
        refresh(16, 11);
    }

    void refreshStepCursor();

    void refreshPlayButton();

    void newNoteEntered(int instrument);

    SequencerButtonMode getSequencerMode() {
        return seqMode_;
    }

    uint8_t getBannerColor() const;

    const char* getSequenceName();

    void cleanCurrentState();

    void sequencerWasUpdated(uint8_t timbre, uint8_t seqValue, uint8_t newValue);

private:
    // Per-screen handlers (implemented in SeqScreenPerf.cpp, SeqScreenStep.cpp, SeqScreenCC.cpp)
    void refreshPerfScreenByStep(int instrument, int &refreshStatus, int &endRefreshStatus);
    void drawSeqButton(int instrument, uint8_t btn);
    void enterScreen(SequencerButtonMode mode, uint8_t viewingTrack = 0);
    void syncSeqTheme(int instrument, bool force = false);
    void refreshSceneScreenByStep(int &refreshStatus, int &endRefreshStatus);
    void refreshStepSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus);
    void refreshStepDetailByStep(int instrument, int &refreshStatus, int &endRefreshStatus);
    void refreshCCSequencerByStep(int instrument, int &refreshStatus, int &endRefreshStatus);
    void encoderTurnedPerf(int instrument, int encoder, int ticks);
    void encoderTurnedScene(int encoder, int ticks);
    void encoderTurnedStep(int instrument, int encoder, int ticks);
    void encoderTurnedCC(int instrument, int encoder, int ticks);
    void buttonPressedScene(int button);
    bool buttonPressedStep(int instrument, int button);
    void tempoClickPerf();
    void tempoClickScene();
    void tempoClickStep(int instrument);
    void tempoClickCC();
    int getActiveMaxSubSteps(int instrument) const;
    void alignStepCursor(int instrument);
    void moveStepCursor(int instrument, int stepDelta);
    bool resizeStepCursor(int instrument, int ticks);
    bool refreshSequence(int instrument);
    void clearSequence(int start, int end);
    void newNoteInSequence(int instrument, int start, int end, bool moreThanOneNote);

    TftDisplay *tft_;
    SynthState *synthState_;
    uint8_t valueChangedCounter_[NUMBER_OF_ENCODERS];
    Sequencer *sequencer_;
    int *refreshStatusP_;
    int *endRefreshStatusP_;
    SequencerButtonMode seqMode_;
    int stepCursor_;
    int stepSize_;
    int stepRedrawSequenceIndex_;
    int stepCurrentInstrument_;
    uint64_t stepCurrentData_;
};

#endif
