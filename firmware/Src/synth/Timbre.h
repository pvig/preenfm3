/*
 * Copyright 2013 Xavier Hosxe
 *
 * Author: Xavier Hosxe (xavier <.> hosxe < a t > gmail.com)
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

#ifndef TIMBRE_H_
#define TIMBRE_H_

#include "Common.h"

#include "Osc.h"
#include "Env.h"
#include "Lfo.h"
#include "LfoOsc.h"
#include "LfoEnv.h"
#include "LfoEnv2.h"
#include "LfoStepSeq.h"
#include "Matrix.h"
#include "note_stack.h"
#include "voice_allocator.h"
#include "event_scheduler.h"

extern const float panTable[];
class Voice;

enum {
    CLOCK_OFF,
    CLOCK_INTERNAL,
    CLOCK_EXTERNAL
};

class Timbre {
    friend class Synth;
    friend class Voice;
public:
    Timbre();
    virtual ~Timbre();
    void init(SynthState *synthState, int timbreNumber);
    void setVoiceNumber(int v, int n);
    void initVoicePointer(int n, Voice *voice);
    void updateArpegiatorInternalClock();
    void cleanNextBlock();
    void prepareMatrixForNewBlock();
    uint8_t voicesNextBlock();
    void glide();
    void voicesToTimbre(float volumeGain);
    bool hasRenderedAudio() const;
    bool isFx2Off() const { return params_.effect2.type == FILTER2_OFF; }
    uint8_t renderDrum909Block(float volumeGain);
    uint8_t renderSh101Block(float volumeGain);
    uint8_t renderFminiBlock(float volumeGain);
    uint8_t renderDrum606Block(float volumeGain);
    uint8_t renderEfmBlock(float volumeGain);
    uint8_t renderOrgBlock(float volumeGain);
    uint8_t renderSyrinxBlock(float volumeGain);
    uint8_t renderTb303Block(float volumeGain);
    void gateFx();
    void afterNewParamsLoad();
    void setNewValue(int index, struct ParameterDisplay *param, float newValue);
    void setNewEffecParam(int encoder);
    int getSeqStepValue(int whichStepSeq, int step);
    void setSeqStepValue(int whichStepSeq, int step, int value);
    int getSeqStepMode(int whichStepSeq, int step);
    void setSeqStepMode(int whichStepSeq, int step, int mode);
    // Arpegiator
    void arpeggiatorNoteOn(char note, char velocity);
    void arpeggiatorNoteOff(char note);
    void StartArpeggio();
    void StepArpeggio(uint8_t effectiveNumNotes = 0);
    void Start();
    void resetArpPatternState();
    void arpeggiatorSetHoldPedal(uint8_t value);
    void setLatchMode(uint8_t value);
    void setDirection(uint8_t value);
    void setNewBPMValue(float bpm);
    void setArpeggiatorClock(float bpm);
    void resetArpeggiator();
    uint16_t getArpeggiatorPattern() const;
    uint16_t getArpeggiatorAccentMask() const;
    int getArpeggiatorPatternLength() const;
    int getArpeggiatorStepMode() const;

    void noteOn(char note, char velocity);
    void noteOff(char note);

    void noteOnMPE(uint8_t channel, uint8_t note, uint8_t velocity);
    void noteOffMPE(uint8_t channel, uint8_t note, uint8_t velocityOff);

    void preenNoteOn(char note, char velocity, bool restored = false);
    inline void preenNoteOnUpdateMatrix(int voiceToUse, int note, int velocity);
    void preenNoteOff(char note, bool restoreHeldNotes = false);

    bool isZeroFadeActive() const {
        return zeroFadeBlocks_ > 0;
    }

    void addRemovalFade(float l, float r) {
        if (l == 0.0f && r == 0.0f) {
            return;
        }
        zeroFadeL_ += l;
        zeroFadeR_ += r;
        zeroFadeStepL_ = zeroFadeL_ * (1.0f / (4.0f * (float) BLOCK_SIZE));
        zeroFadeStepR_ = zeroFadeR_ * (1.0f / (4.0f * (float) BLOCK_SIZE));
        zeroFadeBlocks_ = 4;
    }

    void stepZeroFade(bool additive) {
        if (zeroFadeBlocks_ == 0) {
            if (!additive) {
                cleanNextBlock();
            }
            return;
        }
        float *sp = sampleBlock_;
        float l = zeroFadeL_;
        float r = zeroFadeR_;
        float stepL = zeroFadeStepL_;
        float stepR = zeroFadeStepR_;
        for (int s = 0; s < BLOCK_SIZE; s++) {
            l -= stepL;
            r -= stepR;
            if (additive) {
                *sp++ += l;
                *sp++ += r;
            } else {
                *sp++ = l;
                *sp++ = r;
            }
        }
        zeroFadeL_ = l;
        zeroFadeR_ = r;
        zeroFadeBlocks_--;
        if (zeroFadeBlocks_ == 0) {
            zeroFadeL_ = 0.0f;
            zeroFadeR_ = 0.0f;
        }
    }

    void numberOfVoicesChanged(uint8_t newNumberOfVoices) {
        if (likely(newNumberOfVoices > 0)) {
            numberOfVoiceInverse_ = 1.0f / (float) newNumberOfVoices;
        } else {
            numberOfVoiceInverse_ = 1.0f;
        }
        numberOfVoices_ = newNumberOfVoices;
        voice_allocator_.Init(newNumberOfVoices, getVoicePriorityMode(), voice_allocator_pool_, voice_allocator_lru_);
        if (newNumberOfVoices == 0) {
            if (!isZeroFadeActive()) {
                cleanNextBlock();
            }
            note_stack_.Clear();
            held_note_stack_.Clear();
            event_scheduler_.Init();
            arpRatchetActive_ = false;
            arpRatchetGateOpen_ = false;
            arpRatchetCount_ = 0;
            arpStrumCount_ = 0;
        }
    }

    uint8_t getVoicePriorityMode() const {
        float raw = params_.enginePriority.voicePriority;
        if (!(raw == raw) || raw < 0.0f) {
            return VOICE_PRIORITY_LAST_KEY;
        }
        int mode = (int) (raw + 0.5f);
        if (mode >= VOICE_PRIORITY_COUNT) {
            return VOICE_PRIORITY_LAST_KEY;
        }
        return (uint8_t) mode;
    }

    void updateVoicePriorityMode() {
        voice_allocator_.SetPriorityMode(getVoicePriorityMode());
    }

    uint8_t getCptPartMode() const {
        if (unlikely(mixerState_ == 0)) {
            return CPT_PART_ALL;
        }
        uint8_t mode = mixerState_->instrumentState_[timbreNumber_].cptPart;
        return (mode < CPT_PART_COUNT) ? mode : CPT_PART_ALL;
    }

    uint8_t getCptRuleMode() const {
        if (unlikely(mixerState_ == 0)) {
            return CPT_RULE_ALL;
        }
        uint8_t mode = mixerState_->instrumentState_[timbreNumber_].cptRule;
        return (mode < CPT_RULE_COUNT) ? mode : CPT_RULE_ALL;
    }

    void updateCounterpointMode(uint8_t debounceBlocks = 0);

    void lfoValueChange(int currentRow, int encoder, float newValue);

    void setHoldPedal(int value);

    void resetMatrixDestination(float oldValue);

    void setMatrixSource(enum SourceEnum source, float newValue);
    void setMatrixSourceMPE(uint8_t channel, enum SourceEnum source, float newValue);

    void setMatrixPolyAfterTouch(uint8_t note, float newValue);
    void verifyLfoUsed(int encoder, float oldValue, float newValue);

    void midiClockStop() {
        OnMidiStop();
    }

    bool isArpeggiatorActive() const {
        return params_.engineArp1.clock > 0.0f && running_ != 0;
    }

    int getArpStepTicks() const;

    void midiClockContinue(int songPosition);
    void midiClockStart();
    void midiClockSongPositionStep(int songPosition);

    struct OneSynthParams* getParamRaw() {
        return &params_;
    }

    float* getSampleBlock() {
        return sampleBlock_;
    }

    const float* getSampleBlock() const {
        return sampleBlock_;
    }

    int8_t voiceNumber_[MAX_NUMBER_OF_VOICES];

    // Midi note response
    // Midi Note Scale
    void updateMidiNoteScale(int scale);

    // Do matrix use LFO
    bool isLfoUsed(int lfo) {
        return lfoUSed_[lfo] > 0;
    }

    uint8_t getLowerNote() {
        return lowerNote_;
    }
    float getLowerNoteFrequency() {
        return lowerNoteFrequency;
    }

    char* getPresetName() {
        return params_.presetName;
    }

    float getNumberOfVoiceInverse() {
        return numberOfVoiceInverse_;
    }

    bool isUnisonMode() {
    	return params_.engine1.playMode == PLAY_MODE_UNISON;
    }

    void stopPlayingNow();


    void setMPESetting(uint8_t mpeSetting) {
        mpeSetting_ = mpeSetting;
    }

    uint8_t getMPESetting() {
        return mpeSetting_;
    }

    float getScaleFrequency(int noteIndex) const {
        return mixerState_->instrumentState_[timbreNumber_].scaleFrequencies[noteIndex & 0x7F];
    }

private:
    const NoteEntry& getHeldNoteForRestore() const;
    void restoreHeldNotes(uint8_t numberOfVoices);
    // Voicing & Counterpoint (implemented in TimbreVoicing.cpp)
    void initVoicingState();
    void resetVoicingState();
    void resetArpVoicingState();
    void onVoicingRawNoteOn(uint8_t note, uint8_t velocity);
    bool onVoicingDirectNoteOn(char note, char velocity);
    bool onVoicingDirectNoteOff(char note);
    void onVoicingVoiceNoteOn(uint8_t note);
    void onVoicingVoiceNoteOff(uint8_t note);
    uint8_t getVoicingActiveNote() const;
    void setVoicingLastOutputNote(uint8_t note);
    bool syncArpInternalClockFromMaster();
    void publishArpInternalClockState(bool ticked);
    void onArpStepTriggered(uint8_t curPatternStep);
    void updateArpAboveAnchor();
    uint8_t computeArpMirrorSingleNote(uint8_t rawNote) const;
    void tickVoicingBlock();
    int getChannelMasterTimbre() const;
    void getChannelStackInfo(int *outRank, int *outTotal, int *outMasterTimbre) const;
    uint8_t getEffectiveCptPart() const;
    int buildCounterpointPool(const NoteStack &stack, uint8_t *outIndices) const;
    void reconcileCounterpointDirectNotes();
    void pushCptRuleHistory(uint8_t note, uint8_t velocity);
    bool applyCptRuleDirect(uint8_t rule, uint8_t *inOutNote, uint8_t *inOutVel);
    bool applyCptRuleArp(uint8_t rule, int poolStep, int poolSize, uint8_t *inOutNote, uint8_t *inOutVel);

    // MiniPal Arpegiator
    void SendLater(uint8_t note, uint8_t velocity, uint8_t when, uint8_t tag);
    void SendScheduledNotes();
    void FlushQueue();
    void Tick();
    void OnMidiContinue();
    void OnMidiStart();
    void OnMidiStop();
    void OnMidiClock();
    void SendNote(uint8_t note, uint8_t velocity, int stepMode = -1);
    void updateArpRatchet();
    void stopArpRatchet();
    void updateArpStrum();
    void updateArpPresetCache(int pattern) const;

    /** --------------FX conf--------------  */
    void fxAfterBlock();
    __attribute__((noinline)) void fx2Flange(float matrixFilterFrequency, float matrixFilterParam2, float gainTmp);
    __attribute__((noinline)) void fx2Chorus(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2Dimension(float matrixFilterFrequency, float matrixFilterParam2, float gainTmp);
    __attribute__((noinline)) void fx2Doubler(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2Tripler(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2Bode(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2Wide(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2DelayCrunch(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2PingPong(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2Diffuser(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2Grain1(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2Grain2(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    __attribute__((noinline)) void fx2StereoBp(float matrixFilterFrequency, float matrixFilterParam2, float matrixFilterPan, float gainTmp);
    void initFx();
    float delayInterpolation(float readPos, float buffer[], int bufferLenM1);
    float delayInterpolation2(float readPos, float buffer[], int bufferLenM1, int offset);
    __attribute__((noinline)) float delayInterpolationHermite(float readPos, const float buffer[], int bufferLenM1, int offset);
    float hermiteInterpolation(float frac, float xm1, float x0, float x1, float x2);
    float iirFilter(float x, float a0, float *yn1, float *yn2, float *xn1, float *xn2);

    int prevFx2Type         = 0;

    #define delayBufferSize 2048

    static float delayBuffer[NUMBER_OF_TIMBRES][delayBufferSize];
    float *delayBuffer_;

    float param1S = 0;
    float matrixFilterFrequencyS = 0;
    float param2S = 0;
    float delaySize1 = 0, delaySize2 = 0, delaySize3 = 0;
    float feedback            = 0;
    float shift = 0,   shift2 = 0;
    int delayWritePos         = 0;
    float delayWritePosF      = 0;
    float delayReadPos        = 0;
    float delayReadPos2       = 0;
    float delayReadFrac       = 0;
    float delayReadFrac2      = 0;
    
    float low1 = 0, band1 = 0;
    float low2 = 0, band2 = 0;
    float low3 = 0, band3 = 0;
    float low4 = 0, band4 = 0;
    float low5 = 0, band5 = 0;
    float low6 = 0, band6 = 0;

    float feedbackInput = 0;

    // hp filter
    float hp_in_y0 = 0;
    float hp_in_y1 = 0;
    float hp_in_x1 = 0;
    float hp_in2_y0 = 0;
    float hp_in2_y1 = 0;
    float hp_in2_x1 = 0;

    // allpass filters
    float _ly1 = 0;
    float _lx1 = 0;
    float _ly2 = 0;
    float _lx2 = 0;

    // frequency shifter / lowpass filter (hb1 - hb3) / allpass hb4 / hipass hb5
    float hb1_x1 = 0, hb1_x2 = 0, hb1_y1 = 0, hb1_y2 = 0;
    float hb2_x1 = 0, hb2_x2 = 0, hb2_y1 = 0, hb2_y2 = 0;
    float hb3_x1 = 0, hb3_x2 = 0, hb3_y1 = 0, hb3_y2 = 0;
    float hb4_x1 = 0, hb4_x2 = 0, hb4_y1 = 0, hb4_y2 = 0;
    float hb5_x1 = 0, hb5_x2 = 0, hb5_y1 = 0, hb5_y2 = 0;
    float hb6_x1 = 0, hb6_x2 = 0, hb6_y1 = 0, hb6_y2 = 0;
    float hb7_x1 = 0, hb7_x2 = 0, hb7_y1 = 0, hb7_y2 = 0;
    float hb8_x1 = 0, hb8_x2 = 0, hb8_y1 = 0, hb8_y2 = 0;

    float* hb_x1[8] = {&hb1_x1, &hb2_x1, &hb3_x1, &hb4_x1, &hb5_x1, &hb6_x1, &hb7_x1, &hb8_x1};
    float* hb_x2[8] = {&hb1_x2, &hb2_x2, &hb3_x2, &hb4_x2, &hb5_x2, &hb6_x2, &hb7_x2, &hb8_x2};
    float* hb_y1[8] = {&hb1_y1, &hb2_y1, &hb3_y1, &hb4_y1, &hb5_y1, &hb6_y1, &hb7_y1, &hb8_y1};
    float* hb_y2[8] = {&hb1_y2, &hb2_y2, &hb3_y2, &hb4_y2, &hb5_y2, &hb6_y2, &hb7_y2, &hb8_y2};

    float phase1 = 0;
    float samplen1 = 0;

    // diffuser
    int inputWritePos1     = 0;
    int inputWritePos2     = 0;
    int inputWritePos3     = 0;
    int inputWritePos4     = 0;
    int inputWritePos5     = 0;
    static constexpr int inputBufferLen1 = 126;
    static constexpr int inputBufferLen2 = 180;
    static constexpr int inputBufferLen3 = 204;
    static constexpr int inputBufferLen4 = 245;
    static constexpr int inputBufferLen5 = 269;

    // granulator
    enum GRAIN_PARAMS {
        GRAIN_RAMP = 0,
        GRAIN_POS,
        GRAIN_SIZE,
        GRAIN_CURRENT_SHIFT,
        GRAIN_NEXT_SHIFT,
        GRAIN_INC,
        GRAIN_VOL,
        GRAIN_PAN
    };
    // karplus strong
    enum KARPLUS_PARAMS {
        KARPLUS_RAMP = 0,
        KARPLUS_POS,
        KARPLUS_SIZE,
        KARPLUS_RAMP_INC,
        KARPLUS_F_DAMP,
        KARPLUS_FDBK,
        KARPLUS_VELO,
        KARPLUS_PAN
    };

    uint8_t grainNext = 0, grainPrev = 0;
    float grainTable[3][9] = {
        {1, 1, 1, 0, 0, 0, 1, 0.5f},
        {1, 1, 1, 0, 0, 0, 1, 0.5f},
        {1, 1, 1, 0, 0, 0, 1, 0.5f}
    };
    float lockA, lockB, loopSize = 20;

    bool newNotePlayed;
    
    /** --------------end of FX conf--------------  */

    int8_t timbreNumber_;
    struct OneSynthParams params_;
    struct MixerState *mixerState_;
    float sampleBlock_[BLOCK_SIZE * 2];
    float *sbMax_;
    float numberOfVoiceInverse_;
    // numberOfVoices is to be used instead of params.engine1.numberOfVoice
    // Because numberOfVoices can be just incremented, and we're not sure the voice is ready.
    // numberOfVoices is incremented after the new voices are initialized and ready to use.
    float numberOfVoices_;

    float mixerGain_;
    Voice *voices_[MAX_NUMBER_OF_VOICES];
    bool holdPedal_;
    int8_t lastPlayedNote_;

    // 6 oscillators Max
    Osc osc1_;
    Osc osc2_;
    Osc osc3_;
    Osc osc4_;
    Osc osc5_;
    Osc osc6_;

    // And their 6 envelopes
    Env env1_;
    Env env2_;
    Env env3_;
    Env env4_;
    Env env5_;
    Env env6_;

    // Must recompute LFO steps ?
    bool recomputeNext_;
    float currentGate_;
    // Arpeggiator
    float ticksEveryNCalls_;
    float arpegiatorStep_;
    NoteStack note_stack_;
    NoteStack held_note_stack_;
    ambika::VoiceAllocator voice_allocator_;
    uint8_t voice_allocator_pool_[MAX_NUMBER_OF_VOICES];
    uint8_t voice_allocator_lru_[MAX_NUMBER_OF_VOICES];
    EventScheduler event_scheduler_;

    uint8_t running_;
    uint8_t latch_;
    uint8_t tick_;
    uint8_t idle_ticks_;
    uint16_t bitmask_;
    int8_t current_direction_;
    int8_t current_octave_;
    int8_t current_step_;
    int8_t start_step_;
    uint8_t ignore_note_off_messages_;
    uint8_t recording_;
    uint8_t chord_cycle_;

    uint16_t extClockCounter_;
    float extBlocksPerTick_;
    float arpRatchetSubBlocks_;
    float arpRatchetGateBlocks_;
    float arpRatchetTotalBlocks_;
    float arpRatchetElapsedBlocks_;
    float arpRatchetSubElapsed_;
    uint8_t arpRatchetNotes_[8];
    uint8_t arpRatchetCount_;
    uint8_t arpRatchetVelocity_;
    uint8_t arpRatchetHitIndex_;
    uint8_t arpRatchetSubDiv_;
    int8_t arpRatchetSign_;
    bool arpRatchetGateOpen_;
    bool arpRatchetActive_;

    uint8_t arpStrumNotes_[8];
    uint8_t arpStrumVelocities_[8];
    uint16_t arpStrumDelay_[8];
    uint8_t arpStrumCount_;
    uint8_t arpPendingStepMode_;
    float arpSwingStepScale_;
    mutable uint8_t arpPresetCachePattern_;
    mutable uint8_t arpPresetCacheSeed_;
    mutable uint16_t arpPresetCacheAcc_;
    mutable uint16_t arpPresetCacheTie_;
    mutable uint16_t arpPresetCacheOct_;
    mutable uint16_t arpPresetCacheRt_;
    mutable uint16_t arpPresetCacheOctDown_;
    mutable uint16_t arpPresetCacheDyad_;
    mutable uint16_t arpPresetCacheChord_;
    mutable uint16_t arpPresetCacheSlap_;

    // lfoUsed
    uint8_t lfoUSed_[NUMBER_OF_LFO];
    uint8_t lowerNote_;
    float lowerNoteFrequency;
    bool lowerNoteReleased_;
    float zeroFadeL_;
    float zeroFadeR_;
    float zeroFadeStepL_;
    float zeroFadeStepR_;
    uint8_t zeroFadeBlocks_;

    // Unison phase
    static float unisonPhase[14];

    uint8_t mpeSetting_;

};

#endif /* TIMBRE_H_ */
