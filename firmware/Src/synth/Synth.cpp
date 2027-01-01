/*
 * Copyright 2013 Xavier Hosxe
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

#include "stm32h7xx_hal.h"

#if defined(__GNUC__)
#pragma GCC diagnostic ignored "-Wsequence-point"
#endif

#include "Synth.h"
#include "Drum909Timbre.h"
#include "Sh101Timbre.h"
#include "FminiTimbre.h"
#include "Drum606Timbre.h"
#include "EfmTimbre.h"
#include "OrgTimbre.h"
#include "SyrinxTimbre.h"
#include "Tb303Timbre.h"
#include "Menu.h"
#include "Sequencer.h"
#include "MidiDecoder.h"
#include <math.h>

extern MidiDecoder midiDecoder;

extern RNG_HandleTypeDef hrng;
extern float noise[32];
static float zeroVoiceFade[NUMBER_OF_TIMBRES];

Synth::Synth(void) {
}

Synth::~Synth(void) {
}

inline
float sqrt3(const float x)
{
  union
  {
    int i;
    float x;
  } u;

  u.x = x;
  u.i = (1 << 29) + (u.i >> 1) - (1 << 22);
  return u.x;
}

// Per-(timbre, note) reference count for multi-sequencer MIDI channel convergence (0 bytes DTCMRAM)
static uint8_t seqTimbreNoteRef[NUMBER_OF_TIMBRES][128] __attribute__((section(".ram_d3")));

static void clearSeqNoteRef(int timbre) {
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        return;
    }
    for (int n = 0; n < 128; ++n) {
        seqTimbreNoteRef[timbre][n] = 0;
    }
}

void Synth::init(SynthState *synthState) {
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        for (uint16_t k = 0; k < (sizeof(struct OneSynthParams) / sizeof(float)); k++) {
            ((float*) &timbres_[t].params_)[k] = ((float*) &preenMainPreset)[k];
        }
        timbres_[t].init(synthState, t);
        for (int v = 0; v < MAX_NUMBER_OF_VOICES; v++) {
            timbres_[t].initVoicePointer(v, &voices_[v]);
        }
    }

    newTimbre(0);
    for (int k = 0; k < MAX_NUMBER_OF_VOICES; k++) {
        voices_[k].init();
    }
    rebuidVoiceAllTimbre();
    // Here synthState is already initialized
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        timbres_[t].numberOfVoicesChanged(this->synthState_->mixerState.instrumentState_[t].numberOfVoices);
        smoothVolume_[t] = 0.0f;
        smoothPan_[t] = 0.0f;

        // Default is No compressor
        // We set the sample rate /32 because we update the env only once per BLOCK
        instrumentCompressor_[t].setSampleRate(PREENFM_FREQUENCY / 32.0f);
        instrumentCompressor_[t].setRatio(1.0f);
        instrumentCompressor_[t].setThresh(1000.0f);
        instrumentCompressor_[t].setKnee(0.0f);
        instrumentCompressor_[t].setMakeup(0.0f);
        instrumentCompressor_[t].setAttack(10.0f);
        instrumentCompressor_[t].setRelease(100.0f);
    }

    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        clearSeqNoteRef(t);
    }
    drum909InitAll();
    // Cpu usage
    cptCpuUsage_ = 0;
    totalCyclesUsedInSynth_ = 0;
    numberOfPlayingVoices_ = 0;
    cpuUsage_ = 0.0f;
    totalNumberofCyclesInv_ = 1 / (SystemCoreClock * 32.0f * PREENFM_FREQUENCY_INVERSED);

}

void Synth::noteOn(int timbre, char note, char velocity) {
    if (sequencer_->handleKeyTransposeNote((uint8_t) timbre, (uint8_t) note, true)) {
        return;
    }
    timbres_[timbre].noteOn(note, velocity);

}

void Synth::noteOff(int timbre, char note) {
    if (sequencer_->handleKeyTransposeNote((uint8_t) timbre, (uint8_t) note, false)) {
        return;
    }
    timbres_[timbre].noteOff(note);
}

void Synth::noteOnFromSequencer(uint8_t timbre, int16_t note, uint8_t velocity) {
    if (unlikely(timbre >= NUMBER_OF_TIMBRES || note <= 0 || note >= 127)) {
        return;
    }
    uint8_t n = (uint8_t) note;
    uint8_t srcCh = synthState_->mixerState.instrumentState_[timbre].midiChannel;
    uint8_t outCh = (srcCh > 0u && srcCh <= 16u) ? (uint8_t) (srcCh - 1u) : timbre;
    bool isZeroVoice = (synthState_->mixerState.instrumentState_[timbre].numberOfVoices == 0);
    midiDecoder.enqueueSequencerNote(outCh, isZeroVoice, true, n, velocity);
    if (srcCh == 0) {
        // Omni source track: route only to its own timbre to avoid triggering all 6 timbres unintentionally
        const MixerInstrumentState &inst = synthState_->mixerState.instrumentState_[timbre];
        if (inst.numberOfVoices > 0 && n >= inst.firstNote && n <= inst.lastNote) {
            if (seqTimbreNoteRef[timbre][n] > 0u) {
                timbres_[timbre].noteOff((char) n);
            }
            if (seqTimbreNoteRef[timbre][n] < 255u) {
                seqTimbreNoteRef[timbre][n]++;
            }
            timbres_[timbre].noteOn((char) n, (char) velocity);
        }
        return;
    }

    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        const MixerInstrumentState &inst = synthState_->mixerState.instrumentState_[t];
        if (inst.numberOfVoices == 0) {
            continue;
        }
        if (inst.midiChannel != srcCh && inst.midiChannel != 0) {
            continue;
        }
        if (n < inst.firstNote || n > inst.lastNote) {
            continue;
        }
        if (seqTimbreNoteRef[t][n] > 0u) {
            timbres_[t].noteOff((char) n);
        }
        if (seqTimbreNoteRef[t][n] < 255u) {
            seqTimbreNoteRef[t][n]++;
        }
        timbres_[t].noteOn((char) n, (char) velocity);
    }
}

void Synth::noteOffFromSequencer(uint8_t timbre, int16_t note) {
    if (unlikely(timbre >= NUMBER_OF_TIMBRES || note <= 0 || note >= 127)) {
        return;
    }
    uint8_t n = (uint8_t) note;
    uint8_t srcCh = synthState_->mixerState.instrumentState_[timbre].midiChannel;
    uint8_t outCh = (srcCh > 0u && srcCh <= 16u) ? (uint8_t) (srcCh - 1u) : timbre;
    bool isZeroVoice = (synthState_->mixerState.instrumentState_[timbre].numberOfVoices == 0);
    midiDecoder.enqueueSequencerNote(outCh, isZeroVoice, false, n, 0u);
    if (srcCh == 0) {
        if (seqTimbreNoteRef[timbre][n] > 0u) {
            seqTimbreNoteRef[timbre][n]--;
        }
        if (seqTimbreNoteRef[timbre][n] == 0u) {
            timbres_[timbre].noteOff((char) n);
        }
        return;
    }

    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        const MixerInstrumentState &inst = synthState_->mixerState.instrumentState_[t];
        if (inst.midiChannel != srcCh && inst.midiChannel != 0) {
            continue;
        }
        if (seqTimbreNoteRef[t][n] > 0u) {
            seqTimbreNoteRef[t][n]--;
            if (seqTimbreNoteRef[t][n] == 0u) {
                timbres_[t].noteOff((char) n);
            }
        }
    }
}

void Synth::ccFromSequencer(uint8_t timbre, uint8_t cc, uint8_t value) {
    if (timbre < NUMBER_OF_TIMBRES && synthState_ != 0) {
        uint8_t eng = synthState_->mixerState.instrumentState_[timbre].engineType;
        if (eng == TIMBRE_ENGINE_303 && sh101HandleMidiCC(timbre, cc, value)) {
            return;
        }
        if (eng == TIMBRE_ENGINE_FMINI && fminiHandleMidiCC(timbre, cc, value)) {
            return;
        }
        if (eng == TIMBRE_ENGINE_TB303 && tb303HandleMidiCC(timbre, cc, value)) {
            return;
        }
    }
    midiDecoder.applyCCFromSequencer(timbre, cc, value);
}

bool Synth::ccFloatFromSequencer(uint8_t timbre, uint8_t cc, float normValue) {
    return midiDecoder.applyMatrixCCFloatFromSequencer(timbre, cc, normValue);
}

void Synth::sendMidiCCOut(uint8_t cc, uint8_t value) {
    midiDecoder.sendGlobalMidiCCOut(cc, value);
}

bool Synth::isArpDetached() const {
    return (synthState_ != 0 && synthState_->fullState.midiConfigValue[MIDICONFIG_ARPEGGIATOR_IN_PRESET] == 0);
}

bool Synth::isTimbreActive(uint8_t timbre) const {
    return (timbre < NUMBER_OF_TIMBRES && synthState_ != 0
            && synthState_->mixerState.instrumentState_[timbre].numberOfVoices > 0);
}

static float scDuckEnv = 0.0f;

void synthTriggerSidechain(uint8_t velocity) {
    float v = (float) velocity * (1.0f / 127.0f);
    if (!isfinite(scDuckEnv) || scDuckEnv < 0.0f) scDuckEnv = 0.0f;
    if (v > scDuckEnv) {
        scDuckEnv = v;
    }
}

bool Synth::isTimbreDrum909(uint8_t timbre) const {
    return (timbre < NUMBER_OF_TIMBRES && synthState_ != 0
            && synthState_->mixerState.instrumentState_[timbre].engineType == TIMBRE_ENGINE_909);
}

bool Synth::isTimbreTb303(uint8_t timbre) const {
    if (timbre >= NUMBER_OF_TIMBRES || synthState_ == 0) return false;
    uint8_t eng = synthState_->mixerState.instrumentState_[timbre].engineType;
    return (eng == TIMBRE_ENGINE_303 || eng == TIMBRE_ENGINE_TB303);
}

bool Synth::isTimbreDrum606(uint8_t timbre) const {
    return (timbre < NUMBER_OF_TIMBRES && synthState_ != 0
            && synthState_->mixerState.instrumentState_[timbre].engineType == TIMBRE_ENGINE_606);
}

bool Synth::isTimbreEfm(uint8_t timbre) const {
    return (timbre < NUMBER_OF_TIMBRES && synthState_ != 0
            && synthState_->mixerState.instrumentState_[timbre].engineType == TIMBRE_ENGINE_EFM);
}

bool Synth::isTimbreOrg(uint8_t timbre) const {
    return (timbre < NUMBER_OF_TIMBRES && synthState_ != 0
            && synthState_->mixerState.instrumentState_[timbre].engineType == TIMBRE_ENGINE_ORG);
}

bool Synth::isTimbreSyrinx(uint8_t timbre) const {
    return (timbre < NUMBER_OF_TIMBRES && synthState_ != 0
            && synthState_->mixerState.instrumentState_[timbre].engineType == TIMBRE_ENGINE_SYRINX);
}

uint8_t Synth::getUserCC(uint8_t idx) const {
    if (synthState_ == 0 || idx >= 4u) {
        return 0u;
    }
    return synthState_->mixerState.userCC_[idx];
}

uint8_t Synth::getTimbreMidiChannel(uint8_t timbre) const {
    if (timbre >= NUMBER_OF_TIMBRES || synthState_ == 0) {
        return 0u;
    }
    return synthState_->mixerState.instrumentState_[timbre].midiChannel;
}

void Synth::getTimbreArpState(uint8_t timbre, uint8_t out[7]) {
    if (timbre >= NUMBER_OF_TIMBRES) {
        return;
    }
    const OneSynthParams *p = timbres_[timbre].getParamRaw();
    out[0] = (uint8_t) (p->engineArp1.clock + 0.5f);
    out[1] = (uint8_t) (p->engineArp1.direction + 0.5f);
    out[2] = (uint8_t) (p->engineArp1.octave + 0.5f);
    out[3] = (uint8_t) (p->engineArp2.pattern + 0.5f);
    out[4] = (uint8_t) (p->engineArp2.division + 0.5f);
    out[5] = (uint8_t) (p->engineArp2.duration + 0.5f);
    out[6] = (uint8_t) (p->engineArp2.latche + 0.5f);
}

void Synth::setTimbreArpState(uint8_t timbre, const uint8_t in[7]) {
    if (timbre >= NUMBER_OF_TIMBRES || !isArpDetached()) {
        return;
    }
    setNewValueFromMidi(timbre, ROW_ARPEGGIATOR1, ENCODER_ARPEGGIATOR_CLOCK, (float) in[0]);
    setNewValueFromMidi(timbre, ROW_ARPEGGIATOR1, ENCODER_ARPEGGIATOR_DIRECTION, (float) in[1]);
    setNewValueFromMidi(timbre, ROW_ARPEGGIATOR1, ENCODER_ARPEGGIATOR_OCTAVE, (float) in[2]);
    setNewValueFromMidi(timbre, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_PATTERN, (float) in[3]);
    setNewValueFromMidi(timbre, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_DIVISION, (float) in[4]);
    setNewValueFromMidi(timbre, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_DURATION, (float) in[5]);
    setNewValueFromMidi(timbre, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_LATCH, (float) in[6]);
}

void Synth::midiClockContinue(int songPosition, bool tellSequencer) {
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        timbres_[t].midiClockContinue(songPosition);
    }
    if (tellSequencer) {
        sequencer_->onMidiContinue(songPosition);
    }
}

void Synth::midiClockStart(bool tellSequencer) {
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        timbres_[t].midiClockStart();
    }
    if (tellSequencer) {
        sequencer_->onMidiStart();
    }
}

void Synth::midiClockStop(bool tellSequencer) {
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        timbres_[t].midiClockStop();
    }
    if (tellSequencer) {
        sequencer_->onMidiStop();
    }
}

void Synth::midiTick(bool tellSequencer) {
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        timbres_[t].OnMidiClock();
    }
    if (tellSequencer) {
        sequencer_->onMidiClock();
    }
}

void Synth::midiClockSetSongPosition(int songPosition, bool tellSequencer) {
    if (tellSequencer) {
        sequencer_->midiClockSetSongPosition(songPosition);
    }
}

void Synth::setHoldPedal(int timbre, int value) {
    timbres_[timbre].setHoldPedal(value);
}

void Synth::allNoteOffQuick(int timbre) {
    clearSeqNoteRef(timbre);
    timbres_[timbre].held_note_stack_.Clear();
    timbres_[timbre].voice_allocator_.Clear();
    sh101AllNotesOff(timbre);
    fminiAllNotesOff(timbre);
    int numberOfVoices = this->synthState_->mixerState.instrumentState_[timbre].numberOfVoices;
    for (int k = 0; k < numberOfVoices; k++) {
        // voice number k of timbre
        int n = timbres_[timbre].voiceNumber_[k];
        if (voices_[n].isPlaying()) {
            voices_[n].noteOffQuick();
        }
    }
}

void Synth::stopArpegiator(int timbre) {
    timbres_[timbre].resetArpeggiator();
}


void Synth::allNoteOff(int timbre) {
    clearSeqNoteRef(timbre);
    timbres_[timbre].held_note_stack_.Clear();
    timbres_[timbre].voice_allocator_.ClearNotes();
    sh101AllNotesOff(timbre);
    fminiAllNotesOff(timbre);
    int numberOfVoices = this->synthState_->mixerState.instrumentState_[timbre].numberOfVoices;
    for (int k = 0; k < numberOfVoices; k++) {
        // voice number k of timbre
        int n = timbres_[timbre].voiceNumber_[k];
        if (voices_[n].isPlaying() && !voices_[n].isReleased()) {
            voices_[n].noteOff();
        }
    }
}

void Synth::allSoundOff(int timbre) {
    clearSeqNoteRef(timbre);
    timbres_[timbre].held_note_stack_.Clear();
    timbres_[timbre].voice_allocator_.Clear();
    sh101AllNotesOff(timbre);
    fminiAllNotesOff(timbre);
    int numberOfVoices = this->synthState_->mixerState.instrumentState_[timbre].numberOfVoices;
    for (int k = 0; k < numberOfVoices; k++) {
        // voice number k of timbre
        int n = timbres_[timbre].voiceNumber_[k];
        voices_[n].killNow();
    }
}

void Synth::allSoundOff() {
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        clearSeqNoteRef(t);
        timbres_[t].held_note_stack_.Clear();
        timbres_[t].voice_allocator_.Clear();
        sh101AllNotesOff(t);
        fminiAllNotesOff(t);
    }
    for (int k = 0; k < MAX_NUMBER_OF_VOICES; k++) {
        voices_[k].killNow();
    }
}

bool Synth::isPlaying() {
    for (int k = 0; k < MAX_NUMBER_OF_VOICES; k++) {
        if (voices_[k].isPlaying()) {
            return true;
        }
    }
    return false;
}

static inline void mixMonoToChannel(int32_t *dest, const int32_t *endDest, const float *source, float halfMult, int offset) {
    dest += offset;
    while (dest < endDest) {
        float sL = source[0];
        float sR = source[1];
        source += 2;
        *dest += (int32_t) ((sL + sR) * halfMult);
        dest += 2;
    }
}

__attribute__((section(".itcm_text")))
void Synth::mixAndPan(int32_t *dest, float *source, float &pan, float sampleMultipler) {
    float sampleR, sampleL;
    if (likely(pan == 0.0f)) {
        for (int s = 0; s < BLOCK_SIZE; s++) {
            sampleL = *(source++);
            sampleR = *(source++);

            *dest++ += (int32_t) (sampleR * sampleMultipler);
            *dest++ += (int32_t) (sampleL * sampleMultipler);
        }
        return;
    } else if (likely(pan > 0.0f)) {
        float panMult = pan * sampleMultipler;
        float oneMinusPanMult = (1.0f - pan) * sampleMultipler;
        for (int s = 0; s < BLOCK_SIZE; s++) {
            sampleL = *(source++);
            sampleR = *(source++);

            *dest++ += (int32_t) (sampleR * sampleMultipler + sampleL * panMult);
            *dest++ += (int32_t) (sampleL * oneMinusPanMult);
        }
    } else {
        float onePlusPanMult = (1.0f + pan) * sampleMultipler;
        float minusPanMult = -pan * sampleMultipler;
        for (int s = 0; s < BLOCK_SIZE; s++) {
            sampleL = *(source++);
            sampleR = *(source++);
            *dest++ += (int32_t) (sampleR * onePlusPanMult);
            *dest++ += (int32_t) (sampleL * sampleMultipler + sampleR * minusPanMult);
        }
    }
    if (fabsf(pan) < 1e-5f) {
        pan = 0.0f;
    }
}

/**
 * return : outputSaturated bit field
 */

uint8_t Synth::buildNewSampleBlock(int32_t *buffer1, int32_t *buffer2, int32_t *buffer3) {
    uint8_t outputSaturated = 0;

    CYCLE_MEASURE_START(cycles_all_)
    ;

    // Direct hardware RNG register read (lock-free, no polling loop in Audio ISR)
    uint32_t random32bit;
    if (likely((hrng.Instance->SR & RNG_SR_DRDY) != 0u)) {
        random32bit = hrng.Instance->DR;
    } else {
        random32bit = (uint32_t) (noise[31] * 2147483647.0f);
    }

    noise[0] = (random32bit & 0xffff) * .000030518f - 1.0f; // value between -1 and 1.
    noise[1] = (random32bit >> 16) * .000030518f - 1.0f; // value between -1 and 1.
    for (int noiseIndex = 2; noiseIndex < 32;) {
        random32bit = 214013 * random32bit + 2531011;
        noise[noiseIndex++] = (random32bit & 0xffff) * .000030518f - 1.0f; // value between -1 and 1.
        noise[noiseIndex++] = (random32bit >> 16) * .000030518f - 1.0f; // value between -1 and 1.
    }

    numberOfPlayingVoices_ = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {

        // timbres_[t].cleanNextBlock();
        if (likely(this->synthState_->mixerState.instrumentState_[t].numberOfVoices > 0)) {
            uint8_t eng = this->synthState_->mixerState.instrumentState_[t].engineType;
            if (eng == TIMBRE_ENGINE_909 || eng == TIMBRE_ENGINE_303 || eng == TIMBRE_ENGINE_FMINI || eng == TIMBRE_ENGINE_606 || eng == TIMBRE_ENGINE_EFM || eng == TIMBRE_ENGINE_ORG || eng == TIMBRE_ENGINE_SYRINX || eng == TIMBRE_ENGINE_TB303) {
                timbres_[t].updateArpegiatorInternalClock();
                continue;
            }
            timbres_[t].updateArpegiatorInternalClock();
            // optionally glide
            timbres_[t].glide();
            //
            timbres_[t].prepareMatrixForNewBlock();
            // render all voices in their own buffer
            numberOfPlayingVoices_ += timbres_[t].voicesNextBlock();
        }
    }

    // Dispatch the timbres on the different out !!

    int32_t *cb1 = buffer1;
    const int32_t *endcb1 = buffer1 + 64;
    int32_t *cb2 = buffer2;
    const int32_t *endcb2 = buffer2 + 64;
    int32_t *cb3 = buffer3;
    const int32_t *endcb3 = buffer3 + 64;

    while (cb1 < endcb1) {
        *cb1++ = 0;
        *cb1++ = 0;
        *cb2++ = 0;
        *cb2++ = 0;
        *cb3++ = 0;
        *cb3++ = 0;
    }

    // fxBus - prepare empty mixing block
    FxBus* fxBus = &this->synthState_->mixerState.fxBus_;
    fxBus->mixSumInit();

    bool timbreActive[NUMBER_OF_TIMBRES];
    // Global velocity-weighted Kick Sidechain ducking (block-rate decay, 4 B .bss zero-initialized)
    const float rawDepth = synthState_->mixerState.scDuckDepth_;
    const float rawRel   = synthState_->mixerState.scDuckRelease_;
    const float scDepth  = (isfinite(rawDepth) && rawDepth > 0.0f) ? (rawDepth > 1.0f ? 1.0f : rawDepth) : 0.0f;
    const float scRel    = (isfinite(rawRel) && rawRel > 0.0f) ? (rawRel > 1.0f ? 1.0f : rawRel) : 0.32f;
    const float scRelMs  = 60.0f + scRel * 190.0f; // 60..250 ms
    const float scDecay  = expf(-4.6f * ((float) BLOCK_SIZE / ((float) PREENFM_FREQUENCY * 0.001f * scRelMs)));
    if (!isfinite(scDuckEnv) || scDuckEnv < 0.0f) scDuckEnv = 0.0f;
    if (scDuckEnv > 1.0f) scDuckEnv = 1.0f;
    const float scGain   = (scDepth > 0.005f && scDuckEnv > 0.002f)
        ? (1.0f - (scDepth * 0.75f) * scDuckEnv)
        : 1.0f;
    scDuckEnv *= scDecay;
    if (scDuckEnv < 0.001f) scDuckEnv = 0.0f;

    for (int timbre = 0; timbre < NUMBER_OF_TIMBRES; timbre++) {
        uint8_t eng = this->synthState_->mixerState.instrumentState_[timbre].engineType;
        bool isFadingOut = false;
        float fadeMul = 1.0f;
        // numberOfVoices = 0; => timbre is disabled (or smoothly fading out over ~42 ms)
        if (this->synthState_->mixerState.instrumentState_[timbre].numberOfVoices == 0) {
            if (eng != TIMBRE_ENGINE_FM && zeroVoiceFade[timbre] > 0.0f) {
                isFadingOut = true;
                fadeMul = zeroVoiceFade[timbre];
                zeroVoiceFade[timbre] -= (1.0f / 64.0f);
                if (zeroVoiceFade[timbre] <= 0.0f) {
                    zeroVoiceFade[timbre] = 0.0f;
                    sh101AllNotesOff(timbre);
                    fminiAllNotesOff(timbre);
                }
            } else if (timbres_[timbre].isZeroFadeActive()) {
                timbres_[timbre].stepZeroFade(false);
                timbreActive[timbre] = true;
                continue;
            } else {
                timbreActive[timbre] = false;
                continue;
            }
        }
        timbreActive[timbre] = true;
        //Gate and mixer are per timbre
        if (!isFadingOut) {
            if (fabsf(smoothVolume_[timbre] - synthState_->mixerState.instrumentState_[timbre].volume) < .0005f) {
                smoothVolume_[timbre] = synthState_->mixerState.instrumentState_[timbre].volume;
            } else {
                smoothVolume_[timbre] = smoothVolume_[timbre] * .9f
                    + synthState_->mixerState.instrumentState_[timbre].volume * .1f;
            }
        }

        // We divide by 5 to have headroom before saturating (>1.0f)
        float volGain = smoothVolume_[timbre] * 0.2f * fadeMul;
        bool hasAudio = false;
        if (eng == TIMBRE_ENGINE_909) {
            uint8_t act = timbres_[timbre].renderDrum909Block(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else if (eng == TIMBRE_ENGINE_303) {
            uint8_t act = timbres_[timbre].renderSh101Block(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else if (eng == TIMBRE_ENGINE_FMINI) {
            uint8_t act = timbres_[timbre].renderFminiBlock(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else if (eng == TIMBRE_ENGINE_606) {
            uint8_t act = timbres_[timbre].renderDrum606Block(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else if (eng == TIMBRE_ENGINE_EFM) {
            uint8_t act = timbres_[timbre].renderEfmBlock(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else if (eng == TIMBRE_ENGINE_ORG) {
            uint8_t act = timbres_[timbre].renderOrgBlock(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else if (eng == TIMBRE_ENGINE_SYRINX) {
            uint8_t act = timbres_[timbre].renderSyrinxBlock(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else if (eng == TIMBRE_ENGINE_TB303) {
            uint8_t act = timbres_[timbre].renderTb303Block(volGain);
            numberOfPlayingVoices_ += act;
            hasAudio = (act > 0u);
        } else {
            hasAudio = timbres_[timbre].hasRenderedAudio();
            if (hasAudio) {
                timbres_[timbre].voicesToTimbre(volGain);
            } else if (!timbres_[timbre].isFx2Off()) {
                timbres_[timbre].cleanNextBlock();
            }
        }

        if (!hasAudio && timbres_[timbre].isFx2Off()) {
            instrumentCompressor_[timbre].processSilence();
            timbreActive[timbre] = false;
            continue;
        }

        if (hasAudio) {
            timbres_[timbre].gateFx();
        }
        timbres_[timbre].fxAfterBlock();

        // Smooth pan to avoid audio noise (pre-scaled constant avoids float division)
        smoothPan_[timbre] = smoothPan_[timbre] * .95f
            + (float) synthState_->mixerState.instrumentState_[timbre].pan * (0.05f / 63.0f);

        float *sampleFromTimbre = timbres_[timbre].getSampleBlock();

        // Even without compressor we call this meethod
        // It allows to retrieve the volume in DB
        instrumentCompressor_[timbre].processPfm3(sampleFromTimbre);

        // Dynamics processing: Compressor + Matched Saturation
        int dynMode = this->synthState_->mixerState.instrumentState_[timbre].compressorType;
        switch (dynMode) {
            case 1: FxBus::applyWarmSaturation(sampleFromTimbre, SATURATION_WARM, timbre); break;
            case 2: FxBus::applyWarmSaturation(sampleFromTimbre, SATURATION_PUNCH, timbre); break;
            case 3: FxBus::applyWarmSaturation(sampleFromTimbre, SATURATION_TUBE, timbre); break;
            case 4: FxBus::applyWarmSaturation(sampleFromTimbre, SATURATION_DRIVE, timbre); break;
            case 5: FxBus::applyWarmSaturation(sampleFromTimbre, SATURATION_OVERDRIVE, timbre); break;
            case 6: FxBus::applyWarmSaturation(sampleFromTimbre, SATURATION_FUZZ, timbre); break;
            default: break;
        }

        // Apply global Kick Sidechain ducking to non-kit tracks before fxBus (so reverb breathes too)
        if (scGain < 0.999f
                && eng != TIMBRE_ENGINE_909 && eng != TIMBRE_ENGINE_606
                && eng != TIMBRE_ENGINE_EFM && eng != TIMBRE_ENGINE_ORG) {
            for (int k = 0; k < BLOCK_SIZE * 2; k++) {
                sampleFromTimbre[k] *= scGain;
            }
        }

        // Send to bus fx, to mix with other timbres
        fxBus->mixAdd(sampleFromTimbre, synthState_->mixerState.instrumentState_[timbre].send, synthState_->mixerState.reverbLevel_);
        if (eng == TIMBRE_ENGINE_909 && drum909HasRevBlock(timbre)) {
            fxBus->mixAdd(drum909GetRevBlock(), 1.0f, synthState_->mixerState.reverbLevel_);
        }
    }

    // fxBus - mixing block process
    switch (synthState_->mixerState.reverbOutput_) {
    case 0:
        fxBus->processBlock(buffer1);
        break;
    case 1:
        fxBus->processBlock(buffer2);
        break;
    case 2:
        fxBus->processBlock(buffer3);
        break;
    }

    for (int timbre = 0; timbre < NUMBER_OF_TIMBRES; timbre++) {
        if (!timbreActive[timbre]) {
            continue;
        }
        float *sampleFromTimbre = timbres_[timbre].getSampleBlock();

        // Max is 0x7fffff * [-1:1]
        //float sampleMultipler = (float) 0x7fffff;
        float sampleMultipler = panTable[(int)((1 - synthState_->mixerState.instrumentState_[timbre].send) * 255)] * (float) 0x7fffff;

        float halfMult = 0.5f * sampleMultipler;
        switch (synthState_->mixerState.instrumentState_[timbre].out) {
            // 0 => out1, 1 => out1+out2, 2 => out2
            // 3 => out3, 4 => out3+out4, 5 => out4
            // 6 => out5, 7 => out5+out6, 8 => out6
            case 0:
                mixMonoToChannel(buffer1, endcb1, sampleFromTimbre, halfMult, 1);
                break;
            case 1:
                mixAndPan(buffer1, sampleFromTimbre, smoothPan_[timbre], sampleMultipler);
                break;
            case 2:
                mixMonoToChannel(buffer1, endcb1, sampleFromTimbre, halfMult, 0);
                break;
            case 3:
                mixMonoToChannel(buffer2, endcb2, sampleFromTimbre, halfMult, 1);
                break;
            case 4:
                mixAndPan(buffer2, sampleFromTimbre, smoothPan_[timbre], sampleMultipler);
                break;
            case 5:
                mixMonoToChannel(buffer2, endcb2, sampleFromTimbre, halfMult, 0);
                break;
            case 6:
                mixMonoToChannel(buffer3, endcb3, sampleFromTimbre, halfMult, 1);
                break;
            case 7:
                mixAndPan(buffer3, sampleFromTimbre, smoothPan_[timbre], sampleMultipler);
                break;
            case 8:
                mixMonoToChannel(buffer3, endcb3, sampleFromTimbre, halfMult, 0);
                break;
        }
    }
    /*
     * Master Bus conditioning (main stereo pair buffer1):
     *   1. ~28 Hz sub-cleanup HPF (removes inaudible DC/rumble eating headroom)
     *   2. ~130 Hz M/S Mono-Maker (recenters sub bass in mono)
     *   3. Transparent console safety soft-clipper (linear below -1.7 dBFS, never hard-clips)
     */
    static float masterHpLpL = 0.0f;
    static float masterHpLpR = 0.0f;
    static float masterSideLp = 0.0f;
    if (unlikely(!isfinite(masterHpLpL))) masterHpLpL = 0.0f;
    if (unlikely(!isfinite(masterHpLpR))) masterHpLpR = 0.0f;
    if (unlikely(!isfinite(masterSideLp))) masterSideLp = 0.0f;
    constexpr float kInv24 = 1.0f / 8388608.0f;
    constexpr float kTo24  = 8388607.0f;
    auto masterSoftClip = [](float x) -> float {
        constexpr float thr = 0.82f;
        constexpr float hr  = 0.179f;
        if (unlikely(x > thr)) {
            float d = (x - thr) * (1.0f / hr);
            return thr + hr * (d / (1.0f + d));
        }
        if (unlikely(x < -thr)) {
            float d = (-x - thr) * (1.0f / hr);
            return -thr - hr * (d / (1.0f + d));
        }
        return x;
    };

    cb1 = buffer1;
    cb2 = buffer2;
    cb3 = buffer3;

    while (cb1 < endcb1) {
        float l1 = (float) cb1[0] * kInv24;
        float r1 = (float) cb1[1] * kInv24;
        masterHpLpL += 0.00366f * (l1 - masterHpLpL);
        masterHpLpR += 0.00366f * (r1 - masterHpLpR);
        l1 -= masterHpLpL;
        r1 -= masterHpLpR;
        float mid  = 0.5f * (l1 + r1);
        float side = 0.5f * (l1 - r1);
        masterSideLp += 0.0168f * (side - masterSideLp);
        side -= masterSideLp;
        l1 = mid + side;
        r1 = mid - side;
        if (unlikely(l1 > 0.82f || l1 < -0.82f || r1 > 0.82f || r1 < -0.82f)) {
            outputSaturated |= 0b001;
        }
        cb1[0] = ((int32_t) (masterSoftClip(l1) * kTo24)) << 8;
        cb1[1] = ((int32_t) (masterSoftClip(r1) * kTo24)) << 8;
        cb1 += 2;

        float v2a = (float) cb2[0] * kInv24;
        float v2b = (float) cb2[1] * kInv24;
        if (unlikely(v2a > 0.82f || v2a < -0.82f || v2b > 0.82f || v2b < -0.82f)) {
            outputSaturated |= 0b010;
        }
        cb2[0] = ((int32_t) (masterSoftClip(v2a) * kTo24)) << 8;
        cb2[1] = ((int32_t) (masterSoftClip(v2b) * kTo24)) << 8;
        cb2 += 2;

        float v3a = (float) cb3[0] * kInv24;
        float v3b = (float) cb3[1] * kInv24;
        if (unlikely(v3a > 0.82f || v3a < -0.82f || v3b > 0.82f || v3b < -0.82f)) {
            outputSaturated |= 0b100;
        }
        cb3[0] = ((int32_t) (masterSoftClip(v3a) * kTo24)) << 8;
        cb3[1] = ((int32_t) (masterSoftClip(v3b) * kTo24)) << 8;
        cb3 += 2;
    }

    CYCLE_MEASURE_END();

    // Take 100 of them to have a 0-100 percent value
    totalCyclesUsedInSynth_ += cycles_all_.remove();
    if (cptCpuUsage_++ == 100) {
        cpuUsage_ = totalNumberofCyclesInv_ * ((float) totalCyclesUsedInSynth_);
        cptCpuUsage_ = 0;
        totalCyclesUsedInSynth_ = 0;
    }

    return outputSaturated;
}

int Synth::getNumberOfFreeVoicesForThisTimbre(int timbre) {
    int maxNumberOfFreeVoice = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        if (t != timbre) {
            maxNumberOfFreeVoice += this->synthState_->mixerState.instrumentState_[t].numberOfVoices;
        }
    }
    return MAX_NUMBER_OF_VOICES - maxNumberOfFreeVoice;

}

void Synth::beforeNewParamsLoad(int timbre) {

    for (int k = 0; k < NUMBER_OF_STORED_NOTES; k++) {
        noteBeforeNewParalsLoad_[k] = 0;
        velocityBeforeNewParalsLoad_[k] = 0;
    }

    if (this->synthState_->params->engineArp1.clock > 0) {
        // Arpegiator : we store pressed key
        int numberOfPressedNote = timbres_[timbre].note_stack_.size();
        for (int k = 0; k < numberOfPressedNote && k < NUMBER_OF_STORED_NOTES; k++) {
            const NoteEntry &noteEntry = timbres_[timbre].note_stack_.played_note(k);
            noteBeforeNewParalsLoad_[k] = noteEntry.note;
            velocityBeforeNewParalsLoad_[k] = noteEntry.velocity;
        }
    } else {
        int numberOfVoices = this->synthState_->mixerState.instrumentState_[timbre].numberOfVoices;
        for (int k = 0; k < numberOfVoices && k < NUMBER_OF_STORED_NOTES; k++) {
            // voice number k of timbre
            int n = timbres_[timbre].voiceNumber_[k];
            if (voices_[n].isPlaying() && !voices_[n].isReleased()) {
                noteBeforeNewParalsLoad_[k] = voices_[n].getNote();
                velocityBeforeNewParalsLoad_[k] = voices_[n].getMidiVelocity();
            }
        }
    }

    timbres_[timbre].resetArpeggiator();
    // Stop all voices
    allNoteOffQuick(timbre);
    // Let's allow the buffer to catch up
    // We can do that because we're in the lower priority thread
    HAL_Delay(5);
}
;

void Synth::afterNewParamsLoad(int timbre) {

    timbres_[timbre].afterNewParamsLoad();
    // values to force check lfo used
    timbres_[timbre].verifyLfoUsed(ENCODER_MATRIX_SOURCE, 0.0f, 1.0f);

    for (int k = 0; k < NUMBER_OF_STORED_NOTES; k++) {
        if (noteBeforeNewParalsLoad_[k] != 0) {
            timbres_[timbre].noteOn(noteBeforeNewParalsLoad_[k], velocityBeforeNewParalsLoad_[k]);
            noteBeforeNewParalsLoad_[k] = 0;
        }
    }

}

void Synth::afterNewMixerLoad() {

    // Set to 0 before rebuilding all voices/timbre relation
    for (int timbre = 0; timbre < NUMBER_OF_TIMBRES; timbre++) {
        timbres_[timbre].numberOfVoicesChanged(0);
    }

    rebuidVoiceAllTimbre();

    for (int timbre = 0; timbre < NUMBER_OF_TIMBRES; timbre++) {
        synthState_->scalaSettingsChanged(timbre);
        timbres_[timbre].numberOfVoicesChanged(this->synthState_->mixerState.instrumentState_[timbre].numberOfVoices);
        timbres_[timbre].afterNewParamsLoad();
        // values to force check lfo used
        timbres_[timbre].verifyLfoUsed(ENCODER_MATRIX_SOURCE, 0.0f, 1.0f);
        // Update compressor
        newMixerValue(MIXER_VALUE_COMPRESSOR, timbre, -1,
            this->synthState_->mixerState.instrumentState_[timbre].compressorType);
        uint8_t eng = this->synthState_->mixerState.instrumentState_[timbre].engineType;
        if (eng == TIMBRE_ENGINE_909) {
            drum909Reset(timbre);
        } else if (eng == TIMBRE_ENGINE_303) {
            sh101Reset(timbre);
        } else if (eng == TIMBRE_ENGINE_FMINI) {
            fminiReset(timbre);
        } else if (eng == TIMBRE_ENGINE_606) {
            drum606Reset(timbre);
        } else if (eng == TIMBRE_ENGINE_EFM) {
            efmReset(timbre);
        } else if (eng == TIMBRE_ENGINE_ORG) {
            orgReset(timbre);
        } else if (eng == TIMBRE_ENGINE_SYRINX) {
            syrinxReset(timbre);
        } else if (eng == TIMBRE_ENGINE_TB303) {
            tb303Reset(timbre);
        }
    }

    // Update MPE
    newMixerValue(MIXER_VALUE_GLOBAL_SETTINGS_1, 0, -1, this->synthState_->mixerState.MPE_inst1_);

    // Update Reverb local variables
    this->synthState_->mixerState.fxBus_.paramChanged();
}

int Synth::getFreeVoice() {
    // Loop on all voices
    bool used[MAX_NUMBER_OF_VOICES];
    for (int v = 0; v < MAX_NUMBER_OF_VOICES; v++) {
        used[v] = false;
    }

    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        // Must be different from 0 and -1
        int nv = this->synthState_->mixerState.instrumentState_[t].numberOfVoices;

        for (int v = 0; v < nv; v++) {
            int vn = timbres_[t].voiceNumber_[v];
            if (vn >= 0 && vn < MAX_NUMBER_OF_VOICES) {
                used[vn] = true;
            }
        }
    }

    for (int v = 0; v < MAX_NUMBER_OF_VOICES; v++) {
        if (!used[v]) {
            return v;
        }
    }

    return -1;
}

void Synth::newParamValue(int timbre, int currentRow, int encoder, ParameterDisplay *param, float oldValue,
    float newValue) {
    switch (currentRow) {
        case ROW_ARPEGGIATOR1:
            switch (encoder) {
                case ENCODER_ARPEGGIATOR_CLOCK:
                    allNoteOff(timbre);
                    timbres_[timbre].setArpeggiatorClock((uint8_t) newValue);
                    break;
                case ENCODER_ARPEGGIATOR_BPM:
                    timbres_[timbre].setNewBPMValue((uint8_t) newValue);
                    break;
                case ENCODER_ARPEGGIATOR_DIRECTION:
                    timbres_[timbre].setDirection((uint8_t) newValue);
                    break;
            }
            break;
        case ROW_ARPEGGIATOR2:
            if (unlikely(encoder == ENCODER_ARPEGGIATOR_LATCH)) {
                timbres_[timbre].setLatchMode((uint8_t) newValue);
            }
            break;
        case ROW_ARPEGGIATOR3:
            break;
        case ROW_EFFECT1:
            timbres_[timbre].setNewEffecParam(encoder);
            break;
        case ROW_ENV1_TIME:
        case ROW_ENV1_LEVEL:
            timbres_[timbre].env1_.reloadADSR(encoder);
            break;
        case ROW_ENV2_TIME:
        case ROW_ENV2_LEVEL:
            timbres_[timbre].env2_.reloadADSR(encoder);
            break;
        case ROW_ENV3_TIME:
        case ROW_ENV3_LEVEL:
            timbres_[timbre].env3_.reloadADSR(encoder);
            break;
        case ROW_ENV4_TIME:
        case ROW_ENV4_LEVEL:
            timbres_[timbre].env4_.reloadADSR(encoder);
            break;
        case ROW_ENV5_TIME:
        case ROW_ENV5_LEVEL:
            timbres_[timbre].env5_.reloadADSR(encoder);
            break;
        case ROW_ENV6_TIME:
        case ROW_ENV6_LEVEL:
            timbres_[timbre].env6_.reloadADSR(encoder);
            break;
        case ROW_MATRIX_FIRST ... ROW_MATRIX_LAST:
            timbres_[timbre].verifyLfoUsed(encoder, oldValue, newValue);
            if (encoder == ENCODER_MATRIX_DEST1 || encoder == ENCODER_MATRIX_DEST2) {
                // Reset old destination
                timbres_[timbre].resetMatrixDestination(oldValue);
            }
            break;
        case ROW_LFOOSC1 ... ROW_LFOOSC3:
        case ROW_LFOENV1 ... ROW_LFOENV2:
        case ROW_LFOSEQ1 ... ROW_LFOSEQ2:
        case ROW_LFO_ENV_CURVES:
            // timbres[timbre].lfo[currentRow - ROW_LFOOSC1]->valueChanged(encoder);
            timbres_[timbre].lfoValueChange(currentRow, encoder, newValue);
            if ((currentRow == ROW_LFOSEQ1 || currentRow == ROW_LFOSEQ2) && encoder == ENCODER_STEPSEQ_MODE) {
                timbres_[timbre].verifyLfoUsed(ENCODER_MATRIX_SOURCE, 0.0f, 1.0f);
            }
            break;
        case ROW_PERFORMANCE1:
            timbres_[timbre].setMatrixSource((enum SourceEnum) (MATRIX_SOURCE_CC1 + encoder), newValue);
            break;
        case ROW_MIDINOTE1CURVE:
            timbres_[timbre].updateMidiNoteScale(0);
            break;
        case ROW_MIDINOTE2CURVE:
            timbres_[timbre].updateMidiNoteScale(1);
            break;
        case ROW_ENV1_CURVE:
            timbres_[timbre].env1_.applyCurves();
            break;
        case ROW_ENV2_CURVE:
            timbres_[timbre].env2_.applyCurves();
            break;
        case ROW_ENV3_CURVE:
            timbres_[timbre].env3_.applyCurves();
            break;
        case ROW_ENV4_CURVE:
            timbres_[timbre].env4_.applyCurves();
            break;
        case ROW_ENV5_CURVE:
            timbres_[timbre].env5_.applyCurves();
            break;
        case ROW_ENV6_CURVE:
            timbres_[timbre].env6_.applyCurves();
            break;
        case ROW_ENGINE_PRIORITY:
            if (encoder == ENCODER_ENGINE_VOICE_PRIORITY) {
                timbres_[timbre].updateVoicePriorityMode();
            }
            break;

    }
}

// synth is the only one who knows timbres
void Synth::newTimbre(int timbre) {
    this->synthState_->setParamsAndTimbre(&timbres_[timbre].params_, timbre);
}

void Synth::newMixerValue(uint8_t valueType, uint8_t timbre, float oldValue, float newValue) {
    switch (valueType) {
        case MIXER_VALUE_GLOBAL_SETTINGS_1: {
            // Timbre is the settings number we Set
            uint8_t setting = timbre;
            // Did we change MPE Inst1
            if (setting == 0) {
                // Only Inst1 is impacted
                timbres_[0].setMPESetting((uint8_t) newValue);
            }
            break;
        }
        case MIXER_VALUE_GLOBAL_SETTINGS_3:
        	// Did we change the reverb preset
        	if(timbre == 0) {
        	    this->synthState_->mixerState.fxBus_.presetChanged(this->synthState_->mixerState.reverbPreset_);
        	} else if (timbre >= 3 && timbre <= 5) {
        	    this->synthState_->mixerState.fxBus_.paramChanged();
        	}
        	break;
        case MIXER_VALUE_GLOBAL_SETTINGS_4:
        case MIXER_VALUE_GLOBAL_SETTINGS_5:
            this->synthState_->mixerState.fxBus_.paramChanged();
        	break;
        case MIXER_VALUE_MIDI_CHANNEL:
        case MIXER_VALUE_MIDI_FIRST_NOTE:
        case MIXER_VALUE_MIDI_LAST_NOTE:
        case MIXER_VALUE_MIDI_SHIFT_NOTE:
            timbres_[timbre].resetArpeggiator();
            allNoteOff(timbre);
            break;
        case MIXER_VALUE_CPT_PART:
        case MIXER_VALUE_CPT_RULE:
            timbres_[timbre].updateCounterpointMode();
            break;
        case MIXER_VALUE_ENGINE:
            allNoteOffQuick(timbre);
            sh101AllNotesOff(timbre);
            tb303AllNotesOff(timbre);
    fminiAllNotesOff(timbre);
            if ((int) newValue == TIMBRE_ENGINE_909) {
                drum909Reset(timbre);
            } else if ((int) newValue == TIMBRE_ENGINE_303) {
                sh101Reset(timbre);
            } else if ((int) newValue == TIMBRE_ENGINE_FMINI) {
                fminiReset(timbre);
            } else if ((int) newValue == TIMBRE_ENGINE_606) {
                drum606Reset(timbre);
            } else if ((int) newValue == TIMBRE_ENGINE_EFM) {
                efmReset(timbre);
            } else if ((int) newValue == TIMBRE_ENGINE_ORG) {
                orgReset(timbre);
            } else if ((int) newValue == TIMBRE_ENGINE_SYRINX) {
                syrinxReset(timbre);
            } else if ((int) newValue == TIMBRE_ENGINE_TB303) {
                tb303Reset(timbre);
            }
            break;
        case MIXER_VALUE_NUMBER_OF_VOICES:
            // If unison stop sound !
            if (timbres_[timbre].isUnisonMode()) {
                timbres_[timbre].stopPlayingNow();
            }

            if (newValue == oldValue) {
                return;
            } else if (newValue > oldValue) {
                zeroVoiceFade[timbre] = 0.0f;
                for (int v = (int) oldValue; v < (int) newValue; v++) {
                    timbres_[timbre].setVoiceNumber(v, getFreeVoice());
                }
                timbres_[timbre].numberOfVoicesChanged(newValue);
            } else {
                float removedL = 0.0f;
                float removedR = 0.0f;
                uint8_t eng = this->synthState_->mixerState.instrumentState_[timbre].engineType;
                if ((int) newValue == 0) {
                    if (eng != TIMBRE_ENGINE_FM) {
                        zeroVoiceFade[timbre] = 1.0f;
                    } else {
                        const float *tb = timbres_[timbre].getSampleBlock();
                        removedL = tb[BLOCK_SIZE * 2 - 2];
                        removedR = tb[BLOCK_SIZE * 2 - 1];
                    }
                } else {
                    float gain = smoothVolume_[timbre] * 0.2f;
                    for (int v = (int) newValue; v < (int) oldValue; v++) {
                        int voiceIdx = timbres_[timbre].voiceNumber_[v];
                        if (voiceIdx >= 0 && voices_[voiceIdx].isPlaying()) {
                            const float *vb = voices_[voiceIdx].getSampleBlock();
                            removedL += vb[BLOCK_SIZE * 2 - 2] * gain;
                            removedR += vb[BLOCK_SIZE * 2 - 1] * gain;
                        }
                    }
                }
                if (removedL != 0.0f || removedR != 0.0f) {
                    timbres_[timbre].addRemovalFade(removedL, removedR);
                }
                timbres_[timbre].numberOfVoicesChanged(newValue);
                for (int v = (int) newValue; v < (int) oldValue; v++) {
                    int voiceIdx = timbres_[timbre].voiceNumber_[v];
                    if (voiceIdx >= 0) {
                        voices_[voiceIdx].killNow();
                    }
                    timbres_[timbre].setVoiceNumber(v, -1);
                }
            }
            break;
        case MIXER_VALUE_COMPRESSOR:
            switch ((int) newValue) {
                // 0: Off
                case 0:
                    instrumentCompressor_[timbre].setRatio(1.0f);
                    instrumentCompressor_[timbre].setThresh(1000.0f);
                    instrumentCompressor_[timbre].setKnee(0.0f);
                    instrumentCompressor_[timbre].setMakeup(0.0f);
                    instrumentCompressor_[timbre].setAttack(10.0f);
                    instrumentCompressor_[timbre].setRelease(100.0f);
                    break;
                // 1: Glue (SSL-style VCA Bus Glue + Warm console saturation)
                case 1:
                    instrumentCompressor_[timbre].setRatio(0.58f);
                    instrumentCompressor_[timbre].setThresh(-17.5f);
                    instrumentCompressor_[timbre].setKnee(10.0f);
                    instrumentCompressor_[timbre].setMakeup(2.5f);
                    instrumentCompressor_[timbre].setAttack(30.0f);
                    instrumentCompressor_[timbre].setRelease(550.0f);
                    break;
                // 2: Punch (Percussive VCA comp + Punch / Distressor saturation)
                case 2:
                    instrumentCompressor_[timbre].setRatio(0.10f);
                    instrumentCompressor_[timbre].setThresh(-24.0f);
                    instrumentCompressor_[timbre].setKnee(2.0f);
                    instrumentCompressor_[timbre].setMakeup(8.5f);
                    instrumentCompressor_[timbre].setAttack(30.0f);
                    instrumentCompressor_[timbre].setRelease(50.0f);
                    break;
                // 3: Tube (Opto Leveler + Tube triode saturation)
                case 3:
                    instrumentCompressor_[timbre].setRatio(0.22f);
                    instrumentCompressor_[timbre].setThresh(-18.0f);
                    instrumentCompressor_[timbre].setKnee(8.0f);
                    instrumentCompressor_[timbre].setMakeup(4.5f);
                    instrumentCompressor_[timbre].setAttack(12.0f);
                    instrumentCompressor_[timbre].setRelease(140.0f);
                    break;
                // 4: Limit (Transparent Maximizer + Soft-Knee Safety Limiter)
                case 4:
                    instrumentCompressor_[timbre].setRatio(0.10f);
                    instrumentCompressor_[timbre].setThresh(-14.0f);
                    instrumentCompressor_[timbre].setKnee(6.0f);
                    instrumentCompressor_[timbre].setMakeup(3.5f);
                    instrumentCompressor_[timbre].setAttack(0.5f);
                    instrumentCompressor_[timbre].setRelease(180.0f);
                    break;
                // 5: Drive (Dynamic Preamp / Tape Overdrive + Open Leveler)
                case 5:
                    instrumentCompressor_[timbre].setRatio(0.28f);
                    instrumentCompressor_[timbre].setThresh(-20.0f);
                    instrumentCompressor_[timbre].setKnee(6.0f);
                    instrumentCompressor_[timbre].setMakeup(5.5f);
                    instrumentCompressor_[timbre].setAttack(16.0f);
                    instrumentCompressor_[timbre].setRelease(110.0f);
                    break;
                // 6: Fuzz (Parallel Studio Fuzz / Pentode Grit + Punchy Comp)
                case 6:
                    instrumentCompressor_[timbre].setRatio(0.12f);
                    instrumentCompressor_[timbre].setThresh(-22.0f);
                    instrumentCompressor_[timbre].setKnee(4.0f);
                    instrumentCompressor_[timbre].setMakeup(6.5f);
                    instrumentCompressor_[timbre].setAttack(10.0f);
                    instrumentCompressor_[timbre].setRelease(80.0f);
                    break;
            }
            break;
    }
}

void Synth::rebuidVoiceAllTimbre() {
    int voiceNumber = 0;

    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        int nv = this->synthState_->mixerState.instrumentState_[t].numberOfVoices;

        for (int v = 0; v < nv; v++) {
            timbres_[t].setVoiceNumber(v, voiceNumber++);
        }

        for (int v = nv; v < MAX_NUMBER_OF_VOICES; v++) {
            timbres_[t].setVoiceNumber(v, -1);
        }
    }
}

void Synth::loadPreenFMPatchFromMidi(int timbre, int bank, int bankLSB, int patchNumber) {
    this->synthState_->loadPresetFromMidi(timbre, bank, bankLSB, patchNumber, &timbres_[timbre].params_);
}

void Synth::setNewValueFromMidi(int timbre, int row, int encoder, float newValue) {
    struct ParameterDisplay *param = &(allParameterRows.row[row]->params[encoder]);
    int index = row * NUMBER_OF_ENCODERS_PFM2 + encoder;
    float oldValue = ((float*) this->timbres_[timbre].getParamRaw())[index];

    this->timbres_[timbre].setNewValue(index, param, newValue);
    float newNewValue = ((float*) this->timbres_[timbre].getParamRaw())[index];
    if (oldValue != newNewValue) {
        this->synthState_->propagateNewParamValueFromExternal(timbre, row, encoder, param, oldValue, newNewValue);
    }
}

void Synth::setNewMixerValueFromMidi(int timbre, int mixerValue, float newValue) {
    switch (mixerValue) {
        case MIXER_VALUE_VOLUME: {
            float oldValue = this->synthState_->mixerState.instrumentState_[timbre].volume;
            this->synthState_->mixerState.instrumentState_[timbre].volume = newValue;
            if (oldValue != newValue) {
                this->synthState_->propagateNewMixerValueFromExternal(timbre, mixerValue, oldValue, newValue);
            }
            break;
        }
        case MIXER_VALUE_PAN: {
            float oldValue = this->synthState_->mixerState.instrumentState_[timbre].pan;
            // Can be 64
            if (newValue > 63.0f) {
                newValue = 63.0f;
            }
            this->synthState_->mixerState.instrumentState_[timbre].pan = newValue;
            if (oldValue != newValue) {
                this->synthState_->propagateNewMixerValueFromExternal(timbre, mixerValue, oldValue, newValue);
            }
            break;
        }
        case MIXER_VALUE_SEND: {
            if (newValue < 0.0f) newValue = 0.0f;
            else if (newValue > 1.0f) newValue = 1.0f;
            float oldValue = this->synthState_->mixerState.instrumentState_[timbre].send;
            this->synthState_->mixerState.instrumentState_[timbre].send = newValue;
            if (oldValue != newValue) {
                this->synthState_->propagateNewMixerValueFromExternal(timbre, mixerValue, oldValue, newValue);
            }
            break;
       }
        case MIXER_VALUE_COMPRESSOR: {
            int compProfile = (int) newValue;
            if (compProfile < 0) compProfile = 0;
            if (compProfile > 6) compProfile = 6;
            float oldValue = (float) this->synthState_->mixerState.instrumentState_[timbre].compressorType;
            this->synthState_->mixerState.instrumentState_[timbre].compressorType = compProfile;
            newMixerValue(MIXER_VALUE_COMPRESSOR, timbre, oldValue, (float) compProfile);
            if (oldValue != (float) compProfile) {
                this->synthState_->propagateNewMixerValueFromExternal(timbre, mixerValue, oldValue, (float) compProfile);
            }
            break;
        }
        case MIXER_VALUE_CPT_PART: {
            int v = (int) (newValue + 0.5f);
            if (v < 0) v = 0;
            else if (v >= CPT_PART_COUNT) v = CPT_PART_COUNT - 1;
            float oldValue = (float) this->synthState_->mixerState.instrumentState_[timbre].cptPart;
            this->synthState_->mixerState.instrumentState_[timbre].cptPart = (uint8_t) v;
            newMixerValue(MIXER_VALUE_CPT_PART, timbre, oldValue, (float) v);
            if (oldValue != (float) v) {
                this->synthState_->propagateNewMixerValueFromExternal(timbre, mixerValue, oldValue, (float) v);
            }
            break;
        }
        case MIXER_VALUE_CPT_RULE: {
            int v = (int) (newValue + 0.5f);
            if (v < 0) v = 0;
            else if (v >= CPT_RULE_COUNT) v = CPT_RULE_COUNT - 1;
            float oldValue = (float) this->synthState_->mixerState.instrumentState_[timbre].cptRule;
            this->synthState_->mixerState.instrumentState_[timbre].cptRule = (uint8_t) v;
            newMixerValue(MIXER_VALUE_CPT_RULE, timbre, oldValue, (float) v);
            if (oldValue != (float) v) {
                this->synthState_->propagateNewMixerValueFromExternal(timbre, mixerValue, oldValue, (float) v);
            }
            break;
        }
        case MIXER_VALUE_GLOBAL_SETTINGS_3: {
            if (timbre == 0) {
                int revPreset = (int) (newValue + 0.5f);
                if (revPreset < 0) revPreset = 0;
                else if (revPreset > 18) revPreset = 18;
                float oldValue = (float) this->synthState_->mixerState.reverbPreset_;
                this->synthState_->mixerState.reverbPreset_ = (uint8_t) revPreset;
                this->synthState_->mixerState.fxBus_.presetChanged(revPreset);
                if (oldValue != (float) revPreset) {
                    this->synthState_->propagateNewMixerValueFromExternal(0, MIXER_VALUE_GLOBAL_SETTINGS_3, oldValue, (float) revPreset);
                }
            } else if (timbre == 1) {
                if (newValue < 0.0f) newValue = 0.0f;
                else if (newValue > 1.0f) newValue = 1.0f;
                float oldValue = this->synthState_->mixerState.reverbLevel_;
                this->synthState_->mixerState.reverbLevel_ = newValue;
                if (oldValue != newValue) {
                    this->synthState_->propagateNewMixerValueFromExternal(1, MIXER_VALUE_GLOBAL_SETTINGS_3, oldValue, newValue);
                }
            }
            break;
        }
    }
}


void Synth::setNewSeqValueFromMidi(uint8_t timbre, uint8_t seqValue, uint8_t newValue) {
    sequencer_->setNewSeqValueFromMidi(timbre, seqValue, newValue);
}

void Synth::setNewArpEuclideanSeedFromMidi(int timbre, int newValue) {
    if (newValue < 0) {
        newValue = 0;
    } else if (newValue > 15) {
        newValue = 15;
    }
    struct OneSynthParams *params = this->timbres_[timbre].getParamRaw();
    int oldSeed = getArpEuclideanSeed(params);
    if (oldSeed != newValue) {
        setArpEuclideanSeed(params, newValue);
        this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_ARPEGGIATOR3, 3, NULL, (float) oldSeed,
            (float) newValue);
    }
}

void Synth::setNewArpUserPatternLengthFromMidi(int timbre, int userIdx, int newValue) {
    if (userIdx < 0 || userIdx >= ARPEGGIATOR_USER_PATTERN_COUNT) {
        return;
    }
    if (newValue < 1 || newValue > 16) {
        newValue = 16;
    }
    struct OneSynthParams *params = this->timbres_[timbre].getParamRaw();
    int oldLen = getArpUserPatternLength(params, userIdx);
    if (oldLen != newValue) {
        setArpUserPatternLength(params, userIdx, newValue);
        if ((int) params->engineArp2.pattern == ARPEGGIATOR_PRESET_PATTERN_COUNT + userIdx) {
            this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_ARPEGGIATOR3, 3, NULL,
                (float) oldLen, (float) newValue);
        }
    }
}

void Synth::setNewArpUserStepStateFromMidi(int timbre, int userIdx, int step, int newState) {
    if (userIdx < 0 || userIdx >= ARPEGGIATOR_USER_PATTERN_COUNT || step < 0 || step >= 16) {
        return;
    }
    if (newState < 0) {
        newState = 0;
    } else if (newState > 2) {
        newState = 2;
    }
    struct OneSynthParams *params = this->timbres_[timbre].getParamRaw();
    arp_pattern_t pattern = params->engineArpUserPatterns.patterns[userIdx];
    uint16_t mask = ARP_PATTERN_GETMASK(pattern);
    uint16_t accent = ARP_PATTERN_GETACCENT(pattern);
    uint16_t bit = (uint16_t) (0x1u << step);

    int oldState = ((mask & bit) == 0) ? 0 : (((accent & bit) != 0) ? 2 : 1);
    if (oldState != newState) {
        if (newState == 0) {
            mask &= ~bit;
            accent &= ~bit;
        } else if (newState == 1) {
            mask |= bit;
            accent &= ~bit;
        } else {
            mask |= bit;
            accent |= bit;
        }
        ARP_PATTERN_SETMASK(pattern, mask);
        ARP_PATTERN_SETACCENT(pattern, accent);
        params->engineArpUserPatterns.patterns[userIdx] = pattern;
        if ((int) params->engineArp2.pattern == ARPEGGIATOR_PRESET_PATTERN_COUNT + userIdx) {
            this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_ARPEGGIATOR3, 1, NULL,
                (float) oldState, (float) newState);
        }
    }
}

void Synth::setNewArpUserStepModeFromMidi(int timbre, int userIdx, int step, int newMode) {
    if (userIdx < 0 || userIdx >= ARPEGGIATOR_USER_PATTERN_COUNT || step < 0 || step >= 16) {
        return;
    }
    if (newMode < 0) {
        newMode = 0;
    } else if (newMode >= ARP_STEP_MODE_COUNT) {
        newMode = ARP_STEP_MODE_COUNT - 1;
    }
    struct OneSynthParams *params = this->timbres_[timbre].getParamRaw();
    int oldMode = getArpUserStepMode(params, userIdx, step);
    if (oldMode != newMode) {
        setArpUserStepMode(params, userIdx, step, newMode);
        if ((int) params->engineArp2.pattern == ARPEGGIATOR_PRESET_PATTERN_COUNT + userIdx) {
            this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_ARPEGGIATOR3, 2, NULL,
                (float) oldMode, (float) newMode);
        }
    }
}

void Synth::setNewStepValueFromMidi(int timbre, int whichStepSeq, int step, int newValue) {

    if (whichStepSeq < 0 || whichStepSeq > 1 || step < 0 || step > 15 || newValue < 0 || newValue > 15) {
        return;
    }

    int oldValue = this->timbres_[timbre].getSeqStepValue(whichStepSeq, step);

    if (oldValue != newValue) {
        int oldStep = this->synthState_->stepSelect[whichStepSeq];
        this->synthState_->stepSelect[whichStepSeq] = step;
        if (oldStep != step) {
            this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_LFOSEQ1 + whichStepSeq, 2, NULL, oldStep,
                step);
        }
        this->timbres_[timbre].setSeqStepValue(whichStepSeq, step, newValue);
        int newNewValue = this->timbres_[timbre].getSeqStepValue(whichStepSeq, step);
        if (oldValue != newNewValue) {
            this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_LFOSEQ1 + whichStepSeq, 3, NULL, oldValue,
                newValue);
        }
    }
}

void Synth::setNewStepModeFromMidi(int timbre, int whichStepSeq, int step, int newMode) {
    if (whichStepSeq < 0 || whichStepSeq > 1 || step < 0 || step > 15 || newMode < 0 || newMode >= STEPSEQ_MODE_COUNT) {
        return;
    }

    int oldMode = this->timbres_[timbre].getSeqStepMode(whichStepSeq, step);
    if (oldMode != newMode) {
        int oldStep = this->synthState_->stepSelect[whichStepSeq];
        this->synthState_->stepSelect[whichStepSeq] = step;
        if (oldStep != step) {
            this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_LFOSEQ1 + whichStepSeq, 2, NULL, oldStep,
                step);
        }
        this->timbres_[timbre].setSeqStepMode(whichStepSeq, step, newMode);
        this->timbres_[timbre].verifyLfoUsed(ENCODER_MATRIX_SOURCE, 0.0f, 1.0f);
        this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_LFOSEQ1 + whichStepSeq, ENCODER_STEPSEQ_MODE,
            NULL, oldMode, newMode);
    }
}

void Synth::setNewStepSeqLoopLengthFromMidi(int timbre, int whichStepSeq, int length) {
    if (whichStepSeq < 0 || whichStepSeq > 1 || length < 0 || length > 16) {
        return;
    }

    int targetLen = (length == 0) ? 16 : length;
    StepSequencerParams *seqParams = (whichStepSeq == 0)
        ? &this->timbres_[timbre].getParamRaw()->lfoSeq1
        : &this->timbres_[timbre].getParamRaw()->lfoSeq2;
    int oldLen = (int) seqParams->loopLength;
    if (oldLen < 1 || oldLen > 16) {
        oldLen = 16;
    }
    if (oldLen != targetLen) {
        seqParams->loopLength = (float) targetLen;
        this->synthState_->propagateNewParamValueFromExternal(timbre, ROW_LFOSEQ1 + whichStepSeq, ENCODER_STEPSEQ_LEN,
            NULL, oldLen, targetLen);
    }
}

void Synth::setNewSymbolInPresetName(int timbre, int index, char newchar) {
    this->timbres_[timbre].getParamRaw()->presetName[index] = newchar;
}

void Synth::setCurrentInstrument(int value) {
    if (value >= 1 && value <= (NUMBER_OF_TIMBRES + 1)) {
        this->synthState_->setCurrentInstrument(value);
    }
}

void Synth::setEnvelopeCurvePointFromMidi(int timbre, int envNum, int pointNum, float value) {
    // Pour chaque enveloppe du timbre, applique la modification sur le segment concerné
    // envNum : 0=env1, 1=env2, ... 5=env6
    // pointNum : 0=attack, 1=decay, 2=sustain, 3=release
    float newValue = value;
    int row = -1;
    int encoder = -1;
    // Applique la modification et prépare le row/encoder pour l'UI
    switch (envNum) {
        case 0:
            timbres_[timbre].env1_.setSegmentCurve(pointNum, value);
            row = ROW_ENV1_CURVE;
            break;
        case 1:
            timbres_[timbre].env2_.setSegmentCurve(pointNum, value);
            row = ROW_ENV2_CURVE;
            break;
        case 2:
            timbres_[timbre].env3_.setSegmentCurve(pointNum, value);
            row = ROW_ENV3_CURVE;
            break;
        case 3:
            timbres_[timbre].env4_.setSegmentCurve(pointNum, value);
            row = ROW_ENV4_CURVE;
            break;
        case 4:
            timbres_[timbre].env5_.setSegmentCurve(pointNum, value);
            row = ROW_ENV5_CURVE;
            break;
        case 5:
            timbres_[timbre].env6_.setSegmentCurve(pointNum, value);
            row = ROW_ENV6_CURVE;
            break;
    }
    encoder = ENCODER_ENV_A_CURVE + pointNum; // Utilise l'index du point (A, D, S, R)
    if (this->synthState_ != nullptr && row != -1) {
        this->synthState_->propagateNewParamValueFromExternal(timbre, row, encoder, nullptr, newValue, newValue);
    }
}
