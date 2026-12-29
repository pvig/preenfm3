#ifndef rosic_Open303_h
#define rosic_Open303_h

#include "rosic_AnalogEnvelope.h"
#include "rosic_BiquadFilter.h"
#include "rosic_BlendOscillator.h"
#include "rosic_DecayEnvelope.h"
#include "rosic_EllipticQuarterBandFilter.h"
#include "rosic_LeakyIntegrator.h"
#include "rosic_MidiNoteEvent.h"
#include "rosic_TeeBeeFilter.h"

namespace rosic {

/**

This is a monophonic bass-synth that aims to emulate the sound of the famous Roland TB 303 and
goes a bit beyond.

*/

class Open303 {

public:
    //-----------------------------------------------------------------------------------------------
    // construction/destruction:

    /** Constructor. */
    Open303();

    /** Destructor. */
    ~Open303();

    //-----------------------------------------------------------------------------------------------
    // parameter settings:

    /** Sets the sample-rate (in Hz). */
    void setSampleRate(float newSampleRate);

    /** Sets the internal oversampling factor (2 or 4). Re-derives the oversampled
    sub-components' sample-rates. */
    void setOversampling(int newOversampling);

    /** Sets up the waveform continuously between saw and square - the input should be in the range
    0...1 where 0 means pure saw and 1 means pure square. */
    void setWaveform(float newWaveform) {
        oscillator.setBlendFactor(newWaveform);
    }

    /** Sets the master tuning frequency for note A4 (usually 440 Hz). */
    void setTuning(float newTuning) {
        tuning = newTuning;
    }

    /** Sets the filter's nominal cutoff frequency (in Hz). */
    void setCutoff(float newCutoff);

    /** Sets the resonance amount for the filter. */
    void setResonance(float newResonance) {
        filter.setResonance(newResonance);
    }

    /** Sets the modulation depth of the filter's cutoff frequency by the filter-envelope generator
    (in percent). */
    void setEnvMod(float newEnvMod);

    /** Sets the main envelope's decay time for non-accented notes (in milliseconds).
    Devil Fish provides range of 30...3000 ms for this parameter. On the normal 303, this
    parameter had a range of 200...2000 ms.  */
    void setDecay(float newDecay) {
        normalDecay = newDecay;
    }

    /** Sets the accent (in percent).  */
    void setAccent(float newAccent);

    /** Sets the master volume level (in dB). */
    void setVolume(float newVolume);

    //  from here: parameter settings which were not available to the user in the 303:

    /** Sets the amplitudes envelope's sustain level in decibels. Devil Fish uses the second half
    of the range of the (amplitude) decay pot for this and lets the user adjust it between 0
    and 100% of the full volume. In the normal 303, this parameter was fixed to zero. */
    void setAmpSustain(float newAmpSustain) {
        ampEnv.setSustainInDecibels(newAmpSustain);
    }

    /** Sets the drive (in dB) for the tanh-shaper for 303-square waveform - internal parameter, to
    be scrapped eventually. */
    void setTanhShaperDrive(float newDrive) {
        waveTable2.setTanhShaperDriveFor303Square(newDrive);
    }

    /** Sets the offset (as raw value for the tanh-shaper for 303-square waveform - internal
    parameter, to be scrapped eventually. */
    void setTanhShaperOffset(float newOffset) {
        waveTable2.setTanhShaperOffsetFor303Square(newOffset);
    }

    /** Sets the cutoff frequency for the highpass before the main filter. */
    void setPreFilterHighpass(float newCutoff) {
        highpass1.setCutoff(newCutoff);
    }

    /** Sets the cutoff frequency for the highpass inside the feedback loop of the main filter. */
    void setFeedbackHighpass(float newCutoff) {
        filter.setFeedbackHighpassCutoff(newCutoff);
    }

    /** Sets the cutoff frequency for the highpass after the main filter. */
    void setPostFilterHighpass(float newCutoff) {
        highpass2.setCutoff(newCutoff);
    }

    /** Sets the phase shift of tanh-shaped square wave with respect to the saw-wave (in degrees)
    - this is important when the two are mixed. */
    void setSquarePhaseShift(float newShift) {
        waveTable2.set303SquarePhaseShift(newShift);
    }

    /** Sets the slide-time (in ms). The TB-303 had a slide time of 60 ms. */
    void setSlideTime(float newSlideTime);

    /** Sets the filter envelope's attack time for non-accented notes (in milliseconds).
    Devil Fish provides range of 0.3...30 ms for this parameter. */
    void setNormalAttack(float newNormalAttack) {
        normalAttack = newNormalAttack;
        rc1.setTimeConstant(normalAttack);
    }

    /** Sets the filter envelope's attack time for accented notes (in milliseconds). In the
    Devil Fish, accented notes have a fixed attack time of 3 ms.  */
    void setAccentAttack(float newAccentAttack) {
        accentAttack = newAccentAttack;
        rc2.setTimeConstant(accentAttack);
    }

    /** Sets the filter envelope's decay time for accented notes (in milliseconds).
    Devil Fish provides range of 30...3000 ms for this parameter. On the normal 303, this
    parameter was fixed to 200 ms.  */
    void setAccentDecay(float newAccentDecay) {
        accentDecay = newAccentDecay;
    }

    /** Sets the amplitudes envelope's decay time (in milliseconds). Devil Fish provides range of
    16...3000 ms for this parameter. On the normal 303, this parameter was fixed to
    approximately 3-4 seconds.  */
    void setAmpDecay(float newAmpDecay) {
        ampEnv.setDecay(newAmpDecay);
    }

    /** Sets the amplitudes envelope's release time (in milliseconds). On the normal 303, this
    parameter was fixed to .....  */
    void setAmpRelease(float newAmpRelease) {
        normalAmpRelease = newAmpRelease;
        ampEnv.setRelease(newAmpRelease);
    }

    //-----------------------------------------------------------------------------------------------
    // inquiry:

    /** Returns the waveform as a continuous value between 0...1 where 0 means pure saw and 1 means
    pure square. */
    float getWaveform() const {
        return oscillator.getBlendFactor();
    }

    /** Sets the master tuning frequency for note A4 (usually 440 Hz). */
    float getTuning() const {
        return tuning;
    }

    /** Returns the filter's nominal cutoff frequency (in Hz). */
    float getCutoff() const {
        return cutoff;
    }

    /** Returns the filter's resonance amount (in percent) */
    float getResonance() const {
        return filter.getResonance();
    }

    /** Returns the modulation depth of the filter's cutoff frequency by the filter-envelope
    generator (in percent). */
    float getEnvMod() const {
        return envMod;
    }

    /** Returns the filter envelope's decay time for non-accented notes (in milliseconds). */
    float getDecay() const {
        return normalDecay;
    }

    /** Returns the accent (in percent). */
    float getAccent() const {
        return 100.0 * accent;
    }

    /** Returns the master volume level (in dB). */
    float getVolume() const {
        return level;
    }

    //  from here: parameters which were not available to the user in the 303:

    /** Returns the amplitudes envelope's sustain level (in dB). */
    float getAmpSustain() const {
        return amp2dB(ampEnv.getSustain());
    }

    /** Returns the drive (in dB) for the tanh-shaper for 303-square waveform - internal parameter,
    to be scrapped eventually. */
    float getTanhShaperDrive() const {
        return waveTable2.getTanhShaperDriveFor303Square();
    }

    /** Returns the offset (as raw value for the tanh-shaper for 303-square waveform - internal
    parameter, to be scrapped eventually. */
    float getTanhShaperOffset() const {
        return waveTable2.getTanhShaperOffsetFor303Square();
    }

    /** Returns the cutoff frequency for the highpass before the main filter. */
    float getPreFilterHighpass() const {
        return highpass1.getCutoff();
    }

    /** Retruns the cutoff frequency for the highpass inside the feedback loop of the main
    filter. */
    float getFeedbackHighpass() const {
        return filter.getFeedbackHighpassCutoff();
    }

    /** Returns the cutoff frequency for the highpass after the main filter. */
    float getPostFilterHighpass() const {
        return highpass2.getCutoff();
    }

    /** Returns the phase shift of tanh-shaped square wave with respect to the saw-wave (in degrees)
    - this is important when the two are mixed. */
    float getSquarePhaseShift() const {
        return waveTable2.get303SquarePhaseShift();
    }

    /** Returns the slide-time (in ms). */
    float getSlideTime() const {
        return slideTime;
    }

    /** Returns the filter envelope's attack time for non-accented notes (in milliseconds). */
    float getNormalAttack() const {
        return normalAttack;
    }

    /** Returns the filter envelope's attack time for non-accented notes (in milliseconds). */
    float getAccentAttack() const {
        return accentAttack;
    }

    /** Returns the filter envelope's decay time for non-accented notes (in milliseconds). */
    float getAccentDecay() const {
        return accentDecay;
    }

    /** Returns the amplitudes envelope's decay time (in milliseconds). */
    float getAmpDecay() const {
        return ampEnv.getDecay();
    }

    /** Returns the amplitudes envelope's release time (in milliseconds). */
    float getAmpRelease() const {
        return normalAmpRelease;
    }

    //-----------------------------------------------------------------------------------------------
    // audio processing:

    /** Calculates onse output sample at a time. */
    INLINE float getSample();

    /** Returns true when the synth has decayed to silence. */
    bool isIdle() const { return idle; }

    //-----------------------------------------------------------------------------------------------
    // event handling:

    /** Accepts note-on events (note offs are also handled here as note ons with velocity zero). */
    void noteOn(int noteNumber, int velocity, float detune);

    /** Sets an optional 128-entry Scala frequency table (Hz per MIDI note, 0 = unmapped). */
    void setScaleFrequencies(const float* freqs) { scaleFreqs = freqs; }

    /** Turns all possibly running notes off. */
    void allNotesOff();

    /** Sets the pitchbend value in semitones. */
    void setPitchBend(float newPitchBend);

    //-----------------------------------------------------------------------------------------------
    // embedded objects:

    MipMappedWaveTable waveTable1, waveTable2;
    BlendOscillator oscillator;
    TeeBeeFilter filter;
    AnalogEnvelope ampEnv;
    DecayEnvelope mainEnv;
    LeakyIntegrator pitchSlewLimiter;
    // LeakyIntegrator           ampDeClicker;
    BiquadFilter ampDeClicker;
    LeakyIntegrator rc1, rc2;
    OnePoleFilter highpass1, highpass2, allpass;
    BiquadFilter notch;
    EllipticQuarterBandFilter antiAliasFilter;

protected:
    /** Returns note frequency in Hz using scaleFreqs if mapped, else 12-TET with tuning. */
    float noteToFreq(int noteNumber) const {
        if (scaleFreqs != nullptr && noteNumber >= 0 && noteNumber < 128 && scaleFreqs[noteNumber] > 0.0f) {
            return scaleFreqs[noteNumber];
        }
        return (float)pitchToFreq(noteNumber, tuning);
    }

    const float* scaleFreqs = nullptr;

    /** Triggers a note (called either directly in noteOn or in getSample when the sequencer is
    used). */
    void triggerNote(int noteNumber, bool hasAccent);

    /** Slides to a note (called either directly in noteOn or in getSample when the sequencer is
    used). */
    void slideToNote(int noteNumber, bool hasAccent);

    /** Releases a note (called either directly in noteOn or in getSample when the sequencer is
    used). */
    void releaseNote(int noteNumber);

    /** Sets the decay-time of the main envelope and updates the normalizers n1, n2 accordingly. */
    void setMainEnvDecay(float newDecay);

    void calculateEnvModScalerAndOffset();

    /** Updates the normalizer n1 according to the time-constant of rc1 and the decay-time of the
    main envelope generator. */
    void updateNormalizer1();

    /** Updates the normalizer n2 according to the time-constant of rc2 and the decay-time of the
    main envelope generator. */
    void updateNormalizer2();

    int oversampling; // internal oversampling factor (2 or 4)

    float tuning;           // master tunung for A4 in Hz
    float ampScaler;        // final volume as raw factor
    float oscFreq;          // frequecy of the oscillator (without pitchbend)
    float sampleRate;       // the (non-oversampled) sample rate
    float baseSampleRate;   // last sample rate passed to setSampleRate (for setOversampling)
    float level;            // master volume level (in dB)
    float levelByVel;       // velocity dependence of the level (in dB)
    float accent;           // scales all "byVel" parameters
    float slideTime;        // the time to slide from one note to another (in ms)
    float cutoff;           // nominal cutoff frequency of the filter
    float envMod;           // strength of the envelope modulation in percent
    float envUpFraction;    // fraction of the envelope that goes upward
    float envOffset;        // offset for the normalized envelope ('bipolarity' parameter)
    float envScaler;        // scale-factor for the normalized envelope (derived from envMod)
    float normalAttack;     // attack time for the filter envelope on non-accented notes
    float accentAttack;     // attack time for the filter envelope on accented notes
    float normalDecay;      // decay time for the filter envelope on non-accented notes
    float accentDecay;      // decay time for the filter envelope on accented notes
    float normalAmpRelease; // amp-env release time for non-accented notes
    float accentAmpRelease; // amp-env release time for accented notes
    float accentGain;       // between 0.0...1.0 - to scale the 3rd amp-envelope on accents
    float pitchWheelFactor; // scale factor for oscillator frequency from pitch-wheel
    float n1, n2;           // normalizers for the RCs that are driven by the MEG
    int currentNote;        // note which is currently played (-1 if none)
    int currentVel;         // velocity of currently played note
    bool idle;              // flag to indicate that we have currently nothing to do in getSample
    unsigned char ctrlCounter; // 4-sample control-rate divider for exp2f + filter coeff update

    // Held-note stack (most recent at index 0). Replaces the upstream std::list so noteOn does
    // not allocate. Same semantics: push_front / front / remove-by-key / clear.
    static const int kMaxHeldNotes = 16;
    MidiNoteEvent noteList[kMaxHeldNotes];
    int noteCount;

    void noteListPushFront(const MidiNoteEvent& e) {
        noteListRemove(e.getKey()); // prevent duplicate keys from leaving stuck notes on noteOff
        if (noteCount >= kMaxHeldNotes)
            noteCount = kMaxHeldNotes - 1; // drop the oldest
        for (int i = noteCount; i > 0; i--)
            noteList[i] = noteList[i - 1];
        noteList[0] = e;
        noteCount++;
    }
    void noteListRemove(int key) {
        int dst = 0;
        for (int i = 0; i < noteCount; i++) {
            if (noteList[i].getKey() != key) {
                if (dst != i) {
                    noteList[dst] = noteList[i];
                }
                dst++;
            }
        }
        noteCount = dst;
    }
    bool noteListEmpty() const {
        return noteCount == 0;
    }
    const MidiNoteEvent& noteListFront() const {
        return noteList[0];
    }
    void noteListClear() {
        noteCount = 0;
    }
};
//-------------------------------------------------------------------------------------------------
// inlined functions:

static INLINE float open303FastExp2f(float x) {
    if (x < -10.0f) x = -10.0f;
    if (x > 10.0f)  x = 10.0f;
    float xi = floorf(x);
    float f = x - xi;
    float p = 1.0f + f * (0.6931472f + f * (0.2402265f + f * 0.0666263f));
    union { float fl; unsigned int u; } v;
    v.u = (unsigned int)((int)xi + 127) << 23;
    return p * v.fl;
}

INLINE float Open303::getSample() {
    if (idle)
        return 0.0f;

    // Step pitch slew and filter/amp envelopes at audio rate:
    float instFreq = pitchSlewLimiter.getSample(oscFreq);
    float mainEnvOut = mainEnv.getSample();
    float tmp1 = n1 * rc1.getSample(mainEnvOut);
    float tmp2 = (accentGain > 0.0f) ? mainEnvOut : 0.0f;
    tmp2 = n2 * rc2.getSample(tmp2);

    // Update oscillator increment + TeeBeeFilter cutoff every 8 samples (6 kHz control rate -> inaudible, 8x faster)
    if ((ctrlCounter++ & 7u) == 0u) {
        oscillator.setFrequency(instFreq * pitchWheelFactor);
        oscillator.calculateIncrement();
        float envModOct = envScaler * (tmp1 - envOffset) + accentGain * tmp2;
        filter.setCutoff(cutoff * open303FastExp2f(envModOct));
    }

    float ampEnvOut = ampEnv.getSample();
    const bool noteOn = ampEnv.isNoteOn();
    if (noteOn)
        ampEnvOut += 0.45f * mainEnvOut + accentGain * 4.0f * mainEnvOut;
    ampEnvOut = ampDeClicker.getSample(ampEnvOut);

    // oversampled calculations (skip discarded anti-alias output MACs for i < oversampling):
    float tmp = 0.0f;
    if (oversampling == 1) {
        tmp = -oscillator.getSample();
        tmp = highpass1.getSample(tmp);
        tmp = filter.getSample(tmp);
    } else {
        for (int i = 1; i < oversampling; i++) {
            tmp = -oscillator.getSample();
            tmp = highpass1.getSample(tmp);
            tmp = filter.getSample(tmp);
            antiAliasFilter.advanceStateOnly((double)tmp);
        }
        tmp = -oscillator.getSample();
        tmp = highpass1.getSample(tmp);
        tmp = filter.getSample(tmp);
        tmp = (float)antiAliasFilter.getSample((double)tmp);
    }

    // post-filter stages at base rate:
    tmp = allpass.getSample(tmp);
    tmp = highpass2.getSample(tmp);
    tmp = notch.getSample(tmp);
    tmp *= ampEnvOut * ampScaler;

    // find out whether we may switch ourselves off for the next call (inlined, zero function call):
    idle = (!noteOn && ampEnvOut < 0.000001f && fabsf(tmp) < 0.000001f);

    return tmp;
}

} // namespace rosic

#endif
