/*
 * Tb303Timbre.h — Lightweight Open303 (TB-303) monophonic acid synthesizer.
 * Pruned pure-float port running at kSynthSr = 23958 Hz (2x upsampled to 48 kHz),
 * PolyBLEP Saw + Stinchcombe asymmetric saturating Square (no wavetables),
 * stock TB-303 TeeBeeFilter (Diode Ladder + feedback HPF), Accent/Slide logic,
 * and ultra-light Acid Drive (no Devilfish, no dm-Rat, no oversampling).
 * All state lives in .ram_d2b_cached (0 B DTCMRAM).
 */
#ifndef TB303_TIMBRE_H_
#define TB303_TIMBRE_H_

#include <stdint.h>

static constexpr uint32_t TB303_PRESET_MAGIC = 0x54333033u; // "T303"

enum Tb303ParamId {
    TB303_CUTOFF = 0,
    TB303_RESONANCE,
    TB303_ENV_MOD,
    TB303_DECAY,
    TB303_ACCENT,
    TB303_VOLUME,

    TB303_WAVEFORM,
    TB303_TUNING,
    TB303_SLIDE_TIME,
    TB303_DRIVE,
    TB303_DRIVE_TONE,
    TB303_DRIVE_MIX,

    TB303_ACCENT_DECAY,
    TB303_FEEDBACK_HPF,
    TB303_DIODE_DRIVE,
    TB303_SOFT_ATTACK,
    TB303_FILTER_FM,
    TB303_SUB_OSC,

    TB303_PARAM_COUNT // 18
};

struct Tb303Params {
    float cutoff;       // 0..1 -> 314..2394 Hz
    float resonance;    // 0..1 -> 0..100%
    float envMod;       // 0..1 -> 0..100%
    float decay;        // 0..1 -> 200..2000 ms
    float accent;       // 0..1 -> 0..100%
    float volume;       // 0..1 -> -48..+6 dB

    float waveform;     // 0 = Saw, 1 = Square (Stinchcombe)
    float tuning;       // 0..1 -> 400..480 Hz A4
    float slideTime;    // 0..1 -> 10..200 ms (stock TB-303 = 60 ms)
    float drive;        // 0..1 -> Acid Drive amount
    float driveTone;    // 0..1 -> post-drive LPF 4.5..9.0 kHz
    float driveMix;     // 0..1 -> dry/wet Acid Drive

    // Devilfish-inspired mods (page 3)
    float accentDecay;  // 0..1 -> 30..2000 ms (stock = 200 ms @ 0.45)
    float feedbackHpf;  // 0..1 -> 40..400 Hz (stock = 150 Hz @ 0.57)
    float diodeDrive;   // 0..1 -> internal ZDF clip drive (stock = 0.85 @ 0.43)
    float softAttack;   // 0..1 -> 0.3..150 ms amp attack (stock = 3 ms @ 0.37)
    float filterFm;     // 0..1 -> VCO -> VCF FM amount (stock = 0)
    float subOsc;       // 0..1 -> -1 oct square sub oscillator (stock = 0)
}; // 72 bytes

void tb303Init();
void tb303Reset(int timbre);
void tb303NoteOn(int timbre, uint8_t note, uint8_t velocity);
void tb303NoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz);
void tb303NoteOff(int timbre, uint8_t note);
void tb303AllNotesOff(int timbre);

// Renders BLOCK_SIZE (32) stereo interleaved samples into outStereo (64 floats),
// scaled by volumeGain. Returns 1 if active, 0 if silent.
uint8_t tb303RenderBlock(int timbre, float *outStereo, float volumeGain);

bool  tb303HandleMidiCC(int timbre, uint8_t cc, uint8_t value);
float tb303GetParam(int timbre, int paramId);
void  tb303SetParam(int timbre, int paramId, float value);
void  tb303CopyParamsOut(int timbre, void *dst);
void  tb303CopyParamsIn(int timbre, const void *src);

#endif /* TB303_TIMBRE_H_ */
