/*
 * SyrinxTimbre.h — Bioacoustic Birdsong & Starling (Sturnus vulgaris) Engine
 * for preenfm3-Evo (STM32H7).
 *
 * Bicameral syrinx physical model (independent Syrinx L + Syrinx R membranes)
 * coupled with a stochastic micro-phrase engine:
 *   0: COU — Coucou        (520–700 Hz, 2 pure descending syllables, ~m3)
 *   1: HIB — Hibou         (380–550 Hz, long breathy BP-filtered hoot, slow vibrato)
 *   2: MRL — Merle         (1.2–3.5 kHz, fluid melodic 3–5 syllable whistles)
 *   3: MES — Mésange       (3.2–6.8 kHz, fast AM/FM trills 25–55 Hz)
 *   4: RSG — Rossignol     (1.8–5.5 kHz, crystalline held notes + fast bursts)
 *   5: MOU — Mouette       (1.4–3.2 kHz, wide downward glissando + gritty FM)
 *   6: CRN — Corneille     (600–1.8 kHz, heavy AM/FM 60–85 Hz + raspy noise)
 *   7: STR — Étourneau     (500 Hz–8.5 kHz, full bicameral L whistle + R clicks/rasp)
 */
#ifndef SYNTH_SYRINX_SYRINXTIMBRE_H_
#define SYNTH_SYRINX_SYRINXTIMBRE_H_

#include <stdint.h>

static constexpr int SYRINX_NUM_VOICES  = 8;
static constexpr int SYRINX_NUM_PRESETS = 4;
static constexpr uint32_t SYRINX_PRESET_MAGIC = 0x53595231u; // "SYR1"

enum SyrinxArchetype {
    SYRINX_ARCH_COU = 0, // Coucou
    SYRINX_ARCH_HIB = 1, // Hibou
    SYRINX_ARCH_MRL = 2, // Merle
    SYRINX_ARCH_MES = 3, // Mésange / Canari
    SYRINX_ARCH_RSG = 4, // Rossignol
    SYRINX_ARCH_MOU = 5, // Mouette
    SYRINX_ARCH_CRN = 6, // Corneille / Geai
    SYRINX_ARCH_STR = 7  // Étourneau sansonnet (bicameral)
};

// Per-voice parameter offsets (0..11)
enum SyrinxVoiceParam {
    SYRINX_VP_TUNE      = 0,  // Bipolar: 64 = 0, +-24 semitones
    SYRINX_VP_CONTOUR   = 1,  // Bipolar: <64 falling, 64 flat/arch, >64 rising
    SYRINX_VP_TRILL     = 2,  // Trill/vibrato rate (4 .. 85 Hz)
    SYRINX_VP_ROUGH     = 3,  // Syrinx roughness (pure -> FM / noise / R autonomy)
    SYRINX_VP_PHRASE    = 4,  // Number of micro-syllables (1..8)
    SYRINX_VP_GAP       = 5,  // Inter-syllable gap / duration ratio
    SYRINX_VP_BREATH    = 6,  // Bandpass breath noise amount
    SYRINX_VP_FM_RATIO  = 7,  // Non-integer FM ratio (1.1 .. 2.4)
    SYRINX_VP_FM_DEPTH  = 8,  // FM modulation index
    SYRINX_VP_DECAY     = 9,  // Syllable envelope length
    SYRINX_VP_PAN       = 10, // Bipolar stereo pan (64 = center)
    SYRINX_VP_LEVEL     = 11, // Output level
    SYRINX_VP_COUNT     = 12
};

static constexpr int SYRINX_GLOBAL_BASE = SYRINX_NUM_VOICES * SYRINX_VP_COUNT;

enum SyrinxGlobalParam {
    SYRINX_GP_PITCH     = SYRINX_GLOBAL_BASE + 0, // Global species pitch shift (64 = neutral)
    SYRINX_GP_WIDTH     = SYRINX_GLOBAL_BASE + 1, // L/R membrane stereo separation
    SYRINX_GP_SLEW      = SYRINX_GLOBAL_BASE + 2, // Whistle pitch glide smoothing
    SYRINX_GP_HARMONIC  = SYRINX_GLOBAL_BASE + 3, // 0 = Kit (8 archetypes), 1 = Harmonized (note pitch)
    SYRINX_GP_ARCH_SEL  = SYRINX_GLOBAL_BASE + 4, // Active archetype when harmonized (0..7)
    SYRINX_GP_DRIVE     = SYRINX_GLOBAL_BASE + 5, // Soft saturation
    SYRINX_GP_KIT_LEVEL = SYRINX_GLOBAL_BASE + 6,
    SYRINX_GP_PRESET_ID = SYRINX_GLOBAL_BASE + 7,
    SYRINX_PARAM_COUNT  = SYRINX_GLOBAL_BASE + 8
};

struct SyrinxVoiceParams {
    uint8_t tune;
    uint8_t contour;
    uint8_t trill;
    uint8_t rough;
    uint8_t phrase;
    uint8_t gap;
    uint8_t breath;
    uint8_t fmRatio;
    uint8_t fmDepth;
    uint8_t decay;
    uint8_t pan;
    uint8_t level;
}; // 12 bytes

struct SyrinxParams {
    SyrinxVoiceParams voice[SYRINX_NUM_VOICES]; // 96 bytes
    uint8_t pitch;
    uint8_t width;
    uint8_t slew;
    uint8_t harmonicMode;
    uint8_t archSelect;
    uint8_t drive;
    uint8_t kitLevel;
    uint8_t presetId;
    uint8_t reserved[16];
}; // 120 bytes total

void    syrinxInit();
void    syrinxReset(int timbre);
void    syrinxLoadPreset(int timbre, uint8_t presetId);
void    syrinxNoteOn(int timbre, uint8_t note, uint8_t velocity);
void    syrinxNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float freqHz);
void    syrinxNoteOff(int timbre, uint8_t note);
void    syrinxSetModSource(int timbre, int source, float value);

// Renders 32 stereo interleaved frames (64 floats) into outStereo.
// Returns number of active voices (0..8).
uint8_t syrinxRenderBlock(int timbre, float *outStereo, float volumeGain);

uint8_t syrinxGetParam(int timbre, int paramId);
void    syrinxSetParam(int timbre, int paramId, uint8_t value);
void    syrinxCopyParamsOut(int timbre, void *dst);
void    syrinxCopyParamsIn(int timbre, const void *src);

const char* syrinxGetArchetypeName(int arch);
uint8_t     syrinxGetArchetypeDefaultNote(int arch);

#endif /* SYNTH_SYRINX_SYRINXTIMBRE_H_ */
