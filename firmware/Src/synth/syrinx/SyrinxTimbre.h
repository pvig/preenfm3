/*
 * SyrinxTimbre.h — Bioacoustic & Dual-Formant Creature Laboratory (SYR)
 * for preenfm3-Evo (STM32H7).
 *
 * Bicameral syrinx model (Syrinx L tonal voice + Syrinx R autonomous parasite)
 * feeding a per-voice parallel DualFormantSvf cavity (50 Hz - 8.5 kHz):
 *   0: GRW — Frog / Sub Growl / Leviathan (50–240 Hz, ENV_RAMP)
 *   1: WHL — Whale / Cetacean             (140–650 Hz, ENV_SPINDLE)
 *   2: VOX — Vocal / Talking Creature     (320–1.4 kHz, ENV_PLOSIVE)
 *   3: CRW — Crow / Beast Squawk          (600–2.0 kHz, ENV_PLOSIVE)
 *   4: MRL — Blackbird / Flute Whistle    (1.2–3.6 kHz, ENV_SPINDLE)
 *   5: GUL — Gull / Siren Glissando       (1.4–4.2 kHz, ENV_RAMP)
 *   6: INS — Insect / Bat Sonar           (3.2–8.2 kHz, ENV_BALLISTIC)
 *   7: STR — Starling Bicameral           (520 Hz–8.5 kHz, L whistle + R clicks/rasp)
 */
#ifndef SYNTH_SYRINX_SYRINXTIMBRE_H_
#define SYNTH_SYRINX_SYRINXTIMBRE_H_

#include <stdint.h>

static constexpr int SYRINX_NUM_VOICES  = 8;
static constexpr int SYRINX_NUM_PRESETS = 4;
static constexpr uint32_t SYRINX_PRESET_MAGIC = 0x53595231u; // "SYR1"

enum SyrinxArchetype {
    SYRINX_ARCH_GRW = 0, // Frog / Sub Growl
    SYRINX_ARCH_WHL = 1, // Whale / Cetacean
    SYRINX_ARCH_VOX = 2, // Vocal / Talking Creature
    SYRINX_ARCH_CRW = 3, // Crow / Beast Squawk
    SYRINX_ARCH_MRL = 4, // Blackbird / Flute
    SYRINX_ARCH_GUL = 5, // Gull / Siren
    SYRINX_ARCH_INS = 6, // Insect / Bat Sonar
    SYRINX_ARCH_STR = 7, // Starling Bicameral

    // Legacy aliases
    SYRINX_ARCH_COU = 0,
    SYRINX_ARCH_HIB = 1,
    SYRINX_ARCH_MES = 3,
    SYRINX_ARCH_RSG = 4,
    SYRINX_ARCH_MOU = 5,
    SYRINX_ARCH_CRN = 6
};

enum SyrinxEnvType {
    SYRINX_ENV_BALLISTIC = 0, // Crisp attack, fast concave decay (insects, clicks, sonar)
    SYRINX_ENV_SPINDLE   = 1, // Symmetric fusiform bell (whistles, whale, owl)
    SYRINX_ENV_RAMP      = 2, // Progressive crescendo + clean cut (frogs, alarm cries)
    SYRINX_ENV_PLOSIVE   = 3  // Double glottal peak + vocal body (corvids, talking vox)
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
    uint8_t envOverride[SYRINX_NUM_VOICES];   // 0=Auto(Arch), 1=Ballistic, 2=Spindle, 3=Ramp, 4=Plosive
    uint8_t rModeOverride[SYRINX_NUM_VOICES]; // 0=Auto(Arch), 1=FM/Ring, 2=StochClicks, 3=Breath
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
