/*
 * OrgTimbre.h — 8-piece Acoustic / Modal Percussion Kit (ORG) for preenfm3-Evo.
 *
 * Playable physical-modeling percussion kit:
 *   0: Kick  (Surdo / Cajon Bass / Log Bass with membrane pitch sweep)
 *   1: Wood  (Clave / Woodblock / Rim Slap)
 *   2: Tabla (Tunable Hand Drum / Conga / Tabla with pitch inflection)
 *   3: LogDr (Tuned Modal Bar / Marimba / Kalimba)
 *   4: Bongo (High Hand Drum or Scraped Guiro when Rate >= 32)
 *   5: Shakr (Tight Groove Egg Shaker / Cabasa / Rainstick)
 *   6: Tamb  (Tambourine / Pandeiro with optional frame thump + jingles)
 *   7: Bells (Agogo / Crystal Bell / Sleigh Bells)
 */
#ifndef SYNTH_ORG_ORGTIMBRE_H_
#define SYNTH_ORG_ORGTIMBRE_H_

#include <stdint.h>

static constexpr int ORG_NUM_VOICES  = 8;
static constexpr int ORG_NUM_PRESETS = 4;

enum OrgVoiceIndex {
    ORG_VOICE_KICK  = 0, // Struck bass membrane / cajon / surdo
    ORG_VOICE_WOOD  = 1, // Struck woodblock / clave / slap
    ORG_VOICE_TABLA = 2, // Tuned hand drum / tabla / conga
    ORG_VOICE_LOGDR = 3, // Tuned modal bar / marimba / kalimba
    ORG_VOICE_BONGO = 4, // High bongo (Rate<32) or scraped guiro (Rate>=32)
    ORG_VOICE_SHAKR = 5, // Polyphonic groove shaker / cabasa / rainstick
    ORG_VOICE_TAMB  = 6, // Tambourine / pandeiro (frame + brass jingles)
    ORG_VOICE_BELLS = 7  // Agogo / crystal bell (Rate<32) or sleigh bells (Rate>=32)
};

enum OrgExciterFamily {
    ORG_FAM_MEMBRANE = 0, // Struck membrane/wood/bar with mallet transient & pitch bend
    ORG_FAM_HYBRID   = 1, // Struck bongo (<32) or scraped guiro (>=32)
    ORG_FAM_SHAKER   = 2, // Polyphonic micro-bead shaker / rainstick
    ORG_FAM_CYMBAL   = 3  // Struck/shaken metallic jingles & bells
};

enum OrgLfoDest {
    ORG_LFO_TUNE   = 0,
    ORG_LFO_RATE   = 1,
    ORG_LFO_DAMP   = 2,
    ORG_LFO_CUTOFF = 3,
    ORG_LFO_ALL    = 4
};

// Per-voice parameter offsets (0..11)
enum OrgVoiceParam {
    ORG_VP_TUNE     = 0,  // Bipolar: 64 = 0, +-24 semitones
    ORG_VP_RATE     = 1,  // Pitch bend depth (Membrane) | Grain density (Shaker) | Scrape/Shake (Hybrid/Cymbal)
    ORG_VP_HUMAN    = 2,  // Organic hit-to-hit pitch/timing/velocity variation
    ORG_VP_LENGTH   = 3,  // Envelope / gesture duration
    ORG_VP_CURVE    = 4,  // Bipolar: pitch bend direction / shaker swell curve
    ORG_VP_SYLRATE  = 5,  // Mallet hardness (Membrane) | Grit (Shaker/Guiro) | Wrist bounce (Cymbal)
    ORG_VP_DAMP     = 6,  // Modal ring time / Q
    ORG_VP_SPREAD   = 7,  // Bipolar: harmonic <-> inharmonic mode spacing
    ORG_VP_BODY     = 8,  // Sub-thump / frame body / slap transient
    ORG_VP_TONE     = 9,  // Bipolar spectral tilt (warm <-> crisp)
    ORG_VP_PAN      = 10, // Bipolar stereo pan (64 = center)
    ORG_VP_LEVEL    = 11, // Output level
    ORG_VP_COUNT    = 12
};

// Global kit parameter IDs (base = 8 * 12 = 96)
static constexpr int ORG_GLOBAL_BASE = ORG_NUM_VOICES * ORG_VP_COUNT;

enum OrgGlobalParam {
    ORG_GP_DRIVE     = ORG_GLOBAL_BASE + 0, // Soft saturation drive
    ORG_GP_WIDTH     = ORG_GLOBAL_BASE + 1, // Stereo micro-scatter
    ORG_GP_SWARM     = ORG_GLOBAL_BASE + 2, // Organic kit looseness / humanize
    ORG_GP_LFO_RATE  = ORG_GLOBAL_BASE + 3,
    ORG_GP_LFO_DEPTH = ORG_GLOBAL_BASE + 4,
    ORG_GP_LFO_DEST  = ORG_GLOBAL_BASE + 5,
    ORG_GP_SLEW      = ORG_GLOBAL_BASE + 6, // CC & mod smoothing time
    ORG_GP_KIT_LEVEL = ORG_GLOBAL_BASE + 7,
    ORG_GP_PRESET_ID = ORG_GLOBAL_BASE + 8,
    ORG_GP_CUTOFF    = ORG_GLOBAL_BASE + 9,  // Bipolar SVF: <62 LP, 62..66 Bypass, >66 HP
    ORG_GP_RESO      = ORG_GLOBAL_BASE + 10, // SVF Resonance
    ORG_PARAM_COUNT  = ORG_GLOBAL_BASE + 11
};

static constexpr int orgVoiceParamId(int voice, int vp) {
    return voice * ORG_VP_COUNT + vp;
}

struct OrgVoiceParams {
    uint8_t tune;
    uint8_t rate;
    uint8_t human;
    uint8_t length;
    uint8_t curve;
    uint8_t sylRate;
    uint8_t damp;
    uint8_t spread;
    uint8_t body;
    uint8_t tone;
    uint8_t pan;
    uint8_t level;
}; // 12 bytes

struct OrgParams {
    OrgVoiceParams voice[ORG_NUM_VOICES]; // 96 bytes
    uint8_t drive;
    uint8_t width;
    uint8_t swarm;
    uint8_t lfoRate;
    uint8_t lfoDepth;
    uint8_t lfoDest;
    uint8_t slew;
    uint8_t kitLevel;
    uint8_t presetId;
    uint8_t cutoff;
    uint8_t reso;
    uint8_t reserved[13];
}; // 120 bytes total

void    orgInit();
void    orgReset(int timbre);
void    orgLoadPreset(int timbre, uint8_t presetId);
void    orgNoteOn(int timbre, uint8_t note, uint8_t velocity);
void    orgNoteOnFreq(int timbre, uint8_t note, uint8_t velocity, float scalaFreqHz);
void    orgSetModSource(int timbre, int source, float value);

// Renders 32 stereo interleaved frames (64 floats) into outStereo.
// Returns number of active voices (0..8).
uint8_t orgRenderBlock(int timbre, float *outStereo, float volumeGain);

uint8_t orgGetParam(int timbre, int paramId);
void    orgSetParam(int timbre, int paramId, uint8_t value);
void    orgCopyParamsOut(int timbre, void *dst);
void    orgCopyParamsIn(int timbre, const void *src);

const char* orgGetVoiceName(int voice);
const char* orgGetPresetName(int presetId);
uint8_t     orgGetVoiceDefaultNote(int voice);
uint8_t     orgGetVoiceFamily(int voice);

#endif /* SYNTH_ORG_ORGTIMBRE_H_ */
