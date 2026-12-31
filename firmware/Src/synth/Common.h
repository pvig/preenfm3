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

#ifndef COMMON_H_
#define COMMON_H_

#include <stdint.h>

// #define DEBUG 1

#define likely(x)       __builtin_expect((x),1)
#define unlikely(x)     __builtin_expect((x),0)
#define ARRAY_SIZE(x)  ( sizeof(x) / sizeof((x)[0]) )

#define BLOCK_SIZE 32

#define NUMBER_OF_ENCODERS_PFM2 4
#define NUMBER_OF_ENCODERS 6

#define MAX_NUMBER_OF_VOICES 16

#define NUMBER_OF_TIMBRES 6
#define NUMBER_OF_OPERATORS 6

#define PREENFM_FREQUENCY 47916.0f

#define PREENFM_FREQUENCY_INVERSED 1.0f/PREENFM_FREQUENCY
#define PREENFM_FREQUENCY_INVERSED_LFO PREENFM_FREQUENCY_INVERSED*32.0f

#define NUMBER_OF_WAVETABLES 14


#define BUTTON_PFM3_MIXER 9
#define BUTTON_PFM3_EDIT 10
#define BUTTON_PFM3_SEQUENCER 11

// switch 1
#define BUTTON_PFM3_1 0
#define BUTTON_PFM3_2 1
#define BUTTON_PFM3_3 2
#define BUTTON_PFM3_4 3
#define BUTTON_PFM3_5 4
#define BUTTON_PFM3_6 5

#define BUTTON_PFM3_MENU 6

#define BUTTON_SYNTH  0
#define BUTTON_OSC    1
#define BUTTON_ENV    2
#define BUTTON_MATRIX 3
#define BUTTON_LFO    4

#define BUTTON_PREVIOUS_INSTRUMENT 7
#define BUTTON_NEXT_INSTRUMENT 8


#define BUTTON_MENUSELECT   22
#define BUTTON_ENCODER   23

#define BUTTON_DUMP   0


#define BUTTON_ENCODER_1 12
#define BUTTON_ENCODER_2 13
#define BUTTON_ENCODER_3 14
#define BUTTON_ENCODER_4 15
#define BUTTON_ENCODER_5 16
#define BUTTON_ENCODER_6 17

#ifndef PFM3_VERSIONS_H_
#define PFM3_VERSIONS_H_

// Patch/preset format version
#define PFM3_PATCH_VERSION 1.7f

#endif /* PFM3_VERSIONS_H_ */


struct RowEncoder {
    uint8_t row;
    uint8_t encoder;
};

typedef enum {
    FILE_OK = 0,
    FILE_READ_ONLY,
    FILE_EMPTY
} FileType;

struct WaveTable {
    const float* table;
    int max;
    float useFreq;
    float floatToAdd;
    float precomputedValue;
    float phaseMul;
};

struct AlgoInformation {
    unsigned char osc;
    unsigned char im;
    unsigned char mix;
};

// Button Ids
enum {
    BUTTONID_ONLY_ONE_STATE = 0,
    BUTTONID_MIXER_FIRST_BUTTON = 1,
    BUTTONID_MIXER_MIX = 1,
    BUTTONID_MIXER_OUTPUT,
    BUTTONID_MIXER_VOICE,
    BUTTONID_MIXER_MIDI,
    BUTTONID_MIXER_SCALA,
    BUTTONID_MIXER_GLOBAL,
    BUTTONID_EDIT_ENGINE,
    BUTTONID_EDIT_IM,
    BUTTONID_EDIT_MIX,
    BUTTONID_EDIT_FILTER,
    BUTTONID_OPERATOR_1_2,
    BUTTONID_OPERATOR_3_4,
    BUTTONID_OPERATOR_5_6,
    BUTTONID_MATRIX_1_2,
    BUTTONID_MATRIX_3_4,
    BUTTONID_MATRIX_5_6,
    BUTTONID_MATRIX_7_8,
    BUTTONID_MATRIX_9_10,
    BUTTONID_MATRIX_11_12,
    BUTTONID_EDIT_ARPEGIATOR,
    BUTTONID_EDIT_LFOS,
    BUTTONID_EDIT_ENVS,
    BUTTONID_EDIT_STEPS,
    BUTTONID_EDIT_NOTES,
    BUTTONID_MENU_LOAD,
    BUTTONID_MENU_SAVE,
    BUTTONID_MENU_RANDOM,
    BUTTONID_MENU_SCALA,
    BUTTONID_MENU_SETTINGS,
    BUTTONID_PERFORMANCE,
    BUTTONID_ENV_1,
    // Dedicated state bucket for the Operator Osc page (Osc <-> Phase states).
    BUTTONID_OP_OSC,
    NUMBER_OF_BUTTONIDS
};

enum {
    ROW_ENGINE_FIRST = 0,
    ROW_ENGINE = ROW_ENGINE_FIRST,
    ROW_MODULATION1,
    ROW_MODULATION2,
    ROW_MODULATION3,
    ROW_OSC_MIX1,
    ROW_OSC_MIX2,
    ROW_OSC_MIX3,
    ROW_ARPEGGIATOR1,
    ROW_ARPEGGIATOR2,
    ROW_ARPEGGIATOR3,
    ROW_EFFECT1,
    ROW_OSC_FIRST ,
    ROW_OSC1 = ROW_OSC_FIRST,
    ROW_OSC2,
    ROW_OSC3,
    ROW_OSC4,
    ROW_OSC5,
    ROW_OSC6,
    ROW_OSC_LAST = ROW_OSC6,
    ROW_ENV_FIRST = ROW_OSC_LAST + 1,
    ROW_ENV1_TIME = ROW_ENV_FIRST,
    ROW_ENV2_TIME,
    ROW_ENV3_TIME,
    ROW_ENV4_TIME,
    ROW_ENV5_TIME,
    ROW_ENV6_TIME,
    ROW_ENV1_LEVEL,
    ROW_ENV2_LEVEL,
    ROW_ENV3_LEVEL,
    ROW_ENV4_LEVEL,
    ROW_ENV5_LEVEL,
    ROW_ENV6_LEVEL,
    ROW_ENV_LAST = ROW_ENV6_LEVEL,
    ROW_MATRIX_FIRST = ROW_ENV_LAST + 1,
    ROW_MATRIX1 = ROW_MATRIX_FIRST,
    ROW_MATRIX2,
    ROW_MATRIX3,
    ROW_MATRIX4,
    ROW_MATRIX5,
    ROW_MATRIX6,
    ROW_MATRIX7,
    ROW_MATRIX8,
    ROW_MATRIX9,
    ROW_MATRIX10,
    ROW_MATRIX11,
    ROW_MATRIX12,
    ROW_MATRIX_LAST = ROW_MATRIX12,
    ROW_PERFORMANCE1 = ROW_MATRIX_LAST + 1,
    ROW_LFO_FIRST = ROW_PERFORMANCE1 + 1,
    ROW_LFOOSC1 = ROW_LFO_FIRST,
    ROW_LFOOSC2,
    ROW_LFOOSC3,
    ROW_LFOPHASES,
    ROW_LFOENV1,
    ROW_LFOENV2,
    ROW_LFOSEQ1,
    ROW_LFOSEQ2,
    ROW_MIDINOTE1CURVE,
    ROW_MIDINOTE2CURVE,
    ROW_LFO_LAST = ROW_MIDINOTE2CURVE,
    ROW_LFOSEQ1_STEP,
    ROW_LFOSEQ2_STEP,
    ROW_ENGINE2,
    ROW_ENV1_CURVE,
    ROW_ENV2_CURVE,
    ROW_ENV3_CURVE,
    ROW_ENV4_CURVE,
    ROW_ENV5_CURVE,
    ROW_ENV6_CURVE,
    ROW_EFFECT2,
    // Operator phase rows (one 4-float row per operator for UI/editor indexing).
    ROW_OP_PHASE1,
    ROW_OP_PHASE2,
    ROW_OP_PHASE3,
    ROW_OP_PHASE4,
    ROW_OP_PHASE5,
    ROW_OP_PHASE6,
    ROW_ENGINE_DECIMATION,
    ROW_ENGINE_PRIORITY,
    ROW_LFO_ENV_CURVES,
    ROW_NONE
};

#define NUMBER_OF_ROWS (ROW_LFO_ENV_CURVES+1)
#define NUMBER_OF_ROWS_FOR_EDITOR (ROW_LFO_ENV_CURVES+1)


enum {
    LFO_SEQ_MIDICLOCK_DIV_4 = 241,
    LFO_SEQ_MIDICLOCK_DIV_2,
    LFO_SEQ_MIDICLOCK,
    LFO_SEQ_MIDICLOCK_TIME_2,
    LFO_SEQ_MIDICLOCK_TIME_4,
    LFO_SEQ_STEP_ON_NOTE,
};

#define LFO_FREQ_MAX  99.9f
#define LFO_FREQ_MAX_TIMES_10 (int)(LFO_FREQ_MAX*10.0f)

enum LfoMidiClockMc {
    LFO_BEFORE_MIDI_CLOCK = LFO_FREQ_MAX_TIMES_10,
    LFO_MIDICLOCK_MC_DIV_16, // 1000
    LFO_MIDICLOCK_MC_DIV_8,
    LFO_MIDICLOCK_MC_DIV_4,
    LFO_MIDICLOCK_MC_DIV_2,
    LFO_MIDICLOCK_MC,
    LFO_MIDICLOCK_MC_TIME_2,
    LFO_MIDICLOCK_MC_TIME_3,
    LFO_MIDICLOCK_MC_TIME_4,
    LFO_MIDICLOCK_MC_TIME_8
};

enum {
    ARPEGGIATOR_PRESET_PATTERN_COUNT = 22,
    ARPEGGIATOR_USER_PATTERN_COUNT = 4,
    ARPEGGIATOR_PATTERN_COUNT = ARPEGGIATOR_PRESET_PATTERN_COUNT + ARPEGGIATOR_USER_PATTERN_COUNT
};


extern const struct OneSynthParams preenMainPreset;
extern const struct OneSynthParams defaultPreset;
extern const struct OneSynthParams newPresetParams;

extern const struct AlgoInformation algoInformation[];
extern const uint8_t* allAlgos[];

#define OPERATOR_CARRIER 1
#define OPERATOR_MODULATOR 2
extern const int algoOpInformation[][NUMBER_OF_OPERATORS];

extern uint8_t sysexTmpMem[];
extern struct OneSynthParams oneSynthParamsTmp;


enum {
    PLAY_MODE_MONO = 0,
    PLAY_MODE_POLY,
    PLAY_MODE_UNISON
};

struct Engine1Params {
    float algo;
    float velocity;
    float playMode;
    float glideSpeed;
};


enum {
    GLIDE_TYPE_OFF = 0,
    GLIDE_TYPE_OVERLAP,
    GLIDE_TYPE_ALWAYS
};

struct Engine2Params {
    float glideType;
    float unisonSpread;
    float unisonDetune;
    float pfm3Version;
};

enum {
    FM_DECIMATION_1BIT = 0,
    FM_DECIMATION_2BIT,
    FM_DECIMATION_3BIT,
    FM_DECIMATION_4BIT,
    FM_DECIMATION_5BIT,
    FM_DECIMATION_6BIT,
    FM_DECIMATION_7BIT,
    FM_DECIMATION_8BIT,
    FM_DECIMATION_9BIT,
    FM_DECIMATION_10BIT,
    FM_DECIMATION_11BIT,
    FM_DECIMATION_12BIT,
    FM_DECIMATION_13BIT,
    FM_DECIMATION_14BIT,
    FM_DECIMATION_15BIT,
    FM_DECIMATION_16BIT,
    FM_DECIMATION_17BIT,
    FM_DECIMATION_18BIT,
    FM_DECIMATION_19BIT,
    FM_DECIMATION_FULL,
    FM_DECIMATION_HQ,
    FM_DECIMATION_HQ2X,
    FM_DECIMATION_CURRENT = FM_DECIMATION_FULL
};

enum SaturationType {
    SATURATION_OFF = 0,
    SATURATION_PUNCH,
    SATURATION_TUBE,
    SATURATION_WARM,
    SATURATION_DRIVE,
    SATURATION_FUZZ,
    SATURATION_OVERDRIVE,
    SATURATION_LAST
};

enum VoicePriorityMode {
    VOICE_PRIORITY_LAST_KEY = 0,
    VOICE_PRIORITY_HIGH_KEY,
    VOICE_PRIORITY_LOW_KEY,
    VOICE_PRIORITY_BASS_PROTECT,
    VOICE_PRIORITY_CYCLIC,
    VOICE_PRIORITY_COUNT
};

enum CounterpointPartMode {
    CPT_PART_ALL = 0,
    CPT_PART_BASS,
    CPT_PART_CANTUS,
    CPT_PART_ALTO,
    CPT_PART_SOPRANO,
    CPT_PART_INNER,
    CPT_PART_OUTER,
    CPT_PART_UPPER,
    CPT_PART_LOWER,
    CPT_PART_EVEN,
    CPT_PART_ODD,
    CPT_PART_ABOVE,
    CPT_PART_DIVISI,
    CPT_PART_RISE,
    CPT_PART_FALL,
    CPT_PART_COUNT
};

// Orthogonal counterpoint & dynamic rules (Mixer > Voices > Voice rule, stored in upper nibble of cptPart)
enum CounterpointRule {
    CPT_RULE_ALL = 0, // Standard behavior: triggers every note/step without pitch or dynamic transformation
    CPT_RULE_CASCADE, // Harmonic Shift Register: shifts notes along the channel stack (rank r plays lag r; single poly timbre layers last N notes)
    CPT_RULE_CANON1,  // Canon at 1-note/step delay (lag = 1 from histNotes[])
    CPT_RULE_CANON2,  // Canon at 2-notes/steps delay (lag = 2 from histNotes[])
    CPT_RULE_MIRROR,  // Diatonic contrary motion: register-adaptive D reflection snapped to inferred diatonic key; reverses chord pool & octave in arp
    CPT_RULE_RETRO,   // Retrograde: steps backwards through the 8-note circular history buffer (histNotes[])
    CPT_RULE_SMOOTH,  // Minimal voice-leading: picks the pool note closest to lastOutputNote (and folds octave leaps within +-6 semitones)
    CPT_RULE_SOFT,    // Piano dynamic filter: only triggers on soft notes (velocity < 64, and non-accented pattern steps in arp)
    CPT_RULE_ACCENT,  // Forte accent filter & boost: triggers on firm notes (velocity >= 80, or arp accent steps) with +24 velocity boost
    CPT_RULE_COUNT
};

struct EngineDecimationParams {
    float decimation;
    float unused1;
    float unused2;
    float unused3;
};

struct EnginePriorityParams {
    float voicePriority;
    float unused1;
    float unused2;
    float unused3;
};

//{ "Acti", "Clk ", "BPM ", "Dire" },
//{ "Ptrn", "Divi", "Dura", "Latc" },

struct EngineArp1 {
    float clock;
    float BPM;
    float direction;
    float octave;
};

struct EngineArp2 {
    float pattern;
    float division;
    float duration;
    float latche;
};

/* low 16 bits = pattern mask, high 16 bits = accent mask */
typedef uint32_t arp_pattern_t;
#define ARP_PATTERN_GETMASK(x) (uint16_t)( (x) & 0xffff)
#define ARP_PATTERN_SETMASK(p,m) do { (p) = ((p) & ~0xffffu) | ((uint32_t)(m) & 0xffffu); } while (0)
#define ARP_PATTERN_GETACCENT(x) (uint16_t)( ((x) >> 16) & 0xffff)
#define ARP_PATTERN_SETACCENT(p,a) do { (p) = ((p) & 0xffffu) | (((uint32_t)(a) & 0xffffu) << 16); } while (0)
#define ARP_PATTERN(x) ((uint32_t)(x) & 0xffff)
#define ARP_PATTERN_ACCENT(m,a) (((uint32_t)(m) & 0xffffu) | (((uint32_t)(a) & 0xffffu) << 16))
#define ARP_MASK_GETNIBBLE(m,i) (((m) >> (i*4)) & 0xf)
#define ARP_MASK_SETNIBBLE(m,i,v) do {  mask &= ~(0xf << (i*4)); mask |= (v << (i*4)); } while(0)

struct EngineArpUserPatterns {
    arp_pattern_t patterns[4];
};

struct EngineIm1 {
    float modulationIndex1;
    float modulationIndexVelo1;
    float modulationIndex2;
    float modulationIndexVelo2;
};

struct EngineIm2 {
    float modulationIndex3;
    float modulationIndexVelo3;
    float modulationIndex4;
    float modulationIndexVelo4;
};

struct EngineIm3 {
    float modulationIndex5;
    float modulationIndexVelo5;
    float modulationIndex6;
    float modulationIndexVelo6;
};

struct FlashEngineIm1 {
    float modulationIndex1;
    float modulationIndex2;
    float modulationIndex3;
    float modulationIndex4;
};

struct LfoEnvCurveFlashMemory {
    uint8_t env1AtkCurve;
    uint8_t env1RelCurve;
    uint8_t env2AtkCurve;
    uint8_t env2RelCurve;
};

struct FlashEngineIm2 {
    float modulationIndex5;
    float modulationIndex6;
    // Packed as (curve + 1) so legacy 0-filled patches default to CURVE_TYPE_LIN.
    struct LfoEnvCurveFlashMemory lfoEnvCurves;
    float notUsed2;
};

struct FlashEngineVeloIm1 {
    float modulationIndexVelo1;
    float modulationIndexVelo2;
    float modulationIndexVelo3;
    float modulationIndexVelo4;
};

struct FlashEngineVeloIm2 {
    float modulationIndexVelo5;
    float modulationIndexVelo6;
    // Stored here to keep FlashSynthParams binary compatibility within ALIGNED_PATCH_SIZE.
    float voicePriority;
    float notUsed2;
};

struct EngineMix1 {
    float mixOsc1;
    float panOsc1;
    float mixOsc2;
    float panOsc2;
};

struct EngineMix2 {
    float mixOsc3;
    float panOsc3;
    float mixOsc4;
    float panOsc4;
};

struct EngineMix3 {
    float mixOsc5;
    float panOsc5;
    float mixOsc6;
    float panOsc6;
};

struct EnvelopeParamsA {
    float attackTime;
    float attackLevel;
    float decayTime;
    float decayLevel;
};

struct EnvelopeParamsB {
    float sustainTime;
    float sustainLevel;
    float releaseTime;
    float releaseLevel;
};

struct EnvelopeTimeMemory {
    float attackTime;
    float decayTime;
    float sustainTime;
    float releaseTime;
};

struct EnvelopeLevelMemory {
    float attackLevel;
    float decayLevel;
    float sustainLevel;
    float releaseLevel;
};

struct EnvelopeCurveParams {
    float attackCurve;
    float decayCurve;
    float sustainCurve;
    float releaseCurve;
};

struct EnvelopeCurveFlashMemory1 {
    uint8_t curveAttack1;
    uint8_t curveDecay1;
    uint8_t curveSustain1;
    uint8_t curveRelease1;

    uint8_t curveAttack2;
    uint8_t curveDecay2;
    uint8_t curveSustain2;
    uint8_t curveRelease2;

    uint8_t curveAttack3;
    uint8_t curveDecay3;
    uint8_t curveSustain3;
    uint8_t curveRelease3;

    uint8_t curveAttack4;
    uint8_t curveDecay4;
    uint8_t curveSustain4;
    uint8_t curveRelease4;
};

struct EnvelopeCurveFlashMemory2 {
    uint8_t curveAttack5;
    uint8_t curveDecay5;
    uint8_t curveSustain5;
    uint8_t curveRelease5;

    uint8_t curveAttack6;
    uint8_t curveDecay6;
    uint8_t curveSustain6;
    uint8_t curveRelease6;
};


struct EnvelopeLfoParams {
    float attack;
    float decay;
    float sustain;
    float release;
};

struct Envelope2LfoParams {
    float silence;
    float attack;
    float decay;
    float loop;
};

struct LfoEnvCurveParams {
    float env1AtkCurve;
    float env1RelCurve;
    float env2AtkCurve;
    float env2RelCurve;
};

struct OscillatorParams {
    float shape; // OSC_SHAPE_*
    float frequencyType; // OSC_FT_*
    float frequencyMul;
    float detune;
};

struct MatrixRowParams {
    float source;
    float mul;
    float dest1;
    float dest2;
};

struct LfoParams {
    float shape; // LFO_SHAPE_*
    float freq;  // lfoFreq[]*
    float bias;
    float keybRamp;
};

struct LfoSyncModes {
    float lfo1;
    float lfo2;
    float lfo3;
    float unused1;
};

enum LfoSyncMode {
    LFO_SYNC_INTERNAL = 0,
    LFO_SYNC_EXTERNAL = 1,
    LFO_SYNC_ONESHOT_INTERNAL_1 = 2,
    LFO_SYNC_ONESHOT_INTERNAL_8 = 9,
    LFO_SYNC_ONESHOT_EXTERNAL_1 = 10,
    LFO_SYNC_ONESHOT_EXTERNAL_8 = 17,
};

struct StepSequencerParams {
    float bpm;
    float gate;
    float loopLength;
    float unused2;
};

struct StepSequencerSteps {
    char steps[16];
};

enum StepSeqMode {
    STEPSEQ_MODE_NORM = 0,
    STEPSEQ_MODE_GLIDE1,
    STEPSEQ_MODE_GLIDE2,
    STEPSEQ_MODE_GLIDE3,
    STEPSEQ_MODE_MUTE,
    STEPSEQ_MODE_PASS,
    STEPSEQ_MODE_LFO1,
    STEPSEQ_MODE_LFO2,
    STEPSEQ_MODE_LFO3,
    STEPSEQ_MODE_RATCHET2,
    STEPSEQ_MODE_RATCHET3,
    STEPSEQ_MODE_RATCHET4,
    STEPSEQ_MODE_ALT2,
    STEPSEQ_MODE_ALT3,
    STEPSEQ_MODE_COUNT
};

struct EffectRowParams {
    float type;
    float param1;
    float param2;
    float param3;
};

struct PerformanceRowParams {
    float perf1;
    float perf2;
    float perf3;
    float perf4;
};

struct LfoPhaseRowParams {
    float phaseLfo1;
    float phaseLfo2;
    float phaseLfo3;
    float unused1;
};

struct MidiNoteCurveRowParams {
    float curveBefore;
    float breakNote;
    float curveAfter;
    float unused1;
};

struct OperatorPhaseRowParams {
    // Phase offset in degrees [0..360].
    float phase;
    // Reserved to keep row width aligned with 4-encoder editor storage.
    float unused1;
    float unused2;
    float unused3;
};

struct OneSynthParams {
    struct Engine1Params engine1;
    struct EngineIm1 engineIm1;
    struct EngineIm2 engineIm2;
    struct EngineIm3 engineIm3;
    struct EngineMix1 engineMix1;
    struct EngineMix2 engineMix2;
    struct EngineMix3 engineMix3;
    struct EngineArp1 engineArp1;
    struct EngineArp2 engineArp2;
    struct EngineArpUserPatterns engineArpUserPatterns;
    struct EffectRowParams effect1;
    struct OscillatorParams osc1;
    struct OscillatorParams osc2;
    struct OscillatorParams osc3;
    struct OscillatorParams osc4;
    struct OscillatorParams osc5;
    struct OscillatorParams osc6;
    struct EnvelopeTimeMemory env1Time;
    struct EnvelopeTimeMemory env2Time;
    struct EnvelopeTimeMemory env3Time;
    struct EnvelopeTimeMemory env4Time;
    struct EnvelopeTimeMemory env5Time;
    struct EnvelopeTimeMemory env6Time;
    struct EnvelopeLevelMemory env1Level;
    struct EnvelopeLevelMemory env2Level;
    struct EnvelopeLevelMemory env3Level;
    struct EnvelopeLevelMemory env4Level;
    struct EnvelopeLevelMemory env5Level;
    struct EnvelopeLevelMemory env6Level;
    struct MatrixRowParams matrixRowState1;
    struct MatrixRowParams matrixRowState2;
    struct MatrixRowParams matrixRowState3;
    struct MatrixRowParams matrixRowState4;
    struct MatrixRowParams matrixRowState5;
    struct MatrixRowParams matrixRowState6;
    struct MatrixRowParams matrixRowState7;
    struct MatrixRowParams matrixRowState8;
    struct MatrixRowParams matrixRowState9;
    struct MatrixRowParams matrixRowState10;
    struct MatrixRowParams matrixRowState11;
    struct MatrixRowParams matrixRowState12;
    struct PerformanceRowParams performance1;
    struct LfoParams lfoOsc1;
    struct LfoParams lfoOsc2;
    struct LfoParams lfoOsc3;
    struct LfoPhaseRowParams lfoPhases;
    struct EnvelopeLfoParams lfoEnv1;
    struct Envelope2LfoParams lfoEnv2;
    struct StepSequencerParams lfoSeq1;
    struct StepSequencerParams lfoSeq2;
    struct MidiNoteCurveRowParams midiNote1Curve;
    struct MidiNoteCurveRowParams midiNote2Curve;
    struct StepSequencerSteps lfoSteps1;
    struct StepSequencerSteps lfoSteps2;
    struct Engine2Params engine2;
    struct EnvelopeCurveParams env1Curve;
    struct EnvelopeCurveParams env2Curve;
    struct EnvelopeCurveParams env3Curve;
    struct EnvelopeCurveParams env4Curve;
    struct EnvelopeCurveParams env5Curve;
    struct EnvelopeCurveParams env6Curve;
    struct EffectRowParams effect2;
    // Stored as rows so operator page editing can reuse the standard row*4 indexing path.
    struct OperatorPhaseRowParams phaseOp1;
    struct OperatorPhaseRowParams phaseOp2;
    struct OperatorPhaseRowParams phaseOp3;
    struct OperatorPhaseRowParams phaseOp4;
    struct OperatorPhaseRowParams phaseOp5;
    struct OperatorPhaseRowParams phaseOp6;
    struct EngineDecimationParams engineDecimation;
    struct EnginePriorityParams enginePriority;
    struct LfoEnvCurveParams lfoEnvCurves;
    char presetName[13];
    // Sync mode per LFO oscillator (Int/Ext/1Si..8Si/1Se..8Se).
    struct LfoSyncModes lfoSyncModes;
};

static inline int getArpUserPatternLength(const struct OneSynthParams *params, int userIdx) {
    if (userIdx < 0 || userIdx >= 4) {
        return 16;
    }
    union { float f; uint32_t u; } conv;
    conv.f = params->lfoPhases.unused1;
    int len = (int) ((conv.u >> (userIdx * 4)) & 0x0Fu);
    return (len == 0) ? 16 : len;
}

static inline void setArpUserPatternLength(struct OneSynthParams *params, int userIdx, int length) {
    if (userIdx < 0 || userIdx >= 4) {
        return;
    }
    if (length < 1 || length > 16) {
        length = 16;
    }
    union { float f; uint32_t u; } conv;
    conv.f = params->lfoPhases.unused1;
    uint32_t packed = conv.u & 0xFFFFFu;
    uint32_t shift = (uint32_t) (userIdx * 4);
    packed &= ~(0x0Fu << shift);
    packed |= ((uint32_t) (length == 16 ? 0 : length) << shift);
    conv.u = (packed == 0u) ? 0u : (0x3F800000u | packed);
    params->lfoPhases.unused1 = conv.f;
}

static inline int getArpEuclideanSeed(const struct OneSynthParams *params) {
    union { float f; uint32_t u; } conv;
    conv.f = params->lfoPhases.unused1;
    return (int) ((conv.u >> 16) & 0x0Fu);
}

#define ARP_SWING_GROOVE_COUNT 10

static inline void getArpSwingGrooveDef(int grooveIdx, int *len, uint8_t *mask) {
    static const uint8_t grooveLens[ARP_SWING_GROOVE_COUNT] = {
        8, 8, 8, 8, 8, 3, 6, 5, 7, 4
    };
    static const uint8_t grooveMasks[ARP_SWING_GROOVE_COUNT] = {
        0xAAu, // 0: Classic 8th/16th  (0,1,0,1,0,1,0,1)
        0x44u, // 1: Backbeat 2&4      (0,0,1,0,0,0,1,0)
        0x88u, // 2: Sparse Offbeat    (0,0,0,1,0,0,0,1)
        0x62u, // 3: MPC Broken        (0,1,0,0,0,1,1,0)
        0xACu, // 4: Dilla Push        (0,0,1,1,0,1,0,1)
        0x06u, // 5: Triplet 3-step    (0,1,1)
        0x24u, // 6: Waltz 6/8         (0,0,1,0,0,1)
        0x14u, // 7: 5/8 Swing         (0,0,1,0,1)
        0x54u, // 8: 7/8 Groove        (0,0,1,0,1,0,1)
        0x0Cu  // 9: Sync 4/4          (0,0,1,1)
    };
    if (grooveIdx < 0 || grooveIdx >= ARP_SWING_GROOVE_COUNT) {
        grooveIdx = 0;
    }
    *len = (int) grooveLens[grooveIdx];
    *mask = grooveMasks[grooveIdx];
}

static inline float getArpSwingVelAttenCoeff(int grooveIdx) {
    int len = 8;
    uint8_t mask = 0xAAu;
    getArpSwingGrooveDef(grooveIdx, &len, &mask);
    int swung = 0;
    for (int s = 0; s < len; s++) {
        if ((mask >> s) & 0x1u) {
            swung++;
        }
    }
    float ratio = (len > 0) ? ((float) swung / (float) len) : 0.5f;
    float coeff = 1.2f - 1.4f * ratio;
    if (coeff < 0.30f) {
        coeff = 0.30f;
    } else if (coeff > 0.95f) {
        coeff = 0.95f;
    }
    return coeff;
}

static inline void getArpSwingParams(const struct OneSynthParams *params, int *grooveIdx, int *humanize) {
    union { float f; uint32_t u; } conv;
    conv.f = params->midiNote2Curve.unused1;
    uint32_t p = conv.u & 0x7FFu;
    int g = (int) (p & 0xFu);
    if (g >= ARP_SWING_GROOVE_COUNT) {
        g = 0;
    }
    int h = (int) ((p >> 4) & 0x7Fu);
    if (h > 100) {
        h = 100;
    }
    *grooveIdx = g;
    *humanize = h;
}

static inline void setArpSwingParams(struct OneSynthParams *params, int grooveIdx, int humanize) {
    if (grooveIdx < 0) grooveIdx = 0; else if (grooveIdx >= ARP_SWING_GROOVE_COUNT) grooveIdx = ARP_SWING_GROOVE_COUNT - 1;
    if (humanize < 0) humanize = 0; else if (humanize > 100) humanize = 100;
    uint32_t p = ((uint32_t) grooveIdx & 0xFu)
               | (((uint32_t) humanize & 0x7Fu) << 4);
    union { float f; uint32_t u; } conv;
    conv.u = (p == 0u) ? 0u : (0x3F800000u | p);
    params->midiNote2Curve.unused1 = conv.f;
}

static inline int isArpSwingStep(int stepIdx, int grooveIdx) {
    int len = 8;
    uint8_t mask = 0xAAu;
    getArpSwingGrooveDef(grooveIdx, &len, &mask);
    int pos = stepIdx % len;
    return (mask >> pos) & 0x1u;
}

static inline void setArpEuclideanSeed(struct OneSynthParams *params, int seed) {
    if (seed < 0) {
        seed = 0;
    } else if (seed > 15) {
        seed = 15;
    }
    union { float f; uint32_t u; } conv;
    conv.f = params->lfoPhases.unused1;
    uint32_t packed = (conv.u & 0xFFFFu) | (((uint32_t) seed & 0x0Fu) << 16);
    conv.u = (packed == 0u) ? 0u : (0x3F800000u | packed);
    params->lfoPhases.unused1 = conv.f;
}

static inline uint16_t pickArpEuclideanSteps(const uint8_t *active, int n, int offset, uint16_t usedMask, int target) {
    uint8_t cand[16];
    int count = 0;
    for (int i = 0; i < n; i++) {
        int s = active[(i + offset) % n];
        uint16_t bit = (uint16_t) (1u << s);
        if (!(usedMask & bit)) {
            cand[count++] = (uint8_t) s;
        }
    }
    if (count == 0) {
        return 0;
    }
    int stepPick = (count >= target * 2) ? (count / target) : 1;
    uint16_t out = 0;
    int picked = 0;
    for (int i = 0; i < count && picked < target; i += stepPick) {
        out |= (uint16_t) (1u << cand[i]);
        picked++;
    }
    return out;
}

static inline void computeArpPresetMasks(uint16_t stepMask, uint16_t baseAccent, uint16_t baseTie,
        int seed, uint16_t *outAccent, uint16_t *outTie, uint16_t *outOctUp, uint16_t *outRatchet2,
        uint16_t *outOctDown, uint16_t *outDyad, uint16_t *outChord, uint16_t *outSlap) {
    *outOctUp = 0;
    *outRatchet2 = 0;
    if (outOctDown) *outOctDown = 0;
    if (outDyad) *outDyad = 0;
    if (outChord) *outChord = 0;
    if (outSlap) *outSlap = 0;
    if (seed <= 0) {
        *outAccent = 0;
        *outTie = 0;
        return;
    }
    if (seed == 1) {
        *outAccent = baseAccent;
        *outTie = baseTie;
        return;
    }
    int rawSeed = seed;
    seed -= 1;

    uint8_t active[16];
    int n = 0;
    int baseK = 0;
    int baseTies = 0;
    for (int s = 0; s < 16; s++) {
        uint16_t bit = (uint16_t) (1u << s);
        if (stepMask & bit) {
            active[n++] = (uint8_t) s;
            if (baseAccent & bit) {
                baseK++;
            }
            if (baseTie & bit) {
                baseTies++;
            }
        }
    }
    if (n == 0) {
        *outAccent = 0;
        *outTie = 0;
        return;
    }

    if (baseK < 1) {
        baseK = 1;
    }
    int k = baseK + ((seed / 4) % 3) - 1;
    if (k < 1) {
        k = 1;
    }
    if (n > 1 && k >= n) {
        k = n - 1;
    }

    int rot = seed % n;
    uint16_t accMask = 0;
    for (int i = 0; i < n; i++) {
        int pos = (i + n - rot) % n;
        if (((pos * k) % n) < k) {
            accMask |= (uint16_t) (1u << active[i]);
        }
    }

    uint16_t tieMask = 0;
    if (baseTies > 0) {
        uint8_t cand[16];
        int cCount = 0;
        for (int i = 0; i < n; i++) {
            int s = active[(i + rot) % n];
            uint16_t bit = (uint16_t) (1u << s);
            uint16_t nextBit = (uint16_t) (1u << ((s + 1) & 15));
            if ((accMask & bit) && !(stepMask & nextBit)) {
                cand[cCount++] = (uint8_t) s;
            }
        }
        if (cCount == 0) {
            for (int i = 0; i < n; i++) {
                int s = active[(i + rot) % n];
                uint16_t nextBit = (uint16_t) (1u << ((s + 1) & 15));
                if (!(stepMask & nextBit)) {
                    cand[cCount++] = (uint8_t) s;
                }
            }
        }
        if (cCount > 0) {
            int stepPick = cCount / baseTies;
            if (stepPick < 1) {
                stepPick = 1;
            }
            int picked = 0;
            for (int i = 0; i < cCount && picked < baseTies; i += stepPick) {
                tieMask |= (uint16_t) (1u << cand[i]);
                picked++;
            }
        }
    }

    *outAccent = accMask;
    *outTie = tieMask;

    uint16_t usedMask = tieMask;
    uint16_t octMask = 0;
    uint16_t octDownMask = 0;
    uint16_t rtMask = 0;
    uint16_t dyadMask = 0;
    uint16_t slapMask = 0;
    uint16_t chordMask = 0;

    if (rawSeed >= 8 && n > 2) {
        int target = (rawSeed >= 10 && n >= 6) ? 2 : 1;
        octMask = pickArpEuclideanSteps(active, n, (rot + 1) % n, usedMask, target);
        usedMask |= octMask;
    }
    if (rawSeed >= 10 && n > 3) {
        int target = (rawSeed >= 13 && n >= 7) ? 2 : 1;
        octDownMask = pickArpEuclideanSteps(active, n, (rot + 2) % n, usedMask, target);
        usedMask |= octDownMask;
    }
    if (rawSeed >= 12 && n > 3) {
        int target = (rawSeed >= 14 && n >= 8) ? 2 : 1;
        rtMask = pickArpEuclideanSteps(active, n, (rot * 2 + n - 1) % n, usedMask, target);
        usedMask |= rtMask;
    }
    if (rawSeed >= 13 && n > 4) {
        int target = (rawSeed >= 15 && n >= 8) ? 2 : 1;
        dyadMask = pickArpEuclideanSteps(active, n, (rot + 3) % n, usedMask, target);
        usedMask |= dyadMask;
    }
    if (rawSeed >= 14 && n > 4) {
        slapMask = pickArpEuclideanSteps(active, n, (rot * 3 + 1) % n, usedMask, 1);
        usedMask |= slapMask;
    }
    if (rawSeed >= 15 && n > 5) {
        chordMask = pickArpEuclideanSteps(active, n, (rot + n / 2) % n, usedMask, 1);
    }

    *outOctUp = octMask;
    *outRatchet2 = rtMask;
    if (outOctDown) *outOctDown = octDownMask;
    if (outDyad) *outDyad = dyadMask;
    if (outChord) *outChord = chordMask;
    if (outSlap) *outSlap = slapMask;
}

static inline int getArpPresetLength(int seed) {
    static const uint8_t presetLengths[16] = {
        16, 16, 16, 16, 16, 12, 14, 15,
        16, 13, 11, 15, 16, 12, 10, 7
    };
    if (seed < 0) {
        seed = 0;
    } else if (seed > 15) {
        seed = 15;
    }
    return (int) presetLengths[seed];
}

enum ArpStepMode {
    ARP_STEP_MODE_NORM = 0,
    ARP_STEP_MODE_TIE,
    ARP_STEP_MODE_OCT_UP,
    ARP_STEP_MODE_RATCHET2,
    ARP_STEP_MODE_CHORD,
    ARP_STEP_MODE_SLAP,
    ARP_STEP_MODE_DYAD,
    ARP_STEP_MODE_OCT_DOWN,
    ARP_STEP_MODE_COUNT
};

static inline int getArpUserStepMode(const struct OneSynthParams *params, int userIdx, int step) {
    if (userIdx < 0 || userIdx >= 4 || step < 0 || step >= 16) {
        return ARP_STEP_MODE_NORM;
    }
    const struct OperatorPhaseRowParams *phaseRow = &(&params->phaseOp1)[userIdx];
    union { float f; uint32_t u; } conv;
    conv.f = (step < 8) ? phaseRow->unused1 : phaseRow->unused2;
    int shift = (step & 7) * 2;
    int mode = (int) ((conv.u >> shift) & 0x3u);
    conv.f = phaseRow->unused3;
    if ((conv.u >> step) & 0x1u) {
        mode |= 0x4;
    }
    return (mode < ARP_STEP_MODE_COUNT) ? mode : ARP_STEP_MODE_NORM;
}

static inline void setArpUserStepMode(struct OneSynthParams *params, int userIdx, int step, int mode) {
    if (userIdx < 0 || userIdx >= 4 || step < 0 || step >= 16) {
        return;
    }
    if (mode < 0 || mode >= ARP_STEP_MODE_COUNT) {
        mode = ARP_STEP_MODE_NORM;
    }
    struct OperatorPhaseRowParams *phaseRow = &(&params->phaseOp1)[userIdx];
    float *slot = (step < 8) ? &phaseRow->unused1 : &phaseRow->unused2;
    union { float f; uint32_t u; } conv;
    conv.f = *slot;
    uint32_t packed = conv.u & 0xFFFFu;
    uint32_t shift = (uint32_t) ((step & 7) * 2);
    packed &= ~(0x3u << shift);
    packed |= ((uint32_t) (mode & 0x3) << shift);
    conv.u = (packed == 0u) ? 0u : (0x3F800000u | packed);
    *slot = conv.f;

    conv.f = phaseRow->unused3;
    uint32_t highBits = conv.u & 0xFFFFu;
    if (mode & 0x4) {
        highBits |= (1u << step);
    } else {
        highBits &= ~(1u << step);
    }
    conv.u = (highBits == 0u) ? 0u : (0x3F800000u | highBits);
    phaseRow->unused3 = conv.f;
}

enum SourceEnum {
    MATRIX_SOURCE_NONE = 0,
    MATRIX_SOURCE_LFO1,
    MATRIX_SOURCE_LFO2,
    MATRIX_SOURCE_LFO3,
    MATRIX_SOURCE_LFOENV1,
    MATRIX_SOURCE_LFOENV2,
    MATRIX_SOURCE_LFOSEQ1,
    MATRIX_SOURCE_LFOSEQ2,
    MATRIX_SOURCE_MODWHEEL,
    MATRIX_SOURCE_PITCHBEND,
    MATRIX_SOURCE_AFTERTOUCH,
    MATRIX_SOURCE_VELOCITY,
    MATRIX_SOURCE_NOTE1,
    MATRIX_SOURCE_CC1,
    MATRIX_SOURCE_CC2,
    MATRIX_SOURCE_CC3,
    MATRIX_SOURCE_CC4,
    MATRIX_SOURCE_NOTE2,
    MATRIX_SOURCE_BREATH,
    MATRIX_SOURCE_MPESLIDE,
    MATRIX_SOURCE_RANDOM,
    MATRIX_SOURCE_POLYPHONIC_AFTERTOUCH,
    MATRIX_SOURCE_USER_CC1,
    MATRIX_SOURCE_USER_CC2,
    MATRIX_SOURCE_USER_CC3,
    MATRIX_SOURCE_USER_CC4,
    MATRIX_SOURCE_PITCHBEND_MPE,
    MATRIX_SOURCE_AFTERTOUCH_MPE,
    MATRIX_SOURCE_MAX
};

enum DestinationEnum {
    DESTINATION_NONE = 0,
    MAIN_GATE,
    INDEX_MODULATION1,
    INDEX_MODULATION2,
    INDEX_MODULATION3,
    INDEX_MODULATION4,
    INDEX_ALL_MODULATION,
    MIX_OSC1,
    PAN_OSC1,
    MIX_OSC2,
    PAN_OSC2,
    MIX_OSC3,
    PAN_OSC3,
    MIX_OSC4,
    PAN_OSC4,
    ALL_MIX,
    ALL_PAN,
    OSC1_FREQ,
    OSC2_FREQ,
    OSC3_FREQ,
    OSC4_FREQ,
    OSC5_FREQ,
    OSC6_FREQ,
    ALL_OSC_FREQ,
    ENV1_ATTACK,
    ENV2_ATTACK,
    ENV3_ATTACK,
    ENV4_ATTACK,
    ENV5_ATTACK,
    ENV6_ATTACK,
    ALL_ENV_ATTACK,
    ALL_ENV_RELEASE,
    MTX1_MUL,
    MTX2_MUL,
    MTX3_MUL,
    MTX4_MUL,
    LFO1_FREQ,
    LFO2_FREQ,
    LFO3_FREQ,
    LFOENV2_SILENCE,
    LFOSEQ1_GATE,
    LFOSEQ2_GATE,
    FILTER1_PARAM1,
    ALL_OSC_FREQ_HARM,
    ALL_ENV_DECAY,
    ALL_ENV_ATTACK_MODULATOR,
    ALL_ENV_DECAY_MODULATOR,
    ALL_ENV_RELEASE_MODULATOR,
    MTX_DEST_FEEDBACK,
    FILTER1_PARAM2,
    FILTER1_AMP,
    FILTER2_PARAM1,
    FILTER2_PARAM2,
    FILTER2_AMP,
    OSC1_PHASE,
    OSC2_PHASE,
    OSC3_PHASE,
    OSC4_PHASE,
    OSC5_PHASE,
    OSC6_PHASE,
    OSC1_WARP,
    OSC2_WARP,
    OSC3_WARP,
    OSC4_WARP,
    OSC5_WARP,
    OSC6_WARP,
    MTX_DEST_NOTE_ADD,
    LFOSEQ1_LENGTH,
    LFOSEQ2_LENGTH,
    MTX_DEST_ARP_NOTE,
    MTX_DEST_ARP_VEL,
    MTX_DEST_ARP_GATE,
    MTX_DEST_ARP_DIV,
    MTX_DEST_ARP_RATCHET,
    DESTINATION_MAX
};

enum {
    SCALA_MAPPING_KEYB = 0,
    SCALA_MAPPING_CONT,
    SCALA_MAPPING_NUMBER_OF_OPTIONS
};

enum MixerValueType {
    MIXER_VALUE_OUT = 0,
    MIXER_VALUE_COMPRESSOR,
    MIXER_VALUE_PAN,
    MIXER_VALUE_SEND,
    MIXER_VALUE_VOLUME,
    MIXER_VALUE_NUMBER_OF_VOICES,
    MIXER_VALUE_MIDI_CHANNEL,
    MIXER_VALUE_MIDI_FIRST_NOTE,
    MIXER_VALUE_MIDI_LAST_NOTE,
    MIXER_VALUE_MIDI_SHIFT_NOTE,
    MIXER_VALUE_SCALA_ENABLE,
    MIXER_VALUE_SCALA_MAPPING,
    MIXER_VALUE_SCALA_SCALE,
    MIXER_VALUE_GLOBAL_SETTINGS_1,
    MIXER_VALUE_GLOBAL_SETTINGS_2,
    MIXER_VALUE_GLOBAL_SETTINGS_3,
    MIXER_VALUE_GLOBAL_SETTINGS_4,
    MIXER_VALUE_GLOBAL_SETTINGS_5,
    MIXER_VALUE_CPT_PART,
    MIXER_VALUE_CPT_RULE,
    MIXER_VALUE_ENGINE
};

enum TimbreEngineType {
    TIMBRE_ENGINE_FM = 0,
    TIMBRE_ENGINE_909 = 1,
    TIMBRE_ENGINE_303 = 2,
    TIMBRE_ENGINE_FMINI = 3,
    TIMBRE_ENGINE_606 = 4,
    TIMBRE_ENGINE_EFM = 5,
    TIMBRE_ENGINE_ORG = 6,
    TIMBRE_ENGINE_SYRINX = 7,
    TIMBRE_ENGINE_TB303 = 8,
    TIMBRE_ENGINE_COUNT = 9
};

enum SeqValueType {
    SEQ_VALUE_PLAY_ALL = 0,
    SEQ_VALUE_PLAY_INST,
    SEQ_VALUE_RECORD_INST,
    SEQ_VALUE_SEQUENCE_NUMBER,
    SEQ_VALUE_TRANSPOSE,
    SEQ_VALUE_SCENE
};

enum Algorithm {
    ALGO1 = 0,
    ALGO2,
    ALGO3,
    ALGO4,
    ALGO5,
    ALGO6,
    ALGO7,
    ALGO8,
    ALGO9,
    ALG10,
    ALG11,
    ALG12,
    ALG13,
    ALG14,
    ALG15,
    ALG16,
    ALG17,
    ALG18,
    ALG19,
    ALG20,
    ALG21,
    ALG22,
    ALG23,
    ALG24,
    ALG25,
    ALG26,
    ALG27,
    ALG28,
    ALG29,
    ALG30,
    ALG31,
    ALG32,
    ALGO_END
};

#endif /* COMMON_H_ */
