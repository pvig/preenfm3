/*
 * SequencerGenerator.cpp — Musical Sequence Generator, Diatonic Mutator,
 * Declarative Scene Arc Recipes (SEQ_SCENE_RECIPES), and Auto-Evolve (Drift / Orbit).
 *
 * 0 bytes DTCMRAM: all runtime state & Undo/Anchor snapshots live in .ram_d1.
 * All heavy work runs in the main loop (never inside Audio ISR or SysTick).
 */

#include "SequencerGenerator.h"
#include "SequencerInternal.h"
#include "Synth.h"
#include "stm32h7xx_hal.h"
#include <string.h>

extern RNG_HandleTypeDef hrng;

// ---------------------------------------------------------------------------
// Scale Pitch-Class Masks (matching SequencerStep.cpp 0..9)
// ---------------------------------------------------------------------------
static const uint16_t genScaleMasks[SEQ_SCALE_COUNT] = {
    0x0FFFu, // 0: Chromatic
    0x0AB5u, // 1: Major          (0,2,4,5,7,9,11)
    0x05ADu, // 2: Natural Minor  (0,2,3,5,7,8,10)
    0x06ADu, // 3: Dorian         (0,2,3,5,7,9,10)
    0x05ABu, // 4: Phrygian       (0,1,3,5,7,8,10)
    0x0AC5u, // 5: Lydian         (0,2,4,6,7,9,11)
    0x06B5u, // 6: Mixolydian     (0,2,4,5,7,9,10)
    0x09ADu, // 7: Harmonic Minor (0,2,3,5,7,8,11)
    0x04A9u, // 8: Pentatonic Min (0,3,5,7,10)
    0x0295u  // 9: Pentatonic Maj (0,2,4,7,9)
};

// Scale indices for declarative recipes
enum {
    SC_CHROM = 0,
    SC_MAJ   = 1,
    SC_MIN   = 2,
    SC_DOR   = 3,
    SC_PHR   = 4,
    SC_LYD   = 5,
    SC_MIX   = 6,
    SC_HMIN  = 7,
    SC_PMIN  = 8,
    SC_PMAJ  = 9
};

// Speed indices (SEQ_SPEED_COUNT = 7: 0=/32, 1=/16, 2=/8, 3=/4, 4=/2, 5=x1, 6=x2)
enum {
    SPD_D2 = 4,
    SPD_X1 = 5,
    SPD_X2 = 6
};

// Arp constants matching FMDisplayEditor.cpp / Timbre.cpp
// arp[7] = { clock(0=Off,2=Ext), dir(0=Up,1=Dn,2=UpDn,4=Rand), oct(1..3), pat(0..21), div(8=1/4,10=1/8,11=1/12,12=1/16), dur(0..16), latch(0/1) }
#define ARP_OFF()                              { 0, 0, 1, 0, 12, 12, 0 }
#define ARP_EXT(dir, oct, pat, div, dur)       { 2, (dir), (oct), (pat), (div), (dur), 0 }

// ---------------------------------------------------------------------------
// Declarative Scene Arc Recipes in Flash (0 bytes RAM)
// To add a new recipe, simply append one entry to sceneArcRecipes[]!
// ---------------------------------------------------------------------------
struct SceneSlotSpec {
    int8_t  rootOffset;  // Semitone offset from current Global Root
    uint8_t scaleType;   // SC_CHROM..SC_PMAJ
    int8_t  trp;         // Global transpose (-24..+24)
    uint8_t velPct;      // 25..150 (%)
    uint8_t speedIdx;    // 0..6 (SPD_D2=4, SPD_X1=5, SPD_X2=6)
    uint8_t swing;       // 50..75 (%)
    uint8_t muteMask;    // 6-bit mask (bit t = 1 => track t muted)
    uint8_t roles[NUMBER_OF_TIMBRES]; // CPT_PART_* per timbre
    uint8_t arp[3][SEQ_SCENE_ARP_PARAMS]; // Detached Arp presets for T1..T3
};

// Music-theory engine selectors (embedded in SceneArcRecipe, 0 bytes RAM)
enum {
    HARM_MARKOV  = 0, // Functional diatonic Markov chain (7x7 transition matrix)
    HARM_TONNETZ = 1, // Neo-Riemannian P / L / R minimal-motion chord transformations
    HARM_QUARTAL = 2  // Quartal / quintal open voicings (Debussy / FM ambient)
};

enum {
    CP_CLOSE    = 0, // Standard smooth voice-leading
    CP_CONTRARY = 1, // Contrary-motion counterpoint (melody opposes bass contour)
    CP_MIRROR   = 2, // Diatonic mirror / negative-harmony inversion on answer/B phrase
    CP_LSYSTEM  = 3  // Fibonacci L-System self-similar fractal phrasing
};

enum {
    POLY_STANDARD = 0, // Standard loop lengths + harmonic NDiv
    POLY_ENO      = 1, // Coprime prime loop lengths (7/11/13/15) + staggered NDiv
    POLY_GROOVE   = 2  // Dedicated Drums/Percussion kit (Kick/Snare/Hat/Perc + Harm:Off)
};

struct SceneArcRecipe {
    const char   *name;             // Short label (max 7 chars)
    uint8_t       baseStyle;        // Motif style used in All+Scn mode
    uint8_t       hasArp;           // 1 if arp[][] should be written when Arp in Preset == No
    uint8_t       harmonicEngine;   // HARM_MARKOV / HARM_TONNETZ / HARM_QUARTAL
    uint8_t       counterpointMode; // CP_CLOSE / CP_CONTRARY / CP_MIRROR / CP_LSYSTEM
    uint8_t       polyMode;         // POLY_STANDARD / POLY_ENO
    SceneSlotSpec slots[SEQ_SCENE_COUNT];
};

static const SceneArcRecipe sceneArcRecipes[] = {
    // 1. Reflets dans l'eau — Mediantes chromatiques (+4 / +8 / -3)
    {
        "Mediant", SEQ_GEN_STYLE_AIRY, 0, HARM_TONNETZ, CP_CONTRARY, POLY_STANDARD,
        {
            {  0, SC_PMAJ,   0,  75, SPD_X1, 50, 0x00,
               { CPT_PART_LOWER, CPT_PART_UPPER, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  4, SC_LYD,    4,  95, SPD_X1, 50, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  8, SC_LYD,    8, 110, SPD_X1, 50, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  9, SC_DOR,   -3,  60, SPD_D2, 50, 0x03, // T1-T2 muted
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 2. Pagodes / Estampes — Pedale fixe (Trp = 0), rotation modale
    {
        "Modal", SEQ_GEN_STYLE_AIRY, 0, HARM_QUARTAL, CP_MIRROR, POLY_STANDARD,
        {
            {  0, SC_PMAJ,   0,  80, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_DOR,    0,  90, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  5, SC_LYD,    0, 105, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  9, SC_PMIN,   0,  65, SPD_D2, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 3. L'Apres-midi d'un faune — Triton (+6) et ton entier
    {
        "Tritone", SEQ_GEN_STYLE_AIRY, 0, HARM_TONNETZ, CP_CONTRARY, POLY_STANDARD,
        {
            {  0, SC_LYD,    0,  70, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  6, SC_LYD,    6,  85, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  7, SC_MIX,    7, 100, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            { 10, SC_PMAJ,  -2,  55, SPD_D2, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 4. La Cathedrale engloutie — Clair-obscur grave & solennel
    {
        "Cathedr", SEQ_GEN_STYLE_CHORD, 0, HARM_QUARTAL, CP_CONTRARY, POLY_STANDARD,
        {
            {  0, SC_DOR,  -12,  60, SPD_D2, 54, 0x00,
               { CPT_PART_BASS, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_LYD,    0, 115, SPD_X1, 55, 0x00,
               { CPT_PART_BASS, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  3, SC_MAJ,    3, 125, SPD_X1, 56, 0x00,
               { CPT_PART_BASS, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_PHR,  -12,  55, SPD_D2, 54, 0x00,
               { CPT_PART_BASS, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 5. Jeux d'eau / Harpe impressionniste (Arp detache)
    {
        "Harp", SEQ_GEN_STYLE_CHORD, 1, HARM_QUARTAL, CP_CLOSE, POLY_STANDARD,
        {
            {  0, SC_PMAJ,   0,  70, SPD_X1, 50, 0x06, // T2, T3 muted
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_LYD,    0,  90, SPD_X1, 50, 0x04, // T3 muted
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_EXT(0, 2, 0, 12, 12), ARP_OFF() } },
            {  4, SC_LYD,    4, 115, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_EXT(2, 2, 0, 12, 12), ARP_EXT(4, 3, 0, 10, 11) } },
            {  9, SC_DOR,   -3,  55, SPD_D2, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_EXT(1, 1, 0, 10, 10), ARP_OFF() } }
        }
    },
    // 6. Carillon polyrythmique (1/8 vs 1/12 triolet vs 1/16)
    {
        "Chimes", SEQ_GEN_STYLE_CHORD, 1, HARM_QUARTAL, CP_LSYSTEM, POLY_STANDARD,
        {
            {  0, SC_PMAJ,   0,  75, SPD_X1, 50, 0x04, // T3 muted
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_EXT(0, 1, 0, 10, 11), ARP_OFF() } },
            {  0, SC_DOR,    0,  90, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_EXT(0, 1, 0, 10, 11), ARP_EXT(1, 2, 0, 11, 12), ARP_OFF() } },
            {  3, SC_LYD,    3, 120, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_EXT(2, 1, 0, 10, 11), ARP_EXT(0, 2, 0, 12, 12), ARP_EXT(4, 3, 0, 11, 12) } },
            {  7, SC_PMIN,  -5,  50, SPD_X1, 50, 0x01, // T1 muted
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_EXT(1, 1, 0, 10, 13), ARP_EXT(1, 2, 0, 8, 12) } }
        }
    },
    // 7. Minimalisme FM (Steve Reich / Brian Eno)
    {
        "Minimal", SEQ_GEN_STYLE_CHORD, 1, HARM_MARKOV, CP_LSYSTEM, POLY_STANDARD,
        {
            {  0, SC_PMAJ,   0,  80, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_EXT(0, 1, 0, 10, 12), ARP_OFF(), ARP_OFF() } },
            {  0, SC_PMAJ,   0,  95, SPD_X1, 54, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_EXT(0, 1, 0, 12, 12), ARP_EXT(0, 1, 1, 12, 12), ARP_OFF() } },
            {  7, SC_LYD,    7, 115, SPD_X1, 58, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_EXT(2, 2, 0, 12, 12), ARP_EXT(4, 2, 1, 12, 12), ARP_OFF() } },
            {  0, SC_DOR,    0,  60, SPD_D2, 50, 0x00,
               { CPT_PART_LOWER, CPT_PART_UPPER, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_EXT(1, 1, 0, 10, 11), ARP_OFF() } }
        }
    },
    // 8. Morphing Pad <-> Pulse (Intro / Couplet / Drop / Break)
    {
        "PadPlse", SEQ_GEN_STYLE_CHORD, 1, HARM_MARKOV, CP_CONTRARY, POLY_STANDARD,
        {
            {  0, SC_MIN,    0,  70, SPD_X1, 50, 0x04, // T3 muted
               { CPT_PART_LOWER, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_MIN,    0,  95, SPD_X1, 50, 0x04, // T3 muted
               { CPT_PART_LOWER, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_EXT(0, 1, 2, 12, 13), ARP_OFF(), ARP_OFF() } },
            {  8, SC_LYD,    8, 130, SPD_X1, 50, 0x00,
               { CPT_PART_LOWER, CPT_PART_INNER, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_EXT(0, 2, 2, 12, 13), ARP_OFF(), ARP_EXT(2, 2, 0, 12, 12) } },
            {  7, SC_PHR,    7,  60, SPD_X1, 50, 0x01, // T1 muted
               { CPT_PART_LOWER, CPT_PART_ALL, CPT_PART_FALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_EXT(1, 1, 0, 10, 10) } }
        }
    },
    // 9. Tonnetz — Neo-Riemannian P/L/R minimal-motion harmonic voyage
    {
        "Tonnetz", SEQ_GEN_STYLE_CHORD, 0, HARM_TONNETZ, CP_CONTRARY, POLY_STANDARD,
        {
            {  0, SC_MAJ,    0,  78, SPD_X1, 50, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  4, SC_MIN,    0,  92, SPD_X1, 50, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  8, SC_LYD,    4, 112, SPD_X1, 52, 0x00,
               { CPT_PART_LOWER, CPT_PART_UPPER, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_DOR,    0,  62, SPD_D2, 50, 0x00,
               { CPT_PART_BASS, CPT_PART_ALL, CPT_PART_FALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 10. EnoPoly — Incommensurable prime-length loops (7/11/13/15) + quartal FM voicings
    {
        "EnoPoly", SEQ_GEN_STYLE_AIRY, 0, HARM_QUARTAL, CP_MIRROR, POLY_ENO,
        {
            {  0, SC_PMAJ,   0,  72, SPD_X1, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_LYD,    0,  88, SPD_X1, 50, 0x00,
               { CPT_PART_LOWER, CPT_PART_UPPER, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  5, SC_DOR,    0, 100, SPD_X1, 50, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  9, SC_PMIN,   0,  58, SPD_D2, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 11. Groove — Dedicated Drum/Percussion Kit (Intro / Groove / Peak / Break)
    {
        "Groove", SEQ_GEN_STYLE_PERC, 0, HARM_MARKOV, CP_CLOSE, POLY_GROOVE,
        {
            {  0, SC_MIN,    0,  82, SPD_X1, 52, 0x02, // Intro: T2 (Snare) muted
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_MIN,    0, 100, SPD_X1, 54, 0x00, // Groove: full beat
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_DOR,    0, 120, SPD_X1, 56, 0x00, // Peak: accented + swing
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_PHR,    0,  70, SPD_X1, 52, 0x01, // Break: T1 (Kick) muted
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    }
};

static const uint8_t SEQ_SCENE_RECIPE_COUNT = (uint8_t) (sizeof(sceneArcRecipes) / sizeof(sceneArcRecipes[0]));
// Last index is procedural "RandArc"
static const uint8_t SEQ_SCENE_STYLE_COUNT = SEQ_SCENE_RECIPE_COUNT + 1u;

// ---------------------------------------------------------------------------
// Functional Harmonic Markov Transition Matrix (7x7 in Flash, 0 bytes RAM)
// Rows = current degree 0..6 (I..vii); each row lists 4 weighted next degrees
// ---------------------------------------------------------------------------
static const uint8_t markovNextDeg[7][4] = {
    { 5, 3, 4, 1 }, // I   -> vi, IV, V, ii
    { 4, 4, 3, 5 }, // ii  -> V, V, IV, vi
    { 5, 3, 1, 4 }, // iii -> vi, IV, ii, V
    { 4, 0, 1, 5 }, // IV  -> V, I, ii, vi
    { 0, 0, 5, 3 }, // V   -> I, I, vi, IV
    { 3, 1, 4, 2 }, // vi  -> IV, ii, V, iii
    { 0, 2, 5, 0 }  // vii -> I, iii, vi, I
};

// Fibonacci L-System sequence (A=0, B=1, C=2) pre-expanded to 32 steps (0 bytes RAM)
// A -> AB, B -> AC, C -> A : self-similar non-repeating minimal phrasing
static const uint8_t lsysSeq[32] = {
    0, 1, 0, 2, 0, 1, 0, 0, 1, 0, 2, 0, 1, 0, 1, 0,
    2, 0, 1, 0, 0, 1, 0, 2, 0, 1, 0, 2, 0, 1, 0, 0
};

static const char* const genRootNames[12] = {
    "C", "C#", "D", "Eb", "E", "F", "F#", "G", "Ab", "A", "Bb", "B"
};

static const char* const genScaleNames[SEQ_SCALE_COUNT] = {
    "Chr", "Maj", "Min", "Dor", "Phr", "Lyd", "Mix", "HMn", "Pm", "PM"
};

// ---------------------------------------------------------------------------
// Labels in Flash
// ---------------------------------------------------------------------------
static const char* const trackStyleLabels[SEQ_GEN_TRACK_STYLE_COUNT] = {
    "Bass", "Lead", "Arp", "Chord", "Airy", "Acid", "Perc", "Motif", "Auto"
};

static const char* const evolveLabels[SEQ_GEN_EVO_COUNT] = {
    "Off", "Drft1", "Drft2", "Drft4", "Drft8", "Orbt1", "Orbt2", "Orbt4", "Orbt8"
};

static const uint8_t evolveCadenceBars[SEQ_GEN_EVO_COUNT] = {
    0, 1, 2, 4, 8, 1, 2, 4, 8
};

// ---------------------------------------------------------------------------
// Runtime State & Undo / Anchor Snapshots in .ram_d1 (0 bytes DTCMRAM!)
// ---------------------------------------------------------------------------
struct SeqGenRamState {
    uint8_t      target;                             // 0..8 (SeqGenTarget)
    uint8_t      trackStyle;                         // 0..7 (SeqGenTrackStyle)
    uint8_t      sceneStyle;                         // 0..SEQ_SCENE_STYLE_COUNT-1
    uint8_t      density;                            // 10..95 (%)
    uint8_t      mutPct;                             // 5..60 (%)
    uint8_t      spice;                              // 0..100 (%)
    uint8_t      activeProg[4];                      // 4-chord degree progression (Markov / Tonnetz)
    uint8_t      activeHarmEngine;                   // HARM_MARKOV / HARM_TONNETZ / HARM_QUARTAL
    uint8_t      activeCpMode;                       // CP_CLOSE / CP_CONTRARY / CP_MIRROR / CP_LSYSTEM
    uint8_t      activePolyMode;                     // POLY_STANDARD / POLY_ENO
    uint8_t      evolveMode[NUMBER_OF_TIMBRES];      // 0..8 per track
    uint8_t      evolveMutPct[NUMBER_OF_TIMBRES];    // 5..60 per track
    uint8_t      evolveBarCounter[NUMBER_OF_TIMBRES];
    volatile uint8_t evolvePendingMask;              // 6-bit mask set on loop wrap
    uint8_t      undoValid;                          // 0 = none, 1 = steps, 2 = scenes, 3 = both
    uint8_t      undoSwapped;                        // 0 = Undo available, 1 = currently showing original (Redo)
    uint8_t      undoTrackMask;                      // 6-bit mask of tracks saved in undoSteps
    uint8_t      undoStepActivated[NUMBER_OF_TIMBRES];
    uint8_t      undoNoteDiv[NUMBER_OF_TIMBRES];
    uint8_t      undoNoteSteps[NUMBER_OF_TIMBRES];
    uint8_t      undoHarmFollow[NUMBER_OF_TIMBRES];
    uint8_t      anchorValidMask;                    // 6-bit mask of tracks with valid anchor
    uint16_t     uniqueCounter;
    uint32_t     rngState;
    char         lastActionMsg[28];                  // Short UX feedback line shown on Gen screen
    StepSeqValue undoSteps[NUMBER_OF_TIMBRES][256];
    StepSeqValue anchorSteps[NUMBER_OF_TIMBRES][256];
    SeqScene     undoScenes[SEQ_SCENE_COUNT];
};

static SeqGenRamState seqGen __attribute__((section(".ram_d2c")));
static bool seqGenInitialized = false;

// ---------------------------------------------------------------------------
// Fast Hardware RNG + LCG Fallback (never blocks)
// ---------------------------------------------------------------------------
static uint32_t seqGenRand() {
    if ((hrng.Instance->SR & RNG_SR_DRDY) != 0u) {
        uint32_t hw = hrng.Instance->DR;
        seqGen.rngState ^= hw;
        return hw;
    }
    if (seqGen.rngState == 0u) {
        seqGen.rngState = seqExtra.absTick ^ 0xA53C91E7u;
    }
    seqGen.rngState = seqGen.rngState * 1664525u + 1013904223u;
    return seqGen.rngState;
}

static uint32_t seqGenRandRange(uint32_t maxExclusive) {
    if (maxExclusive <= 1u) {
        return 0u;
    }
    return seqGenRand() % maxExclusive;
}

static uint16_t nextUniqueId() {
    seqGen.uniqueCounter++;
    if (seqGen.uniqueCounter == 0u) {
        seqGen.uniqueCounter = 1u;
    }
    return seqGen.uniqueCounter;
}

static void ensureInit() {
    if (!seqGenInitialized) {
        __HAL_RCC_D2SRAM3_CLK_ENABLE();
        memset(&seqGen, 0, sizeof(seqGen));
        seqGen.target = 0;
        seqGen.trackStyle = SEQ_GEN_STYLE_AUTO;
        seqGen.sceneStyle = 0;
        seqGen.density = 55;
        seqGen.mutPct = 20;
        seqGen.spice = 40;
        seqGen.uniqueCounter = 100;
        seqGen.rngState = 0x13579BDFu;
        seqGenInitialized = true;
    }
}

// ---------------------------------------------------------------------------
// Scale & Euclidean Helpers
// ---------------------------------------------------------------------------
static int buildScaleNotes(uint8_t root, uint8_t scaleType, uint8_t minPitch, uint8_t maxPitch, uint8_t *out, int maxOut) {
    if (scaleType >= SEQ_SCALE_COUNT) {
        scaleType = 0;
    }
    uint16_t mask = genScaleMasks[scaleType];
    root = (uint8_t) (root % 12u);
    int count = 0;
    for (int p = (int) minPitch; p <= (int) maxPitch && count < maxOut; ++p) {
        int pc = (p - (int) root) % 12;
        if (pc < 0) pc += 12;
        if ((mask & (1u << pc)) != 0u) {
            out[count++] = (uint8_t) p;
        }
    }
    if (count == 0 && maxOut > 0) {
        out[0] = (minPitch >= 1u) ? minPitch : 60u;
        count = 1;
    }
    return count;
}

static uint8_t shiftNoteInScale(uint8_t pitch, int deltaDeg, uint8_t root, uint8_t scaleType, uint8_t minPitch, uint8_t maxPitch) {
    uint8_t notes[64];
    int n = buildScaleNotes(root, scaleType, minPitch, maxPitch, notes, 64);
    int closest = 0;
    int bestDist = 128;
    for (int i = 0; i < n; ++i) {
        int d = (int) notes[i] - (int) pitch;
        if (d < 0) d = -d;
        if (d < bestDist) {
            bestDist = d;
            closest = i;
        }
    }
    int idx = closest + deltaDeg;
    if (idx < 0) idx = 0;
    if (idx >= n) idx = n - 1;
    return notes[idx];
}

// Bresenham / Euclidean pulse distribution over `steps` (1..64)
static void buildEuclideanMask(uint8_t steps, uint8_t pulses, uint8_t rotation, uint8_t *maskOut) {
    if (steps < 1u) steps = 1u;
    if (steps > 64u) steps = 64u;
    if (pulses > steps) pulses = steps;
    for (uint8_t i = 0; i < steps; ++i) {
        maskOut[i] = 0u;
    }
    if (pulses == 0u) {
        return;
    }
    uint16_t bucket = 0u;
    for (uint8_t i = 0; i < steps; ++i) {
        bucket += pulses;
        if (bucket >= steps) {
            bucket -= steps;
            uint8_t pos = (uint8_t) ((i + rotation) % steps);
            maskOut[pos] = 1u;
        }
    }
}

// ---------------------------------------------------------------------------
// Track Step Inspection & Snapshot Helpers
// ---------------------------------------------------------------------------
static bool trackHasNotes(Sequencer *seq, uint8_t track) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return false;
    }
    StepSeqValue *buf = seq->stepGetSequence(track);
    uint16_t limit = (uint16_t) seq->getNoteSteps(track) * 4u;
    if (limit > 256u) limit = 256u;
    for (uint16_t i = 0; i < limit; ++i) {
        if (buf[i].values[2] > 0u && buf[i].values[3] > 0u) {
            return true;
        }
    }
    return false;
}

static void refreshTrackStepActivated(Sequencer *seq, uint8_t track) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    seq->setStepActivated(track, trackHasNotes(seq, track));
}

static void setLastActionMsg(const char *prefix, const char *detail) {
    char *dst = seqGen.lastActionMsg;
    int i = 0;
    if (prefix != 0) {
        while (prefix[i] != '\0' && i < 26) {
            dst[i] = prefix[i];
            ++i;
        }
    }
    if (detail != 0) {
        int j = 0;
        while (detail[j] != '\0' && i < 26) {
            dst[i++] = detail[j++];
        }
    }
    dst[i] = '\0';
}

static void saveUndoTracks(Sequencer *seq, uint8_t trackMask) {
    if (seq == 0) return;
    seqGen.undoTrackMask = trackMask;
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((trackMask & (1u << t)) != 0u) {
            memcpy(seqGen.undoSteps[t], seq->stepGetSequence(t), sizeof(StepSeqValue) * 256u);
            seqGen.undoStepActivated[t] = seq->isStepActivated(t) ? 1u : 0u;
            seqGen.undoNoteDiv[t] = seq->getNoteClockDiv(t);
            seqGen.undoNoteSteps[t] = seq->getNoteSteps(t);
            seqGen.undoHarmFollow[t] = seq->isTrackHarmFollow(t) ? 1u : 0u;
        }
    }
    seqGen.undoValid = 1u;
    seqGen.undoSwapped = 0u;
}

static void saveUndoScenes() {
    for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
        seqGen.undoScenes[sc] = seqExtra.scenes[sc];
    }
    seqGen.undoValid = (seqGen.undoValid == 1u) ? 3u : 2u;
    seqGen.undoSwapped = 0u;
}

static void saveAnchorTrack(Sequencer *seq, uint8_t track) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    memcpy(seqGen.anchorSteps[track], seq->stepGetSequence(track), sizeof(StepSeqValue) * 256u);
    seqGen.anchorValidMask |= (uint8_t) (1u << track);
}

static void clearTrackSteps(Sequencer *seq, uint8_t track) {
    StepSeqValue *buf = seq->stepGetSequence(track);
    memset(buf, 0, sizeof(StepSeqValue) * 256u);
}

static void writeStepEvent(StepSeqValue *buf, uint16_t startSub, uint16_t lenSub, uint16_t limitSub,
                           uint8_t vel, const uint8_t *notes, uint8_t noteCount) {
    if (noteCount == 0u || vel == 0u || startSub >= limitSub) {
        return;
    }
    StepSeqValue cell;
    cell.full = 0u;
    cell.unique = nextUniqueId();
    cell.values[2] = vel;
    for (uint8_t n = 0; n < noteCount && n < 5u; ++n) {
        cell.values[3u + n] = notes[n];
    }
    for (uint16_t k = 0; k < lenSub && (startSub + k) < limitSub; ++k) {
        buf[startSub + k] = cell;
    }
}

// 32nd-note ratchet (2 crisp hits inside one 16th-note step: sub 0..1 + sub 2..3)
static void writeRatchetEvent(StepSeqValue *buf, uint16_t startSub, uint16_t limitSub,
                              uint8_t vel, uint8_t note) {
    uint8_t v1 = (vel > 24u) ? (uint8_t) (vel - 18u) : vel;
    writeStepEvent(buf, startSub, 2u, limitSub, v1, &note, 1u);
    if (startSub + 2u < limitSub) {
        writeStepEvent(buf, (uint16_t) (startSub + 2u), 2u, limitSub, vel, &note, 1u);
    }
}

// ---------------------------------------------------------------------------
// Hyperstep (Sub 1..6) Auto-Fill & Trigger Helpers (for Spice >= 70%)
// ---------------------------------------------------------------------------
static bool subHasNotes(Sequencer *seq, uint8_t subIdx) {
    if (seq == 0 || subIdx >= SEQ_SUB_COUNT) return false;
    StepSeqValue *sbuf = seq->subGetSequence(subIdx);
    uint16_t lim = (uint16_t) seq->getSubSteps(subIdx) * 4u;
    if (lim > 256u) lim = 256u;
    for (uint16_t i = 0; i < lim; ++i) {
        if (sbuf[i].values[2] > 0u && sbuf[i].values[3] > 0u) {
            return true;
        }
    }
    return false;
}

static void populateSubIfEmpty(Sequencer *seq, uint8_t subIdx, uint8_t style, uint8_t root, uint8_t genScale) {
    if (seq == 0 || subIdx >= SEQ_SUB_COUNT || subHasNotes(seq, subIdx)) {
        return; // Never overwrite an existing user Sub!
    }
    StepSeqValue *sbuf = seq->subGetSequence(subIdx);
    memset(sbuf, 0, sizeof(StepSeqValue) * 256u);
    seq->setSubSteps(subIdx, 4u);
    seq->setSubClockDiv(subIdx, 1u);

    if (style == SEQ_GEN_STYLE_PERC) {
        // 4-step crescendo percussive fill (vel 62 -> 82 -> 104 -> 124)
        static const uint8_t fillVel[4] = { 62u, 82u, 104u, 124u };
        static const uint8_t fillPitch[4] = { 48u, 50u, 48u, 52u };
        for (uint8_t k = 0; k < 4u; ++k) {
            writeStepEvent(sbuf, (uint16_t) k * 4u, 2u, 16u, fillVel[k], &fillPitch[k], 1u);
        }
        return;
    }

    uint8_t minP = (style == SEQ_GEN_STYLE_BASS || style == SEQ_GEN_STYLE_ACID) ? 36u : 60u;
    uint8_t maxP = (style == SEQ_GEN_STYLE_BASS || style == SEQ_GEN_STYLE_ACID) ? 55u : 84u;
    uint8_t scale[32];
    int scLen = buildScaleNotes(root, genScale, minP, maxP, scale, 32);

    // 4-step musical ornament / arpeggio flourish in the active scale
    static const uint8_t ornPatterns[3][4] = {
        { 0u, 2u, 4u, 7u }, // Ascending triad + octave sparkle
        { 4u, 2u, 4u, 0u }, // Mordent / turnaround
        { 0u, 4u, 2u, 5u }  // Open 5th / 6th lift
    };
    uint8_t pSel = (uint8_t) (subIdx % 3u);
    for (uint8_t k = 0; k < 4u; ++k) {
        uint8_t note = scale[ornPatterns[pSel][k] % (uint8_t) scLen];
        uint8_t vel = (uint8_t) (76u + k * 12u);
        writeStepEvent(sbuf, (uint16_t) k * 4u, 3u, 16u, vel, &note, 1u);
    }
}

static void populateThemeSubIfEmpty(Sequencer *seq, uint8_t subIdx, uint8_t root, uint8_t genScale,
                                    uint8_t density, uint8_t spice) {
    if (seq == 0 || subIdx >= SEQ_SUB_COUNT || subHasNotes(seq, subIdx)) {
        return; // Reuse existing user-composed Sub theme!
    }
    StepSeqValue *sbuf = seq->subGetSequence(subIdx);
    memset(sbuf, 0, sizeof(StepSeqValue) * 256u);
    const uint8_t subSteps = 8u;
    const uint16_t subLim = (uint16_t) subSteps * 4u;
    seq->setSubSteps(subIdx, subSteps);
    seq->setSubClockDiv(subIdx, 1u);

    uint8_t scale[32];
    int scLen = buildScaleNotes(root, genScale, 55u, 79u, scale, 32);

    uint8_t pulses = (uint8_t) (((uint16_t) subSteps * density + 50u) / 100u);
    if (pulses < 3u) pulses = 3u;
    if (pulses > subSteps) pulses = subSteps;
    uint8_t rMask[64];
    buildEuclideanMask(subSteps, pulses, 0u, rMask);

    int curDeg = 0;
    for (uint8_t s = 0; s < subSteps; ++s) {
        if (rMask[s] == 0u) continue;
        if (s == 0u) {
            curDeg = 0;
        } else {
            curDeg += (int) seqGenRandRange(5u) - 2;
            if (curDeg < 0) curDeg = 0;
            if (curDeg >= scLen) curDeg = scLen - 1;
        }
        uint8_t note = scale[curDeg];
        uint8_t vel = (s == 0u) ? (uint8_t) (106u + seqGenRandRange(16u)) : (uint8_t) (74u + seqGenRandRange(34u));
        uint16_t gate = ((s + 1u < subSteps) && rMask[s + 1u] == 0u && spice >= 30u) ? 8u : 3u;
        writeStepEvent(sbuf, (uint16_t) s * 4u, gate, subLim, vel, &note, 1u);
    }
}

static void writeHyperstepEvent(StepSeqValue *buf, uint16_t startSub, uint16_t lenSub, uint16_t limitSub,
                                uint8_t subIdx, int8_t trp) {
    if (subIdx >= SEQ_SUB_COUNT || startSub >= limitSub) return;
    if (trp < -24) trp = -24;
    if (trp > 24) trp = 24;
    StepSeqValue cell;
    cell.full = 0u;
    cell.unique = nextUniqueId();
    cell.values[2] = (uint8_t) ((int) SEQ_SUB_TRANSP_ZERO + (int) trp);
    cell.values[3] = (uint8_t) (SEQ_STEP_SUB_BASE + subIdx);
    for (uint16_t k = 0; k < lenSub && (startSub + k) < limitSub; ++k) {
        buf[startSub + k] = cell;
    }
}

// Generates a 4-chord progression using the 7x7 functional Markov chain
static void buildMarkovProgression(uint8_t outProg[4]) {
    uint8_t cur = 0u; // Start on tonic (I)
    outProg[0] = cur;
    for (uint8_t i = 1u; i < 4u; ++i) {
        cur = markovNextDeg[cur % 7u][seqGenRandRange(4u)];
        outProg[i] = cur;
    }
}

// Returns active chord root scale-degree (0..6) for step `s` out of `steps`
static uint8_t getChordRootDegForStep(uint8_t s, uint8_t steps) {
    uint8_t slot;
    if (steps >= 16u) {
        uint8_t barLen = (uint8_t) (steps / 4u);
        slot = (uint8_t) ((s / barLen) & 3u);
    } else if (steps >= 4u) {
        uint8_t halfLen = (uint8_t) (steps / 2u);
        slot = (uint8_t) ((s / halfLen) & 1u);
    } else {
        slot = 0u;
    }
    return seqGen.activeProg[slot];
}

// Pulls raw chord pitches by +-12 semitones toward `targetCenter` for smooth voice-leading
static void voiceLeadNotes(const int *raw, uint8_t nCount, int &targetCenter, uint8_t *outNotes) {
    int sum = 0;
    for (uint8_t i = 0; i < nCount; ++i) {
        int p = raw[i];
        while (p - targetCenter > 7 && p - 12 >= 42) {
            p -= 12;
        }
        while (targetCenter - p > 7 && p + 12 <= 78) {
            p += 12;
        }
        outNotes[i] = (uint8_t) p;
        sum += p;
    }
    if (nCount > 0u) {
        targetCenter = (targetCenter * 2 + (sum / (int) nCount)) / 3;
    }
}

// Builds a voice-led 3-4 note chord (diatonic triad/7th OR quartal/quintal FM voicing)
static uint8_t buildVoiceLedChord(const uint8_t *scale, int scLen, uint8_t rootDeg,
                                  uint8_t harmEngine, uint8_t spice, int &targetCenter, uint8_t *outNotes) {
    if (scLen <= 0) return 0u;
    int baseIdx = (int) rootDeg % scLen;
    uint8_t nCount = 0u;
    int raw[4];

    if (harmEngine == HARM_QUARTAL) {
        // Quartal / quintal open FM voicing (1 - 4 - b7 - 10): zero muddy harmonic beating
        raw[nCount++] = scale[baseIdx];
        raw[nCount++] = scale[(baseIdx + 3) % scLen];
        raw[nCount++] = scale[(baseIdx + 6) % scLen];
        if (spice >= 40u && scLen >= 10) {
            raw[nCount++] = scale[(baseIdx + 9) % scLen];
        }
    } else {
        raw[nCount++] = scale[baseIdx];
        raw[nCount++] = scale[(baseIdx + 2) % scLen];
        raw[nCount++] = scale[(baseIdx + 4) % scLen];
        if (spice >= 40u && scLen >= 6) {
            int extOff = (spice >= 70u && scLen >= 8) ? 8 : 6;
            raw[nCount++] = scale[(baseIdx + extOff) % scLen];
        }
    }

    voiceLeadNotes(raw, nCount, targetCenter, outNotes);
    return nCount;
}

// Neo-Riemannian Tonnetz transformation (P / L / R): moves ONLY 1 voice by 1-2 semitones!
static void stepTonnetzTriad(int triad[3], bool &isMajor, uint8_t op) {
    if (op == 0u) {
        // P (Parallel): C maj (0,4,7) <-> C min (0,3,7)
        triad[1] += isMajor ? -1 : 1;
        isMajor = !isMajor;
    } else if (op == 1u) {
        // L (Leading-tone): C maj (0,4,7) -> E min (4,7,11) | E min -> C maj
        if (isMajor) {
            int newFifth = triad[0] - 1;
            triad[0] = triad[1];
            triad[1] = triad[2];
            triad[2] = newFifth + 12;
        } else {
            int newRoot = triad[2] + 1;
            triad[2] = triad[1];
            triad[1] = triad[0];
            triad[0] = newRoot - 12;
        }
        isMajor = !isMajor;
    } else {
        // R (Relative): C maj (0,4,7) -> A min (-3,0,4) | A min -> C maj
        if (isMajor) {
            int newRoot = triad[2] + 2 - 12;
            triad[2] = triad[1];
            triad[1] = triad[0];
            triad[0] = newRoot;
        } else {
            int newFifth = triad[0] - 2 + 12;
            triad[0] = triad[1];
            triad[1] = triad[2];
            triad[2] = newFifth;
        }
        isMajor = !isMajor;
    }
    while (triad[0] < 48) { triad[0] += 12; triad[1] += 12; triad[2] += 12; }
    while (triad[0] > 67) { triad[0] -= 12; triad[1] -= 12; triad[2] -= 12; }
}

// ---------------------------------------------------------------------------
// Core Track Generator (Shared Harmony + A-A'-B Phrasing + Expressive Spice)
// ---------------------------------------------------------------------------
static uint8_t resolveAutoStyle(uint8_t track) {
    static const uint8_t autoMap[NUMBER_OF_TIMBRES] = {
        SEQ_GEN_STYLE_BASS,
        SEQ_GEN_STYLE_CHORD,
        SEQ_GEN_STYLE_ARP,
        SEQ_GEN_STYLE_LEAD,
        SEQ_GEN_STYLE_AIRY,
        SEQ_GEN_STYLE_PERC
    };
    return (track < NUMBER_OF_TIMBRES) ? autoMap[track] : SEQ_GEN_STYLE_LEAD;
}

// Assigns musical clock divisions (NDiv) so harmonies span 4..8 bars without short 1-bar loops.
// Never called during Mut / Note / Rhtm / Auto-Evolve (those always preserve NDiv).
static void applyMusicalClockDiv(Sequencer *seq, uint8_t track, uint8_t style, bool forceEnsemble) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES || seqGen.activePolyMode == POLY_ENO) return;
    if (style == SEQ_GEN_STYLE_AUTO) {
        style = resolveAutoStyle(track);
    }
    uint8_t curDiv = seq->getNoteClockDiv(track);
    if (!forceEnsemble && curDiv > 1u) {
        // Respect user's explicit custom NDiv in single-track mode
        return;
    }
    uint8_t steps = seq->getNoteSteps(track);
    uint8_t targetDiv = 1u;
    if (style == SEQ_GEN_STYLE_CHORD) {
        if (steps <= 16u) {
            targetDiv = (seqGen.density < 45u) ? 8u : 4u; // 4 chords across 4 or 8 full bars
        } else if (steps <= 32u) {
            targetDiv = 2u;
        }
    } else if (style == SEQ_GEN_STYLE_AIRY) {
        targetDiv = (seqGen.density < 40u) ? 4u : 2u; // Slow drifting impressionist phrases
    } else if (style == SEQ_GEN_STYLE_MOTIF) {
        targetDiv = (steps <= 16u) ? 2u : 1u; // Gives 8-step Sub themes room to unfold per block
    } else if (style == SEQ_GEN_STYLE_LEAD && forceEnsemble && seqGen.density < 50u) {
        targetDiv = 2u;
    }
    if (targetDiv != curDiv) {
        seq->setNoteClockDiv(track, targetDiv);
    }
}

static void generateSingleTrack(Sequencer *seq, uint8_t track, uint8_t style, uint8_t density, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (style == SEQ_GEN_STYLE_AUTO) {
        style = resolveAutoStyle(track);
    }

    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();
    uint8_t genScale = (scaleType == 0u) ? (uint8_t) ((style == SEQ_GEN_STYLE_AIRY) ? SC_PMAJ : SC_DOR) : scaleType;
    uint8_t harmEngine = seqGen.activeHarmEngine;
    uint8_t cpMode = seqGen.activeCpMode;

    StepSeqValue *buf = seq->stepGetSequence(track);
    clearTrackSteps(seq, track);

    // Special case: MOTIF (places 1 theme in Sub 1..3 — or reuses existing user Sub —
    // and sequences harmonically transposed Hyperstep blocks shaped by Density)
    if (style == SEQ_GEN_STYLE_MOTIF) {
        uint8_t subIdx = (uint8_t) (track % 3u);
        populateThemeSubIfEmpty(seq, subIdx, root, genScale, density, spice);

        uint8_t scale[24];
        int scLen = buildScaleNotes(root, genScale, 48u, 72u, scale, 24);
        uint8_t numBlocks = (density >= 75u && limitSub >= 32u) ? 8u : 4u;
        uint16_t blockSub = (limitSub >= numBlocks * 4u) ? (uint16_t) (limitSub / numBlocks) : limitSub;
        if (blockSub < 4u) blockSub = limitSub;

        uint8_t slot = 0u;
        for (uint16_t pos = 0u; pos < limitSub && slot < numBlocks; pos += blockSub, ++slot) {
            // Low Density (<= 35%): call-and-response phrasing with breathing rests on odd blocks
            if (density <= 35u && (slot & 1u) != 0u) {
                continue;
            }
            uint8_t deg = seqGen.activeProg[slot & 3u];
            int trp = (scLen > 0) ? ((int) scale[deg % (uint8_t) scLen] - (int) scale[0]) : 0;
            if (trp > 12) trp -= 12;
            if ((slot & 3u) == 2u && spice >= 60u && trp + 12 <= 19) {
                trp += 12; // Octave lift on 3rd bar climax
            }
            uint16_t maxLen = (pos + blockSub <= limitSub) ? blockSub : (uint16_t) (limitSub - pos);
            // Medium Density (40..55%): leave a 1-step breath at the end of each block
            uint16_t len = (density < 55u && maxLen >= 12u) ? (uint16_t) (maxLen - 4u) : maxLen;
            writeHyperstepEvent(buf, pos, len, limitSub, subIdx, (int8_t) trp);
        }
        refreshTrackStepActivated(seq, track);
        return;
    }

    // Special case: CHORD (Tonnetz P/L/R, Quartal FM, or voice-led Markov progression)
    // Density shapes harmonic rhythm: <=35% sparse breathing pads, 40..65% sustained 4-bar, >=70% rhythmic stabs/comping
    if (style == SEQ_GEN_STYLE_CHORD) {
        uint8_t scale[48];
        int scLen = buildScaleNotes(root, genScale, 45u, 76u, scale, 48);
        uint8_t chordLenSteps;
        if (density <= 30u && steps >= 16u) {
            chordLenSteps = (uint8_t) (steps / 2u); // 2 long slow chords across the loop
        } else if (steps >= 16u) {
            chordLenSteps = (uint8_t) (steps / 4u); // 4 chords across the loop
        } else if (steps >= 8u && density >= 55u) {
            chordLenSteps = (uint8_t) (steps / 2u);
        } else {
            chordLenSteps = steps;
        }
        if (chordLenSteps < 2u) chordLenSteps = steps;

        int center = 60;
        bool isMinorScale = (genScale == SC_MIN || genScale == SC_DOR || genScale == SC_PHR || genScale == SC_HMIN || genScale == SC_PMIN);
        int tonnetzTriad[3] = { 48 + (int) (root % 12u), 48 + (int) (root % 12u) + (isMinorScale ? 3 : 4), 48 + (int) (root % 12u) + 7 };
        bool tonnetzMaj = !isMinorScale;
        uint8_t chordIdx = 0u;

        for (uint8_t s = 0; s < steps; s += chordLenSteps) {
            uint8_t notes[4];
            uint8_t nCount = 0u;
            if (harmEngine == HARM_TONNETZ) {
                if (chordIdx > 0u) {
                    stepTonnetzTriad(tonnetzTriad, tonnetzMaj, (uint8_t) seqGenRandRange(3u));
                }
                int raw[4] = { tonnetzTriad[0], tonnetzTriad[1], tonnetzTriad[2], tonnetzTriad[0] + 14 };
                nCount = (spice >= 45u) ? 4u : 3u;
                voiceLeadNotes(raw, nCount, center, notes);
            } else {
                uint8_t deg = getChordRootDegForStep(s, steps);
                nCount = buildVoiceLedChord(scale, scLen, deg, harmEngine, spice, center, notes);
            }
            uint8_t vel = (uint8_t) (70u + seqGenRandRange(24u));
            uint16_t startSub = (uint16_t) s * 4u;
            uint16_t durSub = (uint16_t) chordLenSteps * 4u;
            if (startSub + durSub > limitSub) {
                durSub = limitSub - startSub;
            }

            if (density >= 70u && chordLenSteps >= 4u) {
                // Rhythmic chord comping / stabs within each bar (house / Rhodes / dub feel)
                uint8_t hits = (density >= 85u && chordLenSteps >= 8u) ? 4u : 2u;
                uint16_t stabSpacing = (uint16_t) (durSub / hits);
                if (stabSpacing < 8u) stabSpacing = 8u;
                for (uint8_t h = 0; h < hits; ++h) {
                    uint16_t pos = (uint16_t) (startSub + h * stabSpacing);
                    // Syncopate 2nd hit slightly when Spice >= 40%
                    if (h == 1u && spice >= 40u && pos + 4u < startSub + durSub) {
                        pos += 4u;
                    }
                    uint16_t stabDur = (stabSpacing >= 12u) ? (uint16_t) (stabSpacing - 4u) : 4u;
                    if (pos + stabDur > startSub + durSub) {
                        stabDur = (uint16_t) ((startSub + durSub) - pos);
                    }
                    uint8_t hVel = (h == 0u) ? (uint8_t) (vel + 12u) : (uint8_t) (vel - 8u);
                    if (hVel > 127u) hVel = 127u;
                    writeStepEvent(buf, pos, stabDur, limitSub, hVel, notes, nCount);
                }
            } else {
                // Sustained pad (<=35%: leave breathing silence at end of bar; 40..65%: full legato)
                if (density <= 35u && durSub >= 16u) {
                    durSub = (uint16_t) ((durSub * 3u) / 4u);
                }
                writeStepEvent(buf, startSub, durSub, limitSub, vel, notes, nCount);
            }
            chordIdx++;
        }
        refreshTrackStepActivated(seq, track);
        return;
    }

    // Choose pitch range & density adjustment per style
    uint8_t minPitch = 48u, maxPitch = 72u;
    uint8_t effDens = density;
    switch (style) {
        case SEQ_GEN_STYLE_BASS:
            minPitch = 36u; maxPitch = 52u;
            effDens = (uint8_t) ((density * 75u) / 100u);
            break;
        case SEQ_GEN_STYLE_LEAD:
            minPitch = 60u; maxPitch = 81u;
            effDens = (uint8_t) ((density * 62u) / 100u);
            break;
        case SEQ_GEN_STYLE_ARP:
            minPitch = 48u; maxPitch = 76u;
            effDens = (uint8_t) ((density < 65u) ? 75u : density);
            break;
        case SEQ_GEN_STYLE_AIRY:
            minPitch = 52u; maxPitch = 79u;
            effDens = (uint8_t) ((density * 42u) / 100u);
            if (effDens < 15u) effDens = 15u;
            break;
        case SEQ_GEN_STYLE_ACID:
            minPitch = 36u; maxPitch = 60u;
            effDens = (uint8_t) ((density < 60u) ? 70u : density);
            break;
        case SEQ_GEN_STYLE_PERC:
            minPitch = 48u; maxPitch = 60u;
            break;
        default:
            break;
    }

    // Build macro-phrasing across the full loop (A / A' on 16 steps, A / A' / B / C on 32..64 steps)
    uint8_t phraseLen = (steps >= 32u) ? 16u : ((steps >= 16u) ? 8u : steps);
    uint8_t numPhrases = (phraseLen > 0u) ? (uint8_t) ((steps + phraseLen - 1u) / phraseLen) : 1u;

    uint8_t rMask[64];
    for (uint8_t pIdx = 0; pIdx < numPhrases; ++pIdx) {
        uint8_t pStart = (uint8_t) (pIdx * phraseLen);
        uint8_t pLen = (pStart + phraseLen <= steps) ? phraseLen : (uint8_t) (steps - pStart);
        // Vary density slightly across phrases (B contrasts, C resolves)
        uint8_t pDens = effDens;
        if (pIdx == 1u) {
            pDens = (effDens > 20u) ? (uint8_t) (effDens - 8u) : effDens; // Answer breathes more
        } else if (pIdx == 2u) {
            pDens = (effDens < 82u) ? (uint8_t) (effDens + 10u) : effDens; // B develops
        }
        uint8_t pulses = (uint8_t) (((uint16_t) pLen * pDens + 50u) / 100u);
        if (pulses < 1u) pulses = 1u;
        if (pulses > pLen) pulses = pLen;

        uint8_t rot = (style == SEQ_GEN_STYLE_BASS && pIdx == 0u)
            ? 0u
            : (uint8_t) seqGenRandRange((pLen > 4u) ? 4u : pLen);

        uint8_t segMask[64];
        if (pIdx == 0u || pIdx == 2u) {
            // Fresh Euclidean rhythm for Phrase A and contrasting Phrase B
            buildEuclideanMask(pLen, pulses, rot, segMask);
        } else {
            // Phrase A' / C: derive from Phrase A with 2-3 rhythmic mutations (question -> answer)
            for (uint8_t k = 0; k < pLen; ++k) {
                segMask[k] = rMask[k];
            }
            uint8_t edits = (pLen >= 8u) ? 3u : 1u;
            for (uint8_t e = 0; e < edits; ++e) {
                uint8_t idx = (uint8_t) (1u + seqGenRandRange((pLen > 1u) ? (pLen - 1u) : 1u));
                if (idx < pLen) {
                    segMask[idx] ^= 1u;
                }
            }
        }

        // Subtle syncopation
        if (spice >= 30u && pLen >= 8u) {
            uint8_t a = (uint8_t) (1u + seqGenRandRange(pLen - 2u));
            uint8_t tmp = segMask[a];
            segMask[a] = segMask[a + 1u];
            segMask[a + 1u] = tmp;
        }

        // Intentional breath at end of melodic phrases (Lead / Airy) so lines phrase naturally
        if ((style == SEQ_GEN_STYLE_LEAD || style == SEQ_GEN_STYLE_AIRY) && pLen >= 8u && (pIdx & 1u) == 0u) {
            segMask[pLen - 1u] = 0u;
            if (pDens < 70u) {
                segMask[pLen - 2u] = 0u;
            }
        }

        for (uint8_t k = 0; k < pLen; ++k) {
            rMask[pStart + k] = segMask[k];
        }
    }

    uint8_t scale[48];
    int scLen = buildScaleNotes(root, genScale, minPitch, maxPitch, scale, 48);

    // Build full-loop melodic contour (A = theme, A' = answer, B = contrast/lift, C = cadence)
    int8_t fullDegOffset[64];
    int curOff = 0;
    int8_t phraseLift[4] = { 0, 2, 4, 0 }; // A: home, A': answer lift, B: climax, C: resolve
    if (seqGenRandRange(2u) == 0u) {
        phraseLift[1] = -2; // Half the time, answer descends gracefully
    }

    for (uint8_t s = 0; s < steps; ++s) {
        if (rMask[s] == 0u) {
            fullDegOffset[s] = 0;
            continue;
        }
        uint8_t pIdx = (phraseLen > 0u) ? (uint8_t) ((s / phraseLen) & 3u) : 0u;
        uint8_t pPos = (phraseLen > 0u) ? (uint8_t) (s % phraseLen) : s;

        if (cpMode == CP_LSYSTEM && style != SEQ_GEN_STYLE_BASS) {
            static const int8_t lsysDegMap[3] = { 0, 2, 4 };
            curOff = lsysDegMap[lsysSeq[s & 31u]] + phraseLift[pIdx];
        } else if (cpMode == CP_MIRROR && pIdx >= 1u && rMask[pPos] != 0u) {
            curOff = -((int) fullDegOffset[pPos]) + 4;
        } else if (pIdx == 1u && pPos < (phraseLen / 2u) && rMask[pPos] != 0u) {
            // A' echoes the opening of A with a subtle answer shift
            curOff = (int) fullDegOffset[pPos] + phraseLift[1];
        } else if (pPos == 0u) {
            curOff = (style == SEQ_GEN_STYLE_BASS || style == SEQ_GEN_STYLE_ACID)
                ? 0
                : (int) (seqGenRandRange(3u) * 2u) + phraseLift[pIdx];
        } else if (style == SEQ_GEN_STYLE_BASS) {
            static const int8_t bassChoices[6] = { 0, 0, 4, 2, -1, 5 };
            curOff = bassChoices[seqGenRandRange(6u)] + ((pIdx == 2u) ? 2 : 0);
        } else if (style == SEQ_GEN_STYLE_AIRY) {
            static const int8_t airyChoices[6] = { 0, 4, 2, 7, 1, 5 };
            curOff = airyChoices[seqGenRandRange(6u)] + phraseLift[pIdx];
        } else if (style == SEQ_GEN_STYLE_ACID) {
            curOff += (int) seqGenRandRange(5u) - 2;
            if (curOff < -2) curOff = 0;
            if (curOff > 8) curOff = 4;
        } else {
            // Lead: chord tone on strong beats, conjunct lyrical motion on weak beats
            if ((pPos & 3u) == 0u) {
                curOff = (int) (seqGenRandRange(3u) * 2u) + phraseLift[pIdx];
            } else {
                curOff += (int) seqGenRandRange(5u) - 2;
                if (curOff < -3) curOff = -2;
                if (curOff > 10) curOff = 7;
            }
        }
        fullDegOffset[s] = (int8_t) curOff;
    }

    // 4 distinct Arp patterns (instead of 1 fixed 6-note cycle) + 2nd-half inversion
    static const int8_t arpPatterns[4][8] = {
        { 0, 2, 4, 7, 4, 2, 4, 9 }, // Up-Down wide
        { 7, 4, 2, 0, 4, 2, 0, 2 }, // Cascade down
        { 0, 4, 2, 7, 4, 9, 7, 4 }, // Broken leaps
        { 0, 2, 4, 6, 7, 9, 7, 4 }  // Lush 7th/9th climb
    };
    uint8_t arpPat = (uint8_t) seqGenRandRange(4u);
    int arpStep = 0;

    for (uint8_t s = 0; s < steps; ++s) {
        if (rMask[s] == 0u) {
            continue;
        }
        // Count consecutive silent steps after `s` (for clean whole-step sustained phrasing)
        uint8_t freeAfter = 0u;
        while ((uint8_t) (s + 1u + freeAfter) < steps && freeAfter < 3u && rMask[s + 1u + freeAfter] == 0u) {
            freeAfter++;
        }

        uint8_t chordDeg = getChordRootDegForStep(s, steps);
        int8_t contraryBias = 0;
        if (cpMode == CP_CONTRARY && (style == SEQ_GEN_STYLE_LEAD || style == SEQ_GEN_STYLE_AIRY)) {
            contraryBias = (int8_t) (-(int) chordDeg);
        }
        bool inTurnaround = (steps >= 16u && s >= (uint8_t) (steps - 4u));
        uint8_t notes[3];
        uint8_t nCount = 1u;
        uint8_t vel = 90u;
        uint16_t gateSub = 3u;
        bool doRatchet = false;

        switch (style) {
            case SEQ_GEN_STYLE_BASS: {
                int deg = (int) chordDeg + (((s & 3u) == 0u) ? 0 : (int) fullDegOffset[s]);
                if (inTurnaround && s == steps - 1u) {
                    deg = (int) chordDeg + 4; // dominant pickup back to beat 1
                }
                while (deg < 0) deg += scLen;
                deg %= scLen;
                notes[0] = scale[deg];
                if (spice >= 50u && (s & 3u) != 0u && seqGenRandRange(100u) < (uint32_t) (spice / 3u) && notes[0] + 12u <= 64u) {
                    notes[0] = (uint8_t) (notes[0] + 12u);
                }
                vel = ((s & 3u) == 0u) ? (uint8_t) (104u + seqGenRandRange(18u)) : (uint8_t) (74u + seqGenRandRange(24u));
                if (freeAfter >= 1u && seqGenRandRange(100u) < 45u) {
                    uint8_t holdSteps = (freeAfter >= 2u && seqGenRandRange(2u) == 0u) ? 2u : 1u;
                    gateSub = (uint16_t) ((1u + holdSteps) * 4u); // clean 8th or dotted-8th hold
                } else {
                    gateSub = (spice >= 40u && freeAfter >= 1u) ? 4u : 3u;
                }
                break;
            }
            case SEQ_GEN_STYLE_ARP: {
                // Reverse pattern on 2nd half of loop for natural evolution
                uint8_t patIdx = (s >= (steps / 2u)) ? (uint8_t) (7u - (arpStep & 7u)) : (uint8_t) (arpStep & 7u);
                int idx = (int) chordDeg + arpPatterns[arpPat][patIdx];
                arpStep++;
                while (idx < 0) idx += scLen;
                idx %= scLen;
                notes[0] = scale[idx];
                vel = (uint8_t) (((s & 3u) == 0u ? 105u : 78u) + seqGenRandRange(16u));
                gateSub = 3u;
                break;
            }
            case SEQ_GEN_STYLE_AIRY: {
                int deg = (int) chordDeg + (int) fullDegOffset[s] + (int) contraryBias;
                if (inTurnaround) deg += 1;
                while (deg < 0) deg += scLen;
                deg %= scLen;
                notes[0] = scale[deg];
                if (spice >= 40u && seqGenRandRange(100u) < 40u && deg + 4 < scLen) {
                    notes[1] = scale[deg + 4]; // open 5th dyad
                    nCount = 2u;
                }
                vel = (uint8_t) (56u + seqGenRandRange(34u));
                gateSub = (uint16_t) ((1u + freeAfter) * 4u); // lush sustained notes filling rests cleanly
                break;
            }
            case SEQ_GEN_STYLE_ACID: {
                int deg = (int) chordDeg + (((s & 3u) == 0u && seqGenRandRange(100u) < 55u) ? 0 : (int) fullDegOffset[s]);
                if (inTurnaround) deg += (int) seqGenRandRange(3u) - 1;
                while (deg < 0) deg += scLen;
                deg %= scLen;
                notes[0] = scale[deg];
                bool accent = (seqGenRandRange(100u) < (uint32_t) (20u + spice / 2u));
                vel = accent ? (uint8_t) (116u + seqGenRandRange(11u)) : (uint8_t) (64u + seqGenRandRange(20u));
                bool slide = (seqGenRandRange(100u) < (uint32_t) (20u + spice / 2u));
                gateSub = slide ? 4u : 2u;
                break;
            }
            case SEQ_GEN_STYLE_PERC: {
                seq->setTrackHarmFollow(track, false);
                notes[0] = (uint8_t) (48u + ((s & 3u) == 0u ? 0u : (seqGenRandRange(3u) * 2u)));
                vel = ((s & 3u) == 0u) ? (uint8_t) (112u + seqGenRandRange(15u)) : (uint8_t) (38u + seqGenRandRange(56u));
                gateSub = 2u;
                if (spice >= 50u && inTurnaround && seqGenRandRange(100u) < 40u) {
                    doRatchet = true;
                }
                break;
            }
            case SEQ_GEN_STYLE_LEAD:
            default: {
                int deg = (int) chordDeg + (int) fullDegOffset[s] + (int) contraryBias;
                if (inTurnaround) {
                    deg += (seqGenRandRange(2u) == 0u) ? 2 : -1;
                }
                while (deg < 0) deg += scLen;
                deg %= scLen;
                notes[0] = scale[deg];
                vel = (uint8_t) (76u + seqGenRandRange(38u));
                if (freeAfter >= 1u && seqGenRandRange(100u) < 60u) {
                    uint8_t holdSteps = (freeAfter >= 2u && seqGenRandRange(2u) == 0u) ? 2u : 1u;
                    gateSub = (uint16_t) ((1u + holdSteps) * 4u); // lyrical sustained notes (8th / dotted-8th)
                } else {
                    gateSub = (freeAfter >= 1u) ? 4u : 3u;
                }
                break;
            }
        }

        if (doRatchet && nCount == 1u) {
            writeRatchetEvent(buf, (uint16_t) s * 4u, limitSub, vel, notes[0]);
        } else {
            writeStepEvent(buf, (uint16_t) s * 4u, gateSub, limitSub, vel, notes, nCount);
        }
    }

    // High Spice (>= 70%): inject a Hyperstep (Sub 1..6) ornament on the final phrase turnaround
    if (spice >= 70u && steps >= 16u && seqGenRandRange(100u) < (uint32_t) (spice - 30u)) {
        uint8_t subIdx = (style == SEQ_GEN_STYLE_PERC)
            ? (uint8_t) (3u + (track % 3u))  // Sub 4..6 reserved for percussive fills
            : (uint8_t) (track % 3u);        // Sub 1..3 for melodic/harmonic flourishes
        populateSubIfEmpty(seq, subIdx, style, root, genScale);
        uint16_t hsLen = 16u; // 4 steps = full 4-step Sub ornament
        uint16_t hsStart = (limitSub >= hsLen) ? (uint16_t) (limitSub - hsLen) : 0u;
        writeHyperstepEvent(buf, hsStart, hsLen, limitSub, subIdx, 0);
    }

    refreshTrackStepActivated(seq, track);
}

// ---------------------------------------------------------------------------
// Diatonic Mutation Engine (Preserves Musical Identity)
// ---------------------------------------------------------------------------
static bool isStepSlotSwappable(const StepSeqValue *buf, uint8_t step, uint16_t limitSub) {
    uint16_t idx = (uint16_t) step * 4u;
    uint16_t uid = buf[idx].unique;
    if (uid == 0u) {
        // Empty start: ensure no partial tail sits inside sub 1..3
        return (buf[idx + 1u].unique == 0u && buf[idx + 2u].unique == 0u && buf[idx + 3u].unique == 0u);
    }
    if (idx > 0u && buf[idx - 1u].unique == uid) {
        return false; // Continuation tail of previous step
    }
    if ((idx + 4u) < limitSub && buf[idx + 4u].unique == uid) {
        return false; // Extends into next step (multi-step tie/chord)
    }
    return true;
}

static void mutateSingleTrack(Sequencer *seq, uint8_t track, uint8_t mutPct, uint8_t spice, bool notesOnly, bool rhythmOnly) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    StepSeqValue *buf = seq->stepGetSequence(track);
    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();

    // Collect active 16th-note step starts
    uint8_t activeSteps[64];
    uint8_t activeCount = 0;
    for (uint8_t s = 0; s < steps; ++s) {
        uint16_t idx = (uint16_t) s * 4u;
        if (buf[idx].values[2] > 0u && buf[idx].values[3] > 0u && buf[idx].values[3] < SEQ_STEP_SUB_BASE) {
            if (idx == 0u || buf[idx].unique != buf[idx - 1u].unique) {
                activeSteps[activeCount++] = s;
            }
        }
    }

    if (activeCount == 0u) {
        // Nothing to mutate -> generate fresh track
        generateSingleTrack(seq, track, seqGen.trackStyle, seqGen.density, spice);
        return;
    }

    // Rhythm-only mode: rotate pattern in-place (0 extra stack) and swap 1-2 steps
    if (rhythmOnly) {
        uint8_t rot = (uint8_t) (1u + seqGenRandRange((steps > 4u) ? 4u : steps));
        for (uint8_t r = 0; r < rot; ++r) {
            StepSeqValue lastStep[4];
            for (uint8_t sub = 0; sub < 4u; ++sub) {
                lastStep[sub] = buf[(steps - 1u) * 4u + sub];
            }
            for (int s = (int) steps - 1; s > 0; --s) {
                for (uint8_t sub = 0; sub < 4u; ++sub) {
                    buf[s * 4 + sub] = buf[(s - 1) * 4 + sub];
                }
            }
            for (uint8_t sub = 0; sub < 4u; ++sub) {
                buf[sub] = lastStep[sub];
            }
        }
        // Optionally flip 1-2 self-contained steps based on mutPct (never split multi-step ties/chords)
        uint8_t flips = (uint8_t) (1u + (mutPct / 25u));
        for (uint8_t f = 0; f < flips; ++f) {
            uint8_t a = (uint8_t) seqGenRandRange(steps);
            uint8_t b = (uint8_t) seqGenRandRange(steps);
            if (a != b && isStepSlotSwappable(buf, a, limitSub) && isStepSlotSwappable(buf, b, limitSub)) {
                for (uint8_t sub = 0; sub < 4u; ++sub) {
                    StepSeqValue sw = buf[a * 4u + sub];
                    buf[a * 4u + sub] = buf[b * 4u + sub];
                    buf[b * 4u + sub] = sw;
                }
            }
        }
        refreshTrackStepActivated(seq, track);
        return;
    }

    // Determine how many events to touch (at least 1, capped for musical stability)
    uint8_t maxEdits = (uint8_t) (((uint16_t) steps * mutPct + 50u) / 100u);
    if (maxEdits < 1u) maxEdits = 1u;
    if (maxEdits > 12u) maxEdits = 12u;

    for (uint8_t e = 0; e < maxEdits; ++e) {
        uint32_t op = notesOnly ? seqGenRandRange(65u) : seqGenRandRange(100u);

        if (op < 45u) {
            // 1. Diatonic pitch shift (+-1 or +-2 scale degrees, rare octave)
            uint8_t s = activeSteps[seqGenRandRange(activeCount)];
            uint16_t idx = (uint16_t) s * 4u;
            uint16_t uid = buf[idx].unique;
            int delta = (seqGenRandRange(2u) == 0u) ? 1 : -1;
            if (seqGenRandRange(100u) < (uint32_t) (25u + spice / 2u)) {
                delta *= 2;
            }
            for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                for (uint8_t n = 0; n < 5u; ++n) {
                    uint8_t p = buf[k].values[3u + n];
                    if (p > 0u && p < SEQ_STEP_SUB_BASE) {
                        buf[k].values[3u + n] = shiftNoteInScale(p, delta, root, scaleType, 24u, 96u);
                    }
                }
            }
        } else if (op < 65u) {
            // 2. Velocity accent / ghost variation
            uint8_t s = activeSteps[seqGenRandRange(activeCount)];
            uint16_t idx = (uint16_t) s * 4u;
            uint16_t uid = buf[idx].unique;
            int v = (int) buf[idx].values[2] + (int) seqGenRandRange(41u) - 20;
            if (v < 35) v = 35;
            if (v > 127) v = 127;
            for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                buf[k].values[2] = (uint8_t) v;
            }
        } else if (op < 80u && activeCount >= 2u) {
            // 3. Swap two self-contained 16th-note step slots (never split multi-step ties/chords)
            uint8_t a = activeSteps[seqGenRandRange(activeCount)];
            uint8_t b = (uint8_t) seqGenRandRange(steps);
            if (a != b && isStepSlotSwappable(buf, a, limitSub) && isStepSlotSwappable(buf, b, limitSub)) {
                for (uint8_t sub = 0; sub < 4u; ++sub) {
                    StepSeqValue sw = buf[a * 4u + sub];
                    buf[a * 4u + sub] = buf[b * 4u + sub];
                    buf[b * 4u + sub] = sw;
                }
            }
        } else {
            // 4. Careful rhythmic flip (add neighbor diatonic note or mute weak step)
            uint8_t s = (uint8_t) seqGenRandRange(steps);
            uint16_t idx = (uint16_t) s * 4u;
            if (buf[idx].values[2] == 0u) {
                // Borrow pitch from an existing active step and shift +-1 degree
                uint8_t refStep = activeSteps[seqGenRandRange(activeCount)];
                uint8_t refPitch = buf[refStep * 4u].values[3];
                if (refPitch > 0u && refPitch < SEQ_STEP_SUB_BASE) {
                    int delta = (seqGenRandRange(2u) == 0u) ? 1 : -1;
                    uint8_t newNote = shiftNoteInScale(refPitch, delta, root, scaleType, 24u, 96u);
                    uint8_t vel = (uint8_t) (60u + seqGenRandRange(45u));
                    writeStepEvent(buf, idx, 3u, limitSub, vel, &newNote, 1u);
                }
            } else if (activeCount > 2u) {
                uint16_t uid = buf[idx].unique;
                for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                    buf[k].full = 0u;
                }
            }
        }
    }

    refreshTrackStepActivated(seq, track);
}

// ---------------------------------------------------------------------------
// Scene Arc Generator & Mutator (SEQ_SCENE_RECIPES)
// ---------------------------------------------------------------------------
static void applySceneArcRecipe(Sequencer *seq, uint8_t recipeIdx, uint8_t spice) {
    if (seq == 0) return;
    uint8_t baseRoot = seq->getScaleRoot();
    bool arpDetached = seq->isArpDetached();

    if (recipeIdx < SEQ_SCENE_RECIPE_COUNT) {
        const SceneArcRecipe &rec = sceneArcRecipes[recipeIdx];
        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            const SceneSlotSpec &sp = rec.slots[sc];
            SeqScene &dst = seqExtra.scenes[sc];
            uint8_t scRoot = (uint8_t) ((baseRoot + 12u + (sp.rootOffset % 12)) % 12u);
            dst.scalePacked = (uint8_t) ((scRoot << 4) | (sp.scaleType & 0x0Fu));
            dst.transpose = sp.trp;
            // Subtle Spice jitter on velocity/swing (+-8% max)
            int vel = (int) sp.velPct;
            if (spice >= 50u) {
                vel += (int) seqGenRandRange(17u) - 8;
                if (vel < 40) vel = 40;
                if (vel > 145) vel = 145;
            }
            dst.velPct = (uint8_t) vel;
            dst.tempoRatio = sp.speedIdx;
            dst.swing = sp.swing;
            dst.muteMask = sp.muteMask;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                dst.roles[t] = sp.roles[t];
            }
            dst.hasArp = arpDetached ? 1u : 0u;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                for (uint8_t p = 0; p < SEQ_SCENE_ARP_PARAMS; ++p) {
                    dst.arp[t][p] = (t < 3u && rec.hasArp != 0u && arpDetached) ? sp.arp[t][p] : 0u;
                }
            }
            dst.valid = 1u;
        }
    } else {
        // Procedural "RandArc": coherent 4-scene harmonic & dynamic arc around baseRoot
        static const uint8_t modalPool[6] = { SC_PMAJ, SC_LYD, SC_DOR, SC_MIX, SC_MIN, SC_PHR };
        static const int8_t trpArcs[4][4] = {
            {  0,  4,  8, -3 }, // Mediants
            {  0,  0,  0,  0 }, // Fixed pedal
            {  0,  5,  7, -2 }, // 4th / 5th lift
            { -12, 0,  3, -12 } // Cathedral
        };
        uint8_t arcPick = (uint8_t) seqGenRandRange(4u);
        uint8_t velCurve[4] = { 72u, 92u, 118u, 58u };
        uint8_t spdCurve[4] = { SPD_X1, SPD_X1, SPD_X1, SPD_D2 };

        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            SeqScene &dst = seqExtra.scenes[sc];
            int8_t trp = trpArcs[arcPick][sc];
            uint8_t scRoot = (uint8_t) ((baseRoot + 24 + trp) % 12);
            uint8_t scType = modalPool[seqGenRandRange(6u)];
            dst.scalePacked = (uint8_t) ((scRoot << 4) | (scType & 0x0Fu));
            dst.transpose = trp;
            dst.velPct = (uint8_t) (velCurve[sc] + seqGenRandRange(15u) - 7u);
            dst.tempoRatio = spdCurve[sc];
            dst.swing = (spice >= 50u) ? (uint8_t) (50u + seqGenRandRange(8u)) : 50u;
            dst.muteMask = (sc == 3u && seqGenRandRange(2u) == 0u) ? 0x01u : 0x00u;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                dst.roles[t] = (sc == 2u && t == 0u) ? CPT_PART_EVEN
                             : ((sc == 2u && t == 1u) ? CPT_PART_ODD : CPT_PART_ALL);
            }
            dst.hasArp = arpDetached ? 1u : 0u;
            memset(dst.arp, 0, sizeof(dst.arp));
            dst.valid = 1u;
        }
    }

    // Enable Bar-quantized scene switching and immediately recall S1
    seq->setSceneSyncMode(2u);
    seq->applyGeneratedScene(0u);
}

static void mutateExistingScenes(Sequencer *seq, uint8_t mutPct) {
    if (seq == 0) return;
    bool anyValid = false;
    for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
        if (seqExtra.scenes[sc].valid != 0u) {
            anyValid = true;
            break;
        }
    }
    if (!anyValid) {
        applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
        return;
    }

    static const uint8_t modalPool[6] = { SC_PMAJ, SC_LYD, SC_DOR, SC_MIX, SC_MIN, SC_PHR };
    for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
        SeqScene &s = seqExtra.scenes[sc];
        if (s.valid == 0u) continue;
        if (seqGenRandRange(100u) >= (uint32_t) (mutPct + 25u)) continue;

        uint8_t op = (uint8_t) seqGenRandRange(3u);
        if (op == 0u) {
            // Shift modal color while keeping root
            uint8_t r = (s.scalePacked >> 4) & 0x0Fu;
            uint8_t newSc = modalPool[seqGenRandRange(6u)];
            s.scalePacked = (uint8_t) ((r << 4) | newSc);
        } else if (op == 1u) {
            // Velocity nuance
            int v = (int) s.velPct + (int) seqGenRandRange(31u) - 15;
            if (v < 45) v = 45;
            if (v > 140) v = 140;
            s.velPct = (uint8_t) v;
        } else {
            // Subtle swing tweak
            int sw = (int) s.swing + (int) seqGenRandRange(7u) - 3;
            if (sw < 50) sw = 50;
            if (sw > 64) sw = 64;
            s.swing = (uint8_t) sw;
        }
    }

    uint8_t active = seq->getActiveScene();
    if (active < SEQ_SCENE_COUNT) {
        seq->applyGeneratedScene(active);
    }
}

// ---------------------------------------------------------------------------
// Public Lifecycle & Parameter Editing
// ---------------------------------------------------------------------------
void seqGenOnEnterMenu(Sequencer *seq, uint8_t currentTrack) {
    ensureInit();
    if (currentTrack < NUMBER_OF_TIMBRES && seqGen.target < NUMBER_OF_TIMBRES) {
        seqGen.target = currentTrack;
    }
    setLastActionMsg("Ready: Gen / Mut", 0);
    if (seq != 0) {
        // Capture initial anchor for tracks that don't have one yet
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if ((seqGen.anchorValidMask & (1u << t)) == 0u && trackHasNotes(seq, t)) {
                saveAnchorTrack(seq, t);
            }
        }
    }
}

void seqGenResetAll() {
    ensureInit();
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        seqGen.evolveMode[t] = SEQ_GEN_EVO_OFF;
        seqGen.evolveBarCounter[t] = 0u;
    }
    seqGen.evolvePendingMask = 0u;
    seqGen.undoValid = 0u;
    seqGen.undoSwapped = 0u;
    seqGen.undoTrackMask = 0u;
    seqGen.anchorValidMask = 0u;
    setLastActionMsg("", 0);
}

static uint8_t getActiveEvolveForTarget() {
    if (seqGen.target < NUMBER_OF_TIMBRES) {
        return seqGen.evolveMode[seqGen.target];
    }
    return seqGen.evolveMode[0];
}

static void setEvolveForTarget(Sequencer *seq, uint8_t mode) {
    if (mode >= SEQ_GEN_EVO_COUNT) mode = SEQ_GEN_EVO_OFF;
    uint8_t startT = (seqGen.target < NUMBER_OF_TIMBRES) ? seqGen.target : 0u;
    uint8_t endT = (seqGen.target < NUMBER_OF_TIMBRES) ? (uint8_t) (seqGen.target + 1u) : NUMBER_OF_TIMBRES;
    for (uint8_t t = startT; t < endT; ++t) {
        seqGen.evolveMode[t] = mode;
        seqGen.evolveMutPct[t] = seqGen.mutPct;
        seqGen.evolveBarCounter[t] = 0u;
        if (mode >= SEQ_GEN_EVO_ORBIT_1B && seq != 0) {
            saveAnchorTrack(seq, t);
        }
    }
}

bool seqGenChangeParam(Sequencer *seq, int encoder, int ticks) {
    ensureInit();
    if (ticks == 0) return false;
    int delta = (ticks > 0) ? 1 : -1;

    switch (encoder) {
        case 0: { // E1: Target
            int next = (int) seqGen.target + delta;
            if (next < 0) next = 0;
            if (next >= SEQ_GEN_TARGET_COUNT) next = SEQ_GEN_TARGET_COUNT - 1;
            if (next == (int) seqGen.target) return false;
            seqGen.target = (uint8_t) next;
            return true;
        }
        case 1: { // E2: Style (Track Style or Scene Arc)
            if (seqGenIsTargetSceneMode()) {
                int next = (int) seqGen.sceneStyle + delta;
                if (next < 0) next = 0;
                if (next >= SEQ_SCENE_STYLE_COUNT) next = SEQ_SCENE_STYLE_COUNT - 1;
                if (next == (int) seqGen.sceneStyle) return false;
                seqGen.sceneStyle = (uint8_t) next;
                return true;
            } else {
                int next = (int) seqGen.trackStyle + delta;
                if (next < 0) next = 0;
                if (next >= SEQ_GEN_TRACK_STYLE_COUNT) next = SEQ_GEN_TRACK_STYLE_COUNT - 1;
                if (next == (int) seqGen.trackStyle) return false;
                seqGen.trackStyle = (uint8_t) next;
                return true;
            }
        }
        case 2: { // E3: Density (10..95%, step 5)
            int next = (int) seqGen.density + delta * 5;
            if (next < 10) next = 10;
            if (next > 95) next = 95;
            if (next == (int) seqGen.density) return false;
            seqGen.density = (uint8_t) next;
            return true;
        }
        case 3: { // E4: Mut% (5..60%, step 5)
            int next = (int) seqGen.mutPct + delta * 5;
            if (next < 5) next = 5;
            if (next > 60) next = 60;
            if (next == (int) seqGen.mutPct) return false;
            seqGen.mutPct = (uint8_t) next;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                seqGen.evolveMutPct[t] = seqGen.mutPct;
            }
            return true;
        }
        case 4: { // E5: Spice (0..100%, step 10)
            int next = (int) seqGen.spice + delta * 10;
            if (next < 0) next = 0;
            if (next > 100) next = 100;
            if (next == (int) seqGen.spice) return false;
            seqGen.spice = (uint8_t) next;
            return true;
        }
        case 5: { // E6: Evolve
            int cur = (int) getActiveEvolveForTarget();
            int next = cur + delta;
            if (next < 0) next = 0;
            if (next >= SEQ_GEN_EVO_COUNT) next = SEQ_GEN_EVO_COUNT - 1;
            if (next == cur) return false;
            setEvolveForTarget(seq, (uint8_t) next);
            return true;
        }
        default:
            return false;
    }
}

// Generates a sparse, register-separated support layer on a secondary track sharing a MIDI channel
// highLayer = true  -> C5..C6 (72..84) singing ornament picked up by UPPER / SOPRANO roles
// highLayer = false -> C2..B2 (36..47) low bass articulation picked up by BASS / LOWER roles
static void generateRoleSupportTrack(Sequencer *seq, uint8_t track, bool highLayer, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();
    uint8_t genScale = (scaleType == 0u) ? (uint8_t) SC_PMAJ : scaleType;

    StepSeqValue *buf = seq->stepGetSequence(track);
    clearTrackSteps(seq, track);

    uint8_t minPitch = highLayer ? 72u : 36u;
    uint8_t maxPitch = highLayer ? 86u : 47u;
    uint8_t scale[32];
    int scLen = buildScaleNotes(root, genScale, minPitch, maxPitch, scale, 32);

    // Sparse Euclidean rhythm (~22..35% density) so it complements rather than crowds the chord master
    uint8_t dens = highLayer ? (uint8_t) (20u + (spice / 6u)) : (uint8_t) (22u + (spice / 8u));
    uint8_t pulses = (uint8_t) (((uint16_t) steps * dens + 50u) / 100u);
    if (pulses < 2u && steps >= 4u) pulses = 2u;
    if (pulses > steps) pulses = steps;
    uint8_t rot = highLayer ? (uint8_t) (1u + seqGenRandRange(3u)) : 0u;
    uint8_t rMask[64];
    buildEuclideanMask(steps, pulses, rot, rMask);

    for (uint8_t s = 0; s < steps; ++s) {
        if (rMask[s] == 0u) continue;
        uint8_t chordDeg = getChordRootDegForStep(s, steps);
        int deg = (int) chordDeg;
        if (highLayer) {
            // Chord 3rd, 5th, or 9th color in high register
            static const int8_t hiOff[4] = { 0, 2, 4, 1 };
            deg += hiOff[seqGenRandRange(4u)];
        } else if ((s & 3u) != 0u) {
            // Bass root or 5th pickup
            deg += (seqGenRandRange(3u) == 0u) ? 4 : 0;
        }
        while (deg < 0) deg += scLen;
        deg %= scLen;
        uint8_t note = scale[deg];
        uint8_t vel = highLayer ? (uint8_t) (62u + seqGenRandRange(28u)) : (uint8_t) (92u + seqGenRandRange(24u));
        uint16_t gateSub = highLayer ? 4u : 3u;
        writeStepEvent(buf, (uint16_t) s * 4u, gateSub, limitSub, vel, &note, 1u);
    }
    refreshTrackStepActivated(seq, track);
}

// Dedicated Drum / Percussion role generator (0=Kick, 1=Snare, 2=HiHat, 3=Perc)
// Automatically sets Harm:Off so percussion stays tuned across Scene transpositions.
static void generateDrumRoleTrack(Sequencer *seq, uint8_t track, uint8_t drumRole, uint8_t density, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    seq->setTrackHarmFollow(track, false);
    seq->setNoteClockDiv(track, 1u);

    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    StepSeqValue *buf = seq->stepGetSequence(track);
    clearTrackSteps(seq, track);

    for (uint8_t s = 0; s < steps; ++s) {
        uint8_t beatPos = s & 15u;
        bool inFill = (steps >= 8u && s >= (uint8_t) (steps - 2u));
        uint8_t note = 48u;
        uint8_t vel = 0u;
        bool doRatchet = false;

        if (drumRole == 0u) {
            // Kick: strong 4-on-the-floor or broken groove + syncopated 16th pickups
            note = 36u;
            if (beatPos == 0u || beatPos == 8u) {
                vel = (uint8_t) (116u + seqGenRandRange(11u));
            } else if ((beatPos == 4u || beatPos == 12u) && density >= 55u) {
                vel = (uint8_t) (108u + seqGenRandRange(14u));
            } else if ((beatPos == 6u || beatPos == 10u || beatPos == 14u) && seqGenRandRange(100u) < (uint32_t) (density / 2u)) {
                vel = (uint8_t) (86u + seqGenRandRange(24u));
            }
        } else if (drumRole == 1u) {
            // Snare / Clap: backbeat 2 & 4 + subtle ghost notes + fill ratchet
            note = 48u;
            if (beatPos == 4u || beatPos == 12u) {
                vel = (uint8_t) (112u + seqGenRandRange(15u));
            } else if ((beatPos == 7u || beatPos == 9u || beatPos == 15u) && density >= 45u && seqGenRandRange(100u) < (uint32_t) (30u + spice / 3u)) {
                vel = (uint8_t) (36u + seqGenRandRange(22u)); // Ghost note
            }
            if (inFill && spice >= 50u && seqGenRandRange(100u) < 45u) {
                vel = (uint8_t) (92u + seqGenRandRange(28u));
                doRatchet = true;
            }
        } else if (drumRole == 2u) {
            // Hi-Hat: 8th or 16th pulse with open/closed accent dynamics + roll ratchets
            note = 60u;
            if ((beatPos & 1u) == 0u) {
                bool offbeat = ((beatPos & 3u) == 2u);
                vel = offbeat ? (uint8_t) (96u + seqGenRandRange(22u)) : (uint8_t) (62u + seqGenRandRange(20u));
            } else if (density >= 50u && seqGenRandRange(100u) < (uint32_t) (density - 10u)) {
                vel = (uint8_t) (42u + seqGenRandRange(28u));
            }
            if (inFill && spice >= 60u && seqGenRandRange(100u) < 50u) {
                vel = (uint8_t) (95u + seqGenRandRange(25u));
                doRatchet = true;
            }
        } else {
            // Perc / Rim / Tom: syncopated Euclidean hits + wide dynamics + rare fill ratchet
            note = (uint8_t) (52u + (seqGenRandRange(3u) * 2u));
            if (((s * 5u) % 16u) < 5u && seqGenRandRange(100u) < (uint32_t) (35u + density / 2u)) {
                vel = (uint8_t) (48u + seqGenRandRange(70u));
                if (inFill && spice >= 60u && seqGenRandRange(100u) < 40u) {
                    doRatchet = true;
                }
            }
        }

        if (vel > 0u) {
            if (doRatchet) {
                writeRatchetEvent(buf, (uint16_t) s * 4u, limitSub, vel, note);
            } else {
                writeStepEvent(buf, (uint16_t) s * 4u, 2u, limitSub, vel, &note, 1u);
            }
        }
    }
    // High Spice (>= 75%) on Snare or Perc: trigger a 4-step percussive Sub fill at end of loop
    if (spice >= 75u && steps >= 16u && (drumRole == 1u || drumRole == 3u) && seqGenRandRange(100u) < 55u) {
        uint8_t subIdx = (drumRole == 1u) ? 3u : 4u; // Sub 4 (Snare fill) or Sub 5 (Perc fill)
        populateSubIfEmpty(seq, subIdx, SEQ_GEN_STYLE_PERC, 0u, 0u);
        uint16_t hsLen = 16u;
        uint16_t hsStart = (limitSub >= hsLen) ? (uint16_t) (limitSub - hsLen) : 0u;
        writeHyperstepEvent(buf, hsStart, hsLen, limitSub, subIdx, 0);
    }
    refreshTrackStepActivated(seq, track);
}

// Orchestrates all active timbres grouped by MIDI channel (shared-channel Voice Roles + solo tracks)
static void orchestrateActiveTracks(Sequencer *seq, bool sceneMode, uint8_t sceneBaseStyle) {
    bool anyActive = false;
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (seq->isTimbreActive(t)) {
            anyActive = true;
            break;
        }
    }

    uint8_t visitedMask = 0u;
    uint8_t soloRoleSlot = 0u;

    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((visitedMask & (1u << t)) != 0u) continue;
        if (anyActive && !seq->isTimbreActive(t)) continue;

        uint8_t ch = seq->getTimbreMidiChannel(t);
        uint8_t members[NUMBER_OF_TIMBRES];
        uint8_t groupSize = 0u;
        members[groupSize++] = t;
        visitedMask |= (uint8_t) (1u << t);

        // Group all active timbres sharing the same non-Omni MIDI channel (ch > 0)
        if (ch > 0u) {
            for (uint8_t other = (uint8_t) (t + 1u); other < NUMBER_OF_TIMBRES; ++other) {
                if ((visitedMask & (1u << other)) != 0u) continue;
                if (anyActive && !seq->isTimbreActive(other)) continue;
                if (seq->getTimbreMidiChannel(other) == ch) {
                    members[groupSize++] = other;
                    visitedMask |= (uint8_t) (1u << other);
                }
            }
        }

        if (groupSize >= 2u) {
            // Shared MIDI channel group: assign complementary Voice Roles & smart layer distribution
            bool useEvenOdd = (!sceneMode && groupSize == 2u && seqGen.spice >= 50u
                               && (seqGen.trackStyle == SEQ_GEN_STYLE_ARP || seqGen.trackStyle == SEQ_GEN_STYLE_AIRY));
            if (groupSize == 2u) {
                seq->setTimbreVoiceRole(members[0], useEvenOdd ? CPT_PART_EVEN : CPT_PART_LOWER);
                seq->setTimbreVoiceRole(members[1], useEvenOdd ? CPT_PART_ODD : CPT_PART_UPPER);
            } else if (groupSize == 3u) {
                seq->setTimbreVoiceRole(members[0], CPT_PART_BASS);
                seq->setTimbreVoiceRole(members[1], CPT_PART_INNER);
                seq->setTimbreVoiceRole(members[2], CPT_PART_SOPRANO);
            } else {
                for (uint8_t m = 0; m < groupSize; ++m) {
                    seq->setTimbreVoiceRole(members[m], CPT_PART_DIVISI);
                }
            }

            // Master track drives the polyphonic harmony (Chord or Airy) with slow harmonic NDiv
            uint8_t masterStyle = sceneMode
                ? sceneBaseStyle
                : ((seqGen.trackStyle == SEQ_GEN_STYLE_AUTO || seqGen.trackStyle == SEQ_GEN_STYLE_BASS)
                    ? (uint8_t) SEQ_GEN_STYLE_CHORD : seqGen.trackStyle);
            applyMusicalClockDiv(seq, members[0], masterStyle, true);
            generateSingleTrack(seq, members[0], masterStyle, seqGen.density, seqGen.spice);
            saveAnchorTrack(seq, members[0]);

            // Clear secondary tracks of the group first to avoid accidental collisions
            for (uint8_t m = 1u; m < groupSize; ++m) {
                clearTrackSteps(seq, members[m]);
                refreshTrackStepActivated(seq, members[m]);
            }

            // Discernment: add register-separated support layers only when useful to UPPER/SOPRANO or BASS roles
            if (!useEvenOdd && groupSize <= 3u && seqGen.spice >= 30u) {
                // High C5..C6 ornament layer on members[1] at /2 -> floats above slow chords
                seq->setNoteClockDiv(members[1], 2u);
                generateRoleSupportTrack(seq, members[1], true, seqGen.spice);
                saveAnchorTrack(seq, members[1]);
                if (groupSize == 3u && seqGen.spice >= 60u) {
                    // Low C2..B2 bass articulation on members[2] at /1 -> rhythmic anchor under chords
                    seq->setNoteClockDiv(members[2], 1u);
                    generateRoleSupportTrack(seq, members[2], false, seqGen.spice);
                    saveAnchorTrack(seq, members[2]);
                }
            }
        } else {
            // Dedicated MIDI channel (or Omni): solo track with its own role on the shared chord progression
            uint8_t st;
            if (sceneMode) {
                if (sceneBaseStyle == SEQ_GEN_STYLE_CHORD) {
                    st = (soloRoleSlot == 0u) ? SEQ_GEN_STYLE_CHORD
                       : ((soloRoleSlot == 1u) ? SEQ_GEN_STYLE_BASS : SEQ_GEN_STYLE_ARP);
                } else {
                    st = (soloRoleSlot == 0u) ? SEQ_GEN_STYLE_AIRY
                       : ((soloRoleSlot == 1u) ? SEQ_GEN_STYLE_CHORD : SEQ_GEN_STYLE_ARP);
                }
            } else {
                st = (seqGen.trackStyle == SEQ_GEN_STYLE_AUTO) ? resolveAutoStyle(soloRoleSlot) : seqGen.trackStyle;
            }
            if (!sceneMode || soloRoleSlot < 3u) {
                applyMusicalClockDiv(seq, t, st, true);
                generateSingleTrack(seq, t, st, seqGen.density, seqGen.spice);
                saveAnchorTrack(seq, t);
            }
            soloRoleSlot++;
        }
    }
}

// ---------------------------------------------------------------------------
// Button Actions (B1..B5)
// ---------------------------------------------------------------------------
void seqGenActionGen(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;

    // Generate a fresh Markov harmonic progression
    buildMarkovProgression(seqGen.activeProg);

    if (seqGen.target < NUMBER_OF_TIMBRES) {
        uint8_t t = seqGen.target;
        saveUndoTracks(seq, (uint8_t) (1u << t));
        // Cycle harmonic & counterpoint engines naturally for single-track variety
        seqGen.activeHarmEngine = (seqGen.trackStyle == SEQ_GEN_STYLE_AIRY) ? (uint8_t) HARM_QUARTAL
            : ((seqGen.trackStyle == SEQ_GEN_STYLE_CHORD) ? (uint8_t) seqGenRandRange(3u) : (uint8_t) HARM_MARKOV);
        seqGen.activeCpMode = (seqGen.trackStyle == SEQ_GEN_STYLE_LEAD || seqGen.trackStyle == SEQ_GEN_STYLE_AIRY)
            ? (uint8_t) (1u + seqGenRandRange(3u)) : (uint8_t) CP_CLOSE;
        seqGen.activePolyMode = POLY_STANDARD;
        applyMusicalClockDiv(seq, t, seqGen.trackStyle, false);
        generateSingleTrack(seq, t, seqGen.trackStyle, seqGen.density, seqGen.spice);
        saveAnchorTrack(seq, t);
        static const char* const harmLabels[3] = { "Markov", "Tonnetz", "Quartal" };
        setLastActionMsg("Gen: ", harmLabels[seqGen.activeHarmEngine % 3u]);
    } else if (seqGen.target == SEQ_GEN_TARGET_ALL6) {
        saveUndoTracks(seq, 0x3Fu);
        seqGen.activeHarmEngine = (uint8_t) seqGenRandRange(3u);
        seqGen.activeCpMode = CP_CONTRARY;
        seqGen.activePolyMode = POLY_STANDARD;
        orchestrateActiveTracks(seq, false, SEQ_GEN_STYLE_CHORD);
        static const char* const harmLabels[3] = { "Markov", "Tonnetz", "Quartal" };
        setLastActionMsg("All: ", harmLabels[seqGen.activeHarmEngine % 3u]);
    } else if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGen.undoValid = 0u;
        saveUndoScenes();
        applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
        setLastActionMsg("S1-S4: ", seqGenGetStyleLabel());
    } else { // SEQ_GEN_TARGET_ALL_AND_SCENES
        saveUndoTracks(seq, 0x3Fu);
        saveUndoScenes();
        uint8_t baseStyle = SEQ_GEN_STYLE_CHORD;
        if (seqGen.sceneStyle < SEQ_SCENE_RECIPE_COUNT) {
            const SceneArcRecipe &rec = sceneArcRecipes[seqGen.sceneStyle];
            baseStyle = rec.baseStyle;
            seqGen.activeHarmEngine = rec.harmonicEngine;
            seqGen.activeCpMode = rec.counterpointMode;
            seqGen.activePolyMode = rec.polyMode;
        } else {
            seqGen.activeHarmEngine = (uint8_t) seqGenRandRange(3u);
            seqGen.activeCpMode = (uint8_t) seqGenRandRange(4u);
            seqGen.activePolyMode = POLY_STANDARD;
        }
        // In Groove mode, build a dedicated Kick / Snare / Hat / Perc kit (+ Bass/Chord on tracks 5..6)
        if (seqGen.activePolyMode == POLY_GROOVE) {
            uint8_t drumSlot = 0u;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                if (!seq->isTimbreActive(t) && drumSlot > 0u) continue;
                if (drumSlot < 4u) {
                    generateDrumRoleTrack(seq, t, drumSlot, seqGen.density, seqGen.spice);
                } else {
                    uint8_t st = (drumSlot == 4u) ? SEQ_GEN_STYLE_BASS : SEQ_GEN_STYLE_CHORD;
                    seq->setTrackHarmFollow(t, true);
                    applyMusicalClockDiv(seq, t, st, true);
                    generateSingleTrack(seq, t, st, seqGen.density, seqGen.spice);
                }
                saveAnchorTrack(seq, t);
                drumSlot++;
            }
            applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
            setLastActionMsg("Kit: ", seqGenGetStyleLabel());
            return;
        }
        // In EnoPoly mode, assign coprime prime loop lengths (7/11/13/15/9/17) & staggered NDivs
        if (seqGen.activePolyMode == POLY_ENO) {
            static const uint8_t enoSteps[NUMBER_OF_TIMBRES] = { 12u, 7u, 11u, 13u, 15u, 9u };
            static const uint8_t enoDivs[NUMBER_OF_TIMBRES]  = {  4u, 2u,  3u,  2u,  5u, 3u };
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                seq->setNoteSteps(t, enoSteps[t]);
                seq->setNoteClockDiv(t, enoDivs[t]);
            }
        }
        orchestrateActiveTracks(seq, true, baseStyle);
        applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
        setLastActionMsg("Full: ", seqGenGetStyleLabel());
    }
}

void seqGenActionMutate(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;

    if (seqGen.target < NUMBER_OF_TIMBRES) {
        uint8_t t = seqGen.target;
        saveUndoTracks(seq, (uint8_t) (1u << t));
        mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, false);
        setLastActionMsg("Mutated track", 0);
    } else if (seqGen.target == SEQ_GEN_TARGET_ALL6) {
        saveUndoTracks(seq, 0x3Fu);
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if (trackHasNotes(seq, t)) {
                mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, false);
            }
        }
        setLastActionMsg("Mutated tracks", 0);
    } else if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGen.undoValid = 0u;
        saveUndoScenes();
        mutateExistingScenes(seq, seqGen.mutPct);
        setLastActionMsg("Mutated S1-S4", 0);
    } else { // All+Scn
        saveUndoTracks(seq, 0x3Fu);
        saveUndoScenes();
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if (trackHasNotes(seq, t)) {
                mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, false);
            }
        }
        mutateExistingScenes(seq, seqGen.mutPct);
        setLastActionMsg("Mutated All+Scn", 0);
    }
}

void seqGenActionNotes(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGenActionMutate(seq);
        return;
    }
    uint8_t mask = (seqGen.target < NUMBER_OF_TIMBRES) ? (uint8_t) (1u << seqGen.target) : 0x3Fu;
    saveUndoTracks(seq, mask);
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((mask & (1u << t)) != 0u && trackHasNotes(seq, t)) {
            mutateSingleTrack(seq, t, (uint8_t) (seqGen.mutPct + 15u), seqGen.spice, true, false);
        }
    }
    setLastActionMsg("Notes varied", 0);
}

void seqGenActionRhythm(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGenActionMutate(seq);
        return;
    }
    uint8_t mask = (seqGen.target < NUMBER_OF_TIMBRES) ? (uint8_t) (1u << seqGen.target) : 0x3Fu;
    saveUndoTracks(seq, mask);
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((mask & (1u << t)) != 0u && trackHasNotes(seq, t)) {
            mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, true);
        }
    }
    setLastActionMsg("Rhythm shifted", 0);
}

void seqGenActionUndo(Sequencer *seq) {
    ensureInit();
    if (seq == 0 || seqGen.undoValid == 0u) return;

    if ((seqGen.undoValid & 1u) != 0u) {
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if ((seqGen.undoTrackMask & (1u << t)) != 0u) {
                StepSeqValue *cur = seq->stepGetSequence(t);
                for (uint16_t i = 0; i < 256u; ++i) {
                    StepSeqValue tmp = cur[i];
                    cur[i] = seqGen.undoSteps[t][i];
                    seqGen.undoSteps[t][i] = tmp;
                }
                uint8_t curDiv = seq->getNoteClockDiv(t);
                seq->setNoteClockDiv(t, seqGen.undoNoteDiv[t]);
                seqGen.undoNoteDiv[t] = curDiv;
                uint8_t curSteps = seq->getNoteSteps(t);
                if (seqGen.undoNoteSteps[t] >= 1u && seqGen.undoNoteSteps[t] <= 64u) {
                    seq->setNoteSteps(t, seqGen.undoNoteSteps[t]);
                }
                seqGen.undoNoteSteps[t] = curSteps;
                uint8_t curHarm = seq->isTrackHarmFollow(t) ? 1u : 0u;
                seq->setTrackHarmFollow(t, seqGen.undoHarmFollow[t] != 0u);
                seqGen.undoHarmFollow[t] = curHarm;
                refreshTrackStepActivated(seq, t);
            }
        }
    }
    if ((seqGen.undoValid & 2u) != 0u) {
        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            SeqScene tmp = seqExtra.scenes[sc];
            seqExtra.scenes[sc] = seqGen.undoScenes[sc];
            seqGen.undoScenes[sc] = tmp;
        }
        uint8_t active = seq->getActiveScene();
        if (active < SEQ_SCENE_COUNT && seqExtra.scenes[active].valid != 0u) {
            seq->applyGeneratedScene(active);
        }
    }
    seqGen.undoSwapped ^= 1u;
    setLastActionMsg(seqGen.undoSwapped ? "Orig restored" : "Re-applied", 0);
}

// ---------------------------------------------------------------------------
// Auto-Evolve Hooks (ISR-safe trigger -> Main Loop Execution)
// ---------------------------------------------------------------------------
void seqGenNotifyTrackLoopWrap(uint8_t track) {
    if (!seqGenInitialized || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    uint8_t mode = seqGen.evolveMode[track];
    if (mode == SEQ_GEN_EVO_OFF || mode >= SEQ_GEN_EVO_COUNT) {
        return;
    }
    uint8_t cadence = evolveCadenceBars[mode];
    if (cadence == 0u) {
        return;
    }
    seqGen.evolveBarCounter[track]++;
    if (seqGen.evolveBarCounter[track] >= cadence) {
        seqGen.evolveBarCounter[track] = 0u;
        seqGen.evolvePendingMask |= (uint8_t) (1u << track);
    }
}

bool seqGenProcessPendingEvolutions(Sequencer *seq) {
    if (!seqGenInitialized || seq == 0) {
        return false;
    }
    uint8_t mask = seqGen.evolvePendingMask;
    if (mask == 0u) {
        return false;
    }
    seqGen.evolvePendingMask = 0u;
    bool mutatedAny = false;

    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((mask & (1u << t)) == 0u) continue;
        uint8_t mode = seqGen.evolveMode[t];
        if (mode == SEQ_GEN_EVO_OFF) continue;

        if (mode >= SEQ_GEN_EVO_ORBIT_1B) {
            // Orbit mode: restore anchor before applying fresh micro-mutation
            if ((seqGen.anchorValidMask & (1u << t)) != 0u) {
                memcpy(seq->stepGetSequence(t), seqGen.anchorSteps[t], sizeof(StepSeqValue) * 256u);
            } else if (trackHasNotes(seq, t)) {
                saveAnchorTrack(seq, t);
            }
        }
        if (trackHasNotes(seq, t)) {
            mutateSingleTrack(seq, t, seqGen.evolveMutPct[t], seqGen.spice, false, false);
            mutatedAny = true;
        }
    }
    return mutatedAny;
}

// ---------------------------------------------------------------------------
// UI Query Helpers
// ---------------------------------------------------------------------------
uint8_t seqGenGetTarget() {
    ensureInit();
    return seqGen.target;
}

bool seqGenIsTargetSceneMode() {
    ensureInit();
    return (seqGen.target == SEQ_GEN_TARGET_SCENES || seqGen.target == SEQ_GEN_TARGET_ALL_AND_SCENES);
}

const char* seqGenGetTargetLabel(char *buf) {
    ensureInit();
    if (seqGen.target < NUMBER_OF_TIMBRES) {
        buf[0] = 'T';
        buf[1] = 'r';
        buf[2] = 'k';
        buf[3] = ' ';
        buf[4] = (char) ('1' + seqGen.target);
        buf[5] = '\0';
        return buf;
    }
    if (seqGen.target == SEQ_GEN_TARGET_ALL6) return "All 6";
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) return "Scenes";
    return "All+Scn";
}

const char* seqGenGetStyleLabel() {
    ensureInit();
    if (seqGenIsTargetSceneMode()) {
        if (seqGen.sceneStyle < SEQ_SCENE_RECIPE_COUNT) {
            return sceneArcRecipes[seqGen.sceneStyle].name;
        }
        return "RandArc";
    }
    uint8_t st = seqGen.trackStyle;
    if (st >= SEQ_GEN_TRACK_STYLE_COUNT) {
        st = SEQ_GEN_STYLE_AUTO;
        seqGen.trackStyle = st;
    }
    return trackStyleLabels[st];
}

uint8_t seqGenGetDensity() {
    ensureInit();
    return seqGen.density;
}

uint8_t seqGenGetMutPct() {
    ensureInit();
    return seqGen.mutPct;
}

uint8_t seqGenGetSpice() {
    ensureInit();
    return seqGen.spice;
}

const char* seqGenGetEvolveLabel() {
    ensureInit();
    uint8_t mode = getActiveEvolveForTarget();
    return (mode < SEQ_GEN_EVO_COUNT) ? evolveLabels[mode] : "Off";
}

bool seqGenTargetHasData(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return false;
    if (seqGen.target < NUMBER_OF_TIMBRES) {
        return trackHasNotes(seq, seqGen.target);
    }
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            if (seq->isSceneValid(sc)) return true;
        }
        return false;
    }
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (trackHasNotes(seq, t)) return true;
    }
    return false;
}

bool seqGenCanUndo() {
    ensureInit();
    return (seqGen.undoValid != 0u);
}

bool seqGenIsUndoSwapped() {
    ensureInit();
    return (seqGen.undoSwapped != 0u);
}

bool seqGenIsTargetScenesOnly() {
    ensureInit();
    return (seqGen.target == SEQ_GEN_TARGET_SCENES);
}

bool seqGenIsAnyEvolveActive() {
    if (!seqGenInitialized) return false;
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (seqGen.evolveMode[t] != SEQ_GEN_EVO_OFF) return true;
    }
    return false;
}

const char* seqGenGetStatusBadge(Sequencer *seq) {
    ensureInit();
    if (getActiveEvolveForTarget() != SEQ_GEN_EVO_OFF) {
        return "EVO!";
    }
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        return seqGenTargetHasData(seq) ? "SCNS" : "EMPTY";
    }
    return seqGenTargetHasData(seq) ? "DATA" : "EMPTY";
}

const char* seqGenGetLastActionMsg() {
    ensureInit();
    return seqGen.lastActionMsg;
}

void seqGenGetScaleLabel(Sequencer *seq, char *buf) {
    if (seq == 0) {
        buf[0] = '\0';
        return;
    }
    uint8_t r = seq->getScaleRoot() % 12u;
    uint8_t st = seq->getScaleType();
    if (st >= SEQ_SCALE_COUNT) st = 0u;
    const char *rn = genRootNames[r];
    const char *sn = genScaleNames[st];
    int i = 0;
    while (rn[i] != '\0' && i < 3) {
        buf[i] = rn[i];
        ++i;
    }
    buf[i++] = ' ';
    int j = 0;
    while (sn[j] != '\0' && i < 8) {
        buf[i++] = sn[j++];
    }
    buf[i] = '\0';
}

void seqGenGetPreviewStep(Sequencer *seq, uint8_t stepIdx, uint8_t &velOut, bool &isChordOut) {
    velOut = 0u;
    isChordOut = false;
    if (seq == 0 || stepIdx >= 16u) return;
    uint8_t t = (seqGen.target < NUMBER_OF_TIMBRES) ? seqGen.target : 0u;
    if (seqGen.target >= NUMBER_OF_TIMBRES) {
        // Preview the first active track that has notes (or track 0)
        for (uint8_t k = 0; k < NUMBER_OF_TIMBRES; ++k) {
            if (trackHasNotes(seq, k)) {
                t = k;
                break;
            }
        }
    }
    StepSeqValue *buf = seq->stepGetSequence(t);
    uint16_t idx = (uint16_t) stepIdx * 4u;
    uint8_t v3 = buf[idx].values[3];
    if (v3 >= SEQ_STEP_SUB_BASE && v3 < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT)) {
        velOut = 112u;
        isChordOut = true;
        return;
    }
    velOut = buf[idx].values[2];
    isChordOut = (buf[idx].values[4] > 0u);
}
