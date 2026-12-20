/*
 * SequencerGeneratorRecipes.h — Flash-only tables & declarative Scene Arc Recipes
 * for SequencerGenerator (0 bytes RAM).
 *
 * To add a new Scene Arc archetype, simply append one entry to sceneArcRecipes[].
 */
#ifndef MIDI_SEQUENCER_GENERATOR_RECIPES_H_
#define MIDI_SEQUENCER_GENERATOR_RECIPES_H_

#include <stdint.h>
#include "SequencerGenerator.h"
#include "SequencerInternal.h"

// Scale indices for declarative recipes (masks defined once in seqScaleMasks[] / SequencerStep.cpp)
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
    HARM_MARKOV   = 0, // Functional diatonic Markov chain (7x7 transition matrix)
    HARM_TONNETZ  = 1, // Neo-Riemannian P / L / R minimal-motion chord transformations
    HARM_QUARTAL  = 2, // Quartal / quintal open voicings (Debussy / FM ambient)
    HARM_JAZZ     = 3, // Rootless Bill Evans / ii-V-I / tritone-sub jazz voicings
    HARM_MESSIAEN = 4  // Messiaen Mode 2 octatonic / symmetric contemporary polychords
};

enum {
    CP_CLOSE    = 0, // Standard smooth voice-leading
    CP_CONTRARY = 1, // Contrary-motion counterpoint (melody opposes bass contour)
    CP_MIRROR   = 2, // Diatonic mirror / negative-harmony inversion on answer/B phrase
    CP_LSYSTEM  = 3, // Fibonacci L-System self-similar fractal phrasing
    CP_SERIAL   = 4  // Webern / 12-tone pointillist Klangfarbenmelodie + retrograde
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
    uint8_t       polyMode;         // POLY_STANDARD / POLY_ENO / POLY_GROOVE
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
    },
    // 12. Jazz251 — Bill Evans rootless ii-V-I & tritone-sub standard arc
    {
        "Jazz251", SEQ_GEN_STYLE_CHORD, 0, HARM_JAZZ, CP_CONTRARY, POLY_STANDARD,
        {
            {  0, SC_DOR,    0,  80, SPD_X1, 62, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  5, SC_MIX,    0,  94, SPD_X1, 63, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_MAJ,    0, 108, SPD_X1, 64, 0x00,
               { CPT_PART_LOWER, CPT_PART_UPPER, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  9, SC_HMIN,   0,  72, SPD_X1, 62, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_FALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 13. ModJazz — Miles Davis "So What" modal quartal jazz (+1 semitone shift)
    {
        "ModJazz", SEQ_GEN_STYLE_CHORD, 0, HARM_QUARTAL, CP_MIRROR, POLY_STANDARD,
        {
            {  0, SC_DOR,    0,  78, SPD_X1, 60, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  1, SC_DOR,    1,  94, SPD_X1, 62, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_DOR,    0, 108, SPD_X1, 63, 0x00,
               { CPT_PART_LOWER, CPT_PART_UPPER, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            { 10, SC_LYD,   -2,  66, SPD_D2, 60, 0x00,
               { CPT_PART_BASS, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 14. Messiaen — Mode 2 octatonic symmetry (minor-3rd rotations: 0 / +3 / +6 / +9)
    {
        "Messiaen", SEQ_GEN_STYLE_AIRY, 0, HARM_MESSIAEN, CP_MIRROR, POLY_STANDARD,
        {
            {  0, SC_CHROM,  0,  72, SPD_D2, 50, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_SOPRANO, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  3, SC_CHROM,  3,  92, SPD_X1, 50, 0x00,
               { CPT_PART_LOWER, CPT_PART_UPPER, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  6, SC_CHROM,  6, 114, SPD_X1, 50, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  9, SC_CHROM, -3,  58, SPD_D2, 50, 0x00,
               { CPT_PART_BASS, CPT_PART_INNER, CPT_PART_FALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 15. Webern — 12-tone pointillism & Klangfarbenmelodie (note-by-note timbre travel)
    {
        "Webern", SEQ_GEN_STYLE_AIRY, 0, HARM_MESSIAEN, CP_SERIAL, POLY_ENO,
        {
            {  0, SC_CHROM,  0,  58, SPD_X1, 50, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_CHROM,  0, 118, SPD_X1, 50, 0x00,
               { CPT_PART_RISE, CPT_PART_FALL, CPT_PART_DIVISI, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  6, SC_CHROM,  6,  70, SPD_D2, 50, 0x00,
               { CPT_PART_DIVISI, CPT_PART_DIVISI, CPT_PART_DIVISI, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_CHROM,  0, 128, SPD_X1, 50, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } }
        }
    },
    // 16. Ligeti — Micropolyphony / Atmospheres (6 coprime prime-length canons)
    {
        "Ligeti", SEQ_GEN_STYLE_AIRY, 0, HARM_MESSIAEN, CP_LSYSTEM, POLY_ENO,
        {
            {  0, SC_CHROM,  0,  62, SPD_D2, 50, 0x00,
               { CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  1, SC_CHROM,  1,  88, SPD_X1, 50, 0x00,
               { CPT_PART_LOWER, CPT_PART_INNER, CPT_PART_UPPER, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  2, SC_CHROM,  2, 116, SPD_X2, 50, 0x00,
               { CPT_PART_EVEN, CPT_PART_ODD, CPT_PART_RISE, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
               { ARP_OFF(), ARP_OFF(), ARP_OFF() } },
            {  0, SC_CHROM,  0,  54, SPD_D2, 50, 0x00,
               { CPT_PART_BASS, CPT_PART_ALL, CPT_PART_FALL, CPT_PART_ALL, CPT_PART_ALL, CPT_PART_ALL },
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

// Messiaen Mode 2 (octatonic half-whole: 0,1,3,4,6,7,9,10) in Flash
static const uint8_t messiaenMode2[8] = { 0u, 1u, 3u, 4u, 6u, 7u, 9u, 10u };

// Webern-inspired all-interval 12-tone row (rich in M7 / m9 / tritone leaps) in Flash
static const uint8_t serialRow[12] = { 0u, 11u, 3u, 2u, 6u, 5u, 9u, 8u, 1u, 4u, 7u, 10u };

// Jazz 4-chord progressions: { rootSemitoneOffset, chordType (0=min9, 1=dom13, 2=maj9, 3=min7b5) }
struct JazzChordSpec {
    uint8_t rootOff;
    uint8_t quality;
};

static const JazzChordSpec jazzProgs[4][4] = {
    { { 2u, 0u }, { 7u, 1u }, { 0u, 2u }, { 9u, 0u } }, // ii9 - V13 - Imaj9 - vi9
    { { 2u, 0u }, { 1u, 1u }, { 0u, 2u }, { 9u, 1u } }, // ii9 - bII13 (tritone sub) - Imaj9 - VI13
    { { 0u, 2u }, { 9u, 0u }, { 2u, 0u }, { 7u, 1u } }, // Imaj9 - vi9 - ii9 - V13 (turnaround)
    { { 2u, 3u }, { 7u, 1u }, { 4u, 0u }, { 9u, 1u } }  // ii7b5 - V13 - iii9 - VI13 (minor/passing)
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

static const char* const evolveLabels[SEQ_EVO_COUNT] = {
    "Off", "Drft1", "Drft2", "Drft4", "Drft8", "Orbt1", "Orbt2", "Orbt4", "Orbt8"
};

#endif /* MIDI_SEQUENCER_GENERATOR_RECIPES_H_ */
