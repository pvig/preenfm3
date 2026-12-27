#!/usr/bin/env python3
"""
Generate EFM_KITS.BNK — 128 radically contrasted Liquid FM Drumkit presets
for preenfm3-Evo ("EFM1" 136-byte EfmParams format).

Binary layout matches firmware/Src/filesystem/EngineStorage.cpp:
  - 128 slots x 1024 bytes (131,072 bytes total)
  - [0..136)     EfmParams (8 x 14 B voice params + 17 B global + 7 B reserved)
  - [136..152)   Preset name (12 chars + NUL, padded to 16 B)
  - [152..248)   EngineSharedPrefix (Arp/FX1/FX2 off + presetName)
  - [1019..1023) EFM_PRESET_MAGIC = 0x45464D31 ("EFM1", little-endian)
"""
import random
import struct
import sys

ALIGNED_PATCH_SIZE = 1024
EFM_PRESET_MAGIC = 0x45464D31  # "EFM1"

MODE_POLY = 0
MODE_TIGHT = 1
MODE_LIQUID = 2

ALGO_SINFM = 0
ALGO_HOLLOW = 1
ALGO_RING = 2
ALGO_FOLDFM = 3

DEST_PITCH = 0
DEST_RATIO = 1
DEST_FM = 2
DEST_CUTOFF = 3
DEST_ALL = 4

SHAPE_SIN = 0
SHAPE_TRI = 1
SHAPE_DRIFT = 2
SHAPE_SAW = 3
SHAPE_SH = 4

# Harmonic Ratio magnetic detent centers in kRatioLut[128]:
#   0->0.25, 22->0.50, 35->0.75, 44->1.00, 57->1.50, 66->2.00,
#   79->3.00, 88->4.00, 95->5.00, 101->6.00, 110->8.00, 117->10.0, 123->12.0, 127->14.0
HARMONIC_BD_RATIOS = [22, 35, 44, 44, 57, 66]


def clamp(v, lo=0, hi=127):
    return max(lo, min(hi, int(round(v))))


def V(pitch, ratio, fm, dec, fm_dec, algo, swp, swp_tm, gl, col, brst, tone, pan, lvl):
    return [
        clamp(pitch), clamp(ratio), clamp(fm), clamp(dec),
        clamp(fm_dec), clamp(algo, 0, 3), clamp(swp), clamp(swp_tm),
        clamp(gl), clamp(col), clamp(brst), clamp(tone), clamp(pan), clamp(lvl),
    ]


def pack_efm_slot(name, voices, kit_glide, play_mode, fold, decim,
                  cutoff, reso, bd_prot, lfo_rate, lfo_depth, lfo_dest, lfo_shape,
                  drift_amt, slew, kit_level, preset_id,
                  noise_morph, metal_tune):
    slot = bytearray(ALIGNED_PATCH_SIZE)

    pos = 0
    for v in voices:
        assert len(v) == 14
        for b in v:
            slot[pos] = clamp(b)
            pos += 1
    assert pos == 112

    glob = [
        clamp(kit_glide),
        clamp(play_mode, 0, 2),
        clamp(fold),
        clamp(decim),
        clamp(cutoff),
        clamp(reso),
        clamp(bd_prot),
        clamp(lfo_rate),
        clamp(lfo_depth),
        clamp(lfo_dest, 0, 4),
        clamp(lfo_shape, 0, 4),
        clamp(drift_amt),
        clamp(slew),
        clamp(kit_level),
        clamp(preset_id, 0, 3),
        clamp(noise_morph),
        clamp(metal_tune),
        0, 0, 0, 0, 0, 0, 0,
    ]
    for b in glob:
        slot[pos] = b
        pos += 1
    assert pos == 136

    name_bytes = name.encode("ascii", errors="ignore")[:12]
    slot[136:136 + len(name_bytes)] = name_bytes
    slot[136 + 12] = 0

    struct.pack_into("<I", slot, ALIGNED_PATCH_SIZE - 5, EFM_PRESET_MAGIC)
    return bytes(slot)


# 10 radically distinct voice kit archetypes (BD, SD, RS, LT, HT, CH, OH, CY)
# Voice tuple: (pitch, ratio, fm, dec, fm_dec, algo, swp, swp_tm, gl, col, brst, tone, pan, lvl)
ARCHETYPES = {
    # Crisp snappy transient FM (tiny FMDec -> pure woody body, warm BD tone + bright perc)
    "buchla_wood": [
        V(52, 44, 102, 66, 12, ALGO_FOLDFM, 102, 26, 20, 14,  0, 42, 64, 124),
        V(70, 74, 106, 40, 10, ALGO_HOLLOW,  74, 18, 28, 28, 22, 76, 60, 114),
        V(86, 88, 112, 26,  6, ALGO_HOLLOW,  64, 12, 34, 18, 42, 92, 78, 112),
        V(58, 66, 100, 64, 14, ALGO_FOLDFM,  82, 34, 60, 20,  0, 48, 40, 116),
        V(76, 72, 104, 50, 12, ALGO_FOLDFM,  44, 30, 64, 22,  0, 68, 88, 114),
        V(82, 98,  88, 16,  8, ALGO_RING,    64, 10, 16, 48,  0,106, 50,  96),
        V(76, 102, 94, 52, 24, ALGO_RING,    58, 26, 24, 58,  0, 98, 78,  98),
        V(68, 110,106, 82, 74, ALGO_RING,    52, 48, 34, 78,  0, 90, 64,  94),
    ],
    # Fluid Autechre poly kit with anchored harmonic BD (ratio=44 -> 1.00*) & inharmonic ring hats
    "autechre_liq": [
        V(56, 44, 76, 72, 26, ALGO_SINFM,  104, 42, 36, 32,  0, 48, 64, 122),
        V(66, 63, 82, 52, 36, ALGO_HOLLOW,  84, 32, 64, 80,  0, 74, 58, 110),
        V(74, 81, 90, 38, 24, ALGO_RING,    32, 28, 78, 66, 36, 88, 80, 106),
        V(58, 57, 78, 70, 34, ALGO_FOLDFM,  90, 58, 94, 38,  0, 44, 44, 114),
        V(72, 66, 82, 58, 30, ALGO_FOLDFM,  26, 50, 98, 42,  0, 70, 84, 110),
        V(68, 91, 92, 22, 50, ALGO_RING,    64, 18, 34, 88,  0, 98, 50,  94),
        V(64, 93, 96, 64, 72, ALGO_RING,    52, 44, 48, 94,  0, 92, 76,  96),
        V(58,103,104, 88, 94, ALGO_RING,    40, 68, 70,102,  0, 86, 64,  92),
    ],
    # Ultra-minimalist micro-clicks: deep sub sine BD (tone=32) + razor-sharp surgical ticks (tone=118)
    "micro_click": [
        V(38, 44, 88, 78,  4, ALGO_SINFM,  116, 18,  8,  6,  0, 30, 64, 126),
        V(84, 97, 94, 18,  4, ALGO_RING,    64,  8, 12, 92,  0,114, 62, 106),
        V(98,113,108, 12,  3, ALGO_RING,    64,  6, 14, 76, 52,120, 76, 104),
        V(46, 44, 76, 54,  6, ALGO_SINFM,   92, 22, 36, 10,  0, 38, 46, 116),
        V(92, 88, 86, 20,  5, ALGO_HOLLOW,  48, 14, 40, 18, 88,102, 82, 104),
        V(104,119,98,  8,  4, ALGO_RING,    64,  6,  6,110,  0,124, 52,  92),
        V(96,115, 96, 36, 18, ALGO_RING,    64, 16, 12,104,  0,118, 74,  92),
        V(88,121,102, 62, 46, ALGO_RING,    60, 28, 18,112,  0,112, 64,  88),
    ],
    # Heavy punchy Machinedrum EFM club/techno kit (harmonic BD/Toms + snappy bright snare)
    "md_club": [
        V(46, 44, 68, 76, 20, ALGO_SINFM,  114, 34,  6, 38,  0, 52, 64, 126),
        V(62, 66, 84, 48, 28, ALGO_HOLLOW,  86, 22, 10, 94, 18, 82, 64, 116),
        V(70, 84, 92, 34, 22, ALGO_RING,    72, 16, 12, 88, 46, 94, 76, 110),
        V(50, 44, 72, 64, 22, ALGO_SINFM,   94, 38, 18, 34,  0, 48, 44, 114),
        V(64, 66, 76, 54, 20, ALGO_SINFM,   88, 32, 20, 38,  0, 62, 84, 112),
        V(68, 97, 94, 18, 32, ALGO_SINFM,   64, 12,  6, 98,  0,104, 52,  98),
        V(66, 99, 98, 58, 60, ALGO_SINFM,   64, 26, 10,102,  0, 98, 76,  98),
        V(60,107,108, 84, 86, ALGO_RING,    62, 44, 14,108,  0, 92, 64,  94),
    ],
    # Dissonant Gamelan / Iron Foundry Ring-Mod Bells
    "gamelan_ring": [
        V(62, 73, 92, 84, 68, ALGO_RING,    86, 36, 24, 48,  0, 66, 64, 116),
        V(74, 91,106, 68, 62, ALGO_RING,    72, 28, 30, 64,  0, 78, 56, 110),
        V(84,104,114, 56, 54, ALGO_RING,    54, 24, 38, 58, 28, 88, 82, 108),
        V(58, 71, 98, 92, 84, ALGO_RING,    76, 48, 52, 52,  0, 58, 38, 114),
        V(78, 82,104, 84, 78, ALGO_RING,    48, 42, 58, 56,  0, 74, 90, 112),
        V(76,108,112, 28, 44, ALGO_RING,    64, 16, 20,114,  0,102, 48,  96),
        V(72,113,116, 78, 86, ALGO_RING,    58, 38, 28,118,  0, 96, 80,  98),
        V(60,119,122,108,112, ALGO_RING,    48, 64, 40,122,  0, 92, 64,  96),
    ],
    # Hollow Tube / Clarinet / Log-Drum Odd-Harmonic FM (0.50*, 1.00*, 1.50*, 3.00* detents!)
    "hollow_tubes": [
        V(48, 22, 74, 68, 24, ALGO_HOLLOW,  96, 32, 36, 24,  0, 44, 64, 122),
        V(60, 44, 86, 46, 22, ALGO_HOLLOW,  78, 24, 44, 48,  0, 58, 60, 112),
        V(76, 66, 92, 34, 16, ALGO_HOLLOW,  50, 20, 56, 36, 34, 76, 78, 108),
        V(52, 22, 82, 74, 28, ALGO_HOLLOW,  84, 48, 78, 28,  0, 40, 42, 116),
        V(68, 57, 88, 64, 26, ALGO_HOLLOW,  38, 44, 84, 32,  0, 56, 86, 114),
        V(72, 79, 90, 20, 22, ALGO_HOLLOW,  64, 14, 26, 74,  0, 82, 50,  94),
        V(68, 88, 94, 56, 48, ALGO_HOLLOW,  56, 34, 36, 80,  0, 78, 76,  96),
        V(62, 95,100, 82, 76, ALGO_HOLLOW,  46, 52, 48, 88,  0, 74, 64,  92),
    ],
    # Heavy Audio-Rate Burst / Bowed Metal / Ratchet Glitch
    "granular_buzz": [
        V(44, 44, 90, 62, 34, ALGO_FOLDFM, 110, 44, 68, 58, 74, 54, 64, 122),
        V(68, 77,104, 52, 46, ALGO_RING,    26, 38, 76, 90, 92, 88, 52, 112),
        V(84, 93,114, 42, 40, ALGO_RING,    18, 26, 88, 94,114,104, 86, 110),
        V(54, 61, 96, 68, 42, ALGO_HOLLOW, 102, 52, 94, 62, 82, 56, 38, 114),
        V(78, 84,108, 56, 44, ALGO_FOLDFM,  16, 42, 98, 68,104, 84, 90, 112),
        V(74,104,112, 24, 38, ALGO_RING,    36, 16, 60,106, 98,114, 46, 100),
        V(70,107,116, 62, 70, ALGO_RING,    92, 38, 72,110, 86,106, 82, 100),
        V(60,115,122, 88, 98, ALGO_RING,    22, 62, 84,116, 78, 98, 64,  98),
    ],
    # Deep Dub Sub-Cavern (dark warm voice tones 22..48, harmonic sub ratios 22/44)
    "deep_dub": [
        V(30, 22, 46, 94, 18, ALGO_SINFM,  108, 54, 30, 20,  0, 24, 64, 126),
        V(46, 44, 62, 64, 24, ALGO_HOLLOW,  82, 38, 52, 56, 26, 34, 62, 110),
        V(54, 57, 70, 46, 20, ALGO_HOLLOW,  46, 30, 60, 48, 40, 42, 76, 104),
        V(36, 35, 56, 88, 22, ALGO_FOLDFM,  90, 62, 78, 26,  0, 28, 46, 118),
        V(48, 44, 62, 76, 20, ALGO_FOLDFM,  40, 54, 82, 30,  0, 38, 82, 114),
        V(52, 74, 76, 26, 28, ALGO_SINFM,   64, 18, 26, 68,  0, 48, 54,  92),
        V(50, 78, 82, 72, 58, ALGO_SINFM,   58, 42, 36, 76,  0, 44, 72,  94),
        V(42, 84, 88,102, 88, ALGO_RING,    50, 68, 52, 84,  0, 52, 64,  92),
    ],
    # Sci-Fi Upward Lasers, Sweeps & Zaps
    "scifi_laser": [
        V(50, 44, 84, 76, 52, ALGO_FOLDFM, 124, 74, 56, 48,  0, 58, 64, 122),
        V(68, 70, 94, 60, 54, ALGO_HOLLOW,  10, 62, 84, 68, 68, 82, 56, 112),
        V(80, 86,102, 48, 44, ALGO_RING,     6, 50, 90, 60, 96, 98, 82, 108),
        V(56, 57, 88, 80, 62, ALGO_FOLDFM, 120, 80, 98, 54,  0, 52, 40, 116),
        V(76, 66, 92, 70, 58, ALGO_FOLDFM,   4, 76,102, 58,  0, 78, 88, 114),
        V(74, 92,100, 30, 40, ALGO_RING,    18, 34, 60, 88,  0,108, 48,  96),
        V(68, 96,104, 74, 76, ALGO_RING,   112, 64, 70, 92,  0,102, 78,  98),
        V(58,104,112, 98,102, ALGO_RING,    12, 88, 84,100, 74, 94, 64,  96),
    ],
    # Industrial Brutal Noise & Overfolded Crush
    "industrial": [
        V(34, 44,110, 82, 64, ALGO_FOLDFM, 116, 46, 24, 96,  0, 56, 64, 126),
        V(58, 76,118, 62, 58, ALGO_RING,    88, 34, 34,120, 30, 92, 62, 118),
        V(66, 92,122, 44, 42, ALGO_RING,    76, 24, 40,116, 54,104, 78, 114),
        V(40, 57,112, 76, 56, ALGO_FOLDFM,  98, 50, 48, 88,  0, 50, 42, 118),
        V(54, 66,114, 66, 52, ALGO_HOLLOW,  84, 44, 52, 92, 76, 78, 86, 116),
        V(60,104,118, 26, 36, ALGO_RING,    64, 16, 20,124,  0,116, 50, 104),
        V(56,108,122, 68, 74, ALGO_RING,    64, 38, 28,126,  0,110, 78, 104),
        V(48,116,126, 96,104, ALGO_RING,    58, 58, 36,127, 82,102, 64, 102),
    ],
}


def mutate_kit(base_voices, rng, pitch_shift=0, fm_dec_scale=1.0,
               burst_prob=0.25, algo_override=None, bd_prot=90):
    out = []
    anchor_bd = (bd_prot >= 70)
    for idx, v in enumerate(base_voices):
        nv = list(v)
        if idx == 0 and anchor_bd:
            # Keep BD solid and harmonically anchored on musical detents!
            nv[0] = clamp(nv[0] + int(pitch_shift * 0.35) + rng.randint(-4, 4), 24, 68)
            if rng.random() < 0.78:
                nv[1] = rng.choice(HARMONIC_BD_RATIOS)
            else:
                nv[1] = clamp(nv[1] + rng.randint(-6, 6))
        else:
            nv[0] = clamp(nv[0] + pitch_shift + rng.randint(-7, 7))
            nv[1] = clamp(nv[1] + rng.randint(-12, 12))

        nv[2] = clamp(nv[2] + rng.randint(-14, 14))
        nv[3] = clamp(nv[3] + rng.randint(-14, 14))
        nv[4] = clamp(nv[4] * fm_dec_scale + rng.randint(-10, 10))
        if algo_override is not None and (idx > 0 or not anchor_bd) and rng.random() < 0.65:
            nv[5] = algo_override
        elif idx > 0 and rng.random() < 0.25:
            nv[5] = rng.randint(0, 3)
        nv[6] = clamp(nv[6] + rng.randint(-18, 18))
        nv[7] = clamp(nv[7] + rng.randint(-10, 10))
        nv[8] = clamp(nv[8] + rng.randint(-14, 14))
        nv[9] = clamp(nv[9] + rng.randint(-14, 14))
        if idx > 0 and rng.random() < burst_prob:
            nv[10] = rng.choice([rng.randint(16, 56), rng.randint(68, 118)])
        nv[11] = clamp(nv[11] + rng.randint(-14, 14))  # Tone
        if idx > 0:
            nv[12] = clamp(nv[12] + rng.randint(-10, 10))  # Pan (keep BD centered!)
        out.append(nv)
    return out


def build_bank():
    rng = random.Random(20261227)
    slots = []

    # 8 families x 16 presets = 128 presets
    families = [
        # 1. Autechre Liquid & Elastic (001-016)
        (
            [
                "AutechreLiq", "MorphOrgan", "RubberSlide", "GantzGliss",
                "ConfieldFM", "TriRepetae", "AmberLiquid", "ChiasticMph",
                "Draft730", "ExaiBubble", "UntiltedMph", "Quaristice",
                "Oversteps", "ElseqFluid", "NtsLiquid", "SignMorph",
            ],
            ["autechre_liq", "buchla_wood", "hollow_tubes", "granular_buzz"],
            [
                # (glide, mode, fold, decim, cut, reso, bdP, lRate, lDpth, lDst, lShp, drift, slew, nm, mt, pShift, fmDecSc)
                (62, MODE_POLY,   22,  0, 64, 28,  96, 34, 44, DEST_RATIO,  SHAPE_DRIFT, 42, 50,  58, 64,   0, 1.0),
                (88, MODE_LIQUID, 38, 14, 44, 74,  78, 28, 62, DEST_ALL,    SHAPE_SIN,   56, 64,  76, 56,  -8, 1.2),
                (74, MODE_POLY,   46,  0, 50, 62, 104, 22, 48, DEST_CUTOFF, SHAPE_TRI,   46, 58,  34, 48,  +6, 0.5),
                (96, MODE_TIGHT,  18, 34, 82, 58, 114, 68, 58, DEST_PITCH,  SHAPE_DRIFT, 62, 42, 102, 82, +12, 0.8),
            ],
        ),
        # 2. Machinedrum EFM & West-Coast Buchla (017-032)
        (
            [
                "MD_EFM_Club", "BuchlaBongo", "DX_WoodKit", "EFM_Techno",
                "HollowPipes", "EFM_SubKick", "WestCoastFM", "EFM_Detroit",
                "SnappyPluck", "EFM_Electro", "DrySnapEFM", "TightPunch",
                "RubberTubes", "EFM_AcidKit", "CrispStudio", "WarehouseFM",
            ],
            ["md_club", "buchla_wood", "hollow_tubes", "md_club"],
            [
                (10, MODE_POLY,   14,  0, 64, 18, 112, 24, 14, DEST_FM,     SHAPE_TRI,   14, 24,  24, 64,   0, 0.8),
                (28, MODE_POLY,   44,  0, 56, 46, 102, 20, 26, DEST_CUTOFF, SHAPE_DRIFT, 28, 38,  88, 78,  +8, 0.35),
                (18, MODE_TIGHT,  26,  8, 64, 32, 108, 36, 22, DEST_RATIO,  SHAPE_SIN,   22, 30,  46, 54,  -6, 0.45),
                ( 6, MODE_POLY,   32, 18, 48, 58, 118, 42, 30, DEST_CUTOFF, SHAPE_SAW,   18, 22,  68, 70, -10, 0.9),
            ],
        ),
        # 3. Metallic, Gamelan & Ring-Mod Foundry (033-048)
        (
            [
                "GamelanRing", "IronFoundry", "GlassBells", "AnvilStrike",
                "TinCanPerc", "BronzeGongs", "PipeOrganDr", "SteelDrumFM",
                "ChromeHats", "ClockworkFM", "SpringBox", "CrystalChim",
                "HydroMetal", "WireStrike", "RustyScrap", "CathedralFM",
            ],
            ["gamelan_ring", "industrial", "gamelan_ring", "micro_click"],
            [
                (22, MODE_POLY,   20,  0, 64, 36,  42, 30, 32, DEST_RATIO,  SHAPE_SIN,   28, 36, 118, 86,   0, 1.3),
                (38, MODE_POLY,   52, 24, 76, 64, 106, 48, 44, DEST_FM,     SHAPE_DRIFT, 38, 32, 127, 42, -14, 1.1),
                (16, MODE_POLY,   12,  0, 84, 48,  98, 22, 26, DEST_PITCH,  SHAPE_TRI,   24, 44, 108,104, +14, 1.4),
                (48, MODE_TIGHT,  36, 42, 54, 72,  84, 64, 52, DEST_CUTOFF, SHAPE_SAW,   44, 28, 122, 68,  +6, 0.9),
            ],
        ),
        # 4. Glitch, Granular Buzz & Decimated Lo-Fi (049-064)
        (
            [
                "GranulrBuzz", "MicroClicks", "Decim12Bit", "RatchetIDM",
                "ModemCrush", "DataCorrupt", "BowedMetal", "SP1200_FM",
                "SampleHold", "BrokenBot", "SparkGap", "ClicksCuts",
                "BitRot_Kit", "LaserGlitch", "CircuitBent", "ChaosAudio",
            ],
            ["granular_buzz", "micro_click", "industrial", "granular_buzz"],
            [
                (64, MODE_TIGHT,  48, 52, 80, 58, 116, 96, 66, DEST_ALL,    SHAPE_SH,    64, 28, 110, 84,   0, 1.0),
                (12, MODE_POLY,    8, 22, 96, 64, 122, 84, 38, DEST_CUTOFF, SHAPE_SH,    34, 18,  96,112, +18, 0.3),
                (46, MODE_TIGHT,  64, 92, 52, 68, 110, 72, 54, DEST_RATIO,  SHAPE_SAW,   58, 24,  84, 46,  -8, 0.9),
                (82, MODE_LIQUID, 58, 74, 86, 78,  92,112, 74, DEST_ALL,    SHAPE_SIN,   72, 20, 120, 96, +10, 1.1),
            ],
        ),
        # 5. Deep Dub, Sub-Cavern & Resonant LP (065-080)
        (
            [
                "DubSubCavrn", "MuffledAcid", "Deep808_FM", "BasementSub",
                "RumbleFilter", "WarmTapeFM", "HollowSub", "WoodyDub",
                "LowPassReso", "LowGravity", "SubMorphLiq", "VelvetKick",
                "DarkMatter", "EchoChamber", "OceanFloor", "AbyssPulse",
            ],
            ["deep_dub", "hollow_tubes", "autechre_liq", "deep_dub"],
            [
                (44, MODE_POLY,   18,  0, 26, 54, 108, 16, 28, DEST_CUTOFF, SHAPE_SIN,   26, 58,  18, 42, -12, 0.7),
                (62, MODE_POLY,   34, 16, 34, 88, 100, 24, 46, DEST_CUTOFF, SHAPE_DRIFT, 36, 54,  32, 48,  -8, 0.9),
                (84, MODE_LIQUID, 28,  0, 22, 76,  86, 18, 38, DEST_PITCH,  SHAPE_TRI,   42, 68,  14, 36, -16, 0.6),
                (36, MODE_TIGHT,  42, 36, 38, 66, 114, 30, 34, DEST_FM,     SHAPE_SIN,   30, 52,  44, 52,  -6, 0.8),
            ],
        ),
        # 6. Organic, Tribal, Tabla & Log Drums (081-096)
        (
            [
                "TablaSlide", "WoodBlockFM", "BongoLiquid", "KalimbaKit",
                "MarimbaDr", "BambooTubes", "DjembeSkin", "TalkingDrum",
                "ClayPotReso", "RainStick", "TribalMorph", "LogDrumFM",
                "ShellClicks", "EarthPulse", "HollowReed", "CanyonToms",
            ],
            ["hollow_tubes", "buchla_wood", "autechre_liq", "buchla_wood"],
            [
                (58, MODE_POLY,   16,  0, 54, 44,  68, 20, 26, DEST_PITCH,  SHAPE_DRIFT, 38, 56,  36, 58,  +4, 0.45),
                (24, MODE_POLY,   32,  0, 64, 28,  88, 16, 18, DEST_CUTOFF, SHAPE_SIN,   26, 44,  22, 72, +12, 0.25),
                (76, MODE_LIQUID, 24,  0, 48, 58,  54, 26, 36, DEST_ALL,    SHAPE_TRI,   46, 62,  48, 50,  -4, 0.55),
                (42, MODE_POLY,   12, 12, 58, 38,  80, 32, 24, DEST_RATIO,  SHAPE_DRIFT, 34, 48,  62, 66,  +8, 0.35),
            ],
        ),
        # 7. Sci-Fi, Upward Lasers & Acid Zaps (097-112)
        (
            [
                "UpwardLaser", "ZapLiquid", "AlienSquelc", "PlasmaDrop",
                "WarpDrive", "SonarPings", "IonCannon", "ZeroG_Kit",
                "CyberSnaps", "DroidTalk", "PhaseSwell", "HyperGlide",
                "NebulaDrums", "QuantumTap", "AstroBells", "VoidRiser",
            ],
            ["scifi_laser", "granular_buzz", "gamelan_ring", "scifi_laser"],
            [
                (76, MODE_POLY,   36,  0, 64, 52,  92, 42, 52, DEST_PITCH,  SHAPE_SIN,   48, 48,  84, 94,  +6, 1.1),
                (92, MODE_LIQUID, 48, 28, 46, 92,  48, 56, 64, DEST_CUTOFF, SHAPE_SAW,   58, 42,  96, 88,   0, 1.2),
                (64, MODE_TIGHT,  28, 14, 84, 74, 112, 78, 58, DEST_ALL,    SHAPE_SH,    52, 36, 108,106, +14, 0.9),
                (86, MODE_POLY,   54, 44, 56, 82,  84, 34, 48, DEST_RATIO,  SHAPE_DRIFT, 44, 54,  74, 76,  -8, 1.3),
            ],
        ),
        # 8. Extreme Mono-Liquid Organisms & Industrial Beasts (113-128)
        (
            [
                "MonoBeast", "MonoAcid303", "MonoBuchla", "MonoIndustr",
                "MonoWobble", "MonoBubble", "MonoBitRot", "MonoGamelan",
                "MonoChaos", "MonoLaser", "MonoRubber", "MonoSubDub",
                "MonoFoundry", "MonoBuzz", "MonoMicro", "MonoOmega",
            ],
            ["autechre_liq", "buchla_wood", "industrial", "gamelan_ring"],
            [
                (84, MODE_LIQUID, 36, 12, 42, 82,  76, 28, 58, DEST_CUTOFF, SHAPE_SIN,   52, 60,  72, 60,  -6, 1.0),
                (94, MODE_LIQUID, 48,  0, 54, 64,  62, 22, 46, DEST_RATIO,  SHAPE_DRIFT, 48, 66,  52, 74,  +8, 0.4),
                (72, MODE_LIQUID, 78, 68, 82, 88, 112, 88, 72, DEST_ALL,    SHAPE_SH,    68, 34, 122, 48, -12, 1.2),
                (104,MODE_LIQUID, 28, 24, 78, 72,  24, 46, 62, DEST_PITCH,  SHAPE_TRI,   58, 56, 110, 96, +12, 1.3),
            ],
        ),
    ]

    for fam_idx, (names, arch_keys, sub_cfgs) in enumerate(families):
        for i, name in enumerate(names):
            sub = i % 4
            arch = ARCHETYPES[arch_keys[sub]]
            (glide, mode, fold, decim, cut, reso, bd_p, l_rate, l_dpth,
             l_dst, l_shp, drift, slew, nm, mt, p_shift, fm_sc) = sub_cfgs[sub]

            if i < 4:
                voices = mutate_kit(arch, rng, pitch_shift=p_shift, fm_dec_scale=fm_sc,
                                    burst_prob=0.15, bd_prot=bd_p)
            else:
                extra_shift = [-10, +8, -4, +14][(i // 4) % 4]
                algo_ov = [None, ALGO_HOLLOW, ALGO_RING, ALGO_FOLDFM][(i // 4) % 4]
                b_prob = 0.45 if fam_idx in (3, 6, 7) else 0.22
                bd_p   = clamp(bd_p + rng.randint(-14, 14))
                voices = mutate_kit(arch, rng, pitch_shift=p_shift + extra_shift,
                                    fm_dec_scale=fm_sc * rng.uniform(0.65, 1.35),
                                    burst_prob=b_prob, algo_override=algo_ov, bd_prot=bd_p)
                glide  = clamp(glide  + rng.randint(-14, 14))
                fold   = clamp(fold   + rng.randint(-14, 18))
                decim  = clamp(decim  + (rng.randint(-12, 24) if decim > 0 else rng.choice([0, 0, 18])))
                cut    = clamp(cut    + rng.randint(-16, 16))
                reso   = clamp(reso   + rng.randint(-14, 18))
                l_rate = clamp(l_rate + rng.randint(-16, 20))
                l_dpth = clamp(l_dpth + rng.randint(-12, 16))
                nm     = clamp(nm     + rng.randint(-24, 24))
                mt     = clamp(mt     + rng.randint(-22, 22))

            slot = pack_efm_slot(
                name=name.strip(),
                voices=voices,
                kit_glide=glide,
                play_mode=mode,
                fold=fold,
                decim=decim,
                cutoff=cut,
                reso=reso,
                bd_prot=bd_p,
                lfo_rate=l_rate,
                lfo_depth=l_dpth,
                lfo_dest=l_dst,
                lfo_shape=l_shp,
                drift_amt=drift,
                slew=slew,
                kit_level=110,
                preset_id=fam_idx % 4,
                noise_morph=nm,
                metal_tune=mt,
            )
            slots.append(slot)

    assert len(slots) == 128
    return b"".join(slots)


if __name__ == "__main__":
    out_path = sys.argv[1] if len(sys.argv) > 1 else "EFM_KITS.BNK"
    data = build_bank()
    with open(out_path, "wb") as f:
        f.write(data)
    print(f"Wrote {out_path}: {len(data)} bytes ({len(data) // ALIGNED_PATCH_SIZE} EFM1 presets)")
