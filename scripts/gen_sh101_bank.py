#!/usr/bin/env python3
"""
Generate SH101.BNK — 128 diverse Mono & Poly presets for the preenfm3-Evo SH-101 engine
("S101" 27-byte Sh101Params format).

Binary layout matches firmware/Src/filesystem/EngineStorage.cpp:
  - 128 slots x 1024 bytes (131,072 bytes total)
  - [0..27)      Sh101Params (27 uint8_t values)
  - [27..43)     Preset name (12 chars + NUL, padded to 16 B)
  - [1019..1023) SH101_PRESET_MAGIC = 0x53313031 ("S101", little-endian)
"""
import random
import struct
import sys

ALIGNED_PATCH_SIZE = 1024
SH101_PRESET_MAGIC = 0x53313031  # "S101"

SUB_M1_SQ = 0
SUB_M2_SQ = 1
SUB_M2_PL = 2

VCA_ENV  = 0
VCA_GATE = 1

LFO_TRI   = 0
LFO_SQR   = 1
LFO_SH    = 2
LFO_NOISE = 3

QUAL_AUTO = 0
QUAL_1X   = 1
QUAL_2X   = 2


def clamp(v, lo=0, hi=127):
    return max(lo, min(hi, int(round(v))))


def P(saw, pls, pw, sub_l, sub_m, nois,
      cut, res, envm, lfom, ktrk, drv,
      att, dec, sus, rel, vca, vel,
      lfor, lfot, lfop, lfow, glid, vol,
      envw=0, sqch=36, qual=QUAL_AUTO):
    return [
        clamp(saw), clamp(pls), clamp(pw), clamp(sub_l), clamp(sub_m, 0, 2), clamp(nois),
        clamp(cut), clamp(res), clamp(envm), clamp(lfom), clamp(ktrk), clamp(drv),
        clamp(att), clamp(dec), clamp(sus), clamp(rel), clamp(vca, 0, 1), clamp(vel),
        clamp(lfor), clamp(lfot, 0, 3), clamp(lfop), clamp(lfow), clamp(glid), clamp(vol),
        clamp(envw), clamp(sqch), clamp(qual, 0, 2),
    ]


def pack_sh101_slot(name, params):
    assert len(params) == 27
    slot = bytearray(ALIGNED_PATCH_SIZE)
    slot[0:27] = bytes(params)
    name_bytes = name.encode("ascii", errors="ignore")[:12]
    slot[27:27 + len(name_bytes)] = name_bytes
    slot[27 + 12] = 0
    struct.pack_into("<I", slot, ALIGNED_PATCH_SIZE - 5, SH101_PRESET_MAGIC)
    return bytes(slot)


def jitter(rng, val, amt, lo=0, hi=127):
    return clamp(val + rng.randint(-amt, amt), lo, hi)


def build_presets():
    rng = random.Random(101303)
    presets = []

    # ------------------------------------------------------------------
    # 000..015: Classic SH-101 & Electro Basses (Mono / Legato)
    # ------------------------------------------------------------------
    bass_seeds = [
        ("101 InitBass", P(104,  42, 64,  84, SUB_M1_SQ,  0,  48, 56, 76,  0, 80, 24,   0, 46, 28, 30, VCA_ENV,  64,  44, LFO_TRI,  0, 24,  0, 102,  0, 36, QUAL_AUTO)),
        ("ElectroSub  ", P( 88,  20, 64, 120, SUB_M1_SQ,  0,  34, 42, 68,  0, 64, 28,   0, 42, 16, 24, VCA_ENV,  56,  38, LFO_TRI,  0,  0, 10, 108,  0, 28, QUAL_AUTO)),
        ("DrexciyaBass", P(112,  64, 42,  96, SUB_M2_SQ,  8,  38, 72, 86,  0, 72, 42,   0, 38, 12, 22, VCA_ENV,  88,  52, LFO_TRI,  0, 32, 18, 102, 28, 44, QUAL_AUTO)),
        ("Rubber101   ", P( 96,  72, 52,  90, SUB_M1_SQ,  0,  42, 64, 78,  0, 76, 18,   0, 44,  0, 26, VCA_ENV,  72,  42, LFO_TRI,  0, 18, 22, 104, 40, 48, QUAL_AUTO)),
        ("HollowSub-2 ", P( 24,  92, 32, 118, SUB_M2_PL,  0,  36, 48, 70,  0, 70, 20,   0, 48, 22, 28, VCA_ENV,  60,  36, LFO_TRI,  0, 36,  8, 106,  0, 32, QUAL_AUTO)),
        ("ItaloOctave ", P(116,  54, 64, 102, SUB_M1_SQ,  0,  52, 44, 72,  0, 82, 22,   0, 36, 32, 24, VCA_ENV,  68,  48, LFO_TRI,  0, 16,  0, 102,  0, 24, QUAL_AUTO)),
        ("PunchySnapBs", P(120,  30, 58,  80, SUB_M1_SQ,  6,  44, 52, 88,  0, 68, 32,   0, 32,  0, 18, VCA_ENV,  82,  40, LFO_TRI,  0,  0,  0, 104,  0, 16, QUAL_AUTO)),
        ("PWM FatBass ", P( 48, 114, 64,  88, SUB_M1_SQ,  0,  46, 50, 74,  0, 74, 24,   0, 50, 44, 32, VCA_ENV,  58,  42, LFO_TRI,  0, 56, 12, 102, 36, 34, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = bass_seeds[i % len(bass_seeds)]
        p = list(base)
        if i >= len(bass_seeds):
            n = f"Bass {i+1:02d} {n[:4]}"
            p[6] = jitter(rng, p[6], 10, 22, 76)
            p[7] = jitter(rng, p[7], 14, 20, 88)
            p[13] = jitter(rng, p[13], 10, 24, 68)
            p[22] = jitter(rng, p[22], 10, 0, 38)
        presets.append(pack_sh101_slot(n, p))

    # ------------------------------------------------------------------
    # 016..031: Acid & 303-Style Squelches (High Res, Vel Accent, Sqch)
    # ------------------------------------------------------------------
    acid_seeds = [
        ("Acid303 Saw ", P(122,   0, 64,  32, SUB_M1_SQ,  0,  28, 98, 96,  0, 86, 48,   0, 34,  0, 18, VCA_ENV, 112,  44, LFO_TRI,  0,  0, 36, 102,  0, 62, QUAL_AUTO)),
        ("Acid303 Sqr ", P(  0, 122, 54,  40, SUB_M1_SQ,  0,  30, 96, 94,  0, 84, 52,   0, 36,  0, 20, VCA_ENV, 116,  44, LFO_TRI,  0, 12, 34, 102,  0, 58, QUAL_AUTO)),
        ("SquelchLiquid",P(110,  48, 44,  68, SUB_M1_SQ,  0,  26,106,104,  0, 92, 36,   0, 40,  8, 24, VCA_ENV, 108,  46, LFO_TRI,  0, 24, 42, 100, 44, 78, QUAL_AUTO)),
        ("HardTek Acid", P(124,  64, 38,  84, SUB_M2_SQ, 10,  32,102, 98,  0, 78, 84,   0, 32,  0, 16, VCA_ENV, 120,  48, LFO_TRI,  0,  0, 28,  98,  0, 54, QUAL_AUTO)),
        ("SubAcid Deep", P( 76,  36, 64, 116, SUB_M1_SQ,  0,  22, 94, 88,  0, 88, 44,   0, 44, 14, 24, VCA_ENV, 104,  40, LFO_TRI,  0,  0, 46, 102,  0, 68, QUAL_AUTO)),
        ("ChirpReso   ", P(100,  40, 28,  20, SUB_M2_PL,  0,  36,112,110,  0, 96, 28,   0, 28,  0, 18, VCA_ENV, 110,  50, LFO_TRI,  0, 18, 32,  98, 52, 86, QUAL_AUTO)),
        ("GateAcid 101", P(114,  50, 64,  60, SUB_M1_SQ,  0,  30, 94, 92,  0, 84, 56,   0, 34,  0, 22, VCA_GATE,108,  46, LFO_TRI,  0, 20, 30, 100,  0, 60, QUAL_AUTO)),
        ("PhutureZap  ", P( 92,  92, 40,  48, SUB_M2_SQ,  0,  24,114,118,  0, 94, 62,   0, 30,  0, 18, VCA_ENV, 118,  42, LFO_TRI,  0, 28, 44,  98, 60, 72, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = acid_seeds[i % len(acid_seeds)]
        p = list(base)
        if i >= len(acid_seeds):
            n = f"Acid {i-7:02d} {n[:4]}"
            p[6] = jitter(rng, p[6], 8, 16, 48)
            p[7] = jitter(rng, p[7], 10, 86, 118)
            p[13] = jitter(rng, p[13], 10, 22, 54)
            p[25] = jitter(rng, p[25], 16, 40, 96)
        presets.append(pack_sh101_slot(n, p))

    # ------------------------------------------------------------------
    # 032..047: Classic Leads & PWM/Sync Solos
    # ------------------------------------------------------------------
    lead_seeds = [
        ("101 LeadSaw ", P(116,  24, 64,  56, SUB_M1_SQ,  0,  78, 38, 48,  0, 96, 20,   4, 54, 88, 36, VCA_ENV,  52,  58, LFO_TRI, 18, 20, 24, 100,  0, 24, QUAL_AUTO)),
        ("PWM SoloWarm", P( 28, 118, 64,  64, SUB_M1_SQ,  0,  72, 42, 52,  0, 92, 16,   8, 58, 92, 42, VCA_ENV,  48,  48, LFO_TRI, 16, 68, 28, 100, 32, 28, QUAL_AUTO)),
        ("BoardOfCanad", P( 84,  84, 56,  48, SUB_M1_SQ, 16,  60, 48, 36, 12, 86, 26,  14, 64, 84, 48, VCA_ENV,  36,  34, LFO_TRI, 22, 44, 34,  98,  0, 36, QUAL_AUTO)),
        ("SynthPopLead", P(108,  72, 44,  72, SUB_M1_SQ,  0,  84, 34, 60,  0,100, 18,   0, 46, 76, 32, VCA_ENV,  64,  62, LFO_TRI, 14, 30, 16, 100, 24, 20, QUAL_AUTO)),
        ("LegatoWhistl", P( 64,  32, 64,  24, SUB_M1_SQ,  4,  66, 86, 44,  8,124, 10,  10, 52, 82, 40, VCA_ENV,  40,  56, LFO_TRI, 20,  0, 48,  98,  0, 34, QUAL_AUTO)),
        ("ScreamLead  ", P(122,  96, 34,  80, SUB_M2_SQ,  8,  74, 82, 72,  0, 94, 72,   0, 50, 74, 34, VCA_ENV,  76,  64, LFO_TRI, 22, 42, 26,  94, 48, 38, QUAL_AUTO)),
        ("EnvPWM Lead ", P( 36, 120, 26,  50, SUB_M2_PL,  0,  76, 46, 56,  0, 90, 22,   2, 56, 80, 38, VCA_ENV,  58,  52, LFO_TRI, 12, 28, 20, 100, 92, 26, QUAL_AUTO)),
        ("GateLead80s ", P(112,  60, 64,  64, SUB_M1_SQ,  0,  80, 44, 64, 10, 96, 28,   0, 44, 40, 26, VCA_GATE, 56,  60, LFO_TRI, 16, 34, 18, 100,  0, 22, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = lead_seeds[i % len(lead_seeds)]
        p = list(base)
        if i >= len(lead_seeds):
            n = f"Lead {i-7:02d} {n[:4]}"
            p[6] = jitter(rng, p[6], 12, 46, 98)
            p[7] = jitter(rng, p[7], 14, 24, 92)
            p[20] = jitter(rng, p[20], 8, 8, 32)
            p[22] = jitter(rng, p[22], 12, 0, 52)
        presets.append(pack_sh101_slot(n, p))

    # ------------------------------------------------------------------
    # 048..063: Polyphonic Pads & Strings (set Mixer Voices > 1!)
    # ------------------------------------------------------------------
    pad_seeds = [
        ("Juno101 Pad ", P( 88,  96, 64,  48, SUB_M1_SQ,  0,  58, 32, 46, 14, 72, 12,  58, 76, 94, 68, VCA_ENV,  38,  36, LFO_TRI,  8, 72,  0, 100,  0, 32, QUAL_AUTO)),
        ("PWM Strings ", P( 40, 118, 64,  36, SUB_M1_SQ,  6,  64, 28, 42, 10, 80,  8,  66, 82, 98, 74, VCA_ENV,  32,  42, LFO_TRI, 10, 86,  0, 100, 24, 28, QUAL_AUTO)),
        ("WarmAnalogPd", P(104,  54, 48,  64, SUB_M2_SQ,  4,  48, 38, 52, 18, 68, 18,  72, 84, 90, 78, VCA_ENV,  42,  28, LFO_TRI,  6, 48,  0, 102,  0, 38, QUAL_AUTO)),
        ("AiryChoirPad", P( 52,  82, 30,  28, SUB_M2_PL, 28,  62, 54, 48, 22, 86, 10,  76, 88, 92, 82, VCA_ENV,  36,  44, LFO_TRI, 12, 64,  0,  98, 36, 40, QUAL_AUTO)),
        ("GlassHollowP", P( 16, 110, 22,  52, SUB_M2_PL, 10,  68, 64, 54, 16, 90,  6,  52, 74, 86, 70, VCA_ENV,  44,  38, LFO_TRI,  8, 58,  0,  98, 48, 34, QUAL_AUTO)),
        ("DarkTapePad ", P( 92,  68, 58,  74, SUB_M1_SQ, 14,  40, 44, 40, 20, 62, 30,  80, 90, 88, 84, VCA_ENV,  30,  24, LFO_NOISE,14, 38,  0, 100,  0, 44, QUAL_AUTO)),
        ("SweepPad Res", P( 98,  84, 64,  44, SUB_M1_SQ,  0,  42, 74, 68, 26, 78, 16,  64, 86, 82, 76, VCA_ENV,  50,  30, LFO_TRI,  6, 62,  0,  96, 54, 48, QUAL_AUTO)),
        ("PolysixStrng", P(114,  44, 46,  40, SUB_M1_SQ,  4,  70, 26, 38, 12, 84, 14,  50, 72, 96, 64, VCA_ENV,  36,  48, LFO_TRI, 14, 54,  0, 100,  0, 26, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = pad_seeds[i % len(pad_seeds)]
        p = list(base)
        if i >= len(pad_seeds):
            n = f"Pad {i-7:02d} {n[:5]}"
            p[6] = jitter(rng, p[6], 10, 34, 82)
            p[12] = jitter(rng, p[12], 14, 42, 92)
            p[15] = jitter(rng, p[15], 12, 54, 96)
            p[21] = jitter(rng, p[21], 18, 24, 98)
        presets.append(pack_sh101_slot(n, p))

    # ------------------------------------------------------------------
    # 064..079: Polyphonic Brass, Stabs & Keys/Organs
    # ------------------------------------------------------------------
    keys_seeds = [
        ("PolyBrass101", P(118,  42, 64,  44, SUB_M1_SQ,  0,  52, 34, 68,  0, 84, 22,  24, 56, 78, 42, VCA_ENV,  74,  46, LFO_TRI,  8, 24,  0, 100, 32, 30, QUAL_AUTO)),
        ("ComboOrgan  ", P( 32, 112, 40,  96, SUB_M1_SQ,  0,  78, 22, 18,  8, 88, 38,   0, 20,127, 16, VCA_GATE, 36,  58, LFO_TRI, 14,  0,  0,  98,  0, 16, QUAL_AUTO)),
        ("HouseStab101", P(112,  76, 48,  64, SUB_M1_SQ,  4,  46, 54, 78,  0, 76, 36,   0, 36, 18, 24, VCA_ENV,  84,  44, LFO_TRI,  0, 20,  0, 102, 28, 34, QUAL_AUTO)),
        ("ClaviPulse  ", P( 20, 120, 18,  32, SUB_M2_PL,  0,  56, 48, 74,  0, 92, 28,   0, 34,  0, 20, VCA_ENV,  88,  42, LFO_TRI,  0,  0,  0, 102, 64, 22, QUAL_AUTO)),
        ("WarmPolyKeys", P( 76,  86, 56,  52, SUB_M1_SQ,  0,  54, 28, 56,  8, 82, 14,   4, 52, 58, 38, VCA_ENV,  68,  40, LFO_TRI,  6, 42,  0, 100,  0, 28, QUAL_AUTO)),
        ("JunoReedOrg ", P( 12, 104, 26,  84, SUB_M2_PL,  4,  72, 40, 24, 10, 86, 34,   2, 30,122, 20, VCA_GATE, 42,  60, LFO_TRI, 16, 18,  0,  98,  0, 20, QUAL_AUTO)),
        ("DetuneHorn  ", P(124,  28, 64,  68, SUB_M2_SQ,  0,  48, 38, 72,  0, 80, 26,  32, 60, 84, 46, VCA_ENV,  76,  42, LFO_TRI, 10, 16,  0, 100, 24, 34, QUAL_AUTO)),
        ("SubChordKeys", P( 68,  68, 44,  92, SUB_M1_SQ,  0,  44, 42, 64,  0, 74, 24,   2, 48, 42, 34, VCA_ENV,  72,  38, LFO_TRI,  4, 36,  0, 100, 38, 32, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = keys_seeds[i % len(keys_seeds)]
        p = list(base)
        if i >= len(keys_seeds):
            n = f"Keys {i-7:02d} {n[:4]}"
            p[6] = jitter(rng, p[6], 10, 36, 88)
            p[8] = jitter(rng, p[8], 12, 16, 86)
            p[12] = jitter(rng, p[12], 8, 0, 36)
        presets.append(pack_sh101_slot(n, p))

    # ------------------------------------------------------------------
    # 080..095: Plucks, Bells & Tuned Self-Oscillating IR3109 Percs
    # ------------------------------------------------------------------
    pluck_seeds = [
        ("IR3109 Pluck", P( 96,  48, 56,  36, SUB_M1_SQ,  0,  38, 58, 84,  0, 96, 16,   0, 34,  0, 26, VCA_ENV,  82,  44, LFO_TRI,  0,  0,  0, 102, 48, 38, QUAL_AUTO)),
        ("PureSineBell", P(  0,   0, 64,   0, SUB_M1_SQ,  4,  64,124, 24,  0,127,  8,   0, 56,  0, 52, VCA_ENV,  64,  52, LFO_TRI, 10,  0,  0, 108,  0, 16, QUAL_2X)),
        ("SquelchPluk ", P( 84,  72, 34,  28, SUB_M2_PL,  0,  30, 92, 96,  0, 98, 22,   0, 30,  0, 24, VCA_ENV,  94,  48, LFO_TRI,  0, 18,  0, 100, 64, 72, QUAL_AUTO)),
        ("Marimba101  ", P( 12,  24, 50,  16, SUB_M1_SQ,  6,  54,114, 48,  0,124, 10,   0, 38,  0, 32, VCA_ENV,  76,  40, LFO_TRI,  0,  0,  0, 104,  0, 28, QUAL_2X)),
        ("KotoZap     ", P(110,  56, 22,   0, SUB_M1_SQ,  8,  44, 84, 88,  0,104, 26,   0, 28,  0, 22, VCA_ENV,  90,  50, LFO_TRI,  0,  0, 16, 100, 72, 54, QUAL_AUTO)),
        ("AnalogKalimb", P(  0,  36, 48,  48, SUB_M1_SQ, 10,  58,118, 32,  0,126,  6,   0, 42,  0, 36, VCA_ENV,  68,  44, LFO_TRI,  6,  0,  0, 106,  0, 22, QUAL_2X)),
        ("FM-ish Pluck", P(104,  88, 30,  64, SUB_M2_SQ,  0,  40, 88, 86,  0, 92, 34,   0, 32,  0, 24, VCA_ENV,  86,  46, LFO_TRI,  0, 28,  0, 100, 56, 46, QUAL_AUTO)),
        ("SubWoodKnock", P( 28,  16, 64, 104, SUB_M1_SQ, 12,  46,104, 62,  0,112, 20,   0, 24,  0, 18, VCA_ENV,  80,  36, LFO_TRI,  0,  0,  0, 104,  0, 36, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = pluck_seeds[i % len(pluck_seeds)]
        p = list(base)
        if i >= len(pluck_seeds):
            n = f"Pluk {i-7:02d} {n[:4]}"
            p[6] = jitter(rng, p[6], 10, 24, 72)
            p[7] = jitter(rng, p[7], 12, 54, 124)
            p[13] = jitter(rng, p[13], 8, 18, 56)
        presets.append(pack_sh101_slot(n, p))

    # ------------------------------------------------------------------
    # 096..111: S&H / Analord / Modular Sequences
    # ------------------------------------------------------------------
    sh_seeds = [
        ("Analord S&H ", P(112,  54, 48,  72, SUB_M1_SQ,  0,  46, 88, 68, 76, 84, 34,   0, 38, 18, 24, VCA_ENV,  78,  74, LFO_SH,   0, 32, 18,  98, 24, 48, QUAL_AUTO)),
        ("S&H FilterSq", P( 88,  88, 64,  64, SUB_M2_SQ,  6,  52, 96, 48, 92, 76, 26,   0, 42, 46, 28, VCA_GATE, 56,  82, LFO_SH,   0, 48,  0,  96,  0, 42, QUAL_AUTO)),
        ("R2D2 S&H    ", P( 48,  64, 40,   0, SUB_M1_SQ,  8,  64,116, 40, 64,118, 14,   0, 46, 64, 32, VCA_GATE, 42,  88, LFO_SH,  68, 30, 12,  94,  0, 30, QUAL_2X)),
        ("SquareTrance", P( 96,  96, 36,  84, SUB_M1_SQ,  0,  48, 68, 62, 82, 80, 28,   0, 44, 52, 24, VCA_ENV,  64,  78, LFO_SQR,  0, 56,  0,  98,  0, 32, QUAL_AUTO)),
        ("AcidNoiseLFO", P(108,  42, 52,  58, SUB_M2_PL, 18,  44, 92, 74, 72, 82, 44,   0, 36, 12, 22, VCA_ENV,  92,  68, LFO_NOISE,14, 38, 24,  98, 36, 56, QUAL_AUTO)),
        ("StepModPulse", P( 24, 120, 44,  76, SUB_M1_SQ,  0,  56, 78, 56, 68, 86, 24,   0, 40, 36, 26, VCA_ENV,  68,  72, LFO_SH,   0, 74,  0,  98, 42, 38, QUAL_AUTO)),
        ("BioGurgle101", P( 72,  36, 64,  48, SUB_M2_SQ, 12,  38,108, 78, 86, 90, 32,   4, 48, 28, 30, VCA_ENV,  74,  66, LFO_NOISE,22, 44, 34,  96, 48, 66, QUAL_AUTO)),
        ("ArpChatter  ", P(116,  64, 30,  44, SUB_M1_SQ,  0,  50, 82, 72, 64, 88, 30,   0, 28,  0, 18, VCA_ENV,  84,  86, LFO_SH,   8, 40,  0, 100, 32, 40, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = sh_seeds[i % len(sh_seeds)]
        p = list(base)
        if i >= len(sh_seeds):
            n = f"Mod {i-7:02d} {n[:5]}"
            p[9] = jitter(rng, p[9], 16, 44, 108)
            p[18] = jitter(rng, p[18], 14, 52, 104)
            p[7] = jitter(rng, p[7], 12, 64, 118)
        presets.append(pack_sh101_slot(n, p))

    # ------------------------------------------------------------------
    # 112..127: Sub-Drones, Noise FX, Zaps & Self-Osc Sci-Fi
    # ------------------------------------------------------------------
    fx_seeds = [
        ("SubEarthquak", P( 48,  20, 64, 127, SUB_M2_SQ, 12,  24, 62, 54, 18, 48, 46,  36, 96,104, 88, VCA_ENV,  48,  20, LFO_TRI,  8, 28, 42, 102,  0, 48, QUAL_AUTO)),
        ("LaserZap 101", P( 64,  32, 64,   0, SUB_M1_SQ,  0,  22,120,124,  0,110, 24,   0, 26,  0, 18, VCA_ENV,  96,  64, LFO_TRI,  0,  0, 54,  96,  0, 24, QUAL_2X)),
        ("WindResoFX  ", P(  0,   0, 64,   0, SUB_M1_SQ,124,  58,108, 42, 56, 72, 16,  54, 92, 94, 84, VCA_ENV,  36,  34, LFO_NOISE, 0,  0,  0,  98,  0, 52, QUAL_AUTO)),
        ("SelfOscSiren", P(  0,   0, 64,   0, SUB_M1_SQ,  6,  60,126, 36, 72,120, 12,  16, 78,100, 66, VCA_ENV,  42,  48, LFO_TRI,  0,  0, 64,  96,  0, 44, QUAL_2X)),
        ("808Kick 101 ", P(  0,   0, 64,  32, SUB_M1_SQ,  6,  20,122, 82,  0, 88, 38,   0, 38,  0, 24, VCA_ENV,  92,  36, LFO_TRI,  0,  0,  0, 106,  0, 12, QUAL_2X)),
        ("SnareNoise  ", P( 48,  64, 50,  48, SUB_M1_SQ,118,  72, 68, 76,  0, 40, 44,   0, 28,  0, 22, VCA_ENV, 104,  56, LFO_NOISE, 0,  0,  0, 102,  0, 18, QUAL_AUTO)),
        ("SciFiDrone  ", P( 84,  92, 24,  96, SUB_M2_PL, 24,  44, 94, 48, 62, 68, 34,  68,104,110, 92, VCA_ENV,  32,  26, LFO_SQR, 28, 78, 48,  96, 56, 62, QUAL_AUTO)),
        ("IndustrialFx", P(118, 118, 16, 110, SUB_M2_PL, 54,  52,102, 84, 78, 74, 96,   0, 52, 48, 44, VCA_ENV,  88,  96, LFO_NOISE,46, 64, 30,  90, 72, 58, QUAL_AUTO)),
    ]
    for i in range(16):
        n, base = fx_seeds[i % len(fx_seeds)]
        p = list(base)
        if i >= len(fx_seeds):
            n = f"FX {i-7:02d} {n[:6]}"
            p[6] = jitter(rng, p[6], 12, 16, 84)
            p[7] = jitter(rng, p[7], 12, 62, 126)
            p[18] = jitter(rng, p[18], 16, 16, 110)
        presets.append(pack_sh101_slot(n, p))

    assert len(presets) == 128
    return presets


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else "SH101.BNK"
    presets = build_presets()
    with open(out_path, "wb") as f:
        for slot in presets:
            f.write(slot)
    print(f"Wrote {len(presets)} SH-101 presets ({len(presets) * ALIGNED_PATCH_SIZE} bytes) to {out_path}")


if __name__ == "__main__":
    main()
