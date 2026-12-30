#!/usr/bin/env python3
"""
Generate SYR_KITS.BNK — 128 Bioacoustic & Dual-Formant Creature Presets
for preenfm3-Evo ("SYR1" 120-byte SyrinxParams format, 50 Hz - 8.5 kHz).

Anatomical Archetypes (voices 0..7):
  0: GRW — Frog / Sub Growl / Leviathan (50-240 Hz)
  1: WHL — Whale / Cetacean             (140-650 Hz)
  2: VOX — Vocal / Ape / Talking Cavity (320-1.4 kHz)
  3: CRW — Crow / Beast Squawk          (600-2.0 kHz)
  4: MRL — Blackbird / Flute Whistle    (1.2-3.6 kHz)
  5: GUL — Gull / Siren Glissando       (1.4-4.2 kHz)
  6: INS — Insect / Bat Sonar           (3.2-8.2 kHz)
  7: STR — Starling Bicameral           (520 Hz-8.5 kHz)

Voice params: [tune, gesture, pulse, feral, throat, cavQ, breath, fmRatio, fmDepth, decay, pan, level]
Overrides in [104..120): envOverride[8], rModeOverride[8]
"""
import random
import struct
import sys

ALIGNED_PATCH_SIZE = 1024
SYRINX_PRESET_MAGIC = 0x53595231  # "SYR1"

ENV_AUTO = 0
ENV_BALL = 1
ENV_SPND = 2
ENV_RAMP = 3
ENV_PLOS = 4

R_AUTO   = 0
R_RING   = 1
R_CLICKS = 2
R_BREATH = 3


def clamp(v, lo=0, hi=127):
    return max(lo, min(hi, int(round(v))))


def V(tune, gest, pulse, feral, throat, cavq, breath, fm_ratio, fm_depth, decay, pan, lvl):
    return [
        clamp(tune), clamp(gest), clamp(pulse), clamp(feral),
        clamp(throat), clamp(cavq), clamp(breath), clamp(fm_ratio),
        clamp(fm_depth), clamp(decay), clamp(pan), clamp(lvl),
    ]


def pack_syr_slot(name, voices, scale=64, width=82, slew=38, harmonic=0,
                  arch_sel=2, drive=16, kit_level=114, preset_id=0,
                  env_ovr=None, rmode_ovr=None):
    slot = bytearray(ALIGNED_PATCH_SIZE)
    pos = 0
    for v in voices:
        assert len(v) == 12
        for b in v:
            slot[pos] = clamp(b)
            pos += 1
    assert pos == 96

    eo = list(env_ovr) if env_ovr is not None else [0] * 8
    ro = list(rmode_ovr) if rmode_ovr is not None else [0] * 8
    glob = [
        clamp(scale), clamp(width), clamp(slew),
        1 if harmonic else 0, clamp(arch_sel, 0, 7),
        clamp(drive), clamp(kit_level), clamp(preset_id, 0, 3),
    ] + [clamp(x, 0, 4) for x in eo] + [clamp(x, 0, 3) for x in ro]
    for b in glob:
        slot[pos] = b
        pos += 1
    assert pos == 120

    name_bytes = name.encode("ascii", errors="ignore")[:12]
    slot[120:120 + len(name_bytes)] = name_bytes
    slot[120 + 12] = 0

    struct.pack_into("<I", slot, ALIGNED_PATCH_SIZE - 5, SYRINX_PRESET_MAGIC)
    return bytes(slot)


BASE_LAB = [
    V(64, 64, 24,  78,  14,  88,  40,  40,  74,  74, 58, 118),  # 0: GRW
    V(64, 24,  7,  24,  38,  72,  62,   8,  18, 114, 72, 116),  # 1: WHL
    V(64, 72, 12,  68,  76,  94,  32,  20,  42,  64, 50, 116),  # 2: VOX
    V(64, 28,108, 108,  68,  84,  82, 114, 108,  60, 66, 114),  # 3: CRW
    V(64, 78, 12,   8,  92,  48,   6,  30,  10,  48, 46, 114),  # 4: MRL
    V(64, 20, 18,  46, 108,  66,  24,  74,  54,  78, 78, 112),  # 5: GUL
    V(64, 18, 86,  56, 118,  90,   8,  82,  36,  42, 84, 108),  # 6: INS
    V(64, 78, 72, 114,  96,  96,  28, 100,  70,  36, 64, 118),  # 7: STR
]


def make_kit(rng, overrides=None, env_ovr=None, rmode_ovr=None, **kw):
    voices = [list(v) for v in BASE_LAB]
    if overrides:
        for arch, params in overrides.items():
            voices[arch] = list(params)
    return voices, env_ovr or [0] * 8, rmode_ovr or [0] * 8


def build_bank():
    rng = random.Random(20261230)
    slots = []

    def add(name, arch, harm, v_override, scale=64, wid=82, slew=38, drv=16,
            env_ovr=None, rmode_ovr=None, lvl=114, pid=0):
        voices = [list(v) for v in BASE_LAB]
        voices[arch] = list(v_override)
        eo = [0] * 8
        ro = [0] * 8
        if env_ovr is not None:
            eo[arch] = env_ovr
        if rmode_ovr is not None:
            ro[arch] = rmode_ovr
        slots.append(pack_syr_slot(name, voices, scale=scale, width=wid, slew=slew,
                                   harmonic=harm, arch_sel=arch, drive=drv,
                                   kit_level=lvl, preset_id=pid, env_ovr=eo, rmode_ovr=ro))

    # 1. Frogs, Toads & Sub-Bass Leviathans (001-016)
    frogs = [
        ("Lab Kit     ", 0, 0, BASE_LAB[0], 64, 82, 38, 16, ENV_AUTO, R_AUTO),
        ("BullFrog    ", 0, 1, V(56, 74, 28, 84, 12, 96, 36, 44, 78, 72, 64, 120), 58, 70, 44, 28, ENV_RAMP, R_RING),
        ("ToadBass    ", 0, 1, V(48, 52, 22, 92,  8,104, 20, 32, 84, 84, 64, 122), 54, 60, 48, 36, ENV_PLOS, R_RING),
        ("Leviathan   ", 0, 1, V(38, 34, 12, 64,  4, 84, 54, 18, 56,118, 64, 122), 46, 92, 64, 24, ENV_SPND, R_BREATH),
        ("BogPulse    ", 0, 1, V(60, 68, 42, 76, 22, 92, 30, 56, 68, 64, 64, 118), 60, 74, 36, 22, ENV_BALL, R_CLICKS),
        ("DeepThroat  ", 0, 1, V(52, 60, 18, 72, 16,112, 42, 24, 48, 92, 64, 120), 52, 80, 52, 26, ENV_SPND, R_RING),
        ("SwampCry    ", 0, 1, V(70, 88, 36, 94, 32, 88, 48, 68, 82, 68, 64, 116), 64, 84, 34, 32, ENV_RAMP, R_RING),
        ("SubGrowl    ", 0, 1, V(44, 40, 16,102, 10, 96, 36, 48, 92, 88, 64, 120), 48, 68, 46, 42, ENV_PLOS, R_RING),
        ("GeckoBass   ", 0, 1, V(68, 46, 54, 62, 28, 94, 18, 42, 64, 48, 64, 118), 62, 72, 30, 24, ENV_BALL, R_CLICKS),
        ("RibbitLab   ", 0, 1, V(64, 96, 30, 54, 40, 86, 24, 36, 52, 56, 64, 118), 64, 78, 32, 18, ENV_PLOS, R_RING),
        ("BassSac     ", 0, 1, V(42, 64, 14, 48,  6,108, 28, 16, 44, 98, 64, 122), 50, 64, 56, 20, ENV_RAMP, R_BREATH),
        ("PondPulse   ", 0, 1, V(62, 72, 48, 68, 26, 82, 34, 50, 58, 62, 64, 116), 60, 80, 38, 18, ENV_BALL, R_CLICKS),
        ("FrogDrum    ", 0, 1, V(54, 24, 20, 82, 18,100, 16, 62, 88, 44, 64, 122), 56, 56, 24, 34, ENV_BALL, R_RING),
        ("OrganicSub  ", 0, 1, V(46, 64,  8, 32, 12, 78, 22, 12, 28,106, 64, 122), 48, 68, 58, 14, ENV_SPND, R_BREATH),
        ("DarkThroat  ", 0, 1, V(50, 48, 26, 98,  8,116, 44, 74, 96, 82, 64, 118), 50, 86, 44, 38, ENV_PLOS, R_RING),
        ("Swamp Kit   ", 0, 0, V(54, 74, 28, 88, 16, 96, 40, 44, 78, 84, 64, 120), 56, 84, 42, 28, ENV_RAMP, R_RING),
    ]
    for item in frogs:
        add(*item)

    # 2. Whales, Cetaceans & Underwater Sonar (017-032)
    whales = [
        ("BlueWhale   ", 1, 1, V(46, 30,  6, 18, 32, 74, 68,  8, 14,126, 64, 120), 50, 94, 76,  8, ENV_SPND, R_BREATH),
        ("Humpback    ", 1, 1, V(58, 76,  8, 28, 44, 82, 54, 14, 22,122, 64, 118), 56, 92, 68, 10, ENV_SPND, R_BREATH),
        ("SonarPing   ", 1, 1, V(82, 62,  0,  4, 64, 48,  4,  0,  4, 74, 64, 118), 72, 68, 24,  4, ENV_BALL, R_BREATH),
        ("AbyssCall   ", 1, 1, V(40, 22,  4, 36, 20, 88, 78, 18, 26,127, 64, 118), 44, 98, 82, 12, ENV_SPND, R_BREATH),
        ("OrcaCry     ", 1, 1, V(74, 86, 14, 58, 68, 92, 34, 36, 48, 86, 64, 118), 64, 84, 44, 18, ENV_RAMP, R_RING),
        ("Beluga      ", 1, 1, V(78, 68, 24, 34, 84, 76, 28, 22, 24, 78, 64, 116), 68, 82, 40, 10, ENV_SPND, R_CLICKS),
        ("Dolphin     ", 1, 1, V(88, 82, 74, 72, 98, 88, 10, 48, 28, 58, 64, 116), 76, 86, 26, 14, ENV_BALL, R_CLICKS),
        ("DeepOcean   ", 1, 1, V(42, 44,  4, 22, 26, 80, 92, 10, 16,127, 64, 118), 48,104, 84, 10, ENV_SPND, R_BREATH),
        ("SubSonar    ", 1, 1, V(64, 48,  0, 12, 42, 64, 18,  6, 10, 88, 64, 120), 62, 72, 32,  8, ENV_BALL, R_BREATH),
        ("SeaGhost    ", 1, 1, V(54, 36, 10, 42, 36, 94, 84, 28, 34,124, 64, 116), 54, 96, 72, 14, ENV_SPND, R_BREATH),
        ("TideVoice   ", 1, 1, V(50, 56, 12, 30, 40, 78, 64, 12, 18,116, 64, 118), 52, 90, 64, 10, ENV_RAMP, R_BREATH),
        ("CoralEcho   ", 1, 1, V(72, 50, 58, 64, 76, 86, 24, 42, 32, 68, 64, 114), 66, 88, 36, 12, ENV_BALL, R_CLICKS),
        ("WhaleSong   ", 1, 1, V(52, 84,  6, 20, 46, 76, 56, 10, 14,126, 64, 120), 54, 94, 74,  8, ENV_SPND, R_BREATH),
        ("KelpCalls   ", 1, 1, V(62, 70, 16, 38, 52, 84, 48, 20, 26,104, 64, 116), 58, 88, 58, 12, ENV_PLOS, R_BREATH),
        ("Bathys      ", 1, 1, V(36, 28,  4, 46, 16, 96, 88, 24, 32,127, 64, 118), 42,100, 80, 18, ENV_SPND, R_BREATH),
        ("Ocean Kit   ", 1, 0, V(52, 30,  8, 28, 38, 76, 66, 10, 18,120, 64, 118), 54, 94, 68, 12, ENV_SPND, R_BREATH),
    ]
    for item in whales:
        add(*item)

    # 3. Talking Creatures, Vowels & Nasal Voices (033-048)
    vox = [
        ("VocalApe    ", 2, 1, V(54, 78, 18, 82, 54, 98, 36, 26, 54, 74, 64, 118), 58, 84, 36, 26, ENV_PLOS, R_RING),
        ("TalkingVox  ", 2, 1, V(64, 72, 12, 74, 78,104, 24, 18, 42, 68, 64, 118), 64, 86, 34, 20, ENV_PLOS, R_RING),
        ("FormantCat  ", 2, 1, V(76, 88, 16, 62, 92, 96, 18, 22, 36, 82, 64, 116), 68, 80, 42, 18, ENV_RAMP, R_RING),
        ("AlienSpeak  ", 2, 1, V(68, 44, 48, 96, 84,112, 22, 64, 72, 58, 64, 116), 66, 94, 28, 28, ENV_PLOS, R_CLICKS),
        ("RobotBird   ", 2, 1, V(74, 64, 66, 88, 96,108, 10, 82, 64, 48, 64, 116), 70, 88, 22, 24, ENV_BALL, R_RING),
        ("ThroatVox   ", 2, 1, V(48, 56, 24, 86, 28,106, 48, 34, 62, 86, 64, 120), 54, 82, 46, 30, ENV_SPND, R_RING),
        ("ChatterBox  ", 2, 1, V(70, 80, 82, 78, 82, 94, 20, 46, 52, 42, 64, 116), 66, 90, 24, 22, ENV_BALL, R_CLICKS),
        ("MouthHarp   ", 2, 1, V(58, 64, 32, 68, 68,118, 12, 40, 48, 66, 64, 118), 60, 76, 30, 22, ENV_BALL, R_RING),
        ("SyriVox     ", 2, 1, V(64, 76, 14, 70, 74,100, 28, 20, 44, 76, 64, 118), 64, 88, 38, 22, ENV_PLOS, R_BREATH),
        ("BabyDino    ", 2, 1, V(60, 94, 22, 78, 62, 92, 32, 28, 52, 62, 64, 118), 62, 84, 36, 24, ENV_RAMP, R_RING),
        ("ParrotLab   ", 2, 1, V(78, 82, 30, 66, 88, 96, 20, 36, 40, 54, 64, 116), 70, 86, 30, 18, ENV_PLOS, R_BREATH),
        ("SpeakClick  ", 2, 1, V(66, 60, 76, 84, 80,108, 14, 54, 46, 46, 64, 116), 64, 90, 24, 24, ENV_BALL, R_CLICKS),
        ("VowelSet    ", 2, 1, V(62, 64, 10, 58, 72,114, 26, 16, 34, 88, 64, 118), 62, 84, 44, 16, ENV_SPND, R_BREATH),
        ("CyberVox    ", 2, 1, V(64, 48, 54,104, 86,116, 16, 78, 84, 64, 64, 116), 64, 96, 24, 34, ENV_PLOS, R_RING),
        ("NasalCry    ", 2, 1, V(72, 34, 20, 76, 86,110, 30, 30, 48, 70, 64, 116), 68, 82, 34, 22, ENV_RAMP, R_RING),
        ("Vocal Kit   ", 2, 0, V(64, 72, 14, 78, 76,102, 28, 22, 46, 68, 64, 118), 64, 88, 34, 24, ENV_PLOS, R_RING),
    ]
    for item in vox:
        add(*item)

    # 4. Crows, Wolves, Growls & Wild Beasts (049-064)
    beasts = [
        ("RavenCroak  ", 3, 1, V(58, 28,112,112, 68, 88, 82,114,108, 58, 64, 116), 58, 90, 36, 38, ENV_PLOS, R_RING),
        ("WolfHowl    ", 3, 1, V(54, 78,  8, 36, 52, 84, 64, 18, 26,122, 64, 118), 54, 88, 64, 16, ENV_SPND, R_BREATH),
        ("JaySquawk   ", 3, 1, V(74, 32, 98,104, 84, 86, 68, 96, 92, 48, 64, 116), 68, 92, 30, 32, ENV_BALL, R_RING),
        ("HoundGrowl  ", 3, 1, V(44, 46, 88,114, 34, 96, 72, 86,104, 82, 64, 118), 48, 84, 44, 42, ENV_RAMP, R_RING),
        ("BeastRoar   ", 3, 1, V(42, 24, 94,120, 28, 94, 88,104,116, 94, 64, 118), 46, 96, 48, 46, ENV_PLOS, R_RING),
        ("HyenaCall   ", 3, 1, V(72, 92, 74, 92, 78, 88, 54, 68, 76, 64, 64, 116), 66, 90, 32, 28, ENV_PLOS, R_CLICKS),
        ("Banshee     ", 3, 1, V(78, 84, 42, 96,102,108, 62, 78, 84,104, 64, 116), 72, 98, 46, 30, ENV_RAMP, R_RING),
        ("HarborGull  ", 5, 1, V(68, 18, 18, 48,108, 68, 26, 72, 52, 84, 64, 116), 66, 86, 44, 18, ENV_RAMP, R_BREATH),
        ("StormCry    ", 5, 1, V(72, 22, 28, 76,112, 82, 46, 86, 68, 92, 64, 116), 68, 96, 40, 28, ENV_RAMP, R_RING),
        ("EagleScream ", 5, 1, V(82, 14, 24, 62,118, 78, 30, 64, 58, 76, 64, 116), 74, 88, 38, 24, ENV_BALL, R_RING),
        ("Jackal      ", 3, 1, V(66, 76, 84, 98, 64, 90, 66, 82, 88, 56, 64, 116), 62, 90, 34, 34, ENV_PLOS, R_CLICKS),
        ("WildSnarl   ", 3, 1, V(52, 36,104,116, 48, 98, 78,108,112, 68, 64, 118), 54, 92, 36, 40, ENV_PLOS, R_RING),
        ("CliffBirds  ", 5, 0, V(70, 20, 20, 52,106, 70, 28, 74, 56, 82, 64, 116), 66, 94, 42, 22, ENV_RAMP, R_BREATH),
        ("DarkBeast   ", 3, 1, V(46, 20, 96,118, 24,102, 84,112,118, 88, 64, 118), 48, 96, 44, 44, ENV_PLOS, R_RING),
        ("CrowFlock   ", 3, 0, V(64, 28,108,108, 68, 84, 82,114,108, 62, 64, 116), 62, 98, 38, 36, ENV_PLOS, R_RING),
        ("Feral Kit   ", 3, 0, V(60, 32,104,112, 64, 90, 76,108,104, 66, 64, 116), 58, 94, 40, 38, ENV_PLOS, R_RING),
    ]
    for item in beasts:
        add(*item)

    # 5. Pure Woodland Songbirds, Owls & Flutes (065-080)
    birds = [
        ("DawnWoods   ", 4, 0, V(64, 78, 12,  8, 92, 48,  6, 30, 10, 48, 64, 116), 66, 84, 42,  6, ENV_SPND, R_BREATH),
        ("Blackbird   ", 4, 1, V(64, 80, 10,  4, 94, 42,  4, 24,  6, 56, 64, 118), 66, 76, 44,  4, ENV_SPND, R_BREATH),
        ("CuckooPair  ", 4, 1, V(34, 22,  0,  0, 56, 32,  2,  0,  0, 68, 64, 118), 46, 68, 52,  2, ENV_SPND, R_BREATH),
        ("NightOwl    ", 1, 1, V(68, 48, 14, 12, 48, 64, 74, 10,  8, 96, 64, 118), 58, 82, 56,  6, ENV_SPND, R_BREATH),
        ("Canary      ", 4, 1, V(82, 74, 64, 10,110, 44,  4, 34, 10, 40, 64, 116), 76, 74, 32,  6, ENV_BALL, R_BREATH),
        ("FinchFlute  ", 4, 1, V(72, 68, 22,  6, 98, 46, 12, 20,  8, 52, 64, 116), 70, 76, 40,  6, ENV_SPND, R_BREATH),
        ("RobinCry    ", 4, 1, V(76, 86, 18,  8,102, 50,  8, 28, 10, 44, 64, 116), 72, 78, 36,  6, ENV_PLOS, R_BREATH),
        ("SpringCall  ", 4, 1, V(68, 88, 14,  6, 96, 44,  6, 22,  8, 58, 64, 118), 68, 80, 42,  6, ENV_SPND, R_BREATH),
        ("WoodFlute   ", 4, 1, V(56, 64,  8,  4, 76, 56, 38, 14,  8, 82, 64, 118), 58, 74, 52,  6, ENV_SPND, R_BREATH),
        ("Turtledove  ", 1, 1, V(64, 54, 24,  8, 52, 58, 68,  8,  6, 78, 64, 118), 56, 78, 48,  6, ENV_SPND, R_BREATH),
        ("MeadowSong  ", 4, 0, V(68, 76, 16, 10, 96, 48, 10, 26, 10, 52, 64, 116), 68, 86, 40,  8, ENV_SPND, R_BREATH),
        ("BirchAir    ", 4, 1, V(62, 62,  6, 14, 86, 62, 52, 18, 12, 88, 64, 116), 64, 84, 54,  6, ENV_SPND, R_BREATH),
        ("QuietWoods  ", 4, 0, V(58, 70, 10,  6, 88, 46, 16, 22,  8, 64, 64, 114), 62, 82, 48,  6, ENV_SPND, R_BREATH),
        ("PanWhistle  ", 4, 1, V(64, 72,  4,  2, 88, 40, 24, 12,  4, 74, 64, 118), 64, 72, 46,  4, ENV_SPND, R_BREATH),
        ("ValleyBird  ", 4, 1, V(70, 82, 14,  8, 98, 48,  8, 28, 10, 54, 64, 116), 70, 84, 40,  8, ENV_SPND, R_BREATH),
        ("Clean Kit   ", 4, 0, V(64, 76, 12,  6, 92, 46,  8, 26,  8, 52, 64, 116), 66, 80, 44,  6, ENV_SPND, R_BREATH),
    ]
    for item in birds:
        add(*item)

    # 6. Bats, Insects & Poisson Stridulations (081-096)
    insects = [
        ("CicadaBuzz  ", 6, 1, V(66, 64, 92, 62,116, 96, 10, 94, 48, 68, 64, 114), 74, 84, 24, 18, ENV_SPND, R_CLICKS),
        ("CricketSet  ", 6, 1, V(60, 64, 58, 18,110, 82,  2, 42, 12, 62, 64, 116), 70, 76, 28,  8, ENV_BALL, R_CLICKS),
        ("Locust      ", 6, 1, V(54, 58, 84,108,104,108,  6, 76, 36, 48, 64, 114), 68, 86, 20, 22, ENV_BALL, R_CLICKS),
        ("BatSonar    ", 6, 1, V(84, 14,  0, 14,124, 64,  2,  0,  8, 24, 64, 116), 86, 72, 18, 10, ENV_BALL, R_CLICKS),
        ("WaspTrill   ", 6, 1, V(50, 64,114, 78, 92, 92, 14, 68, 56, 58, 64, 114), 64, 80, 24, 22, ENV_RAMP, R_RING),
        ("Katydid     ", 6, 1, V(64, 64, 46, 34,114, 88,  4, 56, 18, 54, 64, 116), 72, 78, 26, 10, ENV_BALL, R_CLICKS),
        ("Mosquito    ", 6, 1, V(72, 66,120, 48,118, 76, 16, 44, 34, 88, 64, 112), 78, 84, 36, 14, ENV_SPND, R_RING),
        ("BeetleClick ", 6, 1, V(44, 48, 72,118, 88,112,  4, 88, 24, 36, 64, 116), 60, 82, 18, 24, ENV_BALL, R_CLICKS),
        ("GlassBug    ", 6, 1, V(76, 56, 68, 86,122,118,  4,102, 30, 44, 64, 114), 80, 88, 20, 14, ENV_BALL, R_CLICKS),
        ("Mantis      ", 6, 1, V(58, 42, 96, 98,108,104,  8, 82, 42, 52, 64, 114), 70, 86, 22, 20, ENV_PLOS, R_CLICKS),
        ("HyperChirp  ", 6, 1, V(74, 88,108, 72,120, 92,  6, 64, 32, 34, 64, 114), 80, 88, 18, 16, ENV_BALL, R_CLICKS),
        ("TinyWings   ", 6, 1, V(68, 64,118, 56,112, 84, 24, 52, 28, 64, 64, 114), 74, 86, 26, 12, ENV_SPND, R_RING),
        ("Ultrason    ", 6, 1, V(90, 22, 40, 24,126, 78,  2, 32, 16, 28, 64, 114), 88, 74, 16, 10, ENV_BALL, R_CLICKS),
        ("MothPulse   ", 6, 1, V(56, 64, 62, 44,100, 88, 32, 48, 24, 72, 64, 114), 68, 84, 32, 12, ENV_SPND, R_CLICKS),
        ("Firefly     ", 6, 1, V(70, 74, 36, 22,116, 72,  4, 28, 12, 46, 64, 116), 76, 80, 28,  8, ENV_SPND, R_CLICKS),
        ("Insect Kit  ", 6, 0, V(64, 64, 86, 68,116, 94,  6, 82, 36, 52, 64, 114), 74, 86, 22, 18, ENV_BALL, R_CLICKS),
    ]
    for item in insects:
        add(*item)

    # 7. Starling Bicameral & Glitch Articulations (097-112)
    starling = [
        ("Starling Kit", 7, 0, BASE_LAB[7], 64, 108, 22, 24, ENV_AUTO, R_AUTO),
        ("StarlingSolo", 7, 1, V(64, 78, 76,116, 96, 98, 26,100, 70, 42, 64, 118), 64, 108, 22, 26, ENV_AUTO, R_AUTO),
        ("ClickChoir  ", 7, 1, V(68, 64, 96,120,104,108, 12, 84, 48, 38, 64, 116), 66, 110, 18, 22, ENV_BALL, R_CLICKS),
        ("SplitMem    ", 7, 1, V(60, 82, 58,124, 88, 96, 28, 94, 82, 54, 64, 116), 62, 118, 20, 30, ENV_PLOS, R_RING),
        ("AsyncTalk   ", 7, 1, V(64, 70, 44,108, 76,106, 22, 68, 56, 60, 64, 116), 64, 102, 24, 24, ENV_PLOS, R_AUTO),
        ("BioGlitch   ", 7, 1, V(72, 40,104,126,112,114, 18,116, 92, 32, 64, 116), 68, 114, 14, 34, ENV_BALL, R_CLICKS),
        ("Sturnus     ", 7, 1, V(64, 76, 68,112, 92, 94, 24, 96, 64, 46, 64, 118), 64, 104, 22, 24, ENV_AUTO, R_AUTO),
        ("MimicLab    ", 7, 0, V(66, 84, 74,110, 98,100, 26, 98, 68, 44, 64, 116), 66, 106, 22, 24, ENV_AUTO, R_AUTO),
        ("DataChirp   ", 7, 1, V(78, 92,112,118,118,112,  8,108, 74, 26, 64, 116), 74, 108, 14, 28, ENV_BALL, R_CLICKS),
        ("MetalWing   ", 7, 1, V(62, 52, 88,122,102,116, 16,118, 98, 48, 64, 116), 64, 112, 18, 36, ENV_BALL, R_RING),
        ("WirePerch   ", 7, 1, V(70, 64, 80,106,108,106, 14, 92, 62, 40, 64, 116), 68, 106, 20, 24, ENV_AUTO, R_CLICKS),
        ("CircuitStr  ", 7, 1, V(64, 36,118,124,110,118, 12,122, 88, 30, 64, 116), 66, 114, 14, 34, ENV_BALL, R_CLICKS),
        ("MicroClick  ", 7, 1, V(74, 48, 94,122,116,110,  4, 86, 40, 22, 64, 116), 72, 104, 14, 20, ENV_BALL, R_CLICKS),
        ("RadioBird   ", 7, 1, V(68, 86, 62,114, 94,102, 34,104, 76, 52, 64, 116), 66, 108, 22, 28, ENV_PLOS, R_RING),
        ("GlitchVox   ", 7, 1, V(58, 68, 78,120, 74,112, 24, 96, 84, 48, 64, 116), 60, 110, 20, 32, ENV_PLOS, R_AUTO),
        ("RawBicam Kit", 7, 0, V(64, 78, 76,122, 98,104, 26,106, 78, 40, 64, 118), 64, 116, 18, 30, ENV_AUTO, R_AUTO),
    ]
    for item in starling:
        add(*item)

    # 8. Harmonized Vocal & Creature Choir (113-128) — uses matching arch_sel 0..7!
    choir = [
        ("HarmBass    ", 0, 1, V(52, 64, 18, 68, 18, 96, 32, 36, 68, 88, 64, 120), 52, 78, 46, 24, ENV_SPND, R_RING),
        ("VocalChoir  ", 2, 1, V(64, 64, 10, 54, 72,108, 28, 18, 32, 98, 64, 118), 64, 96, 48, 14, ENV_SPND, R_BREATH),
        ("WhaleChoir  ", 1, 1, V(56, 64,  6, 24, 42, 82, 60, 10, 16,124, 64, 118), 58, 98, 64, 10, ENV_SPND, R_BREATH),
        ("MetalVox    ", 7, 1, V(64, 64, 48,102, 88,112, 18, 92, 76, 74, 64, 116), 64, 98, 28, 28, ENV_PLOS, R_RING),
        ("SciFiVoice  ", 2, 1, V(64, 78, 24, 88, 86,118, 22, 54, 62, 84, 64, 116), 64, 96, 34, 24, ENV_PLOS, R_RING),
        ("HarmFrog    ", 0, 1, V(58, 72, 26, 80, 16, 94, 34, 40, 72, 76, 64, 118), 58, 76, 42, 26, ENV_RAMP, R_RING),
        ("FormantPad  ", 2, 1, V(64, 64,  8, 48, 64,112, 36, 14, 24,122, 64, 118), 64,102, 58, 12, ENV_SPND, R_BREATH),
        ("ScaleBeast  ", 3, 1, V(54, 52, 68,104, 58, 96, 62, 84, 92, 78, 64, 116), 56, 92, 36, 34, ENV_PLOS, R_RING),
        ("AlienChoir  ", 7, 1, V(64, 72, 32, 92, 94,114, 28, 72, 56, 96, 64, 116), 64,100, 38, 22, ENV_SPND, R_AUTO),
        ("BirdOrgan   ", 4, 1, V(64, 64, 12,  8, 92, 56,  8, 24, 10, 84, 64, 118), 64, 82, 44,  6, ENV_SPND, R_BREATH),
        ("ThroatPad   ", 0, 1, V(48, 64, 12, 64, 24,108, 46, 20, 44,118, 64, 120), 50, 92, 56, 18, ENV_SPND, R_BREATH),
        ("SynthVox    ", 2, 1, V(64, 68, 16, 76, 76,104, 20, 32, 48, 82, 64, 118), 64, 90, 36, 20, ENV_PLOS, R_RING),
        ("DeepChoir   ", 1, 1, V(46, 64,  6, 38, 30, 94, 56, 14, 22,124, 64, 118), 48, 96, 62, 14, ENV_SPND, R_BREATH),
        ("CrystalVox  ", 4, 1, V(70, 64,  8, 28,104, 76, 12, 38, 18, 92, 64, 116), 68, 88, 42,  8, ENV_SPND, R_BREATH),
        ("CyberChoir  ", 7, 1, V(64, 64, 54,106, 96,114, 20, 88, 72, 88, 64, 116), 64,102, 30, 26, ENV_AUTO, R_AUTO),
        ("MasterSyr   ", 2, 1, V(64, 74, 18, 66, 74, 98, 26, 26, 40, 86, 64, 118), 64, 94, 40, 18, ENV_PLOS, R_AUTO),
    ]
    for item in choir:
        add(*item)

    assert len(slots) == 128
    return b"".join(slots)


if __name__ == "__main__":
    out_path = sys.argv[1] if len(sys.argv) > 1 else "SYR_KITS.BNK"
    data = build_bank()
    with open(out_path, "wb") as f:
        f.write(data)
    print(f"Wrote {out_path}: {len(data)} bytes ({len(data) // ALIGNED_PATCH_SIZE} SYR1 presets)")
