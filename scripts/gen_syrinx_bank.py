#!/usr/bin/env python3
"""
Generate SYR_KITS.BNK — 128 Bioacoustic & Dual-Formant Creature Kits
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
"""
import random
import struct
import sys

ALIGNED_PATCH_SIZE = 1024
SYRINX_PRESET_MAGIC = 0x53595231  # "SYR1"


def clamp(v, lo=0, hi=127):
    return max(lo, min(hi, int(round(v))))


def V(tune, gest, pulse, feral, throat, cavq, breath, fm_ratio, fm_depth, decay, pan, lvl):
    return [
        clamp(tune), clamp(gest), clamp(pulse), clamp(feral),
        clamp(throat), clamp(cavq), clamp(breath), clamp(fm_ratio),
        clamp(fm_depth), clamp(decay), clamp(pan), clamp(lvl),
    ]


def pack_syr_slot(name, voices, scale=64, width=82, slew=38, harmonic=0,
                  arch_sel=2, drive=16, kit_level=114, preset_id=0):
    slot = bytearray(ALIGNED_PATCH_SIZE)
    pos = 0
    for v in voices:
        assert len(v) == 12
        for b in v:
            slot[pos] = clamp(b)
            pos += 1
    assert pos == 96

    glob = [
        clamp(scale), clamp(width), clamp(slew),
        1 if harmonic else 0, clamp(arch_sel, 0, 7),
        clamp(drive), clamp(kit_level), clamp(preset_id, 0, 3),
    ] + [0] * 16
    for b in glob:
        slot[pos] = b
        pos += 1
    assert pos == 120

    name_bytes = name.encode("ascii", errors="ignore")[:12]
    slot[120:120 + len(name_bytes)] = name_bytes
    slot[120 + 12] = 0

    struct.pack_into("<I", slot, ALIGNED_PATCH_SIZE - 5, SYRINX_PRESET_MAGIC)
    return bytes(slot)


# Base 8-creature laboratory kit (50 Hz .. 8.5 kHz)
BASE_LAB = [
    V(64, 64, 24,  78,  14,  88,  40,  40,  74,  84, 58, 118),  # GRW: deep frog/sub growl
    V(64, 24,  7,  24,  38,  72,  62,   8,  18, 118, 72, 116),  # WHL: mournful whale
    V(64, 72, 12,  68,  76,  94,  32,  20,  42,  64, 50, 116),  # VOX: talking nasal cavity
    V(64, 28,108, 108,  68,  84,  82, 114, 108,  62, 66, 114),  # CRW: harsh crow squawk
    V(64, 78, 12,   8,  92,  48,   6,  30,  10,  44, 46, 114),  # MRL: pure flute whistle
    V(64, 20, 18,  46, 108,  66,  24,  74,  54,  82, 78, 112),  # GUL: wide gull siren
    V(64, 18, 86,  56, 118,  90,   8,  82,  36,  22, 84, 108),  # INS: bat sonar / insect
    V(64, 78, 72, 114,  96,  96,  28, 100,  70,  28, 64, 118),  # STR: bicameral starling
]


def mutate_voices(base, rng, tune_sp=8, gest_sp=22, pulse_sp=20, feral_sp=22,
                  throat_sp=26, cavq_sp=22, breath_sp=20, fm_sp=24, dec_sp=20,
                  force_feral=None, force_throat=None, force_breath=None, force_pulse=None):
    out = []
    for idx, v in enumerate(base):
        nv = list(v)
        nv[0] = clamp(nv[0] + rng.randint(-tune_sp, tune_sp))
        nv[1] = clamp(nv[1] + rng.randint(-gest_sp, gest_sp))
        nv[2] = clamp((force_pulse if force_pulse is not None else nv[2]) + rng.randint(-pulse_sp, pulse_sp))
        nv[3] = clamp((force_feral if force_feral is not None else nv[3]) + rng.randint(-feral_sp, feral_sp))
        nv[4] = clamp((force_throat if force_throat is not None else nv[4]) + rng.randint(-throat_sp, throat_sp))
        nv[5] = clamp(nv[5] + rng.randint(-cavq_sp, cavq_sp), 18, 127)
        nv[6] = clamp((force_breath if force_breath is not None else nv[6]) + rng.randint(-breath_sp, breath_sp))
        nv[7] = clamp(nv[7] + rng.randint(-fm_sp, fm_sp))
        nv[8] = clamp(nv[8] + rng.randint(-fm_sp, fm_sp))
        nv[9] = clamp(nv[9] + rng.randint(-dec_sp, dec_sp), 12, 127)
        nv[10] = clamp(nv[10] + rng.randint(-20, 20))
        out.append(nv)
    return out


def build_bank():
    rng = random.Random(202612291)
    slots = []

    families = [
        # 1. Frogs, Toads & Sub-Bass Leviathans (001-016)
        (["BullFrog", "ToadBass", "Leviathan", "BogPulse",
          "DeepThroat", "SwampCry", "SubGrowl", "MudBeast",
          "GeckoBass", "RibbitLab", "BassSac", "PondPulse",
          "FrogDrum", "OrganicSub", "DarkThroat", "CaveGroan"],
         0, 0, (42, 76, 48, 34, 118, 0),
         dict(tune_sp=10, pulse_sp=14, force_feral=86, force_throat=18, force_breath=44, dec_sp=26)),

        # 2. Whales, Cetaceans & Underwater Sonar (017-032)
        (["BlueWhale", "Humpback", "SonarPing", "AbyssCall",
          "OrcaCry", "Beluga", "Dolphin", "DeepOcean",
          "SubSonar", "SeaGhost", "TideVoice", "CoralEcho",
          "WhaleSong", "KelpCalls", "Bathys", "OceanLab"],
         0, 1, (52, 92, 62, 14, 116, 1),
         dict(tune_sp=8, gest_sp=28, force_pulse=10, force_feral=32, force_throat=40, force_breath=58, dec_sp=24)),

        # 3. Talking Creatures, Vowels & Nasal Voices (033-048)
        (["VocalApe", "TalkingVox", "FormantCat", "AlienSpeak",
          "RobotBird", "ThroatVox", "ChatterBox", "Gibberish",
          "NasalCry", "MouthHarp", "SyriVox", "BabyDino",
          "ParrotLab", "SpeakClick", "VowelSet", "CyberVox"],
         0, 2, (64, 88, 34, 24, 116, 2),
         dict(tune_sp=10, force_feral=84, force_throat=78, cavq_sp=26, fm_sp=28)),

        # 4. Crows, Wolves, Growls & Wild Beasts (049-064)
        (["RavenCroak", "WolfHowl", "JaySquawk", "HoundGrowl",
          "BeastRoar", "CrowFlock", "HyenaCall", "Banshee",
          "HarborGull", "StormCry", "WildSnarl", "EagleScrea",
          "Jackal", "CliffBirds", "DarkBeast", "FeralLab"],
         0, 3, (56, 94, 42, 36, 114, 0),
         dict(tune_sp=10, gest_sp=30, force_feral=104, force_breath=74, fm_sp=34)),

        # 5. Pure Woodland Songbirds & Flutes (065-080)
        (["DawnWoods", "Blackbird", "CuckooPair", "NightOwl",
          "SpringCall", "Canary", "FinchFlute", "MeadowSong",
          "MossGrove", "PureBirds", "RobinCry", "BirchAir",
          "QuietWoods", "FluteCall", "ValleyBird", "CleanLab"],
         0, 4, (68, 76, 40, 8, 114, 0),
         dict(tune_sp=6, force_feral=16, force_throat=90, force_breath=14, fm_sp=12)),

        # 6. Bats, Insects, Stridulations & High Sonar (081-096)
        (["BatSonar", "CicadaBuzz", "CricketSet", "WaspTrill",
          "GlassBug", "Mantis", "Locust", "Mosquito",
          "HyperChirp", "TinyWings", "Ultrason", "Beetle",
          "Firefly", "MothPulse", "InsectLab", "NanoSonar"],
         0, 6, (82, 84, 22, 18, 110, 0),
         dict(tune_sp=10, force_pulse=88, force_feral=68, force_throat=116, dec_sp=14)),

        # 7. Starling Bicameral & Glitch Articulations (097-112)
        (["Starling", "ClickChoir", "SplitMem", "AsyncTalk",
          "BioGlitch", "Sturnus", "MimicLab", "DataChirp",
          "MetalWing", "WirePerch", "CircuitStr", "MicroClick",
          "RadioBird", "GlitchVox", "HyperSyr", "RawBicam"],
         0, 7, (64, 108, 22, 42, 112, 3),
         dict(tune_sp=12, pulse_sp=30, force_feral=112, throat_sp=38, fm_sp=36)),

        # 8. Harmonized Vocal & Creature Choir (113-128)
        (["HarmBass", "VocalChoir", "WhaleChoir", "MetalVox",
          "SciFiVoice", "HarmFrog", "FormantPad", "ScaleBeast",
          "AlienChoir", "BirdOrgan", "ThroatPad", "SynthVox",
          "DeepChoir", "CrystalVox", "CyberChoir", "MasterSyr"],
         1, 2, (64, 96, 42, 18, 114, 2),
         dict(tune_sp=4, feral_sp=24, throat_sp=34, dec_sp=26)),
    ]

    for names, harm, arch_sel, (scale, wid, slew, drv, lvl, pid), mut_kw in families:
        for i, name in enumerate(names):
            if i == 0 and harm == 0 and pid == 0 and arch_sel == 0:
                voices = [list(v) for v in BASE_LAB]
            else:
                voices = mutate_voices(BASE_LAB, rng, **mut_kw)
            slots.append(pack_syr_slot(
                name=name,
                voices=voices,
                scale=clamp(scale + rng.randint(-6, 6)),
                width=clamp(wid + rng.randint(-12, 12)),
                slew=clamp(slew + rng.randint(-10, 12)),
                harmonic=harm,
                arch_sel=arch_sel,
                drive=clamp(drv + rng.randint(-6, 12)),
                kit_level=lvl,
                preset_id=pid,
            ))

    assert len(slots) == 128
    return b"".join(slots)


if __name__ == "__main__":
    out_path = sys.argv[1] if len(sys.argv) > 1 else "SYR_KITS.BNK"
    data = build_bank()
    with open(out_path, "wb") as f:
        f.write(data)
    print(f"Wrote {out_path}: {len(data)} bytes ({len(data) // ALIGNED_PATCH_SIZE} SYR1 presets)")
