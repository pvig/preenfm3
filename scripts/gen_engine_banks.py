#!/usr/bin/env python3
"""
Generate 4 curated 128-preset factory .BNK banks for preenfm3-Evo non-FM engines:
  - D909KITS.BNK  (128 TR-909 kits, magic "D909")
  - D606KITS.BNK  (128 TR-606 kits, magic "D606")
  - TB303BNK.BNK  (128 TB-303 + Devilfish + RAT patches, magic "T303")
  - FMINI_V1.BNK  (128 FMini Minimoog VA patches, magic "FMN1")

Binary layout matches firmware/Src/filesystem/EngineStorage.cpp (128 x 1024 B).
"""
import random
import struct

ALIGNED_PATCH_SIZE = 1024

MAGIC_D909 = 0x44393039  # "D909"
MAGIC_D606 = 0x44363036  # "D606"
MAGIC_T303 = 0x54333033  # "T303"
MAGIC_FMN1 = 0x464D4E31  # "FMN1"


def clamp_i(v, lo=0, hi=127):
    return max(lo, min(hi, int(round(v))))


def clamp_f(v, lo=0.0, hi=1.0):
    return max(lo, min(hi, float(v)))


def pack_slot(param_bytes, name, magic):
    slot = bytearray(ALIGNED_PATCH_SIZE)
    n = len(param_bytes)
    slot[0:n] = param_bytes
    name_b = name.encode("ascii", errors="ignore")[:12]
    slot[n:n + len(name_b)] = name_b
    slot[n + 12] = 0
    struct.pack_into("<I", slot, ALIGNED_PATCH_SIZE - 5, magic)
    return bytes(slot)


# =============================================================================
# 1. TR-909 (Drum909Params: uint8_t pots[12][11] = 132 bytes)
# =============================================================================
def d909_default_pots():
    # Exact 9W9 engineering defaults from drum909.c (padded to 11 params/voice)
    return [
        [34, 13, 90, 94,  0, 45,  0, 0, 0, 0, 64],  # 0: BD (Tune,Atk,Dec,Lvl,PDpth,Ptch,Drv,Dist,Rev,Dly,Pan)
        [64, 68, 64, 41, 58, 36,  0, 0, 0, 64, 0],  # 1: SD (Tune,Tone,Snap,Dec,Lvl,Drv,Dist,Rev,Dly,Pan)
        [66, 111, 52, 23, 41, 0,  0, 0, 46, 0, 0],  # 2: LT (Tune,Dec,Lvl,Atk,Drv,Dist,Rev,Dly,Pan)
        [69, 100, 52, 23, 41, 0,  0, 0, 64, 0, 0],  # 3: MT
        [53, 105, 52, 23, 41, 0,  0, 0, 82, 0, 0],  # 4: HT
        [103, 62, 24, 0,  0,  0, 74, 0, 0,  0, 0],  # 5: RS (Lvl,Tune,Drv,Dist,Rev,Dly,Pan)
        [122, 63, 63, 30, 0,  0,  0, 64, 0, 0, 0],  # 6: CP (Lvl,Tune,Tail,Drv,Dist,Rev,Dly,Pan)
        [84,  89, 64, 0,  0,  0,  0, 54, 0, 0, 0],  # 7: CH (Dec,Lvl,Tune,Drv,Dist,Rev,Dly,Pan)
        [97,  80, 64, 0,  0,  0,  0, 74, 0, 0, 0],  # 8: OH
        [64,  47, 108, 0, 0,  0,  0, 44, 0, 0, 0],  # 9: CR (Tune,Lvl,Dec,Drv,Dist,Rev,Dly,Pan)
        [64,  42, 108, 0, 0,  0,  0, 84, 0, 0, 0],  # 10: RD
        [42, 127, 0,  0,  0,  0,  0, 0,  0, 0, 0],  # 11: KIT (Accent,Vel)
    ]


def build_909_bank():
    rng = random.Random(909909)
    families = [
        ("Classic 909", [
            "TR909_Stock", "909_Studio", "909_WarmTap", "909_Punchy",
            "909_Clean", "909_Bright", "909_DeepBD", "909_Snappy",
            "909_RoomKit", "909_Vintage", "909_TightBD", "909_WidePan",
            "909_CrispHH", "909_Classic", "909_SoftAtk", "909_FullKit",
        ], dict(bd_t=0, bd_d=0, bd_drv=0, sd_t=0, sd_snap=0, drv=0, dist=0, hh_t=0, hh_d=0)),
        ("Techno", [
            "Tek_Warehse", "Tek_Berlin", "Tek_Rumble", "Tek_909Hard",
            "Tek_ClubBD", "Tek_Dark909", "Tek_Tresor", "Tek_Peak909",
            "Tek_Drive", "Tek_SubKick", "Tek_Stomp", "Tek_Raw909",
            "Tek_Hammer", "Tek_Tunnel", "Tek_Bunker", "Tek_PeakHr",
        ], dict(bd_t=-10, bd_d=20, bd_drv=55, sd_t=-6, sd_snap=22, drv=48, dist=1, hh_t=10, hh_d=-10)),
        ("House", [
            "Hse_Chicago", "Hse_Classic", "Hse_Garage", "Hse_Deep909",
            "Hse_French", "Hse_Filter", "Hse_Soul909", "Hse_Swing",
            "Hse_Jackin", "Hse_Disco9", "Hse_Funky", "Hse_NY_Club",
            "Hse_WarmBD", "Hse_ClapHse", "Hse_HiHat", "Hse_Groove",
        ], dict(bd_t=6, bd_d=-8, bd_drv=18, sd_t=10, sd_snap=14, drv=16, dist=0, hh_t=14, hh_d=6)),
        ("Electro", [
            "Elec_Detrt", "Elec_Boogie", "Elec_Robot", "Elec_80s909",
            "Elec_Crisp", "Elec_Zapp", "Elec_Cybotr", "Elec_Drexy",
            "Elec_Snap", "Elec_Break", "Elec_Laser", "Elec_Bass9",
            "Elec_Tight", "Elec_Modem", "Elec_Grid", "Elec_Pulse",
        ], dict(bd_t=-4, bd_d=14, bd_drv=25, sd_t=16, sd_snap=32, drv=28, dist=0, hh_t=18, hh_d=-18)),
        ("Acid/Rave", [
            "Acid_909", "Rave_1991", "Rave_Oldskl", "Acid_Squel",
            "Rave_Break", "Acid_303Kt", "Rave_Stab", "Acid_Pump",
            "Rave_Whistl", "Acid_Hard", "Rave_909Drv", "Acid_Raw",
            "Rave_Peak", "Acid_Sub", "Rave_Energy", "Acid_Final",
        ], dict(bd_t=4, bd_d=10, bd_drv=42, sd_t=6, sd_snap=26, drv=38, dist=2, hh_t=8, hh_d=12)),
        ("Industrial", [
            "Ind_Crush", "Ind_Noise9", "Ind_Metal9", "Ind_Distort",
            "Ind_Gabber", "Ind_Overdrv", "Ind_Grind", "Ind_Broken",
            "Ind_Factory", "Ind_Fuzz909", "Ind_Shred", "Ind_Scrap",
            "Ind_Brutal", "Ind_Clip909", "Ind_Doom909", "Ind_Terror",
        ], dict(bd_t=-16, bd_d=28, bd_drv=96, sd_t=-14, sd_snap=40, drv=90, dist=3, hh_t=-12, hh_d=16)),
        ("Minimal", [
            "Min_Micro", "Min_Click9", "Min_DryKit", "Min_Tight9",
            "Min_ShortBD", "Min_TickHH", "Min_RimKit", "Min_Snap9",
            "Min_Clean", "Min_Pocket", "Min_Sparse", "Min_Crisp9",
            "Min_Subtle", "Min_Soft9", "Min_Nano", "Min_Zero",
        ], dict(bd_t=8, bd_d=-36, bd_drv=6, sd_t=18, sd_snap=-12, drv=8, dist=0, hh_t=22, hh_d=-36)),
        ("Dub/Deep", [
            "Dub_Sub909", "Dub_Deep", "Dub_LowEnd", "Dub_Warm9",
            "Dub_Roots", "Dub_Chord9", "Dub_Echo9", "Dub_Heavy",
            "Dub_Analog", "Dub_Smoke", "Dub_Tape9", "Dub_Cavern",
            "Dub_SlowBD", "Dub_DarkHH", "Dub_Mellow", "Dub_Abyss",
        ], dict(bd_t=-20, bd_d=32, bd_drv=22, sd_t=-18, sd_snap=-8, drv=20, dist=0, hh_t=-26, hh_d=18)),
    ]

    slots = []
    for _, names, cfg in families:
        for i, name in enumerate(names):
            pots = d909_default_pots()
            j = (lambda d: 0 if i == 0 else rng.randint(-d, d))
            # BD
            pots[0][0] = clamp_i(pots[0][0] + cfg["bd_t"] + j(10))
            pots[0][1] = clamp_i(pots[0][1] + j(24))
            pots[0][2] = clamp_i(pots[0][2] + cfg["bd_d"] + j(14))
            pots[0][4] = clamp_i(20 if cfg["bd_drv"] > 40 else j(18), 0, 127)
            pots[0][6] = clamp_i(pots[0][6] + cfg["bd_drv"] + j(16))
            pots[0][7] = clamp_i(cfg["dist"] if i % 2 == 0 else 0, 0, 6)
            # SD
            pots[1][0] = clamp_i(pots[1][0] + cfg["sd_t"] + j(12))
            pots[1][1] = clamp_i(pots[1][1] + j(18))
            pots[1][2] = clamp_i(pots[1][2] + cfg["sd_snap"] + j(14))
            pots[1][3] = clamp_i(pots[1][3] + j(16))
            pots[1][5] = clamp_i(pots[1][5] + cfg["drv"] + j(16))
            pots[1][6] = clamp_i(cfg["dist"] if i % 3 == 0 else 0, 0, 6)
            # Toms (LT, MT, HT)
            for t in (2, 3, 4):
                pots[t][0] = clamp_i(pots[t][0] + cfg["bd_t"] // 2 + j(14))
                pots[t][1] = clamp_i(pots[t][1] + cfg["bd_d"] // 2 + j(16))
                pots[t][4] = clamp_i(pots[t][4] + cfg["drv"] // 2 + j(16))
            # RS & CP
            pots[5][1] = clamp_i(pots[5][1] + cfg["sd_t"] + j(14))
            pots[5][2] = clamp_i(pots[5][2] + cfg["drv"] // 2 + j(16))
            pots[6][1] = clamp_i(pots[6][1] + j(14))
            pots[6][2] = clamp_i(pots[6][2] + cfg["hh_d"] + j(18))
            pots[6][3] = clamp_i(pots[6][3] + cfg["drv"] // 2 + j(16))
            # CH, OH, CR, RD
            for h in (7, 8):
                pots[h][0] = clamp_i(pots[h][0] + cfg["hh_d"] + j(14))
                pots[h][2] = clamp_i(pots[h][2] + cfg["hh_t"] + j(12))
                pots[h][3] = clamp_i(pots[h][3] + cfg["drv"] // 2 + j(12))
            for c in (9, 10):
                pots[c][0] = clamp_i(pots[c][0] + cfg["hh_t"] + j(14))
                pots[c][2] = clamp_i(pots[c][2] + cfg["hh_d"] + j(16))
            # KIT Accent
            pots[11][0] = clamp_i(42 + cfg["drv"] // 3 + j(16))

            raw = bytes(b for row in pots for b in row)
            assert len(raw) == 132
            slots.append(pack_slot(raw, name, MAGIC_D909))

    assert len(slots) == 128
    return b"".join(slots)


# =============================================================================
# 2. TR-606 Drumatix + DR-110 Hats/Cym/Clap (Drum606Params: uint8_t val[38])
# =============================================================================
def d606_default_vals():
    return [
        112, 56, 58, 64,            # BD: Lvl, Tune, Dec, Click
        104, 62, 54, 88,            # SD: Lvl, Tune, Dec, Snappy
        96,  52, 58,                # LT: Lvl, Tune, Dec
        96,  66, 52,                # HT: Lvl, Tune, Dec
        88,  38, 72, 48, 56,        # CH: Lvl, Dec, Tone, Reso, Noise (DR-110)
        90,  72, 72, 48, 58,        # OH: Lvl, Dec, Tone, Reso, Noise (DR-110)
        86,  84, 68, 54, 68, 52,    # CY: Lvl, Dec, Tone, Reso, Mix, Noise (DR-110)
        96,  64, 24, 64,            # KIT: Accent, Metal, Drive, Spread
        104, 64, 56, 56,            # CP: Lvl, Tone, Dec, Spread (DR-110 Clap)
    ]


def build_606_bank():
    rng = random.Random(606606)
    families = [
        ("Classic 606", [
            "TR606_Stock", "606_Drumatx", "606_Vintage", "606_Crisp",
            "606_Warm", "606_Studio", "606_Punchy", "606_Bright",
            "606_Tight", "606_Analog", "606_Clean", "606_SoftBD",
            "606_Snappy", "606_Classic", "606_WideTom", "606_Full",
        ], dict(bd_t=0, bd_d=0, sd_t=0, sd_sn=0, hh_d=0, hh_t=0, reso=0, nz=0, met=0, drv=0, sprd=0, cp_t=0, cp_d=0, cp_s=0)),
        ("Electro/Acid", [
            "606_Acid", "606_Electro", "606_303Mate", "606_Detroit",
            "606_Robot", "606_Boogie", "606_Snap", "606_Laser",
            "606_Sizzle", "606_Funk", "606_Break", "606_80sClub",
            "606_Sharp", "606_Zapp", "606_Pulse", "606_Neon",
        ], dict(bd_t=-6, bd_d=14, sd_t=12, sd_sn=24, hh_d=-8, hh_t=14, reso=12, nz=12, met=10, drv=22, sprd=10, cp_t=18, cp_d=-8, cp_s=-12)),
        ("Crisp/Tight", [
            "606_Micro", "606_Click", "606_DrySnap", "606_Minimal",
            "606_ShortBD", "606_TickHH", "606_FastCym", "606_Pocket",
            "606_CleanHH", "606_LaserBD", "606_Needle", "606_Trim",
            "606_Zero", "606_Nano", "606_Sparse", "606_Pin",
        ], dict(bd_t=10, bd_d=-26, sd_t=16, sd_sn=-10, hh_d=-22, hh_t=20, reso=-12, nz=-14, met=14, drv=-10, sprd=-8, cp_t=26, cp_d=-28, cp_s=-22)),
        ("Metallic/Reso", [
            "606_Metal", "606_RingHat", "606_BellCym", "606_Shimmer",
            "606_Glass", "606_TinCan", "606_Steel", "606_Clang",
            "606_Chime", "606_ResoKit", "606_RazorHH", "606_Copper",
            "606_Bronze", "606_Iron606", "606_Alloy", "606_Gamelan",
        ], dict(bd_t=4, bd_d=4, sd_t=10, sd_sn=16, hh_d=14, hh_t=8, reso=48, nz=-32, met=28, drv=12, sprd=34, cp_t=32, cp_d=10, cp_s=18)),
        ("Dirty/Drive", [
            "606_Overdrv", "606_Crunch", "606_TapeSat", "606_Raw606",
            "606_LoFi", "606_Gritty", "606_Punk606", "606_Industr",
            "606_Trash", "606_Fuzz606", "606_Clip", "606_Smash",
            "606_Noise6", "606_Dirt", "606_Rave606", "606_Brutal",
        ], dict(bd_t=-12, bd_d=20, sd_t=-8, sd_sn=28, hh_d=8, hh_t=-8, reso=20, nz=34, met=-12, drv=82, sprd=18, cp_t=-14, cp_d=18, cp_s=24)),
        ("Airy/Noisy", [
            "606_AirHats", "606_SandHH", "606_Brush", "606_Vinyl",
            "606_Breath", "606_SilkCym", "606_Mist", "606_WhiteNz",
            "606_SoftCym", "606_Shaker", "606_Spray", "606_Hiss606",
            "606_Cloud", "606_Dust", "606_Breeze", "606_Static",
        ], dict(bd_t=-4, bd_d=6, sd_t=4, sd_sn=32, hh_d=12, hh_t=16, reso=-18, nz=58, met=4, drv=6, sprd=-12, cp_t=12, cp_d=28, cp_s=14)),
        ("Dub/Sub", [
            "606_SubBD", "606_DubKit", "606_Deep", "606_Low606",
            "606_DarkCym", "606_WarmSub", "606_Roots", "606_Heavy",
            "606_Hollow", "606_Bass606", "606_Shadow", "606_Night",
            "606_Abyss", "606_Smoke", "606_Mellow", "606_Cavern",
        ], dict(bd_t=-24, bd_d=34, sd_t=-18, sd_sn=-14, hh_d=18, hh_t=-28, reso=10, nz=14, met=-34, drv=18, sprd=-22, cp_t=-28, cp_d=34, cp_s=28)),
        ("CircuitBent", [
            "606_Bent1", "606_WeirdMt", "606_AlienHH", "606_Modded",
            "606_Detuned", "606_Glitch6", "606_Squeak", "606_Warp606",
            "606_Mutant", "606_Radio", "606_Bleep6", "606_Chaos6",
            "606_Laser6", "606_DroneCy", "606_Cyber6", "606_Omega6",
        ], dict(bd_t=22, bd_d=24, sd_t=24, sd_sn=20, hh_d=28, hh_t=-14, reso=56, nz=24, met=44, drv=46, sprd=52, cp_t=24, cp_d=22, cp_s=36)),
    ]

    slots = []
    for _, names, cfg in families:
        for i, name in enumerate(names):
            v = d606_default_vals()
            j = (lambda d: 0 if i == 0 else rng.randint(-d, d))
            v[1]  = clamp_i(v[1]  + cfg["bd_t"] + j(12))   # BD Tune
            v[2]  = clamp_i(v[2]  + cfg["bd_d"] + j(14))   # BD Decay
            v[3]  = clamp_i(v[3]  + j(24))                 # BD Click
            v[5]  = clamp_i(v[5]  + cfg["sd_t"] + j(12))   # SD Tune
            v[6]  = clamp_i(v[6]  + cfg["bd_d"] // 2 + j(14))
            v[7]  = clamp_i(v[7]  + cfg["sd_sn"] + j(16))  # SD Snappy
            v[9]  = clamp_i(v[9]  + cfg["bd_t"] // 2 + j(14))  # LT Tune
            v[10] = clamp_i(v[10] + cfg["bd_d"] // 2 + j(14))
            v[12] = clamp_i(v[12] + cfg["sd_t"] // 2 + j(14))  # HT Tune
            v[13] = clamp_i(v[13] + cfg["bd_d"] // 2 + j(14))
            # CH
            v[15] = clamp_i(v[15] + cfg["hh_d"] + j(10))
            v[16] = clamp_i(v[16] + cfg["hh_t"] + j(14))
            v[17] = clamp_i(v[17] + cfg["reso"] + j(16))
            v[18] = clamp_i(v[18] + cfg["nz"] + j(14))
            # OH
            v[20] = clamp_i(v[20] + cfg["hh_d"] + j(14))
            v[21] = clamp_i(v[21] + cfg["hh_t"] + j(14))
            v[22] = clamp_i(v[22] + cfg["reso"] + j(16))
            v[23] = clamp_i(v[23] + cfg["nz"] + j(14))
            # CY
            v[25] = clamp_i(v[25] + cfg["hh_d"] + j(16))
            v[26] = clamp_i(v[26] + cfg["hh_t"] + j(14))
            v[27] = clamp_i(v[27] + cfg["reso"] + j(16))
            v[28] = clamp_i(v[28] + j(28))                 # CY Mix
            v[29] = clamp_i(v[29] + cfg["nz"] + j(14))
            # KIT
            v[30] = clamp_i(v[30] + j(20))                 # Accent
            v[31] = clamp_i(v[31] + cfg["met"] + j(16))    # Metal
            v[32] = clamp_i(v[32] + cfg["drv"] + j(16))    # Drive
            v[33] = clamp_i(v[33] + cfg["sprd"] + j(16))   # Spread
            # CP (DR-110 Hand Clap)
            v[34] = clamp_i(v[34] + j(12))                 # CP Level
            v[35] = clamp_i(v[35] + cfg["cp_t"] + j(16))   # CP Tone
            v[36] = clamp_i(v[36] + cfg["cp_d"] + j(16))   # CP Decay
            v[37] = clamp_i(v[37] + cfg["cp_s"] + j(16))   # CP Spread

            raw = bytes(v)
            assert len(raw) == 38
            slots.append(pack_slot(raw, name, MAGIC_D606))

    assert len(slots) == 128
    return b"".join(slots)


# =============================================================================
# 3. TB-303 + Devilfish + RAT (Tb303Params: 18 floats = 72 bytes)
# =============================================================================
def build_303_bank():
    rng = random.Random(303303)
    families = [
        ("Classic Acid Saw", [
            "Acid_Saw_01", "Phuture_303", "ChicagoAcid", "ClassicSaw",
            "LiquidAcid", "Bubbly_303", "SquelchSaw", "TightAcid",
            "DeepAcidSaw", "BrightSaw", "ResoSweep", "Punchy303",
            "FunkyAcid", "Bounce303", "HypnoSaw", "PureTB303",
        ], dict(wave=0.0, cut=0.42, res=0.68, env=0.65, dec=0.45, acc=0.70, dev=0.0, drv_m=0.0, drv=0.0, mix=1.0, os=1.0)),
        ("Square Acid", [
            "Acid_Sqr_01", "Hollow303", "SquareBite", "WoodySqr",
            "RubberSqr", "DeepSquare", "SquelchSqr", "MinimalSqr",
            "ElectroSqr", "SubSquare", "PunchSqr", "FunkSquare",
            "DarkSquare", "BubblySqr", "CrispSqr", "PureSquare",
        ], dict(wave=1.0, cut=0.45, res=0.62, env=0.60, dec=0.48, acc=0.65, dev=0.0, drv_m=0.0, drv=0.0, mix=1.0, os=1.0)),
        ("Devilfish", [
            "Devil_Scream", "Devil_Long", "Devil_Snap", "Devil_FMish",
            "Devil_Slide", "Devil_Soft", "Devil_Sub", "Devil_Acid",
            "Devil_Bite", "Devil_Growl", "Devil_Whip", "Devil_Sqr",
            "Devil_Liquid", "Devil_Sharp", "Devil_Deep", "Devil_Max",
        ], dict(wave=0.0, cut=0.38, res=0.84, env=0.78, dec=0.62, acc=0.82, dev=1.0, drv_m=0.0, drv=0.22, mix=0.85, os=1.0)),
        ("ProCo RAT", [
            "RAT_Classic", "RAT_HardAcd", "RAT_Tekno", "RAT_Screamer",
            "RAT_Fuzz303", "RAT_Square", "RAT_Rave92", "RAT_Bite",
            "RAT_Crunch", "RAT_Berlin", "RAT_Devil", "RAT_SubGrit",
            "RAT_Raw303", "RAT_Satur8", "RAT_Lead", "RAT_Mayhem",
        ], dict(wave=0.0, cut=0.46, res=0.74, env=0.72, dec=0.50, acc=0.78, dev=0.0, drv_m=1.0, drv=0.68, mix=0.88, os=1.0)),
        ("Soft Overdrive", [
            "Warm_303", "Tape_Acid", "Tube_Bass", "SmoothDrive",
            "Fat_Saw303", "AnalogWarm", "PunchDrive", "VelvetAcid",
            "Club_303", "HouseAcid", "DeepDrive", "FunkyDrive",
            "Creamy303", "ThickSqr", "Mojo_303", "StudioAcid",
        ], dict(wave=0.0, cut=0.48, res=0.58, env=0.55, dec=0.52, acc=0.62, dev=0.0, drv_m=0.0, drv=0.48, mix=0.78, os=1.0)),
        ("Deep Sub/Dub", [
            "Sub_303", "Dub_Bass303", "LowEnd_303", "Dark_Saw",
            "Dark_Square", "HollowSub", "Bassment303", "Mellow303",
            "RoundBass", "Roots_303", "DeepPulse", "WarmSub303",
            "NightBass", "Rumble303", "HeavySub", "Abyss_303",
        ], dict(wave=1.0, cut=0.18, res=0.32, env=0.32, dec=0.68, acc=0.45, dev=0.0, drv_m=0.0, drv=0.18, mix=0.65, os=0.0)),
        ("Lo-Fi /2 & /4", [
            "LoFi_Half1", "LoFi_Half2", "LoFi_Qtr1", "LoFi_Qtr2",
            "Rave_24k", "Rave_12k", "Crunch_24k", "Crunch_12k",
            "SP1200_303", "Oldskl_24k", "Oldskl_12k", "Dirty_Qtr",
            "Eco_Acid1", "Eco_Acid2", "Eco_RAT_12k", "Eco_Sub_12k",
        ], dict(wave=0.0, cut=0.44, res=0.70, env=0.66, dec=0.48, acc=0.72, dev=0.0, drv_m=1.0, drv=0.38, mix=0.80, os=-1.0)),
        ("Liquid/Lead", [
            "LiquidLead", "SlideSolo", "SoftAtk303", "AcidPad303",
            "GlideLead", "Singing303", "HighResLd", "Laser303",
            "VocalAcid", "Dreamy303", "SlowSwell", "RubberLead",
            "Siren_303", "HypnoLead", "SpaceAcid", "Cosmic303",
        ], dict(wave=0.0, cut=0.56, res=0.80, env=0.74, dec=0.74, acc=0.76, dev=1.0, drv_m=0.0, drv=0.25, mix=0.75, os=1.0)),
    ]

    slots = []
    for fam_idx, (_, names, cfg) in enumerate(families):
        for i, name in enumerate(names):
            j = (lambda d: 0.0 if i == 0 else rng.uniform(-d, d))
            wave = cfg["wave"]
            if fam_idx in (2, 3, 4, 6, 7) and (i % 3 == 2):
                wave = 1.0 - wave
            os_val = cfg["os"]
            if fam_idx == 6:
                os_val = -2.0 if (i % 2 == 1) else -1.0  # alternate /2 and /4!
            dev = cfg["dev"]
            if fam_idx == 3 and i >= 10:
                dev = 1.0

            vals = [
                clamp_f(cfg["cut"] + j(0.16)),          # cutoff
                clamp_f(cfg["res"] + j(0.14)),          # resonance
                clamp_f(cfg["env"] + j(0.16)),          # envMod
                clamp_f(cfg["dec"] + j(0.18)),          # decay
                clamp_f(cfg["acc"] + j(0.15)),          # accent
                0.85,                                   # volume
                wave,                                   # waveform
                0.5,                                    # tuning (440 Hz)
                dev,                                    # devil
                clamp_f(0.55 + j(0.28)),                # normalDecay
                clamp_f(0.42 + j(0.25)),                # accentDecay
                clamp_f(0.50 + j(0.30)),                # feedbackHpf
                clamp_f((0.45 if fam_idx == 7 else 0.05) + abs(j(0.18))),  # softAttack
                clamp_f((0.68 if fam_idx == 7 else 0.32) + j(0.22)),       # slideTime
                cfg["drv_m"],                           # driveModel
                clamp_f(cfg["drv"] + j(0.18)),          # drive
                clamp_f(cfg["mix"] + j(0.12)),          # driveMix
                os_val,                                 # oversampling (-2..2)
            ]
            raw = struct.pack("<18f", *vals)
            assert len(raw) == 72
            slots.append(pack_slot(raw, name, MAGIC_T303))

    assert len(slots) == 128
    return b"".join(slots)


# =============================================================================
# 4. FMini Minimoog VA (FminiParams: 14 int16_t = 28 bytes)
#    wave (0..6: Saw,Sqr,Tri,Sin,PWM,SYNC,SUB), dtn, mix, nois,
#    cut, res, drv, ktr, ftype (0 LP,1 BP,2 HP), fenv (-64..63),
#    atk, dec, sus, rel
# =============================================================================
def build_fmini_bank():
    rng = random.Random(19701970)
    # wave: 0=Saw, 1=Sqr, 2=Tri, 3=Sin, 4=PWM, 5=SYNC, 6=SUB
    families = [
        ("Moog Bass", [
            "Mini_Bass1", "Funk_Moog", "Sub_Ladder", "Fat_SawBs",
            "Parliament", "StevieBass", "Punch_Moog", "Acid_Moog",
            "Deep_Sub", "RubberBass", "Reese_Mini", "SquareBass",
            "OctaveBass", "Drive_Bass", "Dark_Moog", "House_Bass",
        ], dict(waves=[0, 6, 1, 4], dtn=24, mix=78, nois=4, cut=38, res=36, drv=42, ktr=45, ft=0, fenv=38, atk=0, dec=44, sus=32, rel=22)),
        ("Classic Leads", [
            "Lucky_Lead", "Mini_Lead1", "Prog_Solo", "Funk_Lead",
            "Warm_SawLd", "SquareLead", "Sync_Lead", "ScreamerLd",
            "Smooth_Tri", "WhistleLd", "Fat_Unison", "Bite_Lead",
            "G_Funk_Ld", "Jazz_Lead", "Cyber_Lead", "Hero_Lead",
        ], dict(waves=[0, 1, 5, 2], dtn=32, mix=84, nois=6, cut=72, res=44, drv=36, ktr=82, ft=0, fenv=28, atk=4, dec=54, sus=88, rel=34)),
        ("Warm Pads", [
            "Warm_Pad1", "AnalogPad", "Silk_PWM", "VelvetPad",
            "Dream_Moog", "Dark_Cloud", "Slow_SawPd", "Lush_Strings",
            "Glass_Pad", "Deep_Space", "Soft_TriPd", "Choir_Moog",
            "Tape_Pad", "Drift_Pad", "Sunset_Pad", "Ocean_Pad",
        ], dict(waves=[4, 0, 2, 1], dtn=46, mix=92, nois=12, cut=54, res=24, drv=18, ktr=60, ft=0, fenv=22, atk=68, dec=76, sus=92, rel=84)),
        ("Plucks & Arps", [
            "Mini_Pluck", "Arp_Saw", "Wood_Pluck", "KalimbaVA",
            "Stab_Moog", "Short_Sqr", "Bell_Pluck", "BouncyArp",
            "TechnoStab", "CrispPluck", "Harp_VA", "Pizz_Moog",
            "Acid_Pluck", "MarimbaVA", "SnappyArp", "LaserPluck",
        ], dict(waves=[0, 1, 2, 4], dtn=22, mix=72, nois=8, cut=34, res=42, drv=26, ktr=70, ft=0, fenv=48, atk=0, dec=34, sus=0, rel=26)),
        ("Brass & Keys", [
            "Moog_Brass", "Poly_Brass", "SynthKeys1", "Clav_Moog",
            "Organ_Mini", "EP_Warm", "Horn_Sect", "Jump_Brass",
            "Blade_Brss", "Funk_Clav", "Wurli_VA", "Pipe_Organ",
            "Fanfare", "Soft_Keys", "VintageBr", "Retro_Key",
        ], dict(waves=[0, 4, 1, 2], dtn=28, mix=86, nois=4, cut=46, res=30, drv=28, ktr=76, ft=0, fenv=42, atk=18, dec=60, sus=74, rel=38)),
        ("PWM & Sync", [
            "PWM_Sweep", "Sync_Tear", "HardSync1", "PWM_Bass",
            "PWM_Lead", "Sync_Bass", "MetallicSy", "LiquidPWM",
            "Fat_PWM", "Rave_Sync", "LaserSync", "AlienSync",
            "Crisp_PWM", "GrowlSync", "HollowPWM", "Sync_Stab",
        ], dict(waves=[4, 5], dtn=48, mix=96, nois=8, cut=64, res=54, drv=48, ktr=74, ft=0, fenv=44, atk=6, dec=52, sus=66, rel=36)),
        ("BP/HP Textures", [
            "BP_Sweep", "HP_Shimmer", "Vocal_BP", "Air_Pad_HP",
            "Thin_Acid", "Radio_BP", "Glass_HP", "Hollow_BP",
            "Whisper_HP", "Nasal_Lead", "Band_Pluck", "Crisp_HP",
            "Wind_BP", "Mist_HP", "Reso_Band", "Ice_Chime",
        ], dict(waves=[0, 4, 1, 5], dtn=38, mix=88, nois=24, cut=62, res=68, drv=30, ktr=68, ft=1, fenv=32, atk=28, dec=62, sus=64, rel=58)),
        ("Noise & Sci-Fi", [
            "Wind_Sweep", "Laser_Zap", "Sub_Drop", "Noise_Hit",
            "Alien_Vox", "Space_Srn", "Riser_VA", "Robot_Bzp",
            "Static_Dr", "UFO_Glide", "ThunderVA", "Plasma_FX",
            "Reso_Ping", "Chaos_VA", "Cyber_Hit", "Void_Drone",
        ], dict(waves=[5, 3, 1, 0], dtn=76, mix=96, nois=74, cut=58, res=96, drv=64, ktr=50, ft=0, fenv=-48, atk=16, dec=68, sus=36, rel=72)),
    ]

    slots = []
    for fam_idx, (_, names, cfg) in enumerate(families):
        for i, name in enumerate(names):
            j = (lambda d: 0 if i == 0 else rng.randint(-d, d))
            wave = cfg["waves"][i % len(cfg["waves"])]
            ft = cfg["ft"]
            if fam_idx == 6:
                ft = 1 if (i % 2 == 0) else 2  # BP / HP
            fenv = cfg["fenv"]
            if fam_idx == 7 and (i % 2 == 0):
                fenv = abs(fenv)  # mix positive & negative filter env sweeps!

            vals = [
                wave,
                clamp_i(cfg["dtn"]  + j(16)),
                clamp_i(cfg["mix"]  + j(18)),
                clamp_i(cfg["nois"] + j(12)),
                clamp_i(cfg["cut"]  + j(18)),
                clamp_i(cfg["res"]  + j(18)),
                clamp_i(cfg["drv"]  + j(18)),
                clamp_i(cfg["ktr"]  + j(18)),
                ft,
                clamp_i(fenv + j(14), -64, 63),
                clamp_i(cfg["atk"]  + j(14)),
                clamp_i(cfg["dec"]  + j(16)),
                clamp_i(cfg["sus"]  + j(18)),
                clamp_i(cfg["rel"]  + j(16)),
            ]
            raw = struct.pack("<14h", *vals)
            assert len(raw) == 28
            slots.append(pack_slot(raw, name, MAGIC_FMN1))

    assert len(slots) == 128
    return b"".join(slots)


if __name__ == "__main__":
    import sys
    only = sys.argv[1] if len(sys.argv) > 1 else None
    banks = [
        ("D909KITS.BNK", build_909_bank, MAGIC_D909, 132),
        ("D606KITS.BNK", build_606_bank, MAGIC_D606, 38),
        ("TB303BNK.BNK", build_303_bank, MAGIC_T303, 72),
        ("FMINI_V1.BNK", build_fmini_bank, MAGIC_FMN1, 28),
    ]
    for path, builder, magic, name_off in banks:
        if only and only.upper() not in path:
            continue
        data = builder()
        with open(path, "wb") as f:
            f.write(data)
        assert len(data) == 128 * ALIGNED_PATCH_SIZE
        s0 = data[0:ALIGNED_PATCH_SIZE]
        s127 = data[127 * ALIGNED_PATCH_SIZE:128 * ALIGNED_PATCH_SIZE]
        m0, = struct.unpack_from("<I", s0, ALIGNED_PATCH_SIZE - 5)
        m127, = struct.unpack_from("<I", s127, ALIGNED_PATCH_SIZE - 5)
        assert m0 == magic and m127 == magic
        n0 = s0[name_off:name_off + 13].split(b"\x00")[0].decode()
        n127 = s127[name_off:name_off + 13].split(b"\x00")[0].decode()
        print(f"OK {path:<14} ({len(data)} B)  magic=0x{magic:08X}  #001={n0:<12}  #128={n127}")
