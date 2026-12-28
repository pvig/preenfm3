#!/usr/bin/env python3
"""
Generate ORG_KITS.BNK — 128 Playable Acoustic & Modal Percussion Kits
for preenfm3-Evo ("ORG1" 120-byte OrgParams format).

Voices:
  0: Kick  (Surdo / Cajon Bass / Log Bass)
  1: Wood  (Woodblock / Clave / Rim Slap)
  2: Tabla (Tuned Hand Drum / Conga / Tabla)
  3: LogDr (Tuned Modal Bar / Marimba / Kalimba)
  4: Bongo (High Hand Drum when Rate<32, Guiro scrape when Rate>=32)
  5: Shakr (Tight Groove Shaker / Cabasa / Rainstick)
  6: Tamb  (Tambourine / Pandeiro)
  7: Bells (Agogo / Crystal Bell when Rate<32, Sleigh Bells when Rate>=32)
"""
import random
import struct
import sys

ALIGNED_PATCH_SIZE = 1024
ORG_PRESET_MAGIC = 0x4F524731  # "ORG1"

DEST_TUNE   = 0
DEST_RATE   = 1
DEST_DAMP   = 2
DEST_CUTOFF = 3
DEST_ALL    = 4


def clamp(v, lo=0, hi=127):
    return max(lo, min(hi, int(round(v))))


def V(tune, rate, human, length, curve, malet, damp, spread, body, tone, pan, lvl):
    return [
        clamp(tune), clamp(rate), clamp(human), clamp(length),
        clamp(curve), clamp(malet), clamp(damp), clamp(spread),
        clamp(body), clamp(tone), clamp(pan), clamp(lvl),
    ]


def pack_org_slot(name, voices, drive, width, swarm, lfo_rate, lfo_depth,
                  lfo_dest, slew, kit_level, preset_id, cutoff=64, reso=24):
    slot = bytearray(ALIGNED_PATCH_SIZE)
    pos = 0
    for v in voices:
        assert len(v) == 12
        for b in v:
            slot[pos] = clamp(b)
            pos += 1
    assert pos == 96

    glob = [
        clamp(drive), clamp(width), clamp(swarm),
        clamp(lfo_rate), clamp(lfo_depth), clamp(lfo_dest, 0, 4),
        clamp(slew), clamp(kit_level), clamp(preset_id, 0, 3),
        clamp(cutoff), clamp(reso),
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    ]
    for b in glob:
        slot[pos] = b
        pos += 1
    assert pos == 120

    name_bytes = name.encode("ascii", errors="ignore")[:12]
    slot[120:120 + len(name_bytes)] = name_bytes
    slot[120 + 12] = 0

    struct.pack_into("<I", slot, ALIGNED_PATCH_SIZE - 5, ORG_PRESET_MAGIC)
    return bytes(slot)


# 10 expressive acoustic/modal & extreme-musical kit archetypes tuned for Plaits DSP:
#   - spread: frequency spread + cosine strike-position weighting (low=center/round, high=edge/hollow)
#   - malet:  resonant LPF excitation_filter_ cutoff on struck voices (low=felt 180 Hz, high=hard stick 7.5 kHz)
#   - tone:   qLoss high-partial damping + Dust excitation LPF cutoff
#   - damp:   frequency-proportional Q (1 + modeF * qBase * 8)
ARCHETYPES = {
    # 1. Tight Studio Acoustic Percussion (contrasted center/edge strikes, punchy clap, crisp shaker)
    "acoust": [
        V(58, 76, 10, 56, 96, 26, 54, 22, 94, 34, 64, 124),  # Warm felt kick, center strike
        V(64, 62, 22, 34, 72, 96, 56, 86, 22, 92, 62, 118),  # Crisp Hand Clap (Rate=62)
        V(64, 66, 18, 48, 92, 58, 78, 78, 44, 76, 74, 116),  # Singing tabla
        V(64, 18, 12, 66, 68, 22, 96, 28, 24, 52, 48, 114),  # Soft mallet log-drum
        V(64, 24, 18, 36, 84, 88, 62, 94, 20, 86, 82, 112),  # Hard-stick bongo rim
        V(64, 82, 52, 34, 42, 48, 38, 72, 22, 94, 52, 106),  # Crisp groove Dust shaker
        V(64, 48, 40, 44, 48, 56, 94, 92, 30,104, 78, 110),  # Bright brass tamb
        V(54, 14, 16, 68, 64, 68,108, 84,  0,100, 56, 108),  # Clear agogo bell
    ],
    # 2. Flamenco Palmas & Percussive Cajon (ultra-snappy claps vs deep felt bass)
    "clap_kit": [
        V(50, 84, 12, 66, 98, 18, 60, 14,112, 24, 64, 124),
        V(66, 72, 28, 38, 78,106, 64, 98, 26,104, 64, 122),  # Razor Palmas slap
        V(60, 70, 20, 54, 96, 52, 82, 84, 46, 72, 74, 116),
        V(62, 16, 12, 68, 68, 20, 98, 24, 24, 48, 46, 114),
        V(66, 50, 26, 54, 80, 78, 68,102, 16, 88, 82, 112),  # Expressive Guiro scrape
        V(64, 86, 58, 38, 44, 62, 44, 80, 24, 98, 50, 108),
        V(64, 58, 44, 48, 48, 64, 96, 96, 68, 96, 76, 116),
        V(52, 12, 14, 70, 64, 66,112, 92,  0,102, 54, 110),
    ],
    # 3. Wide Crowd Applause (lush Dust handclaps across stereo field)
    "crowd_kit": [
        V(52, 80, 12, 62, 96, 22, 56, 18,100, 28, 64, 124),
        V(64,106, 64,104, 64, 88, 78,106, 36, 90, 64, 122),  # Lush Dust Crowd Applause
        V(62, 66, 20, 52, 90, 54, 76, 72, 46, 68, 74, 116),
        V(64, 18, 12, 66, 68, 24, 94, 30, 24, 54, 48, 114),
        V(64, 22, 16, 38, 82, 82, 64, 88, 20, 82, 82, 112),
        V(62, 84, 58, 42, 44, 56, 48, 76, 24, 92, 50, 106),
        V(64, 64, 46, 50, 48, 64, 96, 94, 42, 98, 78, 114),
        V(54, 14, 16, 68, 64, 62,108, 88,  0, 96, 56, 108),
    ],
    # 4. Afro-Cuban & Brazilian (rim clave crack, singing deep surdo, spicy guiro, pandeiro)
    "afro": [
        V(52, 72, 14, 72, 96, 16, 68, 14,112, 22, 64, 124),  # Deep Surdo felt thump
        V(74, 22, 14, 20, 74,118, 66,104, 14,108, 52, 114),  # Extreme rim-shot Clave crack
        V(56, 76, 22, 56,102, 48, 84, 82, 52, 68, 76, 118),  # Resonant Conga
        V(58, 22, 14, 70, 70, 20, 98, 26, 28, 42, 44, 114),
        V(62, 58, 28, 60, 82, 74, 68,108, 12, 90, 84, 112),  # Crisp Guiro teeth
        V(60, 90, 62, 42, 46, 64, 46, 84, 28, 96, 48, 108),
        V(60, 60, 46, 50, 50, 68, 92, 90,104, 88, 64, 116),  # Big-skin Pandeiro
        V(48, 12, 14, 72, 64, 82,114, 98,  0,100, 54, 110),
    ],
    # 5. Soft Felt Marimba, Singing Kalimba & Silky Rainstick (extreme warm/long resonance)
    "marimba": [
        V(54, 44, 10, 68, 84, 12, 82, 12, 92, 22, 64, 122),  # Giant felt mallet bass
        V(60, 16, 12, 38, 68, 28, 92, 24, 12, 46, 56, 112),  # Soft warm rosewood knock
        V(68, 32, 16, 62, 74, 22, 96, 30, 26, 50, 72, 114),
        V(64, 12,  8, 98, 64, 14,120, 18, 18, 48, 46, 122),  # Ultra-long singing bar
        V(72, 16, 12, 56, 68, 26,104, 34, 10, 56, 82, 114),
        V(58, 30, 88,108, 48, 28, 86, 64, 14, 78, 50, 106),  # Silky long Dust Rainstick
        V(66, 14, 16, 82, 64, 20,120, 94,  0,106, 76, 110),  # Suspended jingle chime
        V(60, 10, 12,102, 64, 32,126, 82,  0,112, 56, 114),  # Pure crystal bell
    ],
    # 6. Festive Steel Sleigh Bells & Sparkling Brass Tambourines (ultra-bright extreme Q)
    "xmas": [
        V(62, 72, 12, 52, 92, 30, 52, 24, 92, 40, 64, 122),
        V(68, 26, 16, 22, 76,104, 60, 98, 22,102, 56, 112),
        V(66, 56, 18, 48, 84, 52, 78, 76, 38, 84, 74, 114),
        V(70, 14, 12, 72, 64, 42,108, 86, 14, 98, 48, 112),
        V(74, 20, 16, 36, 74, 86, 74,104, 14,102, 82, 112),
        V(68, 92, 58, 40, 44, 68, 52, 96, 26,114, 50, 108),  # Icy sparkling shaker
        V(66, 82, 46, 54, 36, 84,114,112, 32,118, 78, 120),  # Bright brass sleigh tamb
        V(64, 94, 56, 72, 48, 98,122,108, 14,120, 52, 120),  # Shimmering Santa bells
    ],
    # 7. Subterranean Cajon, Giant Taiko & Deep Roots Drums (extreme dark/sub)
    "cajon": [
        V(42, 88, 10, 78,104,  8, 66,  8,124, 14, 64, 126),  # Monster felt Taiko sub
        V(58, 36, 18, 20, 80,114, 46,108, 62, 96, 58, 116),  # Dry cajon top-edge slap
        V(50, 68, 20, 62, 96, 28, 78, 26, 76, 34, 74, 118),
        V(46, 16, 12, 82, 72, 12,102, 16, 48, 24, 46, 118),  # Deep muted bass bar
        V(54, 22, 16, 44, 84, 38, 68, 42, 38, 44, 82, 114),
        V(54, 72, 62, 40, 40, 32, 30, 36, 30, 52, 50, 104),  # Dark woody maraca
        V(56, 42, 42, 46, 50, 40, 84, 44,108, 56, 76, 114),
        V(42, 12, 14, 78, 64, 36,112, 32,  0, 58, 54, 108),  # Dark bronze gong bell
    ],
    # 8. Elastic Talking Tabla, Ghatam & Clay Hand Percussion
    "tabla": [
        V(54, 92, 14, 68,112, 16, 82, 18,102, 32, 64, 124),  # Elastic Bayan pitch bend
        V(66, 44, 16, 22, 84,106, 60,104, 20,100, 58, 112),
        V(64, 90, 20, 64,118, 68, 96, 88, 36, 88, 72, 122),  # Singing resonant Dayan
        V(60, 22, 12, 72, 74, 24,106, 38, 24, 58, 46, 114),
        V(70, 28, 18, 48, 98, 78, 86,110, 18, 92, 82, 116),  # High rim tabla slap
        V(64, 84, 52, 34, 46, 58, 40, 74, 18, 98, 50, 104),
        V(62, 54, 40, 46, 52, 52, 96, 84, 78, 92, 76, 110),
        V(56, 10, 12, 88, 64, 48,122, 96,  0,110, 54, 110),
    ],
    # 9. Extreme Musical: Gamelan Bowls, Glass Harp & Sparse Crystalline Dust
    "glass_metal": [
        V(48, 24, 10, 96, 64, 18,118, 12, 72,110, 64, 120),  # Singing bronze bowl bass
        V(76, 14, 14, 88, 64, 92,122,114,  8,122, 54, 110),  # High glass ping
        V(62, 18, 12,102, 72, 32,124,102, 20,118, 76, 112),  # Inharmonic gong partial
        V(70, 10,  8,114, 64, 14,127, 22,  8,114, 44, 116),  # Endless singing crystal bar
        V(80, 12, 14, 92, 64, 84,124,118,  6,124, 84, 110),  # Shimmering ceramic ping
        V(66, 18, 96,114, 38, 48,110,108,  8,118, 50, 104),  # Sparse crystalline Dust
        V(70, 26, 48,104, 40, 64,124,116,  8,126, 78, 114),  # Glass wind-chime wash
        V(68,  8, 12,118, 64, 42,127,108,  0,126, 52, 116),  # Pure high metal bell
    ],
    # 10. Extreme Musical: Micro-Wood IDM, Razor Clicks & Dry Organic Glitch
    "micro_click": [
        V(68,104,  8, 22,112,118, 22,108, 48,104, 64, 122),  # Punchy micro-click kick
        V(82, 32, 14, 10, 88,126, 14,122, 10,122, 56, 114),  # Razor wood tick
        V(74, 88, 16, 18,108,114, 24,112, 22,114, 76, 116),  # Snappy dry pip
        V(78, 26, 10, 16, 76,122, 18,118, 10,118, 46, 112),  # Ultra-short marimba tick
        V(76,108, 22, 24,116,118, 20,124,  8,116, 84, 112),  # Hyper-fast micro guiro
        V(74,116, 46, 14, 62,112, 10,114, 12,124, 48, 106),  # Staccato Dust burst
        V(74, 96, 38, 18, 64,108, 26,120, 12,124, 78, 110),  # Dry micro-jingle snap
        V(72, 24, 12, 20, 74,118, 28,116,  0,124, 52, 110),  # Tiny steel tic
    ],
}


def mutate_kit(base, rng, tune_span=8, rate_span=12, damp_span=14):
    out = []
    for idx, v in enumerate(base):
        nv = list(v)
        t_sp = 10 if idx == 0 else tune_span
        nv[0] = clamp(nv[0] + rng.randint(-t_sp, t_sp))
        if idx == 7 and v[1] < 32:
            nv[1] = clamp(v[1] + rng.randint(-4, 6), 4, 28)
        elif idx == 4 and v[1] < 32:
            nv[1] = clamp(v[1] + rng.randint(-6, 6), 8, 28)
        else:
            nv[1] = clamp(nv[1] + rng.randint(-rate_span, rate_span))
        nv[2] = clamp(nv[2] + rng.randint(-16, 18))
        nv[3] = clamp(nv[3] + rng.randint(-18, 18))
        nv[4] = clamp(nv[4] + rng.randint(-26, 26))
        nv[5] = clamp(nv[5] + rng.randint(-28, 28))  # Mallet LPF cutoff
        nv[6] = clamp(nv[6] + rng.randint(-damp_span, damp_span))
        nv[7] = clamp(nv[7] + rng.randint(-34, 34))  # Strike position (posW) + spread
        nv[8] = clamp(nv[8] + rng.randint(-24, 24))
        nv[9] = clamp(nv[9] + rng.randint(-26, 26))  # qLoss + Dust LPF brightness
        if idx > 0:
            nv[10] = clamp(nv[10] + rng.randint(-12, 12))
        out.append(nv)
    return out


def build_bank():
    rng = random.Random(202612275)
    slots = []

    families = [
        # 1. Studio Acoustic Percussion (001-016)
        (["AcoustKit", "PalmasClap", "CrowdClap", "TightGroove",
          "HandClapSet", "CoffeeHouse", "FolkClub", "DryPercSet",
          "WarmStudio", "LiveStage", "JazzPerc", "PopAcoustic",
          "CleanModal", "SessionKit", "RoomPerc", "MinimalWood"],
         ["acoust", "clap_kit", "crowd_kit", "acoust"],
         (18, 62, 16, 22, 0, DEST_CUTOFF, 64, 20, 14, 18, 20)),

        # 2. Afro-Cuban, Latin & Brazilian (017-032)
        (["AfroCuban", "SambaSurdo", "BossaPerc", "HavanaClub",
          "CongaLine", "ClaveGroove", "PandeiroSet", "BatuqueOrg",
          "CubanWood", "Carnival", "Candombe", "TropicPerc",
          "GuiroBeat", "MamboModal", "SonMontuno", "RioStreet"],
         ["afro", "afro", "cajon", "acoust"],
         (26, 58, 22, 26, 0, DEST_DAMP, 60, 26, 16, 20, 22)),

        # 3. Marimba, Kalimba & Tuned Bars (033-048)
        (["MarimbaKit", "KalimbaSet", "Balafon", "WoodenBars",
          "ThumbPiano", "MbiraGroove", "Rosewood", "LogDrumSet",
          "RainMarimba", "BambooBar", "WarmMallet", "SoftMallets",
          "ZenWood", "ForestChime", "GardenModal", "HollowBars"],
         ["marimba", "marimba", "acoust", "tabla"],
         (12, 64, 14, 18, 0, DEST_DAMP, 64, 18, 14, 16, 22)),

        # 4. Festive Tambourines & Christmas Sleigh Bells (049-064)
        (["XmasSleigh", "SantaBells", "StudioTamb", "GospelTamb",
          "OrchTamb", "SilverBells", "FrostJingle", "BrassJingle",
          "PopTamb", "WinterRing", "CrystalBell", "GlassChimes",
          "FrameTamb", "AnkleBells", "HolidayKit", "BellGroove"],
         ["xmas", "xmas", "marimba", "acoust"],
         (14, 76, 24, 28, 0, DEST_DAMP, 64, 24, 14, 18, 20)),

        # 5. Cajon, Taiko & Deep Earth Drums (065-080)
        (["CajonBass", "DeepSurdo", "TaikoWood", "EarthDrums",
          "SubFrame", "CedarBox", "CaveTom", "HeavyConga",
          "DubWood", "WarmCajon", "DarkModal", "LowEndOrg",
          "BassMarimba", "HollowSub", "RootsPerc", "ChestThump"],
         ["cajon", "cajon", "afro", "marimba"],
         (34, 46, 16, 16, 0, DEST_CUTOFF, 44, 34, 16, 18, 22)),

        # 6. Tabla, Djembe & World Hand Drums (081-096)
        (["TablaSet", "DjembeClub", "GhatamClay", "DarbukaKit",
          "RiqFrame", "BongoGroove", "HandDrums", "DesertPerc",
          "SilkRoad", "ClayPots", "BendirKit", "UduGroove",
          "TarFrame", "Kanjira", "Mrdangam", "NomadPerc"],
         ["tabla", "tabla", "afro", "cajon"],
         (22, 54, 20, 22, 0, DEST_DAMP, 62, 24, 16, 18, 22)),

        # 7. Filtered Dub, Glass Bowls & Singing Metal (097-112)
        (["GlassBowls", "BronzeGong", "GamelanOrg", "SingingPot",
          "FilterTabla", "DustyCajon", "LoFiShaker", "GlassChime",
          "IceBells", "AnalogWood", "VelvetPerc", "DeepFilter",
          "CrystalOrg", "HazyAfro", "SmokePerc", "NightClub"],
         ["glass_metal", "glass_metal", "cajon", "marimba"],
         (38, 56, 24, 24, 14, DEST_CUTOFF, 42, 48, 18, 22, 24)),

        # 8. Extreme IDM Micro-Wood, Glitch Clicks & Kinetic Modal (113-128)
        (["MicroClick", "GlitchWood", "RazorTick", "IDMModal",
          "SharpClave", "ClickWood", "SparkleSet", "TightDust",
          "FastBongo", "SnapTabla", "KineticOrg", "NanoWood",
          "ModernPerc", "ClubModal", "HybridOrg", "MasterOrg"],
         ["micro_click", "micro_click", "acoust", "glass_metal"],
         (26, 82, 32, 38, 12, DEST_CUTOFF, 78, 42, 20, 26, 28)),
    ]

    for fam_idx, (names, arch_keys, cfg) in enumerate(families):
        drv, wid, swm, l_rt, l_dp, l_dst, cut, res, t_sp, r_sp, d_sp = cfg
        for i, name in enumerate(names):
            arch = ARCHETYPES[arch_keys[i % len(arch_keys)]]
            if i == 0:
                voices = [list(v) for v in arch]
            else:
                voices = mutate_kit(arch, rng, tune_span=t_sp, rate_span=r_sp, damp_span=d_sp)
            slot = pack_org_slot(
                name=name,
                voices=voices,
                drive=clamp(drv + rng.randint(-8, 12)),
                width=clamp(wid + rng.randint(-12, 12)),
                swarm=clamp(swm + rng.randint(-8, 10)),
                lfo_rate=clamp(l_rt + rng.randint(-10, 14)),
                lfo_depth=clamp(l_dp + (rng.randint(-4, 8) if l_dp > 0 else 0)),
                lfo_dest=l_dst,
                slew=clamp(34 + rng.randint(-10, 12)),
                kit_level=114,
                preset_id=fam_idx % 4,
                cutoff=clamp(cut + rng.randint(-8, 8)),
                reso=clamp(res + rng.randint(-8, 12)),
            )
            slots.append(slot)

    assert len(slots) == 128
    return b"".join(slots)


if __name__ == "__main__":
    out_path = sys.argv[1] if len(sys.argv) > 1 else "ORG_KITS.BNK"
    data = build_bank()
    with open(out_path, "wb") as f:
        f.write(data)
    print(f"Wrote {out_path}: {len(data)} bytes ({len(data) // ALIGNED_PATCH_SIZE} ORG1 presets)")
