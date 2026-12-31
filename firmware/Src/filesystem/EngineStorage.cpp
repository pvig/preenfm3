/*
 * EngineStorage.cpp — V2-compatible 1024-byte preset slot serialization for
 * TR-909, TB-303, FMini, TR-606, and EFM in PatchBank & MixerBank.
 */
#include "EngineStorage.h"

#include <math.h>
#include <string.h>
#include "PreenFMFileType.h"
#include "SynthState.h"
#include "Drum909Timbre.h"
#include "Sh101Params.h"
#include "Sh101Timbre.h"
#include "FminiParams.h"
#include "FminiTimbre.h"
#include "Drum606Timbre.h"
#include "EfmTimbre.h"
#include "OrgTimbre.h"
#include "SyrinxTimbre.h"
#include "Tb303Timbre.h"

// Matches the leading fields of preenfm3 V2 TimbreSharedParams so V2 .bnk files
// (such as FMINI.BNK) load cleanly on preenfm3-Evo and vice versa.
struct EngineSharedPrefix {
    struct EngineArp1 engineArp1;
    struct EngineArp2 engineArp2;
    struct EngineArpUserPatterns engineArpUserPatterns;
    struct EffectRowParams effect1;
    struct EffectRowParams effect2;
    char presetName[13];
};

static uint32_t readMagic(const char *slot1024) {
    uint32_t magic = 0u;
    memcpy(&magic, slot1024 + ALIGNED_PATCH_SIZE - 5, sizeof(uint32_t));
    return magic;
}

static void writeMagic(char *slot1024, uint32_t magic) {
    memcpy(slot1024 + ALIGNED_PATCH_SIZE - 5, &magic, sizeof(uint32_t));
}

static bool isValidNameField16(const uint8_t *n) {
    if (n[0] < 0x20u || n[0] > 0x7Eu) return false;
    bool foundNul = false;
    for (int i = 1; i <= 12; ++i) {
        if (n[i] == 0u) {
            foundNul = true;
            break;
        }
        if (n[i] < 0x20u || n[i] > 0x7Eu) return false;
    }
    if (!foundNul) return false;
    return (n[12] == 0u && n[13] == 0u && n[14] == 0u && n[15] == 0u);
}

static bool allZeroBytes(const uint8_t *p, int count) {
    for (int i = 0; i < count; ++i) {
        if (p[i] != 0u) return false;
    }
    return true;
}

static bool hasValidSharedPrefixAt(const uint8_t *s, int nameOff) {
    EngineSharedPrefix sh;
    memcpy(&sh, s + nameOff + 16, sizeof(sh));
    if (!isfinite(sh.engineArp1.BPM) || !isfinite(sh.engineArp1.clock)) return false;
    if (sh.engineArp1.clock < 0.0f || sh.engineArp1.clock > 2.0f) return false;
    if (sh.engineArp1.BPM < 10.0f || sh.engineArp1.BPM > 400.0f) return false;
    return (memcmp(s + nameOff, sh.presetName, 12) == 0);
}

int engineStorageDetectEfmNameOffset(const char *slot1024) {
    if (slot1024 == nullptr) return (int) sizeof(EfmParams);
    const uint8_t *s = (const uint8_t *) slot1024;

    // 1. Current 136-byte EfmParams (8 x 14 B voices + 17 B global + 7 B reserved zeros)
    if ((isValidNameField16(s + 136) || hasValidSharedPrefixAt(s, 136))
        && allZeroBytes(s + 129, 7) && s[113] <= 2u) {
        return 136;
    }
    // 2. Intermediate 128-byte EfmParams (8 x 13 B voices + 16 B global + 8 B reserved zeros)
    if ((isValidNameField16(s + 128) || hasValidSharedPrefixAt(s, 128))
        && allZeroBytes(s + 120, 8) && s[105] <= 2u) {
        return 128;
    }
    // 3. Original 96-byte EfmParams (8 x 10 B voices + 14 B global + 2 B reserved zeros)
    if ((isValidNameField16(s + 96) || hasValidSharedPrefixAt(s, 96))
        && allZeroBytes(s + 94, 2) && s[81] <= 2u) {
        return 96;
    }
    return (int) sizeof(EfmParams);
}

int engineStorageDetectFminiNameOffset(const char *slot1024) {
    if (slot1024 == nullptr) return (int) sizeof(FminiParams);
    const uint8_t *s = (const uint8_t *) slot1024;
    // 1. Current 40-byte FminiParams (20 x int16_t)
    if (isValidNameField16(s + 40) || hasValidSharedPrefixAt(s, 40)) {
        return 40;
    }
    // 2. Legacy 28-byte FminiParams (14 x int16_t)
    if (isValidNameField16(s + 28) || hasValidSharedPrefixAt(s, 28)) {
        return 28;
    }
    return (int) sizeof(FminiParams);
}

static void unpackFminiParamsWithMigration(int timbre, const char *slot1024, uint32_t detectedSize) {
    if (detectedSize == sizeof(FminiParams)) {
        fminiCopyParamsIn(timbre, slot1024);
        return;
    }
    FminiParams migrated;
    memset(&migrated, 0, sizeof(migrated));
    memcpy(&migrated, slot1024, 28u);
    migrated.shape    = 64;
    migrated.glide    = 0;
    migrated.lfoRate  = 48;
    migrated.lfoDepth = 0;
    migrated.lfoDest  = 2;
    migrated.velCut   = 48;
    fminiCopyParamsIn(timbre, &migrated);
}

static void unpackEfmParamsWithMigration(int timbre, const char *slot1024, uint32_t detectedSize) {
    const uint8_t *s = (const uint8_t *) slot1024;
    if (detectedSize == sizeof(EfmParams)) {
        efmCopyParamsIn(timbre, slot1024);
        return;
    }

    EfmParams migrated;
    memset(&migrated, 0, sizeof(migrated));

    if (detectedSize == 128u) {
        // Migrate 128-byte layout (13 B/voice: pitch,ratio,fm,dec,fmDec,algo,swp,swpTm,gl,col,brst,lvl,pan)
        for (int v = 0; v < EFM_NUM_VOICES; ++v) {
            const uint8_t *sv = s + v * 13;
            EfmVoiceParams &dv = migrated.voice[v];
            dv.pitch     = sv[0];
            dv.ratio     = sv[1];
            dv.fmAmt     = sv[2];
            dv.decay     = sv[3];
            dv.fmDecay   = sv[4];
            dv.algo      = (sv[5] <= EFM_ALGO_FOLDFM) ? sv[5] : 0u;
            dv.sweep     = sv[6];
            dv.sweepTime = sv[7];
            dv.glide     = sv[8];
            dv.color     = sv[9];
            dv.burst     = sv[10];
            dv.tone      = 64u;
            dv.pan       = sv[12];
            dv.level     = sv[11];
        }
        const uint8_t *sg = s + 104;
        migrated.kitGlide   = sg[0];
        migrated.playMode   = (sg[1] <= EFM_MODE_LIQUID) ? sg[1] : 0u;
        migrated.fold       = sg[2];
        migrated.decim      = sg[3];
        migrated.cutoff     = sg[4];
        migrated.reso       = sg[5];
        migrated.bdProt     = 92u;
        migrated.lfo1Rate   = sg[6];
        migrated.lfo1Depth  = sg[7];
        migrated.lfo1Dest   = (sg[8] <= EFM_LFO_ALL) ? sg[8] : 0u;
        migrated.lfo1Shape  = (sg[9] <= EFM_SHAPE_SH) ? sg[9] : 0u;
        migrated.driftAmt   = sg[10];
        migrated.slew       = sg[11];
        migrated.kitLevel   = (sg[12] > 0u) ? sg[12] : 108u;
        migrated.presetId   = (sg[13] < EFM_NUM_PRESETS) ? sg[13] : 0u;
        migrated.noiseMorph = sg[14];
        migrated.metalTune  = sg[15];
    } else {
        // Migrate original 96-byte layout (10 B/voice: pitch,ratio,fm,dec,swp,swpTm,gl,col,lvl,pan)
        for (int v = 0; v < EFM_NUM_VOICES; ++v) {
            const uint8_t *sv = s + v * 10;
            EfmVoiceParams &dv = migrated.voice[v];
            dv.pitch     = sv[0];
            dv.ratio     = sv[1];
            dv.fmAmt     = sv[2];
            dv.decay     = sv[3];
            dv.fmDecay   = (uint8_t) ((sv[3] * 3u) / 4u);
            dv.algo      = EFM_ALGO_SINFM;
            dv.sweep     = sv[4];
            dv.sweepTime = sv[5];
            dv.glide     = sv[6];
            dv.color     = sv[7];
            dv.burst     = 0u;
            dv.tone      = 64u;
            dv.pan       = sv[9];
            dv.level     = sv[8];
        }
        const uint8_t *sg = s + 80;
        migrated.kitGlide   = sg[0];
        migrated.playMode   = (sg[1] <= EFM_MODE_LIQUID) ? sg[1] : 0u;
        migrated.fold       = sg[2];
        migrated.decim      = (sg[2] > 64u) ? (uint8_t) ((sg[2] - 64u) / 2u) : 0u;
        migrated.cutoff     = sg[3];
        migrated.reso       = 24u;
        migrated.bdProt     = 92u;
        migrated.lfo1Rate   = sg[4];
        migrated.lfo1Depth  = sg[5];
        migrated.lfo1Dest   = (sg[6] <= EFM_LFO_ALL) ? sg[6] : 0u;
        migrated.lfo1Shape  = (sg[7] <= EFM_SHAPE_SH) ? sg[7] : 0u;
        migrated.driftAmt   = sg[8];
        migrated.slew       = sg[9];
        migrated.kitLevel   = (sg[10] > 0u) ? sg[10] : 108u;
        migrated.presetId   = (sg[11] < EFM_NUM_PRESETS) ? sg[11] : 0u;
        migrated.noiseMorph = sg[12];
        migrated.metalTune  = (sg[13] > 0u) ? sg[13] : 64u;
    }

    efmCopyParamsIn(timbre, &migrated);
}

static void sanitizeEffectRow(struct EffectRowParams &fx, int maxType) {
    if (!isfinite(fx.type) || !isfinite(fx.param1) || !isfinite(fx.param2) || !isfinite(fx.param3)
        || fx.type < 0.0f || fx.type >= (float) maxType) {
        fx.type   = 0.0f;
        fx.param1 = 0.5f;
        fx.param2 = 0.5f;
        fx.param3 = 1.0f;
        return;
    }
    if (fx.type == 0.0f && fx.param1 == 0.0f && fx.param2 == 0.0f && fx.param3 == 0.0f) {
        fx.param1 = 0.5f;
        fx.param2 = 0.5f;
        fx.param3 = 1.0f;
    }
}

static void sanitizeArpParams(struct EngineArp1 &a1, struct EngineArp2 &a2) {
    if (!isfinite(a1.clock) || !isfinite(a1.BPM) || !isfinite(a1.octave) || !isfinite(a1.direction)
        || !isfinite(a2.division) || !isfinite(a2.duration) || !isfinite(a2.latche)
        || a1.clock < 0.0f || a1.clock > 2.0f) {
        a1.clock     = 0.0f;
        a1.BPM       = 90.0f;
        a1.direction = 0.0f;
        a1.octave    = 1.0f;
        a2.pattern   = 2.0f;
        a2.division  = 12.0f;
        a2.duration  = 14.0f;
        a2.latche    = 0.0f;
        return;
    }
    // Zero-initialized .BNK slot: keep Arp OFF with usable defaults if user later turns Arp ON
    if (a1.BPM < 10.0f && a1.octave < 1.0f) {
        a1.clock     = 0.0f;
        a1.BPM       = 90.0f;
        a1.direction = 0.0f;
        a1.octave    = 1.0f;
        a2.pattern   = 2.0f;
        a2.division  = 12.0f;
        a2.duration  = 14.0f;
        a2.latche    = 0.0f;
    }
}

int engineStorageNameOffset(uint32_t magic) {
    switch (magic) {
    case DRUM909_PRESET_MAGIC: return (int) sizeof(Drum909Params);
    case SH101_PRESET_MAGIC:   return (int) sizeof(Sh101Params);
    case FMINI_PRESET_MAGIC:   return (int) sizeof(FminiParams);
    case DRUM606_PRESET_MAGIC: return (int) sizeof(Drum606Params);
    case EFM_PRESET_MAGIC:
    case EFM2_LEGACY_MAGIC:    return (int) sizeof(EfmParams);
    case ORG_PRESET_MAGIC:     return (int) sizeof(OrgParams);
    case SYRINX_PRESET_MAGIC:  return (int) sizeof(SyrinxParams);
    case TB303_PRESET_MAGIC:   return (int) sizeof(Tb303Params);
    default:                   return -1;
    }
}

uint8_t engineStorageMagicToEngine(uint32_t magic) {
    switch (magic) {
    case DRUM909_PRESET_MAGIC: return TIMBRE_ENGINE_909;
    case SH101_PRESET_MAGIC:   return TIMBRE_ENGINE_303;
    case FMINI_PRESET_MAGIC:   return TIMBRE_ENGINE_FMINI;
    case DRUM606_PRESET_MAGIC: return TIMBRE_ENGINE_606;
    case EFM_PRESET_MAGIC:
    case EFM2_LEGACY_MAGIC:    return TIMBRE_ENGINE_EFM;
    case ORG_PRESET_MAGIC:     return TIMBRE_ENGINE_ORG;
    case SYRINX_PRESET_MAGIC:  return TIMBRE_ENGINE_SYRINX;
    case TB303_PRESET_MAGIC:   return TIMBRE_ENGINE_TB303;
    default:                   return TIMBRE_ENGINE_FM;
    }
}

bool engineStoragePackSlot(uint8_t engineType, int timbre, const struct OneSynthParams *params,
                           bool includeArp, char *slot1024) {
    if (engineType == TIMBRE_ENGINE_FM || slot1024 == nullptr || params == nullptr) {
        return false;
    }

    memset(slot1024, 0, ALIGNED_PATCH_SIZE);
    uint32_t paramSize = 0u;
    uint32_t magic = 0u;

    switch (engineType) {
    case TIMBRE_ENGINE_909: {
        paramSize = sizeof(Drum909Params);
        magic = DRUM909_PRESET_MAGIC;
        Drum909Params *p = drum909GetParams(timbre);
        if (p != nullptr) {
            memcpy(slot1024, p, paramSize);
        }
        break;
    }
    case TIMBRE_ENGINE_303:
        paramSize = sizeof(Sh101Params);
        magic = SH101_PRESET_MAGIC;
        sh101CopyParamsOut(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_FMINI:
        paramSize = sizeof(FminiParams);
        magic = FMINI_PRESET_MAGIC;
        fminiCopyParamsOut(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_606:
        paramSize = sizeof(Drum606Params);
        magic = DRUM606_PRESET_MAGIC;
        drum606CopyParamsOut(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_EFM:
        paramSize = sizeof(EfmParams);
        magic = EFM_PRESET_MAGIC;
        efmCopyParamsOut(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_ORG:
        paramSize = sizeof(OrgParams);
        magic = ORG_PRESET_MAGIC;
        orgCopyParamsOut(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_SYRINX:
        paramSize = sizeof(SyrinxParams);
        magic = SYRINX_PRESET_MAGIC;
        syrinxCopyParamsOut(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_TB303:
        paramSize = sizeof(Tb303Params);
        magic = TB303_PRESET_MAGIC;
        tb303CopyParamsOut(timbre, slot1024);
        break;
    default:
        return false;
    }

    const uint32_t nameOffset = paramSize;
    const uint32_t sharedOffset = nameOffset + 16u;
    if (sharedOffset + sizeof(EngineSharedPrefix) > (uint32_t) (ALIGNED_PATCH_SIZE - 5)) {
        return false;
    }

    memcpy(slot1024 + nameOffset, params->presetName, 13u);
    slot1024[nameOffset + 12u] = '\0';

    EngineSharedPrefix shared;
    memset(&shared, 0, sizeof(shared));
    if (includeArp) {
        shared.engineArp1 = params->engineArp1;
        shared.engineArp2 = params->engineArp2;
        shared.engineArpUserPatterns = params->engineArpUserPatterns;
    }
    shared.effect1 = params->effect1;
    shared.effect2 = params->effect2;
    memcpy(shared.presetName, params->presetName, 13u);
    shared.presetName[12] = '\0';

    memcpy(slot1024 + sharedOffset, &shared, sizeof(shared));
    writeMagic(slot1024, magic);
    return true;
}

bool engineStorageUnpackSlot(const char *slot1024, int timbre, struct OneSynthParams *params,
                             bool includeArp, uint8_t *outEngineType) {
    if (slot1024 == nullptr || params == nullptr) {
        if (outEngineType != nullptr) *outEngineType = TIMBRE_ENGINE_FM;
        return false;
    }

    uint32_t magic = readMagic(slot1024);
    uint8_t eng = engineStorageMagicToEngine(magic);
    if (outEngineType != nullptr) {
        *outEngineType = eng;
    }
    if (eng == TIMBRE_ENGINE_FM) {
        return false;
    }

    uint32_t paramSize = 0u;
    switch (eng) {
    case TIMBRE_ENGINE_909: {
        paramSize = sizeof(Drum909Params);
        Drum909Params *p = drum909GetParams(timbre);
        if (p != nullptr) {
            memcpy(p, slot1024, paramSize);
            drum909ApplyParams(timbre);
        }
        break;
    }
    case TIMBRE_ENGINE_303:
        paramSize = sizeof(Sh101Params);
        sh101CopyParamsIn(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_FMINI:
        paramSize = (uint32_t) engineStorageDetectFminiNameOffset(slot1024);
        unpackFminiParamsWithMigration(timbre, slot1024, paramSize);
        break;
    case TIMBRE_ENGINE_606: {
        const uint8_t *s = (const uint8_t *) slot1024;
        if (isValidNameField16(s + sizeof(Drum606Params)) || hasValidSharedPrefixAt(s, (int) sizeof(Drum606Params))) {
            paramSize = sizeof(Drum606Params);
            drum606CopyParamsIn(timbre, slot1024);
        } else if (isValidNameField16(s + 38u) || hasValidSharedPrefixAt(s, 38)) {
            // Migrate 38-byte Drum606Params (before DR-110 Balance)
            paramSize = 38u;
            Drum606Params migrated;
            memset(&migrated, 0, sizeof(migrated));
            memcpy(&migrated, slot1024, 38u);
            migrated.val[D606_KIT_BALANCE] = 64;
            drum606CopyParamsIn(timbre, &migrated);
        } else {
            // Migrate legacy 34-byte Drum606Params (before DR-110 Clap & Balance)
            paramSize = 34u;
            Drum606Params migrated;
            memset(&migrated, 0, sizeof(migrated));
            memcpy(&migrated, slot1024, 34u);
            migrated.val[D606_CP_LEVEL]    = 104;
            migrated.val[D606_CP_TONE]     = 64;
            migrated.val[D606_CP_DECAY]    = 56;
            migrated.val[D606_CP_SPREAD]   = 56;
            migrated.val[D606_KIT_BALANCE] = 64;
            drum606CopyParamsIn(timbre, &migrated);
        }
        break;
    }
    case TIMBRE_ENGINE_EFM:
        paramSize = (uint32_t) engineStorageDetectEfmNameOffset(slot1024);
        unpackEfmParamsWithMigration(timbre, slot1024, paramSize);
        break;
    case TIMBRE_ENGINE_ORG:
        paramSize = sizeof(OrgParams);
        orgCopyParamsIn(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_SYRINX:
        paramSize = sizeof(SyrinxParams);
        syrinxCopyParamsIn(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_TB303: {
        const uint8_t *s = (const uint8_t *) slot1024;
        if (isValidNameField16(s + sizeof(Tb303Params)) || hasValidSharedPrefixAt(s, (int) sizeof(Tb303Params))) {
            paramSize = sizeof(Tb303Params);
            tb303CopyParamsIn(timbre, slot1024);
        } else {
            // Migrate legacy 48-byte Tb303Params (before Devilfish page)
            paramSize = 48u;
            Tb303Params migrated;
            memset(&migrated, 0, sizeof(migrated));
            memcpy(&migrated, slot1024, 48u);
            migrated.accentDecay = 0.45f; // ~200 ms
            migrated.feedbackHpf = 0.57f; // ~150 Hz
            migrated.diodeDrive  = 0.43f; // 0.85x clip
            migrated.softAttack  = 0.37f; // ~3.0 ms
            migrated.filterFm    = 0.00f;
            migrated.subOsc      = 0.00f;
            tb303CopyParamsIn(timbre, &migrated);
        }
        break;
    }
    default:
        return false;
    }

    const uint32_t nameOffset = paramSize;
    const uint32_t sharedOffset = nameOffset + 16u;

    memcpy(params->presetName, slot1024 + nameOffset, 13u);
    params->presetName[12] = '\0';

    if (sharedOffset + sizeof(EngineSharedPrefix) <= (uint32_t) (ALIGNED_PATCH_SIZE - 5)) {
        EngineSharedPrefix shared;
        memcpy(&shared, slot1024 + sharedOffset, sizeof(shared));
        if (includeArp) {
            sanitizeArpParams(shared.engineArp1, shared.engineArp2);
            params->engineArp1 = shared.engineArp1;
            params->engineArp2 = shared.engineArp2;
            params->engineArpUserPatterns = shared.engineArpUserPatterns;
        }
        sanitizeEffectRow(shared.effect1, FILTER_LAST);
        sanitizeEffectRow(shared.effect2, FILTER2_LAST);
        params->effect1 = shared.effect1;
        params->effect2 = shared.effect2;
    }
    return true;
}
