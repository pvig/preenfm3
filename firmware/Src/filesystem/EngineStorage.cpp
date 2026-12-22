/*
 * EngineStorage.cpp — V2-compatible 1024-byte preset slot serialization for
 * TR-909, TB-303, and FMini in PatchBank & MixerBank.
 */
#include "EngineStorage.h"

#include <string.h>
#include "PreenFMFileType.h"
#include "Drum909Timbre.h"
#include "Tb303Params.h"
#include "Tb303Timbre.h"
#include "FminiParams.h"
#include "FminiTimbre.h"
#include "Drum606Timbre.h"
#include "EfmTimbre.h"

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

int engineStorageNameOffset(uint32_t magic) {
    switch (magic) {
    case DRUM909_PRESET_MAGIC: return (int) sizeof(Drum909Params);
    case TB303_PRESET_MAGIC:   return (int) sizeof(Tb303Params);
    case FMINI_PRESET_MAGIC:   return (int) sizeof(FminiParams);
    case DRUM606_PRESET_MAGIC: return (int) sizeof(Drum606Params);
    case EFM_PRESET_MAGIC:     return (int) sizeof(EfmParams);
    default:                   return -1;
    }
}

uint8_t engineStorageMagicToEngine(uint32_t magic) {
    switch (magic) {
    case DRUM909_PRESET_MAGIC: return TIMBRE_ENGINE_909;
    case TB303_PRESET_MAGIC:   return TIMBRE_ENGINE_303;
    case FMINI_PRESET_MAGIC:   return TIMBRE_ENGINE_FMINI;
    case DRUM606_PRESET_MAGIC: return TIMBRE_ENGINE_606;
    case EFM_PRESET_MAGIC:     return TIMBRE_ENGINE_EFM;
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
        paramSize = sizeof(Tb303Params);
        magic = TB303_PRESET_MAGIC;
        tb303CopyParamsOut(timbre, slot1024);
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
        paramSize = sizeof(Tb303Params);
        tb303CopyParamsIn(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_FMINI:
        paramSize = sizeof(FminiParams);
        fminiCopyParamsIn(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_606:
        paramSize = sizeof(Drum606Params);
        drum606CopyParamsIn(timbre, slot1024);
        break;
    case TIMBRE_ENGINE_EFM:
        paramSize = sizeof(EfmParams);
        efmCopyParamsIn(timbre, slot1024);
        break;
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
            params->engineArp1 = shared.engineArp1;
            params->engineArp2 = shared.engineArp2;
            params->engineArpUserPatterns = shared.engineArpUserPatterns;
        }
        params->effect1 = shared.effect1;
        params->effect2 = shared.effect2;
    }
    return true;
}
