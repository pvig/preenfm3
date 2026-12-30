/*
 * EngineStorage.h — V2-compatible 1024-byte preset slot serialization for
 * non-FM engines (TR-909, TB-303, FMini).
 *
 * Binary layout inside each ALIGNED_PATCH_SIZE (1024 B) slot matches preenfm3 V2:
 *   [0 .. paramSize)              Engine-specific params struct
 *   [paramSize .. paramSize+16)   Preset name (12 chars + NUL, padded to 16 B)
 *   [paramSize+16 .. +shared)     Shared Arp / FX1 / FX2 block
 *   [1019 .. 1023)                32-bit V2 magic 4CC ("D909", "T303", "FMN1")
 */
#ifndef FILESYSTEM_ENGINE_STORAGE_H_
#define FILESYSTEM_ENGINE_STORAGE_H_

#include <stdint.h>
#include "Common.h"

constexpr uint32_t DRUM909_PRESET_MAGIC = 0x44393039u; // "D909"
constexpr uint32_t SH101_PRESET_MAGIC   = 0x53313031u; // "S101"
constexpr uint32_t FMINI_PRESET_MAGIC   = 0x464D4E31u; // "FMN1"
constexpr uint32_t DRUM606_PRESET_MAGIC = 0x44363036u; // "D606"
constexpr uint32_t EFM_PRESET_MAGIC     = 0x45464D31u; // "EFM1"
constexpr uint32_t EFM2_LEGACY_MAGIC    = 0x45464D32u; // "EFM2" (accepted on load)
constexpr uint32_t ORG_PRESET_MAGIC     = 0x4F524731u; // "ORG1" (120-byte OrgParams)

// Returns byte offset of presetName inside a 1024-byte slot for non-FM magics, or -1 for FM.
int engineStorageNameOffset(uint32_t magic);

// Detects legacy (96 B / 128 B) vs current (136 B) EFM slot layout and returns the name offset.
int engineStorageDetectEfmNameOffset(const char *slot1024);
int engineStorageDetectFminiNameOffset(const char *slot1024);

// Maps a 32-bit slot magic to TimbreEngineType (returns TIMBRE_ENGINE_FM for FM magics).
uint8_t engineStorageMagicToEngine(uint32_t magic);

// Packs a 1024-byte slot for 909/303/FMini (returns false if engineType == TIMBRE_ENGINE_FM).
bool engineStoragePackSlot(uint8_t engineType, int timbre, const struct OneSynthParams *params,
                           bool includeArp, char *slot1024);

// Unpacks a 1024-byte slot if its magic is 909/303/FMini (sets *outEngineType and returns true).
// Returns false (with *outEngineType = TIMBRE_ENGINE_FM) for standard FM presets.
bool engineStorageUnpackSlot(const char *slot1024, int timbre, struct OneSynthParams *params,
                             bool includeArp, uint8_t *outEngineType);

#endif /* FILESYSTEM_ENGINE_STORAGE_H_ */
