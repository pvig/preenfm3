/*
 * Copyright 2019 Xavier Hosxe
 *
 * Author: Xavier Hosxe (xavier . hosxe (at) gmail . com)
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */

#include "PatchBank.h"
#include "EngineStorage.h"
#include <string.h>

__attribute__((section(".ram_d2b"))) struct PFM3File preenFMBankAlloc[NUMBEROFPREENFMBANKS];

static inline uint32_t getLegacyV2NamePosition() {
    // PRESET_VERSION2 stored presetName before the newly added operator phase rows.
    // This offset points to the legacy name location for safe migration.
    OneSynthParams *params = (OneSynthParams*) 0;
    return (uint32_t) (((unsigned int) &params->phaseOp1) - ((unsigned int) params));
}

PatchBank::PatchBank() {
    numberOfFilesMax_ = NUMBEROFPREENFMBANKS;
    myFiles_ = preenFMBankAlloc;
}

PatchBank::~PatchBank() {
}

const char* PatchBank::getFolderName() {
    return PREENFM_DIR;
}

bool PatchBank::isCorrectFile(char *name, int size) {
    if (size < 100000) {
        return false;
    }
    int pointPos = -1;
    for (int k = 1; k < 9 && pointPos == -1; k++) {
        if (name[k] == '.') {
            pointPos = k;
        }
    }
    if (pointPos == -1)
        return false;
    if (name[pointPos + 1] != 'b' && name[pointPos + 1] != 'B')
        return false;
    if (name[pointPos + 2] != 'n' && name[pointPos + 2] != 'N')
        return false;
    if (name[pointPos + 3] != 'k' && name[pointPos + 3] != 'K')
        return false;

    return true;
}

void PatchBank::createPatchBank(const char *name) {
    UINT byteWritten;

    if (!isInitialized_) {
        initFiles();
    }

    const struct PFM3File *newBank = addEmptyFile(name);
    const char *fullBankName = getFullName(name);
    if (newBank == 0) {
        return;
    }

    FIL bankFile = createFile(fullBankName);
    if (bankFile.err > 0) {
        return;
    }

    for (uint32_t s = 0; s < ALIGNED_PATCH_SIZE; s++) {
        storageBuffer[s] = 0;
    }
    convertParamsToFlash(&preenMainPreset, (struct FlashSynthParams*) storageBuffer, *arpeggiatorPartOfThePreset_ > 0);
    *(uint32_t*) (&storageBuffer[ALIGNED_PATCH_SIZE - 5]) = PRESET_CURRENT_VERSION;

    for (int k = 0; k < 128; k++) {
        f_write(&bankFile, storageBuffer, ALIGNED_PATCH_SIZE, &byteWritten);
    }
    closeFile(bankFile);
}

void PatchBank::loadPatch(const struct PFM3File *bank, int patchNumber, struct OneSynthParams *params,
                          int timbre, uint8_t *outEngineType) {
    const char *fullBankName = getFullName(bank->name);

    int result = load(fullBankName, patchNumber * ALIGNED_PATCH_SIZE, (void*) storageBuffer, ALIGNED_PATCH_SIZE);

    if (result == ALIGNED_PATCH_SIZE) {
        if (timbre >= 0 && engineStorageUnpackSlot(storageBuffer, timbre, params, *arpeggiatorPartOfThePreset_ > 0, outEngineType)) {
            return;
        }
        if (outEngineType != 0) {
            *outEngineType = TIMBRE_ENGINE_FM;
        }
        uint32_t version = *(uint32_t*) (&storageBuffer[ALIGNED_PATCH_SIZE - 5]);
        switch (version) {
            case PRESET_VERSION2: {
                uint32_t legacyNamePosition = getLegacyV2NamePosition();
                uint32_t newNamePosition = (uint32_t) (((unsigned int) params->presetName) - ((unsigned int) params));

                for (uint32_t p = 0; p < sizeof(struct OneSynthParams); p++) {
                    ((char*) params)[p] = 0;
                }
                for (uint32_t p = 0; p < legacyNamePosition; p++) {
                    ((char*) params)[p] = storageBuffer[p];
                }
                for (uint32_t p = 0; p < 13; p++) {
                    ((char*) params)[newNamePosition + p] = storageBuffer[legacyNamePosition + p];
                }
                break;
            }
            default:
                // VERSION1 Needs a conversion
                convertFlashToParams((const struct FlashSynthParams*) storageBuffer, params, *arpeggiatorPartOfThePreset_ > 0);
                break;
        }
    }
}

const char* PatchBank::loadPatchName(const struct PFM3File *bank, int patchNumber) {

    const char *fullBankName = getFullName(bank->name);
    uint32_t version;
    load(fullBankName, patchNumber * ALIGNED_PATCH_SIZE + ALIGNED_PATCH_SIZE - 5, (void*) &version, 4);

    int namePosition;
    if (version == EFM_PRESET_MAGIC || version == EFM2_LEGACY_MAGIC) {
        load(fullBankName, ALIGNED_PATCH_SIZE * patchNumber, (void*) storageBuffer, ALIGNED_PATCH_SIZE);
        namePosition = engineStorageDetectEfmNameOffset(storageBuffer);
        memcpy(presetName_, storageBuffer + namePosition, 12);
        presetName_[12] = 0;
        return presetName_;
    }
    if (version == FMINI_PRESET_MAGIC) {
        load(fullBankName, ALIGNED_PATCH_SIZE * patchNumber, (void*) storageBuffer, ALIGNED_PATCH_SIZE);
        namePosition = engineStorageDetectFminiNameOffset(storageBuffer);
        memcpy(presetName_, storageBuffer + namePosition, 12);
        presetName_[12] = 0;
        return presetName_;
    }
    int engNameOff = engineStorageNameOffset(version);
    if (engNameOff >= 0) {
        namePosition = engNameOff;
    } else switch (version) {
        case PRESET_VERSION2:
            namePosition = (int) getLegacyV2NamePosition();
            break;
        default: {
            // VERSION 1
            FlashSynthParams *flashSynthParams = (FlashSynthParams*) storageBuffer;
            namePosition = (int) (((unsigned int) flashSynthParams->presetName) - (unsigned int) flashSynthParams);
            break;
        }
    }

    load(fullBankName, ALIGNED_PATCH_SIZE * patchNumber + namePosition, (void*) presetName_, 12);
    presetName_[12] = 0;
    return presetName_;

}

void PatchBank::savePatch(const struct PFM3File *bank, int patchNumber, const struct OneSynthParams *params,
                          int timbre, uint8_t engineType) {
    const char *fullBankName = getFullName(bank->name);

    if (!(timbre >= 0 && engineStoragePackSlot(engineType, timbre, params, *arpeggiatorPartOfThePreset_ > 0, storageBuffer))) {
        for (int p = 0; p < ALIGNED_PATCH_SIZE; p++) {
            storageBuffer[p] = 0;
        }
        convertParamsToFlash(params, (struct FlashSynthParams*) storageBuffer, *arpeggiatorPartOfThePreset_ > 0);
        *(uint32_t*) (&storageBuffer[ALIGNED_PATCH_SIZE - 5]) = PRESET_CURRENT_VERSION;
    }

    // Save patch
    save(fullBankName, patchNumber * ALIGNED_PATCH_SIZE, storageBuffer, ALIGNED_PATCH_SIZE);
}

void PatchBank::copyNewPreset(struct OneSynthParams *params) {
    bool keepArp = (arpeggiatorPartOfThePreset_ != 0 && *arpeggiatorPartOfThePreset_ == 0);
    struct EngineArp1 savedArp1;
    struct EngineArp2 savedArp2;
    struct EngineArpUserPatterns savedUserPatterns;
    float savedLfoUnused = 0.0f, savedCurve1Unused = 0.0f, savedCurve2Unused = 0.0f;
    if (keepArp) {
        savedArp1 = params->engineArp1;
        savedArp2 = params->engineArp2;
        savedUserPatterns = params->engineArpUserPatterns;
        savedLfoUnused = params->lfoPhases.unused1;
        savedCurve1Unused = params->midiNote1Curve.unused1;
        savedCurve2Unused = params->midiNote2Curve.unused1;
    }
    char *source = (char*) &newPresetParams;
    char *dest = (char*) params;
    for (uint32_t k = 0; k < sizeof(struct OneSynthParams); k++) {
        dest[k] = source[k];
    }
    if (keepArp) {
        params->engineArp1 = savedArp1;
        params->engineArp2 = savedArp2;
        params->engineArpUserPatterns = savedUserPatterns;
        params->lfoPhases.unused1 = savedLfoUnused;
        params->midiNote1Curve.unused1 = savedCurve1Unused;
        params->midiNote2Curve.unused1 = savedCurve2Unused;
    }
}

