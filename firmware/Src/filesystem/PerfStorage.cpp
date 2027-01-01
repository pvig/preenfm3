/*
 * PerfStorage.cpp — Versioned unified Performance (.PRF) file save/load.
 * Reuses MixerBank::saveMixerDataAt/loadMixerDataAt and
 * SequenceBank::saveSequencerDataAt/loadSequencerDataAt with zero format
 * duplication.
 */

#include "PerfStorage.h"

#include <string.h>
#include "ff.h"
#include "PreenFMFileType.h"
#include "MixerBank.h"
#include "MixerState.h"
#include "SequenceBank.h"
#include "Sequencer.h"

static FIL perfFile __attribute__((section(".ram_d2b")));

static void buildPerfPath(const char *name, char *outPath, int outSize) {
    /* "/pfm3/perf/" + up to 12 chars + ".prf" + NUL */
    static const char kPrefix[] = PERF_FOLDER_NAME "/";
    static const char kExt[] = ".prf";
    int pos = 0;
    for (int i = 0; kPrefix[i] != '\0' && pos < outSize - 6; ++i) {
        outPath[pos++] = kPrefix[i];
    }
    int nLen = 0;
    if (name != nullptr) {
        for (int i = 0; name[i] != '\0' && nLen < 12 && pos < outSize - 5; ++i) {
            char c = name[i];
            if (c == '/' || c == '\\' || c == ':' || c == ' ') {
                c = '_';
            }
            outPath[pos++] = c;
            nLen++;
        }
    }
    if (nLen == 0) {
        const char *fallback = "PERF01";
        for (int i = 0; fallback[i] != '\0' && pos < outSize - 5; ++i) {
            outPath[pos++] = fallback[i];
        }
    }
    for (int i = 0; kExt[i] != '\0' && pos < outSize - 1; ++i) {
        outPath[pos++] = kExt[i];
    }
    outPath[pos] = '\0';
}

bool perfStorageReadHeader(const char *name, PerfFileHeader *outHeader) {
    if (outHeader == nullptr) {
        return false;
    }
    char path[40];
    buildPerfPath(name, path, sizeof(path));

    if (f_open(&perfFile, path, FA_READ) != FR_OK) {
        return false;
    }
    UINT byteRead = 0;
    FRESULT res = f_read(&perfFile, outHeader, sizeof(PerfFileHeader), &byteRead);
    f_close(&perfFile);

    if (res != FR_OK || byteRead != sizeof(PerfFileHeader)) {
        return false;
    }
    if (outHeader->magic != PERF_FILE_MAGIC || outHeader->version == 0u || outHeader->headerSize < sizeof(PerfFileHeader)) {
        return false;
    }
    outHeader->name[12] = '\0';
    return true;
}

bool perfStorageSave(const char *name,
                     MixerBank *mixerBank,
                     SequenceBank *seqBank,
                     Sequencer *seq,
                     MixerState *mixerState) {
    if (mixerBank == nullptr || seqBank == nullptr || seq == nullptr || mixerState == nullptr) {
        return false;
    }

    /* Ensure target folder exists (FR_EXIST is harmless) */
    f_mkdir(PERF_FOLDER_NAME);

    char path[40];
    buildPerfPath(name, path, sizeof(path));

    PerfFileHeader hdr;
    memset(&hdr, 0, sizeof(hdr));
    hdr.magic      = PERF_FILE_MAGIC;
    hdr.version    = PERF_FILE_VERSION;
    hdr.headerSize = (uint16_t) sizeof(PerfFileHeader);
    if (name != nullptr) {
        strncpy(hdr.name, name, 12);
        hdr.name[12] = '\0';
    }
    hdr.activeScene = seq->getActiveScene();
    uint8_t muteMask = 0u;
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (seq->isMuted(t)) {
            muteMask |= (uint8_t) (1u << t);
        }
    }
    hdr.muteMask      = muteMask;
    hdr.muteSyncBar   = seq->isMuteSyncBar() ? 1u : 0u;
    hdr.mixerOffset   = (uint32_t) sizeof(PerfFileHeader);
    hdr.mixerSize     = (uint32_t) FULL_MIXER_SIZE;
    hdr.seqVersion    = (uint32_t) SEQUENCE_BANK_CURRENT_VERSION;
    hdr.seqOffset     = hdr.mixerOffset + hdr.mixerSize;
    hdr.seqSize       = SEQ_V3_SLOT_STRIDE;
    hdr.bpm           = (float) seq->getTempo();
    hdr.scDuckDepth   = mixerState->scDuckDepth_;
    hdr.scDuckRelease = mixerState->scDuckRelease_;

    if (f_open(&perfFile, path, FA_CREATE_ALWAYS | FA_WRITE) != FR_OK) {
        return false;
    }

    UINT byteWritten = 0;
    bool ok = (f_write(&perfFile, &hdr, sizeof(hdr), &byteWritten) == FR_OK && byteWritten == sizeof(hdr));
    if (ok) {
        ok = mixerBank->saveMixerDataAt(&perfFile, hdr.mixerOffset, mixerState);
    }
    if (ok) {
        ok = seqBank->saveSequencerDataAt(&perfFile, hdr.seqOffset);
    }
    f_close(&perfFile);
    return ok;
}

bool perfStorageLoad(const char *name,
                     MixerBank *mixerBank,
                     SequenceBank *seqBank,
                     Sequencer *seq,
                     MixerState *mixerState) {
    if (mixerBank == nullptr || seqBank == nullptr || seq == nullptr || mixerState == nullptr) {
        return false;
    }

    char path[40];
    buildPerfPath(name, path, sizeof(path));

    if (f_open(&perfFile, path, FA_READ) != FR_OK) {
        return false;
    }

    PerfFileHeader hdr;
    UINT byteRead = 0;
    FRESULT res = f_read(&perfFile, &hdr, sizeof(hdr), &byteRead);
    bool ok = (res == FR_OK && byteRead == sizeof(hdr)
               && hdr.magic == PERF_FILE_MAGIC
               && hdr.version >= 1u
               && hdr.headerSize >= sizeof(hdr));

    if (ok) {
        ok = mixerBank->loadMixerDataAt(&perfFile, hdr.mixerOffset);
    }
    if (ok) {
        ok = seqBank->loadSequencerDataAt(&perfFile, hdr.seqOffset, hdr.seqVersion);
    }
    f_close(&perfFile);

    if (ok) {
        mixerState->scDuckDepth_   = hdr.scDuckDepth;
        mixerState->scDuckRelease_ = hdr.scDuckRelease;
        if (hdr.bpm >= 20.0f && hdr.bpm <= 300.0f) {
            seq->setTempo(hdr.bpm);
        }
        if ((seq->isMuteSyncBar() ? 1u : 0u) != hdr.muteSyncBar) {
            seq->toggleMuteSyncBar();
        }
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            seq->setMuted(t, (hdr.muteMask & (uint8_t) (1u << t)) != 0u);
        }
        if (hdr.activeScene < 4u) {
            seq->recallScene(hdr.activeScene, true);
        }
    }
    return ok;
}

static bool isPrfFilename(const char *fname) {
    if (fname == nullptr) return false;
    int len = (int) strlen(fname);
    if (len < 5) return false;
    const char *ext = fname + len - 4;
    if (ext[0] != '.') return false;
    char c1 = (char) (ext[1] | 0x20);
    char c2 = (char) (ext[2] | 0x20);
    char c3 = (char) (ext[3] | 0x20);
    return (c1 == 'p' && c2 == 'r' && c3 == 'f');
}

int perfStorageCountFiles() {
    DIR dir;
    FILINFO fno;
    if (f_opendir(&dir, PERF_FOLDER_NAME) != FR_OK) {
        return 0;
    }
    int count = 0;
    while (f_readdir(&dir, &fno) == FR_OK && fno.fname[0] != '\0') {
        if ((fno.fattrib & AM_DIR) == 0 && isPrfFilename(fno.fname)) {
            count++;
        }
    }
    f_closedir(&dir);
    return count;
}

bool perfStorageGetNameAt(int index, char *outName13) {
    if (outName13 == nullptr || index < 0) {
        return false;
    }
    DIR dir;
    FILINFO fno;
    if (f_opendir(&dir, PERF_FOLDER_NAME) != FR_OK) {
        return false;
    }
    int cur = 0;
    bool found = false;
    while (f_readdir(&dir, &fno) == FR_OK && fno.fname[0] != '\0') {
        if ((fno.fattrib & AM_DIR) == 0 && isPrfFilename(fno.fname)) {
            if (cur == index) {
                int len = (int) strlen(fno.fname) - 4;
                if (len > 12) len = 12;
                if (len < 0) len = 0;
                memcpy(outName13, fno.fname, (size_t) len);
                outName13[len] = '\0';
                found = true;
                break;
            }
            cur++;
        }
    }
    f_closedir(&dir);
    return found;
}
