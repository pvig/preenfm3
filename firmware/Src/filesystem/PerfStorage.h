/*
 * PerfStorage.h — Versioned unified Performance (.PRF) file format combining
 * a complete MixerBank slot (6 timbres, FM & non-FM engines) and a full
 * SequenceBank slot with global performance metadata (BPM, scene, mutes,
 * sidechain ducking). Zero permanent DSP/DTCMRAM overhead.
 */

#ifndef FILESYSTEM_PERFSTORAGE_H_
#define FILESYSTEM_PERFSTORAGE_H_

#include <stdint.h>

class MixerBank;
class SequenceBank;
class Sequencer;
class MixerState;

#define PERF_FILE_MAGIC   0x50524631u /* "PRF1" */
#define PERF_FILE_VERSION 1u
#define PERF_FOLDER_NAME  "/pfm3/perf"

struct PerfFileHeader {
    uint32_t magic;         /* PERF_FILE_MAGIC ("PRF1") */
    uint16_t version;       /* PERF_FILE_VERSION */
    uint16_t headerSize;    /* 64 bytes */
    char     name[13];      /* NUL-terminated ASCII name */
    uint8_t  activeScene;   /* Active scene index (0..7) */
    uint8_t  muteMask;      /* Bitmask for 6 tracks */
    uint8_t  muteSyncBar;   /* 0 = immediate, 1 = bar-quantized */
    uint32_t mixerOffset;   /* Byte offset to mixer block (64) */
    uint32_t mixerSize;     /* FULL_MIXER_SIZE (7168) */
    uint32_t seqVersion;    /* SEQUENCE_BANK_VERSION* */
    uint32_t seqOffset;     /* Byte offset to sequence block */
    uint32_t seqSize;       /* Sequence payload bytes */
    float    bpm;           /* Global sequencer tempo */
    float    scDuckDepth;   /* Global sidechain duck depth (0..1) */
    float    scDuckRelease; /* Global sidechain release (0..1) */
    uint32_t reserved[2];   /* Zero-filled for future expansion */
};

static_assert(sizeof(PerfFileHeader) == 64u, "PerfFileHeader must be exactly 64 bytes");

bool perfStorageSave(const char *name,
                     MixerBank *mixerBank,
                     SequenceBank *seqBank,
                     Sequencer *seq,
                     MixerState *mixerState);

bool perfStorageLoad(const char *name,
                     MixerBank *mixerBank,
                     SequenceBank *seqBank,
                     Sequencer *seq,
                     MixerState *mixerState);

bool perfStorageReadHeader(const char *name, PerfFileHeader *outHeader);

int  perfStorageCountFiles();
bool perfStorageGetNameAt(int index, char *outName13);

#endif /* FILESYSTEM_PERFSTORAGE_H_ */
