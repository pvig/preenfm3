/*
 * SequencerGenerator.cpp — Musical Sequence Generator, Diatonic Mutator,
 * Declarative Scene Arc Recipes (SEQ_SCENE_RECIPES), and Auto-Evolve (Drift / Orbit).
 *
 * 0 bytes DTCMRAM: all runtime state & Undo/Anchor snapshots live in .ram_d2c.
 * All heavy work runs in the main loop (never inside Audio ISR or SysTick).
 */

#include "SequencerGenerator.h"
#include "SequencerGeneratorRecipes.h"
#include "Synth.h"
#include "stm32h7xx_hal.h"
#include <string.h>

extern RNG_HandleTypeDef hrng;

// ---------------------------------------------------------------------------
// Runtime State & Undo / Anchor Snapshots in .ram_d2c (0 bytes DTCMRAM!)
// ---------------------------------------------------------------------------
struct SeqGenRamState {
    uint8_t      target;                             // 0..8 (SeqGenTarget)
    uint8_t      trackStyle;                         // 0..8 (SeqGenTrackStyle)
    uint8_t      sceneStyle;                         // 0..SEQ_SCENE_STYLE_COUNT-1
    uint8_t      density;                            // 10..95 (%)
    uint8_t      mutPct;                             // 5..60 (%)
    uint8_t      spice;                              // 0..100 (%)
    uint8_t      activeHarmEngine;                   // HARM_MARKOV / HARM_TONNETZ / HARM_QUARTAL
    uint8_t      activeCpMode;                       // CP_CLOSE / CP_CONTRARY / CP_MIRROR / CP_LSYSTEM
    uint8_t      activePolyMode;                     // POLY_STANDARD / POLY_ENO / POLY_GROOVE
    uint8_t      undoValid;                          // 0 = none, 1 = steps, 2 = scenes, 3 = both
    uint8_t      undoSwapped;                        // 0 = Undo available, 1 = currently showing original (Redo)
    uint8_t      undoTrackMask;                      // 6-bit mask of tracks saved in undoSteps
    uint8_t      undoStepActivated[NUMBER_OF_TIMBRES];
    uint8_t      undoNoteDiv[NUMBER_OF_TIMBRES];
    uint8_t      undoNoteSteps[NUMBER_OF_TIMBRES];
    uint8_t      undoHarmMode[NUMBER_OF_TIMBRES];
    uint8_t      undoVoiceRole[NUMBER_OF_TIMBRES];
    SeqTrackProfile undoProfiles[NUMBER_OF_TIMBRES];
    SeqHarmonicGrid undoHarmGrid;
    uint8_t      anchorValidMask;                    // 6-bit mask of tracks with valid anchor
    uint16_t     uniqueCounter;
    uint32_t     rngState;
    char         lastActionMsg[28];                  // Short UX feedback line shown on Gen screen
    StepSeqValue undoSteps[NUMBER_OF_TIMBRES][256];
    StepSeqValue anchorSteps[NUMBER_OF_TIMBRES][256];
    SeqScene     undoScenes[SEQ_SCENE_COUNT];
};

static SeqGenRamState seqGen __attribute__((section(".ram_d2c")));
static bool seqGenInitialized = false;

// ---------------------------------------------------------------------------
// Fast Hardware RNG + LCG Fallback (never blocks)
// ---------------------------------------------------------------------------
static uint32_t seqGenRand() {
    if ((hrng.Instance->SR & RNG_SR_DRDY) != 0u) {
        uint32_t hw = hrng.Instance->DR;
        seqGen.rngState ^= hw;
        return hw;
    }
    if (seqGen.rngState == 0u) {
        seqGen.rngState = seqExtra.absTick ^ 0xA53C91E7u;
    }
    seqGen.rngState = seqGen.rngState * 1664525u + 1013904223u;
    return seqGen.rngState;
}

static uint32_t seqGenRandRange(uint32_t maxExclusive) {
    if (maxExclusive <= 1u) {
        return 0u;
    }
    return seqGenRand() % maxExclusive;
}

static uint16_t nextUniqueId() {
    seqGen.uniqueCounter++;
    if (seqGen.uniqueCounter == 0u) {
        seqGen.uniqueCounter = 1u;
    }
    return seqGen.uniqueCounter;
}

static void ensureInit() {
    if (!seqGenInitialized) {
        __HAL_RCC_D2SRAM3_CLK_ENABLE();
        memset(&seqGen, 0, sizeof(seqGen));
        seqGen.target = 0;
        seqGen.trackStyle = SEQ_GEN_STYLE_AUTO;
        seqGen.sceneStyle = 0;
        seqGen.density = 55;
        seqGen.mutPct = 20;
        seqGen.spice = 40;
        seqGen.uniqueCounter = 100;
        seqGen.rngState = 0x13579BDFu;
        seqGenInitialized = true;
    }
}

// ---------------------------------------------------------------------------
// Scale & Euclidean Helpers
// ---------------------------------------------------------------------------
static int buildScaleNotes(uint8_t root, uint8_t scaleType, uint8_t minPitch, uint8_t maxPitch, uint8_t *out, int maxOut) {
    if (scaleType >= SEQ_SCALE_COUNT) {
        scaleType = 0;
    }
    uint16_t mask = seqScaleMasks[scaleType];
    root = (uint8_t) (root % 12u);
    int count = 0;
    for (int p = (int) minPitch; p <= (int) maxPitch && count < maxOut; ++p) {
        int pc = (p - (int) root) % 12;
        if (pc < 0) pc += 12;
        if ((mask & (1u << pc)) != 0u) {
            out[count++] = (uint8_t) p;
        }
    }
    if (count == 0 && maxOut > 0) {
        out[0] = (minPitch >= 1u) ? minPitch : 60u;
        count = 1;
    }
    return count;
}

static uint8_t shiftNoteInScale(uint8_t pitch, int deltaDeg, uint8_t root, uint8_t scaleType, uint8_t minPitch, uint8_t maxPitch) {
    uint8_t notes[64];
    int n = buildScaleNotes(root, scaleType, minPitch, maxPitch, notes, 64);
    int closest = 0;
    int bestDist = 128;
    for (int i = 0; i < n; ++i) {
        int d = (int) notes[i] - (int) pitch;
        if (d < 0) d = -d;
        if (d < bestDist) {
            bestDist = d;
            closest = i;
        }
    }
    int idx = closest + deltaDeg;
    if (idx < 0) idx = 0;
    if (idx >= n) idx = n - 1;
    return notes[idx];
}

// Bresenham / Euclidean pulse distribution over `steps` (1..64)
static void buildEuclideanMask(uint8_t steps, uint8_t pulses, uint8_t rotation, uint8_t *maskOut) {
    if (steps < 1u) steps = 1u;
    if (steps > 64u) steps = 64u;
    if (pulses > steps) pulses = steps;
    for (uint8_t i = 0; i < steps; ++i) {
        maskOut[i] = 0u;
    }
    if (pulses == 0u) {
        return;
    }
    uint16_t bucket = 0u;
    for (uint8_t i = 0; i < steps; ++i) {
        bucket += pulses;
        if (bucket >= steps) {
            bucket -= steps;
            uint8_t pos = (uint8_t) ((i + rotation) % steps);
            maskOut[pos] = 1u;
        }
    }
}

// ---------------------------------------------------------------------------
// Track Step Inspection & Snapshot Helpers
// ---------------------------------------------------------------------------
static bool trackHasNotes(Sequencer *seq, uint8_t track) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return false;
    }
    return seq->seqSequenceHasEvents(seq->getInstrumentStepSeq(track));
}

static void refreshTrackStepActivated(Sequencer *seq, uint8_t track) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    seq->setStepActivated(track, trackHasNotes(seq, track));
}

static void setLastActionMsg(const char *prefix, const char *detail) {
    char *dst = seqGen.lastActionMsg;
    int i = 0;
    if (prefix != 0) {
        while (prefix[i] != '\0' && i < 26) {
            dst[i] = prefix[i];
            ++i;
        }
    }
    if (detail != 0) {
        int j = 0;
        while (detail[j] != '\0' && i < 26) {
            dst[i++] = detail[j++];
        }
    }
    dst[i] = '\0';
}

static void setTrackProfile(Sequencer *seq, uint8_t track, uint8_t family, uint8_t minPitch, uint8_t maxPitch, uint8_t subIdx) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    SeqTrackProfile p;
    p.family = family;
    p.minPitch = minPitch;
    p.maxPitch = maxPitch;
    p.subIdx = subIdx;
    seq->setTrackProfile(track, p);
}

static void saveUndoTracks(Sequencer *seq, uint8_t trackMask) {
    if (seq == 0) return;
    seqGen.undoTrackMask = trackMask;
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((trackMask & (1u << t)) != 0u) {
            seq->unpackSequenceToGrid(seq->getInstrumentStepSeq(t), seqGen.undoSteps[t], seqGen.uniqueCounter);
            seqGen.undoStepActivated[t] = seq->isStepActivated(t) ? 1u : 0u;
            seqGen.undoNoteDiv[t] = seq->getNoteClockDiv(t);
            seqGen.undoNoteSteps[t] = seq->getNoteSteps(t);
            seqGen.undoHarmMode[t] = seq->getTrackHarmMode(t);
            seqGen.undoVoiceRole[t] = seq->getTimbreVoiceRole(t);
            seqGen.undoProfiles[t] = seq->getTrackProfile(t);
        }
    }
    seqGen.undoHarmGrid = seq->getHarmonicGrid();
    seqGen.undoValid = 1u;
    seqGen.undoSwapped = 0u;
}

static void saveUndoScenes() {
    for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
        seqGen.undoScenes[sc] = seqExtra.scenes[sc];
    }
    seqGen.undoValid = (seqGen.undoValid == 1u) ? 3u : 2u;
    seqGen.undoSwapped = 0u;
}

static void saveAnchorTrack(Sequencer *seq, uint8_t track) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    seq->unpackSequenceToGrid(seq->getInstrumentStepSeq(track), seqGen.anchorSteps[track], seqGen.uniqueCounter);
    seqGen.anchorValidMask |= (uint8_t) (1u << track);
}

static void clearTrackSteps(Sequencer *seq, uint8_t track) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    seq->seqClearSequence(seq->getInstrumentStepSeq(track));
}

static void writeStepEvent(StepSeqValue *buf, uint16_t startSub, uint16_t lenSub, uint16_t limitSub,
                           uint8_t vel, const uint8_t *notes, uint8_t noteCount) {
    if (noteCount == 0u || vel == 0u || startSub >= limitSub) {
        return;
    }
    StepSeqValue cell;
    cell.full = 0u;
    cell.unique = nextUniqueId();
    cell.values[2] = vel;
    for (uint8_t n = 0; n < noteCount && n < 5u; ++n) {
        cell.values[3u + n] = notes[n];
    }
    for (uint16_t k = 0; k < lenSub && (startSub + k) < limitSub; ++k) {
        buf[startSub + k] = cell;
    }
}

// 32nd-note ratchet (2 crisp hits inside one 16th-note step: sub 0..1 + sub 2..3)
static void writeRatchetEvent(StepSeqValue *buf, uint16_t startSub, uint16_t limitSub,
                              uint8_t vel, uint8_t note) {
    uint8_t v1 = (vel > 24u) ? (uint8_t) (vel - 18u) : vel;
    writeStepEvent(buf, startSub, 2u, limitSub, v1, &note, 1u);
    if (startSub + 2u < limitSub) {
        writeStepEvent(buf, (uint16_t) (startSub + 2u), 2u, limitSub, vel, &note, 1u);
    }
}

// ---------------------------------------------------------------------------
// Hyperstep (Sub 1..6) Auto-Fill & Trigger Helpers (for Spice >= 70%)
// ---------------------------------------------------------------------------
static bool subHasNotes(Sequencer *seq, uint8_t subIdx) {
    if (seq == 0 || subIdx >= SEQ_SUB_COUNT) return false;
    return seq->seqSequenceHasEvents((uint8_t) (SEQ_SUB_SEQ_BASE + subIdx));
}

static void populateSubIfEmpty(Sequencer *seq, uint8_t subIdx, uint8_t style, uint8_t root, uint8_t genScale) {
    if (seq == 0 || subIdx >= SEQ_SUB_COUNT || subHasNotes(seq, subIdx)) {
        return; // Never overwrite an existing user Sub!
    }
    uint8_t subSeqId = (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx);
    seq->seqClearSequence(subSeqId);
    seq->setSubSteps(subIdx, 4u);
    seq->setSubClockDiv(subIdx, 1u);

    if (style == SEQ_GEN_STYLE_PERC) {
        // 4-step crescendo percussive fill using valid 606/909/GM drum voices (SD, CP, HT, LT, CH, CY)
        static const uint8_t fillVel[4] = { 64u, 84u, 106u, 125u };
        static const uint8_t fillPitches[3][4] = {
            { 38u, 38u, 48u, 41u }, // Snare double -> High Tom -> Low Tom
            { 42u, 39u, 48u, 41u }, // Hat -> DR-110 Clap -> High Tom -> Low Tom
            { 38u, 39u, 41u, 49u }  // Snare -> Clap -> Low Tom -> Cymbal crash
        };
        uint8_t fSel = (uint8_t) ((subIdx + seqGenRandRange(3u)) % 3u);
        for (uint8_t k = 0; k < 4u; ++k) {
            seq->seqAddEvent(subSeqId, k, 0, fillPitches[fSel][k], fillVel[k], 2u, 0u, 0u);
        }
        seq->setStepActivatedById(subSeqId, true);
        return;
    }

    uint8_t minP = (style == SEQ_GEN_STYLE_BASS || style == SEQ_GEN_STYLE_ACID) ? 36u : 60u;
    uint8_t maxP = (style == SEQ_GEN_STYLE_BASS || style == SEQ_GEN_STYLE_ACID) ? 55u : 84u;
    uint8_t scale[32];
    int scLen = buildScaleNotes(root, genScale, minP, maxP, scale, 32);

    // 4-step musical ornament / arpeggio flourish in the active scale
    static const uint8_t ornPatterns[3][4] = {
        { 0u, 2u, 4u, 7u }, // Ascending triad + octave sparkle
        { 4u, 2u, 4u, 0u }, // Mordent / turnaround
        { 0u, 4u, 2u, 5u }  // Open 5th / 6th lift
    };
    uint8_t pSel = (uint8_t) (subIdx % 3u);
    for (uint8_t k = 0; k < 4u; ++k) {
        uint8_t note = scale[ornPatterns[pSel][k] % (uint8_t) scLen];
        uint8_t vel = (uint8_t) (76u + k * 12u);
        seq->seqAddEvent(subSeqId, k, 0, note, vel, 3u, 0u, 0u);
    }
    seq->setStepActivatedById(subSeqId, true);
}

static void populateThemeSubIfEmpty(Sequencer *seq, uint8_t subIdx, uint8_t root, uint8_t genScale,
                                    uint8_t density, uint8_t spice) {
    if (seq == 0 || subIdx >= SEQ_SUB_COUNT || subHasNotes(seq, subIdx)) {
        return; // Reuse existing user-composed Sub theme!
    }
    uint8_t subSeqId = (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx);
    seq->seqClearSequence(subSeqId);
    const uint8_t subSteps = 8u;
    seq->setSubSteps(subIdx, subSteps);
    seq->setSubClockDiv(subIdx, 1u);

    uint8_t scale[32];
    int scLen = buildScaleNotes(root, genScale, 55u, 79u, scale, 32);

    uint8_t pulses = (uint8_t) (((uint16_t) subSteps * density + 50u) / 100u);
    if (pulses < 3u) pulses = 3u;
    if (pulses > subSteps) pulses = subSteps;
    uint8_t rMask[64];
    buildEuclideanMask(subSteps, pulses, 0u, rMask);

    int curDeg = 0;
    bool wroteAny = false;
    for (uint8_t s = 0; s < subSteps; ++s) {
        if (rMask[s] == 0u) continue;
        if (s == 0u) {
            curDeg = 0;
        } else {
            curDeg += (int) seqGenRandRange(5u) - 2;
            if (curDeg < 0) curDeg = 0;
            if (curDeg >= scLen) curDeg = scLen - 1;
        }
        uint8_t note = scale[curDeg];
        uint8_t vel = (s == 0u) ? (uint8_t) (106u + seqGenRandRange(16u)) : (uint8_t) (74u + seqGenRandRange(34u));
        uint8_t gateCode = ((s + 1u < subSteps) && rMask[s + 1u] == 0u && spice >= 30u) ? 8u : 3u;
        seq->seqAddEvent(subSeqId, s, 0, note, vel, gateCode, 0u, 0u);
        wroteAny = true;
    }
    seq->setStepActivatedById(subSeqId, wroteAny);
}

static void writeHyperstepEvent(StepSeqValue *buf, uint16_t startSub, uint16_t lenSub, uint16_t limitSub,
                                uint8_t subIdx, int8_t trp) {
    if (subIdx >= SEQ_SUB_COUNT || startSub >= limitSub) return;
    if (trp < -24) trp = -24;
    if (trp > 24) trp = 24;
    StepSeqValue cell;
    cell.full = 0u;
    cell.unique = nextUniqueId();
    cell.values[2] = (uint8_t) ((int) SEQ_SUB_TRANSP_ZERO + (int) trp);
    cell.values[3] = (uint8_t) (SEQ_STEP_SUB_BASE + subIdx);
    for (uint16_t k = 0; k < lenSub && (startSub + k) < limitSub; ++k) {
        buf[startSub + k] = cell;
    }
}

// Smooth boundary reflection for scale degrees (0..scLen-1): prevents brutal 2-octave
// modulo teleportation that breaks CP_CONTRARY / CP_MIRROR melodic contour direction.
static int foldDegreeSmooth(int deg, int scLen) {
    if (scLen <= 1) return 0;
    int maxIdx = scLen - 1;
    while (deg < 0 || deg > maxIdx) {
        if (deg < 0) {
            deg = -deg;
        }
        if (deg > maxIdx) {
            deg = 2 * maxIdx - deg;
        }
    }
    return deg;
}

// Transposes a reference MIDI pitch by +-12 into [minPitch..maxPitch]
static uint8_t fitPitchToRange(uint8_t pitch, uint8_t minPitch, uint8_t maxPitch) {
    int p = (int) pitch;
    while (p < (int) minPitch && p + 12 <= 120) p += 12;
    while (p > (int) maxPitch && p - 12 >= 12)  p -= 12;
    if (p < (int) minPitch) p = (int) minPitch;
    if (p > (int) maxPitch) p = (int) maxPitch;
    return (uint8_t) p;
}

// Pulls raw chord pitches by +-12 semitones toward `targetCenter`, deduplicates & sorts ascending
static uint8_t voiceLeadNotes(const int *raw, uint8_t rawCount, int &targetCenter, uint8_t *outNotes) {
    uint8_t outCount = 0u;
    int sum = 0;
    for (uint8_t i = 0; i < rawCount && outCount < 4u; ++i) {
        int p = raw[i];
        while (p - targetCenter > 7 && p - 12 >= 42) {
            p -= 12;
        }
        while (targetCenter - p > 7 && p + 12 <= 78) {
            p += 12;
        }
        // Deduplicate against already emitted chord pitches (avoid wasting FM voices)
        bool dup = false;
        for (uint8_t j = 0; j < outCount; ++j) {
            if ((int) outNotes[j] == p) {
                dup = true;
                break;
            }
        }
        if (dup) {
            if (p + 12 <= 82) {
                p += 12;
            } else if (p - 12 >= 40) {
                p -= 12;
            }
            dup = false;
            for (uint8_t j = 0; j < outCount; ++j) {
                if ((int) outNotes[j] == p) {
                    dup = true;
                    break;
                }
            }
            if (dup) {
                continue;
            }
        }
        outNotes[outCount++] = (uint8_t) p;
        sum += p;
    }
    // Sort ascending for clean Voice Roles (BASS / INNER / SOPRANO / LOWER / UPPER)
    for (uint8_t i = 1u; i < outCount; ++i) {
        uint8_t key = outNotes[i];
        int j = (int) i - 1;
        while (j >= 0 && outNotes[j] > key) {
            outNotes[j + 1] = outNotes[j];
            --j;
        }
        outNotes[j + 1] = key;
    }
    if (outCount > 0u) {
        targetCenter = (targetCenter * 2 + (sum / (int) outCount)) / 3;
    }
    return outCount;
}

// Builds a voice-led, deduplicated 3-4 note chord (diatonic triad/7th OR quartal/quintal FM voicing)
static uint8_t buildVoiceLedChord(const uint8_t *scale, int scLen, uint8_t rootDeg,
                                  uint8_t harmEngine, uint8_t spice, int &targetCenter, uint8_t *outNotes) {
    if (scLen <= 0) return 0u;
    int baseIdx = (int) rootDeg % scLen;
    uint8_t rawCount = 0u;
    int raw[4];

    if (harmEngine == HARM_QUARTAL) {
        // Quartal / quintal open FM voicing (1 - 4 - b7 - 10): zero muddy harmonic beating
        raw[rawCount++] = scale[baseIdx];
        raw[rawCount++] = scale[(baseIdx + 3) % scLen];
        raw[rawCount++] = scale[(baseIdx + 6) % scLen];
        if (spice >= 40u && scLen >= 10) {
            raw[rawCount++] = scale[(baseIdx + 9) % scLen];
        }
    } else {
        raw[rawCount++] = scale[baseIdx];
        raw[rawCount++] = scale[(baseIdx + 2) % scLen];
        raw[rawCount++] = scale[(baseIdx + 4) % scLen];
        if (spice >= 40u && scLen >= 6) {
            int extOff = (spice >= 70u && scLen >= 8) ? 8 : 6;
            raw[rawCount++] = scale[(baseIdx + extOff) % scLen];
        }
    }

    return voiceLeadNotes(raw, rawCount, targetCenter, outNotes);
}

// Neo-Riemannian Tonnetz transformation (P / L / R): moves ONLY 1 voice by 1-2 semitones!
static void stepTonnetzTriad(int triad[3], bool &isMajor, uint8_t op) {
    if (op == 0u) {
        // P (Parallel): C maj (0,4,7) <-> C min (0,3,7)
        triad[1] += isMajor ? -1 : 1;
        isMajor = !isMajor;
    } else if (op == 1u) {
        // L (Leading-tone): C maj (0,4,7) -> E min (4,7,11) | E min -> C maj
        if (isMajor) {
            int newFifth = triad[0] - 1;
            triad[0] = triad[1];
            triad[1] = triad[2];
            triad[2] = newFifth + 12;
        } else {
            int newRoot = triad[2] + 1;
            triad[2] = triad[1];
            triad[1] = triad[0];
            triad[0] = newRoot - 12;
        }
        isMajor = !isMajor;
    } else {
        // R (Relative): C maj (0,4,7) -> A min (-3,0,4) | A min -> C maj
        if (isMajor) {
            int newRoot = triad[2] + 2 - 12;
            triad[2] = triad[1];
            triad[1] = triad[0];
            triad[0] = newRoot;
        } else {
            int newFifth = triad[0] - 2 + 12;
            triad[0] = triad[1];
            triad[1] = triad[2];
            triad[2] = newFifth;
        }
        isMajor = !isMajor;
    }
    while (triad[0] < 48) { triad[0] += 12; triad[1] += 12; triad[2] += 12; }
    while (triad[0] > 67) { triad[0] -= 12; triad[1] -= 12; triad[2] -= 12; }
}

// Builds the unified 4-chord SeqHarmonicGrid (Markov / Tonnetz / Quartal / Jazz / Messiaen) into Sequencer
static void buildHarmonicGrid(Sequencer *seq, uint8_t root, uint8_t genScale, uint8_t harmEngine, uint8_t spice, uint16_t cycleRealSteps) {
    if (seq == 0) return;
    SeqHarmonicGrid grid;
    grid.numSlots = 4u;
    uint16_t slotSteps = (cycleRealSteps >= 16u) ? (uint16_t) (cycleRealSteps / 4u) : 4u;
    if (slotSteps < 4u) slotSteps = 4u;
    grid.slotRealSteps = slotSteps;

    uint8_t scale[48];
    int scLen = buildScaleNotes(root, genScale, 45u, 76u, scale, 48);
    int center = 60;
    int basePc = (int) (root % 12u);

    if (harmEngine == HARM_TONNETZ) {
        bool isMinorScale = (genScale == SC_MIN || genScale == SC_DOR || genScale == SC_PHR
                             || genScale == SC_HMIN || genScale == SC_PMIN);
        int triad[3] = { 48 + basePc, 48 + basePc + (isMinorScale ? 3 : 4), 48 + basePc + 7 };
        bool isMaj = !isMinorScale;

        for (uint8_t i = 0u; i < 4u; ++i) {
            if (i > 0u) {
                stepTonnetzTriad(triad, isMaj, (uint8_t) seqGenRandRange(3u));
            }
            int raw[4] = { triad[0], triad[1], triad[2], triad[0] + 14 };
            uint8_t wantCount = (spice >= 45u) ? 4u : 3u;
            SeqHarmonicSlot &sl = grid.slots[i];
            sl.rootMidi = fitPitchToRange((uint8_t) triad[0], 48u, 59u);
            // Approximate nearest diatonic degree for auxiliary contour offsets
            int semiOff = ((int) sl.rootMidi - (48 + basePc) + 12) % 12;
            sl.scaleDeg = (uint8_t) ((semiOff * 7 + 6) / 12) % 7u;
            sl.noteCount = voiceLeadNotes(raw, wantCount, center, sl.notes);
        }
    } else if (harmEngine == HARM_JAZZ) {
        // Rootless Bill Evans voicings (ii9 - V13 - Imaj9 / tritone-sub / turnaround)
        uint8_t progIdx = (uint8_t) seqGenRandRange(4u);
        for (uint8_t i = 0u; i < 4u; ++i) {
            const JazzChordSpec &spec = jazzProgs[progIdx][i];
            int chordRoot = 48 + ((basePc + (int) spec.rootOff) % 12);
            int raw[4];
            if (spec.quality == 0u) {
                // min9 rootless: b3 - 5 - b7 - 9
                raw[0] = chordRoot + 3;  raw[1] = chordRoot + 7;
                raw[2] = chordRoot + 10; raw[3] = chordRoot + 14;
            } else if (spec.quality == 1u) {
                // dom13 (or altered b9/#11 at high spice): 3 - b7 - 9 - 13
                if (spice >= 70u && seqGenRandRange(100u) < 40u) {
                    raw[0] = chordRoot + 4;  raw[1] = chordRoot + 10;
                    raw[2] = chordRoot + 13; raw[3] = chordRoot + 18;
                } else {
                    raw[0] = chordRoot + 4;  raw[1] = chordRoot + 10;
                    raw[2] = chordRoot + 14; raw[3] = chordRoot + 21;
                }
            } else if (spec.quality == 2u) {
                // maj9 rootless: 3 - 5 - 7 - 9
                raw[0] = chordRoot + 4;  raw[1] = chordRoot + 7;
                raw[2] = chordRoot + 11; raw[3] = chordRoot + 14;
            } else {
                // min7b5 rootless: b3 - b5 - b7 - 9
                raw[0] = chordRoot + 3;  raw[1] = chordRoot + 6;
                raw[2] = chordRoot + 10; raw[3] = chordRoot + 14;
            }
            uint8_t wantCount = (spice >= 30u) ? 4u : 3u;
            SeqHarmonicSlot &sl = grid.slots[i];
            sl.rootMidi = fitPitchToRange((uint8_t) chordRoot, 48u, 59u);
            int semiOff = ((int) sl.rootMidi - (48 + basePc) + 12) % 12;
            sl.scaleDeg = (uint8_t) ((semiOff * 7 + 6) / 12) % 7u;
            sl.noteCount = voiceLeadNotes(raw, wantCount, center, sl.notes);
        }
    } else if (harmEngine == HARM_MESSIAEN) {
        // Messiaen Mode 2 octatonic symmetry: minor-3rd rotations (0 / +3 / +6 / +9)
        uint8_t rotBase = (uint8_t) seqGenRandRange(4u);
        for (uint8_t i = 0u; i < 4u; ++i) {
            int chordRoot = 48 + ((basePc + (int) (((i + rotBase) & 3u) * 3u)) % 12);
            int raw[4];
            if (spice >= 60u && ((i & 1u) != 0u)) {
                // Dense contemporary cluster / polychord from Mode 2 (0, 1, 4, 7)
                raw[0] = chordRoot + messiaenMode2[0];
                raw[1] = chordRoot + messiaenMode2[1];
                raw[2] = chordRoot + messiaenMode2[3];
                raw[3] = chordRoot + messiaenMode2[5];
            } else if ((i & 1u) == 0u) {
                // Luminous Mode 2 maj7#11 / Lydian-diminished color (0, 4, 6, 10)
                raw[0] = chordRoot + messiaenMode2[0];
                raw[1] = chordRoot + messiaenMode2[3];
                raw[2] = chordRoot + messiaenMode2[4];
                raw[3] = chordRoot + messiaenMode2[7];
            } else {
                // Symmetric diminished-seventh pillar (0, 3, 6, 9)
                raw[0] = chordRoot + messiaenMode2[0];
                raw[1] = chordRoot + messiaenMode2[2];
                raw[2] = chordRoot + messiaenMode2[4];
                raw[3] = chordRoot + messiaenMode2[6];
            }
            uint8_t wantCount = (spice >= 40u) ? 4u : 3u;
            SeqHarmonicSlot &sl = grid.slots[i];
            sl.rootMidi = fitPitchToRange((uint8_t) chordRoot, 48u, 59u);
            int semiOff = ((int) sl.rootMidi - (48 + basePc) + 12) % 12;
            sl.scaleDeg = (uint8_t) ((semiOff * 7 + 6) / 12) % 7u;
            sl.noteCount = voiceLeadNotes(raw, wantCount, center, sl.notes);
        }
    } else {
        uint8_t curDeg = 0u;
        for (uint8_t i = 0u; i < 4u; ++i) {
            if (i > 0u) {
                curDeg = markovNextDeg[curDeg % 7u][seqGenRandRange(4u)];
            }
            SeqHarmonicSlot &sl = grid.slots[i];
            sl.scaleDeg = curDeg;
            sl.noteCount = buildVoiceLedChord(scale, scLen, curDeg, harmEngine, spice, center, sl.notes);
            uint8_t rootNote = (scLen > 0) ? scale[curDeg % (uint8_t) scLen] : (uint8_t) (48u + (root % 12u));
            sl.rootMidi = fitPitchToRange(rootNote, 48u, 59u);
        }
    }
    grid.valid = 1u;
    seq->setHarmonicGrid(grid);
}

// Queries the active SeqHarmonicSlot at a track's step `s`, taking its real-time clock divider `trackDiv` into account.
// Tracks with different NDivs (e.g. Chord at /4 vs Bass at /1) stay harmonically locked in real time!
static const SeqHarmonicSlot& getHarmonicSlotForStep(Sequencer *seq, uint8_t step, uint8_t trackDiv) {
    const SeqHarmonicGrid &grid = seq->getHarmonicGrid();
    uint16_t slotSteps = (grid.slotRealSteps >= 4u) ? grid.slotRealSteps : 16u;
    uint16_t div = (trackDiv >= 1u) ? (uint16_t) trackDiv : 1u;
    uint16_t realStep = (uint16_t) step * div;
    uint8_t slotIdx = (uint8_t) ((realStep / slotSteps) & 3u);
    return grid.slots[slotIdx];
}

// ---------------------------------------------------------------------------
// Core Track Generator (Shared Harmony + A-A'-B Phrasing + Expressive Spice)
// ---------------------------------------------------------------------------
static uint8_t resolveAutoStyle(uint8_t track) {
    static const uint8_t autoMap[NUMBER_OF_TIMBRES] = {
        SEQ_GEN_STYLE_BASS,
        SEQ_GEN_STYLE_CHORD,
        SEQ_GEN_STYLE_ARP,
        SEQ_GEN_STYLE_LEAD,
        SEQ_GEN_STYLE_AIRY,
        SEQ_GEN_STYLE_PERC
    };
    return (track < NUMBER_OF_TIMBRES) ? autoMap[track] : (uint8_t) SEQ_GEN_STYLE_LEAD;
}

// Assigns musical clock divisions (NDiv) so harmonies span 4..8 bars without short 1-bar loops.
// Never called during Mut / Note / Rhtm / Auto-Evolve (those always preserve NDiv).
static void applyMusicalClockDiv(Sequencer *seq, uint8_t track, uint8_t style, bool forceEnsemble) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES || seqGen.activePolyMode == POLY_ENO) return;
    if (style == SEQ_GEN_STYLE_AUTO) {
        style = resolveAutoStyle(track);
    }
    uint8_t curDiv = seq->getNoteClockDiv(track);
    if (!forceEnsemble && curDiv > 1u) {
        // Respect user's explicit custom NDiv in single-track mode
        return;
    }
    uint8_t steps = seq->getNoteSteps(track);
    uint8_t targetDiv = 1u;
    if (style == SEQ_GEN_STYLE_CHORD) {
        if (steps <= 16u) {
            targetDiv = (seqGen.density < 45u) ? 8u : 4u; // 4 chords across 4 or 8 full bars
        } else if (steps <= 32u) {
            targetDiv = 2u;
        }
    } else if (style == SEQ_GEN_STYLE_AIRY) {
        targetDiv = (seqGen.density < 40u) ? 4u : 2u; // Slow drifting impressionist phrases
    } else if (style == SEQ_GEN_STYLE_MOTIF) {
        targetDiv = (steps <= 16u) ? 2u : 1u; // Gives 8-step Sub themes room to unfold per block
    } else if (style == SEQ_GEN_STYLE_LEAD && forceEnsemble && seqGen.density < 50u) {
        targetDiv = 2u;
    }
    if (targetDiv != curDiv) {
        seq->setNoteClockDiv(track, targetDiv);
    }
}

// Polyphonic multi-archetype drum kit groove generator (TR-606+DR-110, TR-909, EFM, ORG).
// Exploits all 8 voices of Drum606 (36 BD, 38 SD, 39 CP, 41 LT, 48 HT, 42 CH, 46 OH, 49 CY)
// with 8 distinct rhythmic styles, multi-bar phrasing, velocity accents, and 32nd-note ratchets.
static void generateDrum909Track(Sequencer *seq, uint8_t track, uint8_t density, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    seq->setTrackHarmFollow(track, false);
    seq->setNoteClockDiv(track, 1u);

    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    memset(buf, 0, sizeof(StepSeqValue) * 256u);

    const bool is606 = seq->isTimbreDrum606(track);
    const uint8_t rideCymNote = is606 ? 49u : 51u; // 606 CY (49) vs 909 Ride (51)
    const uint8_t midTomNote  = is606 ? 48u : 45u; // 606 uses HT(48)/LT(41); 909 adds MT(45)

    // 8 distinct drum archetypes:
    // 0=House/Techno 4x4, 1=80s Electro Break, 2=2-Step/Garage Shuffle, 3=Tribal/Acid Tom Groove,
    // 4=DR-110 Synth-Pop/Motorik, 5=IDM/Micro-Funk Glitch, 6=Half-Time/Dub/Trap, 7=Cymbal-Drive Breakbeat
    uint8_t arch;
    uint32_t rArch = seqGenRandRange(100u);
    if (spice < 25u) {
        static const uint8_t kCalmArch[4] = { 0u, 1u, 4u, 2u };
        arch = kCalmArch[rArch & 3u];
    } else if (spice >= 70u) {
        static const uint8_t kWildArch[6] = { 1u, 2u, 3u, 5u, 6u, 7u };
        arch = kWildArch[rArch % 6u];
    } else {
        arch = (uint8_t) (rArch & 7u);
    }

    // Per-generation groove DNA for wide variety even within the same archetype
    const uint8_t clapMode = (uint8_t) seqGenRandRange(4u); // 0=SD2/CP4, 1=SD+CP stack, 2=CP lead+SD ghost, 3=SD backbeat+CP syncopation
    const uint8_t hatMode  = (uint8_t) seqGenRandRange(5u); // 0=8th+OH, 1=16th groove, 2=offbeat OH->CH choke, 3=syncopated, 4=Cymbal/Ride pulse
    const uint8_t cymMode  = (uint8_t) seqGenRandRange(4u); // 0=downbeat crash, 1=half-bar crashes, 2=syncopated splashes, 3=retrig ride ostinato
    const uint8_t tomRot   = (uint8_t) seqGenRandRange(8u);
    const uint8_t eucKickRot = (uint8_t) seqGenRandRange(4u);

    // Build a 16-step Euclidean kick mask for IDM/Glitch archetype
    uint8_t idmKickMask[16];
    {
        uint8_t kPulses = (uint8_t) (3u + (density / 28u)); // 3..6 pulses
        buildEuclideanMask(16u, kPulses, eucKickRot, idmKickMask);
        idmKickMask[0] = 1u;
    }
    // Build a 16-step interlocking Tom clave/Euclidean mask
    uint8_t tomMask[16];
    {
        uint8_t tPulses = (arch == 3u) ? (uint8_t) (4u + (density / 26u)) : (uint8_t) (2u + (spice / 36u));
        if (tPulses > 7u) tPulses = 7u;
        buildEuclideanMask(16u, tPulses, (uint8_t) (1u + (tomRot & 3u)), tomMask);
        tomMask[0] = 0u; // Leave bar downbeat clean for Kick/Crash
    }

    for (uint8_t st = 0u; st < steps; ++st) {
        const uint8_t s16 = st & 15u;
        const uint8_t barIdx = st >> 4;
        const bool isOddBar = ((barIdx & 1u) != 0u);
        const bool inTurnaround = (steps >= 16u && st >= (uint8_t) (steps - 4u));
        const uint8_t turnIdx = inTurnaround ? (uint8_t) (st - (steps - 4u)) : 0u;

        uint8_t notes[5];
        uint8_t nCnt = 0u;
        uint8_t vel = 88u;
        uint8_t ratchetNote = 0u;

        auto pushNote = [&](uint8_t n, uint8_t v) {
            for (uint8_t k = 0u; k < nCnt; ++k) {
                if (notes[k] == n) {
                    if (v > vel) vel = v;
                    return;
                }
            }
            if (nCnt < 5u) {
                notes[nCnt++] = n;
                if (nCnt == 1u || v > vel) vel = v;
            }
        };

        // 1. KICK (36) by archetype + odd-bar / turnaround variations
        bool kick = false;
        uint8_t kickVel = (s16 == 0u) ? 124u : 112u;
        switch (arch) {
            case 0: // House / Techno 4x4
                kick = ((s16 & 3u) == 0u) || (isOddBar && density >= 55u && s16 == 14u);
                break;
            case 1: // 80s Electro Break
                kick = (s16 == 0u || s16 == 6u || s16 == 10u || (isOddBar && s16 == 14u && density >= 45u));
                if (!isOddBar && (tomRot & 1u) != 0u && s16 == 3u) kick = true;
                break;
            case 2: // 2-Step / UK Garage
                kick = (s16 == 0u || s16 == ((tomRot & 1u) ? 7u : 3u) || s16 == 10u || (isOddBar && s16 == 15u));
                kickVel = (s16 == 0u || s16 == 10u) ? 122u : 94u;
                break;
            case 3: // Tribal / Acid Tom Groove
                kick = ((tomRot & 1u) == 0u)
                    ? ((s16 & 3u) == 0u)
                    : (s16 == 0u || s16 == 6u || s16 == 8u || s16 == 14u);
                break;
            case 4: // DR-110 Synth-Pop / Motorik
                kick = (s16 == 0u || (density >= 50u && s16 == 2u) || s16 == 8u || s16 == 10u);
                break;
            case 5: // IDM / Micro-Funk
                kick = (idmKickMask[s16] != 0u);
                if (isOddBar && s16 == 11u) kick = !kick;
                kickVel = (s16 == 0u) ? 124u : (uint8_t) (92u + seqGenRandRange(28u));
                break;
            case 6: // Half-Time / Dub / Trap
                kick = (s16 == 0u || (density >= 45u && s16 == 5u) || s16 == 11u || (isOddBar && s16 == 14u));
                break;
            case 7: // Cymbal-Drive Funky Breakbeat
            default:
                kick = (s16 == 0u || s16 == 2u || s16 == 10u || (isOddBar && density >= 60u && s16 == 7u));
                kickVel = (s16 == 2u) ? 98u : 122u;
                break;
        }
        if (inTurnaround && turnIdx >= 2u && arch != 0u && seqGenRandRange(100u) < 55u) {
            kick = false; // Leave air for end-of-phrase tom/snare fill
        }
        if (kick) {
            pushNote(36u, kickVel);
        }

        // 2. SNARE (38) & DR-110 HAND CLAP (39)
        const bool isHalfTimeBackbeat = (arch == 6u);
        const bool mainSnarePos = isHalfTimeBackbeat
            ? (s16 == 8u)
            : ((arch == 5u) ? (s16 == 4u || s16 == 13u) : (s16 == 4u || s16 == 12u));

        if (mainSnarePos) {
            uint8_t bVel = (uint8_t) (112u + seqGenRandRange(14u));
            if (clapMode == 0u) {
                pushNote((s16 == 4u) ? 38u : 39u, bVel);
                if (isOddBar && s16 == 12u && density >= 50u) pushNote(38u, bVel);
            } else if (clapMode == 1u) {
                pushNote(38u, bVel);
                if (s16 >= 8u || density >= 55u) pushNote(39u, bVel);
            } else if (clapMode == 2u) {
                pushNote(39u, bVel);
                if (density >= 70u && s16 == 12u) pushNote(38u, 108u);
            } else {
                pushNote(38u, bVel);
            }
        } else {
            // Signature DR-110 / Electro syncopated Claps (39)
            bool syncClap = false;
            if (arch == 4u && ((s16 == 14u && !inTurnaround) || (isOddBar && s16 == 6u))) {
                syncClap = true; // Classic DR-110 double-clap on 4 & 4+
            } else if ((clapMode == 3u || arch == 1u) && (s16 == 3u || s16 == 11u || s16 == 15u)
                       && seqGenRandRange(100u) < (uint32_t) (22u + spice / 3u)) {
                syncClap = true;
            }
            if (syncClap) {
                pushNote(39u, (uint8_t) (92u + seqGenRandRange(26u)));
                if (spice >= 65u && s16 == 15u && seqGenRandRange(100u) < 40u) {
                    ratchetNote = 39u;
                }
            }

            // Ghost Snares (38) — especially rich on Breakbeat, 2-Step, IDM
            const bool ghostCand = (s16 == 7u || s16 == 9u || s16 == 15u || (arch == 5u && s16 == 2u));
            uint32_t ghostProb = (arch == 7u || arch == 2u) ? (uint32_t) (42u + density / 3u) : (uint32_t) (spice / 2u);
            if (ghostCand && density >= 30u && seqGenRandRange(100u) < ghostProb) {
                pushNote(38u, (uint8_t) (48u + seqGenRandRange(24u)));
                if (arch == 5u && spice >= 55u && seqGenRandRange(100u) < 35u) {
                    ratchetNote = 38u;
                }
            }
        }

        // 3. TOMS: High Tom (48) & Low Tom (41) (+ Mid Tom 45 on 909)
        // Active both as syncopated groove elements AND end-of-phrase turnarounds!
        if (inTurnaround && (density >= 40u || spice >= 35u)) {
            if (turnIdx == 1u && seqGenRandRange(100u) < 65u) {
                pushNote(48u, 106u); // High Tom lead-in
            } else if (turnIdx == 2u && seqGenRandRange(100u) < 75u) {
                pushNote(midTomNote, 112u);
                if (spice >= 60u && seqGenRandRange(100u) < 35u) ratchetNote = 48u;
            } else if (turnIdx == 3u && seqGenRandRange(100u) < 80u) {
                pushNote(41u, 118u); // Low Tom resolution
            }
        } else if (tomMask[s16] != 0u && !mainSnarePos) {
            uint32_t tomProb = (arch == 3u)
                ? (uint32_t) (62u + density / 3u)
                : (uint32_t) (16u + (spice * 2u) / 5u);
            if (seqGenRandRange(100u) < tomProb) {
                // Alternate High Tom (48) on earlier/upbeat positions & Low Tom (41) on answers
                bool useHighTom = (((s16 + tomRot) & 2u) == 0u);
                uint8_t tNote = useHighTom ? 48u : 41u;
                if (!is606 && !useHighTom && (s16 & 1u) != 0u) tNote = 45u;
                uint8_t tVel = (uint8_t) (78u + seqGenRandRange(38u));
                pushNote(tNote, tVel);
            }
        }

        // Non-606 Rimshot (37) spice (skipped on 606 where note 37 is unused)
        if (!is606 && spice >= 40u && (s16 == 3u || s16 == 11u) && seqGenRandRange(100u) < (uint32_t) (spice / 3u)) {
            pushNote(37u, 88u);
        }

        // 4. HI-HATS (42 CH, 46 OH) & DR-110 CYMBAL (49 CY / 51 Ride)
        const bool rideArchetype = (arch == 7u || hatMode == 4u || cymMode == 3u);
        if (rideArchetype && density >= 30u) {
            // Active Cymbal / Ride pattern (showcases DR-110 Cymbal HF retrigger surge!)
            bool cymHit = (cymMode == 3u)
                ? (s16 == 0u || s16 == 3u || s16 == 6u || s16 == 8u || s16 == 11u || s16 == 14u)
                : ((s16 & 1u) == 0u);
            if (cymHit && seqGenRandRange(100u) < (uint32_t) (58u + density / 3u)) {
                uint8_t cVel = ((s16 & 3u) == 0u) ? 112u : (uint8_t) (74u + seqGenRandRange(28u));
                pushNote(rideCymNote, cVel);
            } else if ((s16 & 1u) != 0u && density >= 55u && seqGenRandRange(100u) < 50u) {
                pushNote(42u, (uint8_t) (54u + seqGenRandRange(24u))); // Chick CH under Cymbal
            }
            if (s16 == 14u && spice >= 40u && seqGenRandRange(100u) < 50u) {
                pushNote(46u, 96u); // Open hat lift at bar end
            }
        } else {
            // Hi-Hat groove modes with authentic OH -> CH choke interplay
            if (hatMode == 2u || arch == 0u) {
                // Classic offbeat Open Hat (2, 6, 10, 14) choked by Closed Hat
                if ((s16 & 3u) == 2u && density >= 25u) {
                    pushNote(46u, (uint8_t) (96u + seqGenRandRange(22u)));
                } else if (density >= 35u && ((s16 & 1u) == 0u || (density >= 60u && seqGenRandRange(100u) < (uint32_t) density))) {
                    uint8_t hVel = ((s16 & 3u) == 3u) ? 92u : (uint8_t) (56u + seqGenRandRange(28u));
                    pushNote(42u, hVel);
                }
            } else if (hatMode == 1u || arch == 1u || arch == 6u) {
                // Driving 16th-note CH with accented dynamics + occasional 32nd Trap/Electro rolls + OH lift
                if (s16 == 14u && density >= 35u && (isOddBar || seqGenRandRange(100u) < 60u)) {
                    pushNote(46u, 104u);
                } else if (density >= 25u && seqGenRandRange(100u) < (uint32_t) (42u + (density * 3u) / 5u)) {
                    uint8_t hVel = ((s16 & 3u) == 0u) ? 104u : (((s16 & 1u) == 0u) ? 84u : (uint8_t) (50u + seqGenRandRange(24u)));
                    pushNote(42u, hVel);
                    if ((arch == 6u || arch == 5u) && spice >= 40u && (s16 == 7u || s16 == 13u || s16 == 15u)
                        && ratchetNote == 0u && seqGenRandRange(100u) < (uint32_t) (25u + spice / 2u)) {
                        ratchetNote = 42u;
                    }
                }
            } else {
                // Broken / syncopated 8th + 16th CH/OH shuffle
                if ((s16 == 2u || s16 == 10u || (isOddBar && s16 == 14u)) && density >= 35u && seqGenRandRange(100u) < 55u) {
                    pushNote(46u, (uint8_t) (88u + seqGenRandRange(24u)));
                } else if (((s16 & 1u) == 0u || (s16 == 5u || s16 == 13u)) && density >= 20u
                           && seqGenRandRange(100u) < (uint32_t) (48u + density / 2u)) {
                    pushNote(42u, (uint8_t) (58u + seqGenRandRange(42u)));
                }
            }
        }

        // 5. CYMBAL CRASH / ACCENTS (49) — exploited across normal grooves too, not just spice >= 60!
        if (!rideArchetype) {
            bool crash = false;
            if (st == 0u && (density >= 35u || spice >= 25u) && seqGenRandRange(100u) < 72u) {
                crash = true; // Bar-1 downbeat crash
            } else if (cymMode == 1u && s16 == 0u && barIdx > 0u && (barIdx & 1u) == 0u && density >= 50u) {
                crash = true; // Bar-3 crash
            } else if (cymMode == 2u && ((isOddBar && s16 == 12u) || (inTurnaround && turnIdx == 0u)) && spice >= 35u) {
                crash = true; // Syncopated DR-110 cymbal accent / retrigger!
            }
            if (crash) {
                pushNote(49u, (st == 0u) ? 116u : 98u);
            }
        }

        if (nCnt > 0u) {
            writeStepEvent(buf, (uint16_t) st * 4u, 2u, limitSub, vel, notes, nCnt);
            // Optional 32nd-note micro-ratchet/flam on sub+2 for living IDM/Electro/Trap detail
            if (ratchetNote != 0u && ((uint16_t) st * 4u + 2u) < limitSub) {
                uint8_t rVel = (vel > 18u) ? (uint8_t) (vel - 14u) : vel;
                writeStepEvent(buf, (uint16_t) st * 4u + 2u, 2u, limitSub, rVel, &ratchetNote, 1u);
            }
        }
    }

    seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
    setTrackProfile(seq, track, SEQ_TRK_FAM_PERC, 36u, 51u, 0u);
    refreshTrackStepActivated(seq, track);
}

// Authentic Acid TB-303 bassline generator (locked to HarmonicGrid, accents >= 100, legato slides)
static void generateTb303Track(Sequencer *seq, uint8_t track, uint8_t density, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    seq->setNoteClockDiv(track, 1u);

    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();
    uint8_t genScale = (scaleType == 0u) ? (uint8_t) SC_MIN : scaleType;
    if (seq->getHarmonicGrid().valid == 0u) {
        buildHarmonicGrid(seq, root, genScale, seqGen.activeHarmEngine, spice, (uint16_t) steps);
    }

    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    memset(buf, 0, sizeof(StepSeqValue) * 256u);

    uint8_t scale[32];
    int scLen = buildScaleNotes(root, genScale, 36u, 60u, scale, 32);
    if (scLen <= 0) {
        return;
    }

    uint8_t activeStep[64];
    uint8_t stepNote[64];
    uint8_t stepVel[64];
    uint8_t activeProb = (uint8_t) (40u + (density * 45u) / 100u);
    uint8_t accentProb = (uint8_t) (18u + (spice * 32u) / 100u);
    uint8_t slideProb  = (uint8_t) (15u + (spice * 30u) / 100u);
    uint8_t octProb    = (uint8_t) (12u + (spice * 28u) / 100u);

    for (uint8_t st = 0u; st < steps && st < 64u; ++st) {
        uint8_t s16 = st & 15u;
        bool on = (s16 == 0u) || (seqGenRandRange(100u) < activeProb);
        activeStep[st] = on ? 1u : 0u;
        if (!on) {
            stepNote[st] = 0u;
            stepVel[st] = 0u;
            continue;
        }

        const SeqHarmonicSlot &hs = getHarmonicSlotForStep(seq, st, 1u);
        uint8_t baseNote = fitPitchToRange(hs.rootMidi, 36u, 47u);
        if (s16 != 0u && seqGenRandRange(100u) < (uint32_t) (35u + spice / 2u)) {
            // Acid scale degrees: root, 2nd/b3rd, 4th/5th, b7th
            int deg = (int) hs.scaleDeg;
            static const int8_t kAcidDeg[6] = { 0, 0, 2, 4, 6, 1 };
            deg += kAcidDeg[seqGenRandRange(6u)];
            while (deg < 0) deg += scLen;
            deg %= scLen;
            baseNote = fitPitchToRange(scale[deg], 36u, 52u);
        }
        // Classic 303 octave jump (+12)
        if (seqGenRandRange(100u) < octProb && baseNote + 12u <= 60u) {
            baseNote = (uint8_t) (baseNote + 12u);
        }
        stepNote[st] = baseNote;

        bool accent = (s16 == 0u && seqGenRandRange(100u) < 50u) || (seqGenRandRange(100u) < accentProb);
        stepVel[st] = accent
            ? (uint8_t) (110u + seqGenRandRange(16u)) // >= 100 triggers TB-303 accent
            : (uint8_t) (72u + seqGenRandRange(18u));
    }

    for (uint8_t st = 0u; st < steps && st < 64u; ++st) {
        if (!activeStep[st]) continue;
        uint8_t nextSt = (uint8_t) ((st + 1u) % steps);
        bool slide = (activeStep[nextSt] != 0u) && (seqGenRandRange(100u) < slideProb);
        // Gate = 5 substeps overlaps the next 16th-note onset -> triggers Open303 pitch slide!
        uint16_t gateSub = slide ? 5u : 2u;
        writeStepEvent(buf, (uint16_t) st * 4u, gateSub, limitSub, stepVel[st], &stepNote[st], 1u);
    }

    seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
    setTrackProfile(seq, track, SEQ_TRK_FAM_MELODIC, 36u, 60u, 0u);
    if (!seq->isTrackHarmFollow(track)) {
        seq->setTrackHarmFollow(track, true);
    }
    refreshTrackStepActivated(seq, track);
}

// Bioacoustic Birdsong & Starling generator for SyrinxTimbre (notes 36..43 = COU..STR).
// 1 noteOn = 1 crisp syllable, so the sequencer owns ALL phrasing:
//   - COU (36): authentic 2-note pair (call + softer minor-3rd reply)
//   - HIB (37): single spacious hoot
//   - MRL/RSG (38/40): melodic 2-4 syllable bursts
//   - MES/STR (39/43): crisp heterogeneous micro-bursts & double-calls (ratchets)
static void generateSyrinxTrack(Sequencer *seq, uint8_t track, uint8_t density, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    seq->setTrackHarmFollow(track, false);
    seq->setNoteClockDiv(track, (density < 35u) ? 2u : 1u);

    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    memset(buf, 0, sizeof(StepSeqValue) * 256u);

    static const uint8_t kSpeciesPool[12] = {
        38u, 38u, // VOX (Talking Creature)
        40u, 40u, // MRL (Blackbird / Flute)
        42u, 42u, // INS (Insect / Bat Sonar)
        43u, 43u, // STR (Starling Bicameral)
        36u,      // GRW (Frog / Sub Growl)
        37u,      // WHL (Whale / Cetacean)
        41u,      // GUL (Gull / Siren)
        39u       // CRW (Crow / Beast)
    };
    static const uint8_t kAnswerSpecies[8] = {
        38u, 36u, 43u, 41u, 38u, 39u, 43u, 42u
    };

    uint8_t st = (uint8_t) seqGenRandRange(steps < 4u ? steps : 2u);
    uint8_t lastLead = 38u;

    while (st < steps) {
        uint8_t lead = kSpeciesPool[seqGenRandRange(12u)];
        if (lead == lastLead && seqGenRandRange(100u) < 60u) {
            lead = kSpeciesPool[seqGenRandRange(12u)];
        }
        lastLead = lead;

        uint8_t burstLen;
        if (lead == 36u) {
            burstLen = 2u; // Frog double-croak pair
        } else if (lead == 37u || lead == 41u) {
            burstLen = 1u; // Whale / Gull solitary call
        } else {
            uint8_t maxCalls = (density >= 70u) ? 4u : ((density >= 40u) ? 3u : 2u);
            burstLen = (uint8_t) (2u + seqGenRandRange(maxCalls));
        }

        for (uint8_t c = 0u; c < burstLen && st < steps; ++c) {
            uint8_t note = lead;
            uint8_t vel;
            if (lead == 36u) {
                vel = (c == 0u) ? (uint8_t) (104u + seqGenRandRange(20u))
                                : (uint8_t) (76u + seqGenRandRange(22u));
            } else if (c == 0u) {
                vel = (uint8_t) (96u + seqGenRandRange(28u));
            } else if (spice >= 35u && c == (uint8_t) (burstLen - 1u) && seqGenRandRange(100u) < (uint32_t) (45u + spice / 3u)) {
                note = kAnswerSpecies[(lead - 36u) & 7u];
                vel = (uint8_t) (48u + seqGenRandRange(36u)); // Soft distant reply (closed cavity!)
            } else {
                vel = (uint8_t) (68u + seqGenRandRange(42u));
            }

            uint16_t micro = (spice >= 20u) ? (uint16_t) seqGenRandRange(3u) : 0u;
            uint16_t startSub = (uint16_t) st * 4u + micro;
            if (startSub >= limitSub) break;

            if ((note == 43u || note == 42u) && spice >= 45u && seqGenRandRange(100u) < (uint32_t) (32u + spice / 3u)) {
                writeRatchetEvent(buf, (uint16_t) st * 4u, limitSub, vel, note);
            } else {
                uint16_t gate = (note == 36u || note == 37u || note == 41u) ? 3u : 2u;
                writeStepEvent(buf, startSub, gate, limitSub, vel, &note, 1u);
            }

            uint8_t innerGap;
            if (lead == 36u) {
                innerGap = 2u;
            } else if (note == 43u || note == 42u) {
                innerGap = (uint8_t) (1u + seqGenRandRange(2u));
            } else {
                innerGap = (uint8_t) (1u + seqGenRandRange(3u));
            }
            st = (uint8_t) (st + innerGap);
        }

        uint8_t minPause = (density >= 75u) ? 2u : ((density >= 45u) ? 4u : 6u);
        uint8_t spanPause = (density >= 75u) ? 4u : ((density >= 45u) ? 6u : 8u);
        st = (uint8_t) (st + minPause + seqGenRandRange(spanPause));
    }

    seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
    setTrackProfile(seq, track, SEQ_TRK_FAM_PERC, 36u, 43u, 0u);
    seq->generateSyrinxMotion(track, spice);
    refreshTrackStepActivated(seq, track);
}

static void generateSingleTrack(Sequencer *seq, uint8_t track, uint8_t style, uint8_t density, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    if (seq->isTimbreSyrinx(track)) {
        generateSyrinxTrack(seq, track, density, spice);
        return;
    }
    if (seq->isTimbreDrum909(track) || seq->isTimbreDrum606(track) || seq->isTimbreEfm(track) || seq->isTimbreOrg(track)) {
        generateDrum909Track(seq, track, density, spice);
        return;
    }
    if (seq->isTimbreTb303(track)) {
        generateTb303Track(seq, track, density, spice);
        return;
    }
    if (style == SEQ_GEN_STYLE_AUTO) {
        style = resolveAutoStyle(track);
    }

    uint8_t steps = seq->getNoteSteps(track);
    uint8_t trackDiv = seq->getNoteClockDiv(track);
    if (trackDiv < 1u) trackDiv = 1u;
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();
    uint8_t genScale = (scaleType == 0u) ? (uint8_t) ((style == SEQ_GEN_STYLE_AIRY) ? SC_PMAJ : SC_DOR) : scaleType;
    uint8_t harmEngine = seqGen.activeHarmEngine;
    uint8_t cpMode = seqGen.activeCpMode;

    if (seq->getHarmonicGrid().valid == 0u) {
        buildHarmonicGrid(seq, root, genScale, harmEngine, spice, (uint16_t) steps * (uint16_t) trackDiv);
    }

    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    memset(buf, 0, sizeof(StepSeqValue) * 256u);

    // Special case: MOTIF (places 1 theme in Sub 1..3 — or reuses existing user Sub —
    // and sequences harmonically transposed Hyperstep blocks locked to HarmonicGrid)
    if (style == SEQ_GEN_STYLE_MOTIF) {
        uint8_t subIdx = (uint8_t) (track % 3u);
        populateThemeSubIfEmpty(seq, subIdx, root, genScale, density, spice);

        uint8_t numBlocks = (density >= 75u && limitSub >= 32u) ? 8u : 4u;
        uint16_t blockSub = (limitSub >= numBlocks * 4u) ? (uint16_t) (limitSub / numBlocks) : limitSub;
        if (blockSub < 4u) blockSub = limitSub;
        int homeRootMidi = (int) seq->getHarmonicGrid().slots[0].rootMidi;

        uint8_t slot = 0u;
        for (uint16_t pos = 0u; pos < limitSub && slot < numBlocks; pos += blockSub, ++slot) {
            // Low Density (<= 35%): call-and-response phrasing with breathing rests on odd blocks
            if (density <= 35u && (slot & 1u) != 0u) {
                continue;
            }
            const SeqHarmonicSlot &hs = getHarmonicSlotForStep(seq, (uint8_t) (pos / 4u), trackDiv);
            int trp = (int) hs.rootMidi - homeRootMidi;
            while (trp > 12) trp -= 12;
            while (trp < -12) trp += 12;
            if ((slot & 3u) == 2u && spice >= 60u && trp + 12 <= 19) {
                trp += 12; // Octave lift on 3rd bar climax
            }
            uint16_t maxLen = (pos + blockSub <= limitSub) ? blockSub : (uint16_t) (limitSub - pos);
            // Medium Density (40..55%): leave a 1-step breath at the end of each block
            uint16_t len = (density < 55u && maxLen >= 12u) ? (uint16_t) (maxLen - 4u) : maxLen;
            writeHyperstepEvent(buf, pos, len, limitSub, subIdx, (int8_t) trp);
        }
        seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
        setTrackProfile(seq, track, SEQ_TRK_FAM_MOTIF, 48u, 72u, subIdx);
        if (!seq->isTrackHarmFollow(track)) seq->setTrackHarmFollow(track, true);
        refreshTrackStepActivated(seq, track);
        return;
    }

    // Special case: CHORD (consumes unified HarmonicGrid directly: Tonnetz / Quartal / Markov)
    // Density shapes harmonic rhythm: <=35% sparse breathing pads, 40..65% sustained 4-bar, >=70% rhythmic stabs/comping
    if (style == SEQ_GEN_STYLE_CHORD) {
        uint8_t chordLenSteps;
        if (density <= 30u && steps >= 16u) {
            chordLenSteps = (uint8_t) (steps / 2u); // 2 long slow chords across the loop
        } else if (steps >= 16u) {
            chordLenSteps = (uint8_t) (steps / 4u); // 4 chords across the loop
        } else if (steps >= 8u && density >= 55u) {
            chordLenSteps = (uint8_t) (steps / 2u);
        } else {
            chordLenSteps = steps;
        }
        if (chordLenSteps < 2u) chordLenSteps = steps;

        for (uint8_t s = 0; s < steps; s += chordLenSteps) {
            const SeqHarmonicSlot &hs = getHarmonicSlotForStep(seq, s, trackDiv);
            uint8_t nCount = hs.noteCount;
            if (nCount == 0u) continue;
            uint8_t vel = (uint8_t) (70u + seqGenRandRange(24u));
            uint16_t startSub = (uint16_t) s * 4u;
            uint16_t durSub = (uint16_t) chordLenSteps * 4u;
            if (startSub + durSub > limitSub) {
                durSub = limitSub - startSub;
            }

            if (density >= 70u && chordLenSteps >= 4u) {
                // Rhythmic chord comping / stabs within each bar (house / Rhodes / dub feel)
                uint8_t hits = (density >= 85u && chordLenSteps >= 8u) ? 4u : 2u;
                uint16_t stabSpacing = (uint16_t) (durSub / hits);
                if (stabSpacing < 8u) stabSpacing = 8u;
                for (uint8_t h = 0; h < hits; ++h) {
                    uint16_t pos = (uint16_t) (startSub + h * stabSpacing);
                    // Syncopate 2nd hit slightly when Spice >= 40%
                    if (h == 1u && spice >= 40u && pos + 4u < startSub + durSub) {
                        pos += 4u;
                    }
                    uint16_t stabDur = (stabSpacing >= 12u) ? (uint16_t) (stabSpacing - 4u) : 4u;
                    if (pos + stabDur > startSub + durSub) {
                        stabDur = (uint16_t) ((startSub + durSub) - pos);
                    }
                    uint8_t hVel = (h == 0u) ? (uint8_t) (vel + 12u) : (uint8_t) (vel - 8u);
                    if (hVel > 127u) hVel = 127u;
                    writeStepEvent(buf, pos, stabDur, limitSub, hVel, hs.notes, nCount);
                }
            } else {
                // Sustained pad (<=35%: leave breathing silence at end of bar; 40..65%: full legato)
                if (density <= 35u && durSub >= 16u) {
                    durSub = (uint16_t) ((durSub * 3u) / 4u);
                }
                writeStepEvent(buf, startSub, durSub, limitSub, vel, hs.notes, nCount);
            }
        }
        seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
        setTrackProfile(seq, track, SEQ_TRK_FAM_CHORD, 42u, 80u, 0u);
        if (!seq->isTrackHarmFollow(track)) seq->setTrackHarmFollow(track, true);
        refreshTrackStepActivated(seq, track);
        return;
    }

    // Choose pitch range & density adjustment per style
    uint8_t minPitch = 48u, maxPitch = 72u;
    uint8_t effDens = density;
    switch (style) {
        case SEQ_GEN_STYLE_BASS:
            minPitch = 36u; maxPitch = 52u;
            effDens = (uint8_t) ((density * 75u) / 100u);
            break;
        case SEQ_GEN_STYLE_LEAD:
            minPitch = 60u; maxPitch = 81u;
            effDens = (uint8_t) ((density * 62u) / 100u);
            break;
        case SEQ_GEN_STYLE_ARP:
            minPitch = 48u; maxPitch = 76u;
            effDens = (uint8_t) ((density < 65u) ? 75u : density);
            break;
        case SEQ_GEN_STYLE_AIRY:
            minPitch = 52u; maxPitch = 79u;
            effDens = (uint8_t) ((density * 42u) / 100u);
            if (effDens < 15u) effDens = 15u;
            break;
        case SEQ_GEN_STYLE_ACID:
            minPitch = 36u; maxPitch = 60u;
            effDens = (uint8_t) ((density < 60u) ? 70u : density);
            break;
        case SEQ_GEN_STYLE_PERC:
            minPitch = 36u; maxPitch = 76u;
            break;
        default:
            break;
    }

    // Build macro-phrasing across the full loop (A / A' on 16 steps, A / A' / B / C on 32..64 steps)
    uint8_t phraseLen = (steps >= 32u) ? 16u : ((steps >= 16u) ? 8u : steps);
    uint8_t numPhrases = (phraseLen > 0u) ? (uint8_t) ((steps + phraseLen - 1u) / phraseLen) : 1u;

    uint8_t rMask[64];
    for (uint8_t pIdx = 0; pIdx < numPhrases; ++pIdx) {
        uint8_t pStart = (uint8_t) (pIdx * phraseLen);
        uint8_t pLen = (pStart + phraseLen <= steps) ? phraseLen : (uint8_t) (steps - pStart);
        // Vary density slightly across phrases (B contrasts, C resolves)
        uint8_t pDens = effDens;
        if (pIdx == 1u) {
            pDens = (effDens > 20u) ? (uint8_t) (effDens - 8u) : effDens; // Answer breathes more
        } else if (pIdx == 2u) {
            pDens = (effDens < 82u) ? (uint8_t) (effDens + 10u) : effDens; // B develops
        }
        uint8_t pulses = (uint8_t) (((uint16_t) pLen * pDens + 50u) / 100u);
        if (pulses < 1u) pulses = 1u;
        if (pulses > pLen) pulses = pLen;

        uint8_t rot = (style == SEQ_GEN_STYLE_BASS && pIdx == 0u)
            ? 0u
            : (uint8_t) seqGenRandRange((pLen > 4u) ? 4u : pLen);

        uint8_t segMask[64];
        if (pIdx == 0u || pIdx == 2u) {
            // Fresh Euclidean rhythm for Phrase A and contrasting Phrase B
            buildEuclideanMask(pLen, pulses, rot, segMask);
        } else {
            // Phrase A' / C: derive from Phrase A with 2-3 rhythmic mutations (question -> answer)
            for (uint8_t k = 0; k < pLen; ++k) {
                segMask[k] = rMask[k];
            }
            uint8_t edits = (pLen >= 8u) ? 3u : 1u;
            for (uint8_t e = 0; e < edits; ++e) {
                uint8_t idx = (uint8_t) (1u + seqGenRandRange((pLen > 1u) ? (pLen - 1u) : 1u));
                if (idx < pLen) {
                    segMask[idx] ^= 1u;
                }
            }
        }

        // Subtle syncopation
        if (spice >= 30u && pLen >= 8u) {
            uint8_t a = (uint8_t) (1u + seqGenRandRange(pLen - 2u));
            uint8_t tmp = segMask[a];
            segMask[a] = segMask[a + 1u];
            segMask[a + 1u] = tmp;
        }

        // Intentional breath at end of melodic phrases (Lead / Airy) so lines phrase naturally
        if ((style == SEQ_GEN_STYLE_LEAD || style == SEQ_GEN_STYLE_AIRY) && pLen >= 8u && (pIdx & 1u) == 0u) {
            segMask[pLen - 1u] = 0u;
            if (pDens < 70u) {
                segMask[pLen - 2u] = 0u;
            }
        }

        for (uint8_t k = 0; k < pLen; ++k) {
            rMask[pStart + k] = segMask[k];
        }
    }

    uint8_t scale[48];
    int scLen = buildScaleNotes(root, genScale, minPitch, maxPitch, scale, 48);

    // Build full-loop melodic contour (A = theme, A' = answer, B = contrast/lift, C = cadence)
    int8_t fullDegOffset[64];
    int curOff = 0;
    int8_t phraseLift[4] = { 0, 2, 4, 0 }; // A: home, A': answer lift, B: climax, C: resolve
    if (seqGenRandRange(2u) == 0u) {
        phraseLift[1] = -2; // Half the time, answer descends gracefully
    }

    for (uint8_t s = 0; s < steps; ++s) {
        if (rMask[s] == 0u) {
            fullDegOffset[s] = 0;
            continue;
        }
        uint8_t pIdx = (phraseLen > 0u) ? (uint8_t) ((s / phraseLen) & 3u) : 0u;
        uint8_t pPos = (phraseLen > 0u) ? (uint8_t) (s % phraseLen) : s;

        if (cpMode == CP_LSYSTEM && style != SEQ_GEN_STYLE_BASS) {
            static const int8_t lsysDegMap[3] = { 0, 2, 4 };
            curOff = lsysDegMap[lsysSeq[s & 31u]] + phraseLift[pIdx];
        } else if (cpMode == CP_MIRROR && pIdx >= 1u && rMask[pPos] != 0u) {
            curOff = -((int) fullDegOffset[pPos]) + 4;
        } else if (pIdx == 1u && pPos < (phraseLen / 2u) && rMask[pPos] != 0u) {
            // A' echoes the opening of A with a subtle answer shift
            curOff = (int) fullDegOffset[pPos] + phraseLift[1];
        } else if (pPos == 0u) {
            curOff = (style == SEQ_GEN_STYLE_BASS || style == SEQ_GEN_STYLE_ACID)
                ? 0
                : (int) (seqGenRandRange(3u) * 2u) + phraseLift[pIdx];
        } else if (style == SEQ_GEN_STYLE_BASS) {
            static const int8_t bassChoices[6] = { 0, 0, 4, 2, -1, 5 };
            curOff = bassChoices[seqGenRandRange(6u)] + ((pIdx == 2u) ? 2 : 0);
        } else if (style == SEQ_GEN_STYLE_AIRY) {
            static const int8_t airyChoices[6] = { 0, 4, 2, 7, 1, 5 };
            curOff = airyChoices[seqGenRandRange(6u)] + phraseLift[pIdx];
        } else if (style == SEQ_GEN_STYLE_ACID) {
            curOff += (int) seqGenRandRange(5u) - 2;
            if (curOff < -2) curOff = 0;
            if (curOff > 8) curOff = 4;
        } else {
            // Lead: chord tone on strong beats, conjunct lyrical motion on weak beats
            if ((pPos & 3u) == 0u) {
                curOff = (int) (seqGenRandRange(3u) * 2u) + phraseLift[pIdx];
            } else {
                curOff += (int) seqGenRandRange(5u) - 2;
                if (curOff < -3) curOff = -2;
                if (curOff > 10) curOff = 7;
            }
        }
        fullDegOffset[s] = (int8_t) curOff;
    }

    // 4 distinct Arp patterns (instead of 1 fixed 6-note cycle) + 2nd-half inversion
    static const int8_t arpPatterns[4][8] = {
        { 0, 2, 4, 7, 4, 2, 4, 9 }, // Up-Down wide
        { 7, 4, 2, 0, 4, 2, 0, 2 }, // Cascade down
        { 0, 4, 2, 7, 4, 9, 7, 4 }, // Broken leaps
        { 0, 2, 4, 6, 7, 9, 7, 4 }  // Lush 7th/9th climb
    };
    uint8_t arpPat = (uint8_t) seqGenRandRange(4u);
    int arpStep = 0;
    bool useChordTones = (harmEngine == HARM_TONNETZ || harmEngine == HARM_JAZZ || harmEngine == HARM_MESSIAEN);
    uint8_t serialIdx = (uint8_t) ((track * 3u) % 12u);
    uint8_t rowTrans = (uint8_t) ((root + (track * 5u)) % 12u);

    for (uint8_t s = 0; s < steps; ++s) {
        if (rMask[s] == 0u) {
            continue;
        }
        // Count consecutive silent steps after `s` (for clean whole-step sustained phrasing)
        uint8_t freeAfter = 0u;
        while ((uint8_t) (s + 1u + freeAfter) < steps && freeAfter < 3u && rMask[s + 1u + freeAfter] == 0u) {
            freeAfter++;
        }

        const SeqHarmonicSlot &hs = getHarmonicSlotForStep(seq, s, trackDiv);
        uint8_t chordDeg = hs.scaleDeg;
        int8_t contraryBias = 0;
        if (cpMode == CP_CONTRARY && (style == SEQ_GEN_STYLE_LEAD || style == SEQ_GEN_STYLE_AIRY)) {
            contraryBias = (int8_t) (-(int) chordDeg);
        }
        bool inTurnaround = (steps >= 16u && s >= (uint8_t) (steps - 4u));
        uint8_t notes[3];
        uint8_t nCount = 1u;
        uint8_t vel = 90u;
        uint16_t gateSub = 3u;
        bool doRatchet = false;

        switch (style) {
            case SEQ_GEN_STYLE_BASS: {
                if (useChordTones && hs.noteCount > 0u) {
                    if (harmEngine == HARM_JAZZ) {
                        // Jazz walking bass: root on beat 1, chromatic half-step approach before chord change
                        const SeqHarmonicSlot &nextHs = getHarmonicSlotForStep(seq, (uint8_t) ((s + 1u) % steps), trackDiv);
                        if ((s & 3u) == 0u) {
                            notes[0] = fitPitchToRange(hs.rootMidi, minPitch, maxPitch);
                        } else if ((&nextHs != &hs) || (inTurnaround && s == steps - 1u)) {
                            int approach = (int) nextHs.rootMidi + ((seqGenRandRange(2u) == 0u) ? -1 : 1);
                            notes[0] = fitPitchToRange((uint8_t) approach, minPitch, maxPitch);
                        } else {
                            uint8_t pick = (uint8_t) (((int) fullDegOffset[s] + 16) % (int) hs.noteCount);
                            notes[0] = fitPitchToRange(hs.notes[pick], minPitch, maxPitch);
                        }
                    } else if ((s & 3u) == 0u) {
                        notes[0] = fitPitchToRange(hs.rootMidi, minPitch, maxPitch);
                    } else if (inTurnaround && s == steps - 1u) {
                        notes[0] = fitPitchToRange((uint8_t) (hs.rootMidi + 7u), minPitch, maxPitch);
                    } else {
                        uint8_t pick = (uint8_t) (((int) fullDegOffset[s] + 16) % (int) hs.noteCount);
                        notes[0] = fitPitchToRange(hs.notes[pick], minPitch, maxPitch);
                    }
                } else {
                    int deg = (int) chordDeg + (((s & 3u) == 0u) ? 0 : (int) fullDegOffset[s]);
                    if (inTurnaround && s == steps - 1u) {
                        deg = (int) chordDeg + 4; // dominant pickup back to beat 1
                    }
                    deg = foldDegreeSmooth(deg, scLen);
                    notes[0] = scale[deg];
                }
                if (spice >= 50u && (s & 3u) != 0u && seqGenRandRange(100u) < (uint32_t) (spice / 3u) && notes[0] + 12u <= 64u) {
                    notes[0] = (uint8_t) (notes[0] + 12u);
                }
                vel = ((s & 3u) == 0u) ? (uint8_t) (104u + seqGenRandRange(18u)) : (uint8_t) (74u + seqGenRandRange(24u));
                if (freeAfter >= 1u && seqGenRandRange(100u) < 45u) {
                    uint8_t holdSteps = (freeAfter >= 2u && seqGenRandRange(2u) == 0u) ? 2u : 1u;
                    gateSub = (uint16_t) ((1u + holdSteps) * 4u); // clean 8th or dotted-8th hold
                } else {
                    gateSub = (spice >= 40u && freeAfter >= 1u) ? 4u : 3u;
                }
                break;
            }
            case SEQ_GEN_STYLE_ARP: {
                // Reverse pattern on 2nd half of loop for natural evolution
                uint8_t patIdx = (s >= (steps / 2u)) ? (uint8_t) (7u - (arpStep & 7u)) : (uint8_t) (arpStep & 7u);
                if (cpMode == CP_SERIAL) {
                    uint8_t rowPos = (s >= (steps / 2u)) ? (uint8_t) (11u - (serialIdx % 12u)) : (uint8_t) (serialIdx % 12u);
                    serialIdx++;
                    uint8_t rawPitch = (uint8_t) (48u + ((rowTrans + serialRow[rowPos]) % 12u) + (((serialIdx & 1u) != 0u) ? 12u : 0u));
                    notes[0] = fitPitchToRange(rawPitch, minPitch, maxPitch);
                } else if (useChordTones && hs.noteCount > 0u) {
                    int8_t patVal = arpPatterns[arpPat][patIdx];
                    uint8_t baseTone = hs.notes[(uint8_t) (patVal >= 0 ? patVal : -patVal) % hs.noteCount];
                    int p = (int) baseTone + ((patVal >= 6) ? 12 : 0);
                    notes[0] = fitPitchToRange((uint8_t) p, minPitch, maxPitch);
                } else {
                    int idx = (int) chordDeg + arpPatterns[arpPat][patIdx];
                    idx = foldDegreeSmooth(idx, scLen);
                    notes[0] = scale[idx];
                }
                arpStep++;
                vel = (cpMode == CP_SERIAL)
                    ? (((serialIdx & 2u) != 0u) ? (uint8_t) (40u + seqGenRandRange(20u)) : (uint8_t) (106u + seqGenRandRange(20u)))
                    : (uint8_t) (((s & 3u) == 0u ? 105u : 78u) + seqGenRandRange(16u));
                gateSub = (cpMode == CP_SERIAL && (serialIdx & 1u) == 0u) ? 2u : 3u;
                break;
            }
            case SEQ_GEN_STYLE_AIRY: {
                if (cpMode == CP_SERIAL) {
                    // Webern 12-tone pointillism: retrograde on 2nd half, wide leaps, pp/ff dynamics
                    uint8_t rowPos = (s >= (steps / 2u)) ? (uint8_t) (11u - (serialIdx % 12u)) : (uint8_t) (serialIdx % 12u);
                    serialIdx++;
                    uint8_t octShift = ((serialIdx & 1u) != 0u) ? 12u : 0u;
                    uint8_t rawPitch = (uint8_t) (48u + ((rowTrans + serialRow[rowPos]) % 12u) + octShift);
                    notes[0] = fitPitchToRange(rawPitch, minPitch, maxPitch);
                    vel = ((serialIdx & 2u) != 0u)
                        ? (uint8_t) (36u + seqGenRandRange(22u))
                        : (uint8_t) (106u + seqGenRandRange(20u));
                    gateSub = ((serialIdx & 1u) != 0u) ? 2u : (uint16_t) ((1u + freeAfter) * 4u);
                } else {
                    if (useChordTones && hs.noteCount > 0u) {
                        uint8_t pick = (uint8_t) (((int) fullDegOffset[s] + (int) contraryBias + 32) % (int) hs.noteCount);
                        notes[0] = fitPitchToRange(hs.notes[pick], minPitch, maxPitch);
                        if (spice >= 40u && seqGenRandRange(100u) < 40u && hs.noteCount >= 2u) {
                            uint8_t pick2 = (uint8_t) ((pick + 1u) % hs.noteCount);
                            uint8_t n2 = fitPitchToRange(hs.notes[pick2], minPitch, maxPitch);
                            if (n2 != notes[0]) {
                                notes[1] = n2;
                                nCount = 2u;
                            }
                        }
                    } else {
                        int deg = (int) chordDeg + (int) fullDegOffset[s] + (int) contraryBias;
                        if (inTurnaround) deg += 1;
                        deg = foldDegreeSmooth(deg, scLen);
                        notes[0] = scale[deg];
                        if (spice >= 40u && seqGenRandRange(100u) < 40u && deg + 4 < scLen) {
                            notes[1] = scale[deg + 4]; // open 5th dyad
                            nCount = 2u;
                        }
                    }
                    vel = (uint8_t) (56u + seqGenRandRange(34u));
                    gateSub = (uint16_t) ((1u + freeAfter) * 4u); // lush sustained notes filling rests cleanly
                }
                break;
            }
            case SEQ_GEN_STYLE_ACID: {
                if (useChordTones && hs.noteCount > 0u && ((s & 3u) == 0u)) {
                    notes[0] = fitPitchToRange(hs.rootMidi, minPitch, maxPitch);
                } else {
                    int deg = (int) chordDeg + (((s & 3u) == 0u && seqGenRandRange(100u) < 55u) ? 0 : (int) fullDegOffset[s]);
                    if (inTurnaround) deg += (int) seqGenRandRange(3u) - 1;
                    deg = foldDegreeSmooth(deg, scLen);
                    notes[0] = scale[deg];
                }
                bool accent = (seqGenRandRange(100u) < (uint32_t) (20u + spice / 2u));
                vel = accent ? (uint8_t) (116u + seqGenRandRange(11u)) : (uint8_t) (64u + seqGenRandRange(20u));
                bool slide = (seqGenRandRange(100u) < (uint32_t) (20u + spice / 2u));
                gateSub = slide ? 4u : 2u;
                break;
            }
            case SEQ_GEN_STYLE_PERC: {
                seq->setTrackHarmFollow(track, false);
                // Multi-register FM/Synth percussion palettes (low body, mid wood/snare, high metallic tick)
                static const uint8_t kPercPalettes[4][5] = {
                    { 36u, 43u, 48u, 60u, 67u }, // Kick/Tom + Wood + Bell tick
                    { 38u, 45u, 52u, 64u, 74u }, // Electro Zap + Metallic Clicks
                    { 41u, 48u, 53u, 58u, 65u }, // Tribal Tuned Conga/Bongo
                    { 36u, 39u, 42u, 46u, 49u }  // GM/606 Drum-mapped pitches
                };
                uint8_t palIdx = (uint8_t) ((serialRow[0] + track) & 3u);
                uint8_t s16 = s & 15u;
                uint8_t tier;
                if (s16 == 0u || (s16 == 8u && (serialRow[1] & 1u) == 0u)) {
                    tier = 0u; // Low anchor
                    vel = (uint8_t) (114u + seqGenRandRange(13u));
                    gateSub = 2u;
                } else if (s16 == 4u || s16 == 12u) {
                    tier = (uint8_t) (1u + (seqGenRandRange(2u))); // Mid backbeat
                    vel = (uint8_t) (102u + seqGenRandRange(22u));
                    gateSub = 2u;
                } else if ((s16 & 1u) != 0u) {
                    tier = (uint8_t) (3u + seqGenRandRange(2u)); // High 16th tick/shaker
                    vel = (uint8_t) (40u + seqGenRandRange(48u));
                    gateSub = 1u;
                } else {
                    tier = (uint8_t) (1u + seqGenRandRange(4u)); // Offbeat tom/metal syncopation
                    vel = (uint8_t) (68u + seqGenRandRange(46u));
                    gateSub = (freeAfter >= 1u && seqGenRandRange(3u) == 0u) ? 3u : 2u;
                }
                notes[0] = kPercPalettes[palIdx][tier];
                if (spice >= 40u && (inTurnaround || (s16 & 3u) == 3u) && seqGenRandRange(100u) < (uint32_t) (22u + spice / 3u)) {
                    doRatchet = true;
                }
                break;
            }
            case SEQ_GEN_STYLE_LEAD:
            default: {
                if (cpMode == CP_SERIAL) {
                    uint8_t rowPos = (s >= (steps / 2u)) ? (uint8_t) (11u - (serialIdx % 12u)) : (uint8_t) (serialIdx % 12u);
                    serialIdx++;
                    uint8_t octShift = ((serialIdx & 1u) != 0u) ? 12u : 0u;
                    uint8_t rawPitch = (uint8_t) (60u + ((rowTrans + serialRow[rowPos]) % 12u) + octShift);
                    notes[0] = fitPitchToRange(rawPitch, minPitch, maxPitch);
                    vel = ((serialIdx & 2u) != 0u)
                        ? (uint8_t) (38u + seqGenRandRange(20u))
                        : (uint8_t) (108u + seqGenRandRange(18u));
                    gateSub = ((serialIdx & 1u) != 0u) ? 2u : (uint16_t) ((1u + freeAfter) * 4u);
                } else {
                    if (useChordTones && hs.noteCount > 0u && ((s & 3u) == 0u || seqGenRandRange(100u) < 60u)) {
                        uint8_t pick = (uint8_t) (((int) fullDegOffset[s] + (int) contraryBias + 32) % (int) hs.noteCount);
                        notes[0] = fitPitchToRange(hs.notes[pick], minPitch, maxPitch);
                    } else {
                        int deg = (int) chordDeg + (int) fullDegOffset[s] + (int) contraryBias;
                        if (inTurnaround) {
                            deg += (seqGenRandRange(2u) == 0u) ? 2 : -1;
                        }
                        deg = foldDegreeSmooth(deg, scLen);
                        notes[0] = scale[deg];
                    }
                    vel = (uint8_t) (76u + seqGenRandRange(38u));
                    if (freeAfter >= 1u && seqGenRandRange(100u) < 60u) {
                        uint8_t holdSteps = (freeAfter >= 2u && seqGenRandRange(2u) == 0u) ? 2u : 1u;
                        gateSub = (uint16_t) ((1u + holdSteps) * 4u); // lyrical sustained notes (8th / dotted-8th)
                    } else {
                        gateSub = (freeAfter >= 1u) ? 4u : 3u;
                    }
                }
                break;
            }
        }

        if (doRatchet && nCount == 1u) {
            writeRatchetEvent(buf, (uint16_t) s * 4u, limitSub, vel, notes[0]);
        } else {
            writeStepEvent(buf, (uint16_t) s * 4u, gateSub, limitSub, vel, notes, nCount);
        }
    }

    // High Spice (>= 70%): inject a Hyperstep (Sub 1..6) ornament on the final phrase turnaround
    if (spice >= 70u && steps >= 16u && seqGenRandRange(100u) < (uint32_t) (spice - 30u)) {
        uint8_t subIdx = (style == SEQ_GEN_STYLE_PERC)
            ? (uint8_t) (3u + (track % 3u))  // Sub 4..6 reserved for percussive fills
            : (uint8_t) (track % 3u);        // Sub 1..3 for melodic/harmonic flourishes
        populateSubIfEmpty(seq, subIdx, style, root, genScale);
        uint16_t hsLen = 16u; // 4 steps = full 4-step Sub ornament
        uint16_t hsStart = (limitSub >= hsLen) ? (uint16_t) (limitSub - hsLen) : 0u;
        writeHyperstepEvent(buf, hsStart, hsLen, limitSub, subIdx, 0);
    }

    seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
    setTrackProfile(seq, track, (style == SEQ_GEN_STYLE_PERC) ? (uint8_t) SEQ_TRK_FAM_PERC : (uint8_t) SEQ_TRK_FAM_MELODIC,
                    minPitch, maxPitch, 0u);
    if (style != SEQ_GEN_STYLE_PERC && !seq->isTrackHarmFollow(track)) {
        seq->setTrackHarmFollow(track, true);
    }
    refreshTrackStepActivated(seq, track);
}

// ---------------------------------------------------------------------------
// Typed Mutation Engine (Dispatches by TrackProfile: MELODIC / CHORD / MOTIF / PERC)
// ---------------------------------------------------------------------------
static bool isStepSlotSwappable(const StepSeqValue *buf, uint8_t step, uint16_t limitSub) {
    uint16_t idx = (uint16_t) step * 4u;
    uint16_t uid = buf[idx].unique;
    if (uid == 0u) {
        // Empty start: ensure no partial tail sits inside sub 1..3
        return (buf[idx + 1u].unique == 0u && buf[idx + 2u].unique == 0u && buf[idx + 3u].unique == 0u);
    }
    if (idx > 0u && buf[idx - 1u].unique == uid) {
        return false; // Continuation tail of previous step
    }
    if ((idx + 4u) < limitSub && buf[idx + 4u].unique == uid) {
        return false; // Extends into next step (multi-step tie/chord)
    }
    return true;
}

// Resolves (or infers for user-recorded / legacy V1-V3 tracks) the shared musical profile of a track
static SeqTrackProfile resolveTrackProfile(Sequencer *seq, uint8_t track, const StepSeqValue *buf, uint16_t limitSub) {
    SeqTrackProfile prof = seq->getTrackProfile(track);
    uint8_t hyperCount = 0u;
    uint8_t noteCount = 0u;
    uint8_t chordCount = 0u;
    uint8_t lo = 127u;
    uint8_t hi = 0u;
    uint8_t firstSub = 0u;

    for (uint16_t i = 0u; i < limitSub; i += 4u) {
        if (i > 0u && buf[i].unique != 0u && buf[i].unique == buf[i - 1u].unique) {
            continue;
        }
        uint8_t v3 = buf[i].values[3];
        if (v3 >= SEQ_STEP_SUB_BASE && v3 < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT)) {
            if (hyperCount == 0u) firstSub = (uint8_t) (v3 - SEQ_STEP_SUB_BASE);
            hyperCount++;
        } else if (buf[i].values[2] > 0u && v3 > 0u) {
            noteCount++;
            if (buf[i].values[4] > 0u) chordCount++;
            for (uint8_t n = 0u; n < 5u; ++n) {
                uint8_t p = buf[i].values[3u + n];
                if (p > 0u && p < SEQ_STEP_SUB_BASE) {
                    if (p < lo) lo = p;
                    if (p > hi) hi = p;
                }
            }
        }
    }

    // Safety inference for legacy / manually-edited tracks (never override an explicit MELODIC/CHORD/MOTIF profile)
    if (prof.family == SEQ_TRK_FAM_UNKNOWN && !seq->isTrackHarmFollow(track)) {
        prof.family = SEQ_TRK_FAM_PERC;
        if (prof.minPitch == 0u) { prof.minPitch = 36u; prof.maxPitch = 64u; }
        return prof;
    }
    if (hyperCount > 0u && noteCount == 0u) {
        prof.family = SEQ_TRK_FAM_MOTIF;
        prof.subIdx = firstSub;
        return prof;
    }

    if (prof.family == SEQ_TRK_FAM_UNKNOWN || prof.minPitch >= prof.maxPitch) {
        if (chordCount > 0u && chordCount * 2u >= noteCount) {
            prof.family = SEQ_TRK_FAM_CHORD;
            prof.minPitch = (lo > 42u) ? (uint8_t) (lo - 6u) : 36u;
            prof.maxPitch = (hi < 78u) ? (uint8_t) (hi + 6u) : 84u;
        } else {
            prof.family = SEQ_TRK_FAM_MELODIC;
            prof.minPitch = (lo > 33u && lo < 127u) ? (uint8_t) (lo - 5u) : 36u;
            prof.maxPitch = (hi > 0u && hi < 87u) ? (uint8_t) (hi + 5u) : 84u;
            if (prof.maxPitch < prof.minPitch + 12u) {
                prof.maxPitch = (uint8_t) (prof.minPitch + 12u);
            }
        }
        seq->setTrackProfile(track, prof);
    }
    return prof;
}

static void rotateStepsInPlace(StepSeqValue *buf, uint8_t steps, uint8_t rot) {
    for (uint8_t r = 0; r < rot; ++r) {
        StepSeqValue lastStep[4];
        for (uint8_t sub = 0; sub < 4u; ++sub) {
            lastStep[sub] = buf[(steps - 1u) * 4u + sub];
        }
        for (int s = (int) steps - 1; s > 0; --s) {
            for (uint8_t sub = 0; sub < 4u; ++sub) {
                buf[s * 4 + sub] = buf[(s - 1) * 4 + sub];
            }
        }
        for (uint8_t sub = 0; sub < 4u; ++sub) {
            buf[sub] = lastStep[sub];
        }
    }
}

// Family 1: MOTIF (Hyperstep blocks) — mutates block transpositions or reorders blocks, never erases!
static void mutateMotifTrack(StepSeqValue *buf, uint8_t steps, uint16_t limitSub,
                             uint8_t mutPct, uint8_t spice, bool rhythmOnly) {
    uint16_t blockStarts[16];
    uint8_t blockCount = 0u;
    for (uint16_t i = 0u; i < limitSub && blockCount < 16u; i += 4u) {
        uint8_t v3 = buf[i].values[3];
        if (v3 >= SEQ_STEP_SUB_BASE && v3 < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT)) {
            if (i == 0u || buf[i].unique != buf[i - 1u].unique) {
                blockStarts[blockCount++] = i;
            }
        }
    }
    if (blockCount == 0u) return;

    if (rhythmOnly) {
        uint8_t rot = (steps >= 16u) ? 4u : 2u;
        rotateStepsInPlace(buf, steps, rot);
        return;
    }

    static const int8_t trpChoices[9] = { 0, 2, 3, 4, 5, 7, -2, -3, -5 };
    uint8_t edits = (uint8_t) (1u + (mutPct / 25u));
    if (edits > blockCount) edits = blockCount;

    for (uint8_t e = 0u; e < edits; ++e) {
        if (blockCount >= 2u && seqGenRandRange(100u) < 35u) {
            // Swap transpositions of two Hyperstep blocks
            uint16_t aIdx = blockStarts[seqGenRandRange(blockCount)];
            uint16_t bIdx = blockStarts[seqGenRandRange(blockCount)];
            if (aIdx != bIdx) {
                uint8_t trpA = buf[aIdx].values[2];
                uint8_t trpB = buf[bIdx].values[2];
                uint16_t uidA = buf[aIdx].unique;
                uint16_t uidB = buf[bIdx].unique;
                for (uint16_t k = aIdx; k < limitSub && buf[k].unique == uidA; ++k) buf[k].values[2] = trpB;
                for (uint16_t k = bIdx; k < limitSub && buf[k].unique == uidB; ++k) buf[k].values[2] = trpA;
            }
        } else {
            // Shift a block's harmonic transposition
            uint16_t idx = blockStarts[seqGenRandRange(blockCount)];
            uint16_t uid = buf[idx].unique;
            int trp = (int) trpChoices[seqGenRandRange(9u)];
            if (spice >= 65u && seqGenRandRange(100u) < 30u && trp + 12 <= 19) {
                trp += 12;
            }
            uint8_t packed = (uint8_t) ((int) SEQ_SUB_TRANSP_ZERO + trp);
            for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                buf[k].values[2] = packed;
            }
        }
    }
}

// Simplifies / removes 32nd-note ratchets (and orphan sub+1/2/3 hits) when Spice is lowered
static void pruneRatchetsInTrack(StepSeqValue *buf, uint8_t steps, uint16_t limitSub, uint8_t spice) {
    if (buf == 0 || spice >= 50u) return;
    for (uint8_t s = 0u; s < steps; ++s) {
        uint16_t idx = (uint16_t) s * 4u;
        if (idx >= limitSub) break;
        const StepSeqValue &sub0 = buf[idx];
        const bool sub0HasEvent = (sub0.values[2] != 0u);
        for (uint16_t sub = 1u; sub < 4u && (idx + sub) < limitSub; ++sub) {
            StepSeqValue &cell = buf[idx + sub];
            if (cell.values[2] == 0u || cell.values[3] >= SEQ_STEP_SUB_BASE) continue;
            // Distinct event starting inside this 16th-note cell -> ratchet / micro-hit
            if (!sub0HasEvent || cell.unique != sub0.unique) {
                bool isOrphan = !sub0HasEvent;
                if (isOrphan || spice < 30u || seqGenRandRange(100u) < 60u) {
                    uint16_t rUid = cell.unique;
                    for (uint16_t k = idx + sub; k < idx + 4u && k < limitSub && buf[k].unique == rUid; ++k) {
                        buf[k].full = 0u;
                    }
                }
            }
        }
    }
}

// Family 2: PERC (Harm:Off / Drums) — strictly rhythmic, velocity & ratchet mutations; NEVER shifts pitch!
static void mutatePercTrack(StepSeqValue *buf, uint8_t steps, uint16_t limitSub,
                            const uint8_t *activeSteps, uint8_t activeCount,
                            uint8_t mutPct, uint8_t spice, bool rhythmOnly) {
    pruneRatchetsInTrack(buf, steps, limitSub, spice);
    if (rhythmOnly) {
        uint8_t rot = (uint8_t) (1u + seqGenRandRange((steps > 4u) ? 4u : steps));
        rotateStepsInPlace(buf, steps, rot);
        uint8_t flips = (uint8_t) (1u + (mutPct / 25u));
        for (uint8_t f = 0; f < flips; ++f) {
            uint8_t a = (uint8_t) seqGenRandRange(steps);
            uint8_t b = (uint8_t) seqGenRandRange(steps);
            if (a != b && isStepSlotSwappable(buf, a, limitSub) && isStepSlotSwappable(buf, b, limitSub)) {
                for (uint8_t sub = 0; sub < 4u; ++sub) {
                    StepSeqValue sw = buf[a * 4u + sub];
                    buf[a * 4u + sub] = buf[b * 4u + sub];
                    buf[b * 4u + sub] = sw;
                }
            }
        }
        return;
    }

    uint8_t refPitch = buf[activeSteps[0] * 4u].values[3];
    uint8_t maxEdits = (uint8_t) (((uint16_t) steps * mutPct + 50u) / 100u);
    if (maxEdits < 1u) maxEdits = 1u;
    if (maxEdits > 8u) maxEdits = 8u;

    for (uint8_t e = 0; e < maxEdits; ++e) {
        uint32_t op = seqGenRandRange(100u);
        if (op < 45u) {
            // Velocity humanization / ghost accents
            uint8_t s = activeSteps[seqGenRandRange(activeCount)];
            uint16_t idx = (uint16_t) s * 4u;
            uint16_t uid = buf[idx].unique;
            int v = (int) buf[idx].values[2] + (int) seqGenRandRange(45u) - 22;
            if (v < 34) v = 34;
            if (v > 127) v = 127;
            for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                buf[k].values[2] = (uint8_t) v;
            }
        } else if (op < 75u && activeCount >= 2u) {
            // Syncopate by swapping two swappable steps (keep beat 1 intact 75% of the time)
            uint8_t a = activeSteps[seqGenRandRange(activeCount)];
            uint8_t b = (uint8_t) seqGenRandRange(steps);
            if ((a == 0u || b == 0u) && seqGenRandRange(4u) != 0u) continue;
            if (a != b && isStepSlotSwappable(buf, a, limitSub) && isStepSlotSwappable(buf, b, limitSub)) {
                for (uint8_t sub = 0; sub < 4u; ++sub) {
                    StepSeqValue sw = buf[a * 4u + sub];
                    buf[a * 4u + sub] = buf[b * 4u + sub];
                    buf[b * 4u + sub] = sw;
                }
            }
        } else {
            // Add ghost hit / fill ratchet at original drum pitch, or mute weak non-downbeat hit
            uint8_t s = (uint8_t) (1u + seqGenRandRange((steps > 1u) ? (steps - 1u) : 1u));
            uint16_t idx = (uint16_t) s * 4u;
            if (buf[idx].values[2] == 0u) {
                if (spice >= 50u && steps >= 8u && s >= (uint8_t) (steps - 2u) && seqGenRandRange(100u) < 35u) {
                    writeRatchetEvent(buf, idx, limitSub, (uint8_t) (88u + seqGenRandRange(30u)), refPitch);
                } else {
                    uint8_t ghostVel = (uint8_t) (36u + seqGenRandRange(36u));
                    writeStepEvent(buf, idx, 2u, limitSub, ghostVel, &refPitch, 1u);
                }
            } else if (activeCount > 2u && (s & 3u) != 0u) {
                // Clear the full 16th-note cell (including any 32nd-note ratchet tail at sub+2)
                uint16_t uid = buf[idx].unique;
                for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                    buf[k].full = 0u;
                }
                if (idx + 2u < limitSub && buf[idx + 2u].values[2] > 0u && buf[idx + 2u].values[3] < SEQ_STEP_SUB_BASE) {
                    uint16_t rUid = buf[idx + 2u].unique;
                    for (uint16_t k = idx + 2u; k < idx + 4u && k < limitSub && buf[k].unique == rUid; ++k) {
                        buf[k].full = 0u;
                    }
                }
            }
        }
    }
}

// Family 3: CHORD — inversions, upper-voice color shifts & comping splits (never holes chords!)
static void mutateChordTrack(StepSeqValue *buf, uint8_t steps, uint16_t limitSub,
                             const uint8_t *activeSteps, uint8_t activeCount,
                             const SeqTrackProfile &prof, uint8_t root, uint8_t scaleType,
                             uint8_t mutPct, bool rhythmOnly) {
    if (rhythmOnly) {
        // Rotate by 1 bar/half-bar or split one long sustained chord into 2 rhythmic stabs
        if (seqGenRandRange(2u) == 0u) {
            uint8_t s = activeSteps[seqGenRandRange(activeCount)];
            uint16_t idx = (uint16_t) s * 4u;
            uint16_t uid = buf[idx].unique;
            uint16_t dur = 0u;
            while (idx + dur < limitSub && buf[idx + dur].unique == uid) dur++;
            if (dur >= 16u) {
                uint8_t notes[5];
                uint8_t nCount = 0u;
                for (uint8_t n = 0u; n < 5u; ++n) {
                    if (buf[idx].values[3u + n] > 0u) notes[nCount++] = buf[idx].values[3u + n];
                }
                uint8_t vel = buf[idx].values[2];
                uint16_t half = (uint16_t) (dur / 2u);
                for (uint16_t k = 0u; k < dur; ++k) buf[idx + k].full = 0u;
                writeStepEvent(buf, idx, (uint16_t) (half - 4u), limitSub, vel, notes, nCount);
                writeStepEvent(buf, (uint16_t) (idx + half), (uint16_t) (dur - half), limitSub,
                               (vel > 12u) ? (uint8_t) (vel - 10u) : vel, notes, nCount);
                return;
            }
        }
        uint8_t rot = (steps >= 16u) ? 4u : 2u;
        rotateStepsInPlace(buf, steps, rot);
        return;
    }

    uint8_t edits = (uint8_t) (1u + (mutPct / 25u));
    if (edits > activeCount) edits = activeCount;

    for (uint8_t e = 0u; e < edits; ++e) {
        uint8_t s = activeSteps[seqGenRandRange(activeCount)];
        uint16_t idx = (uint16_t) s * 4u;
        uint16_t uid = buf[idx].unique;
        uint8_t notes[5];
        uint8_t nCount = 0u;
        for (uint8_t n = 0u; n < 5u; ++n) {
            uint8_t p = buf[idx].values[3u + n];
            if (p > 0u && p < SEQ_STEP_SUB_BASE) notes[nCount++] = p;
        }
        if (nCount == 0u) continue;

        uint32_t op = seqGenRandRange(100u);
        if (op < 45u && nCount >= 2u) {
            // Voicing inversion: lift lowest voice +12 or drop highest voice -12 (deduplicated)
            bool liftLow = (seqGenRandRange(2u) == 0u);
            uint8_t vIdx = liftLow ? 0u : (uint8_t) (nCount - 1u);
            int cand = (int) notes[vIdx] + (liftLow ? 12 : -12);
            if (cand >= (int) prof.minPitch && cand <= (int) prof.maxPitch) {
                bool dup = false;
                for (uint8_t j = 0u; j < nCount; ++j) {
                    if (j != vIdx && (int) notes[j] == cand) { dup = true; break; }
                }
                if (!dup) {
                    notes[vIdx] = (uint8_t) cand;
                    for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                        buf[k].values[3u + vIdx] = notes[vIdx];
                    }
                }
            }
        } else if (op < 80u) {
            // Diatonic color shift on one upper voice (sus2 / sus4 / add9 nuance)
            uint8_t vIdx = (nCount >= 2u) ? (uint8_t) (1u + seqGenRandRange(nCount - 1u)) : 0u;
            int delta = (seqGenRandRange(2u) == 0u) ? 1 : -1;
            uint8_t cand = shiftNoteInScale(notes[vIdx], delta, root, scaleType, prof.minPitch, prof.maxPitch);
            bool dup = false;
            for (uint8_t j = 0u; j < nCount; ++j) {
                if (j != vIdx && notes[j] == cand) { dup = true; break; }
            }
            if (!dup) {
                for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                    buf[k].values[3u + vIdx] = cand;
                }
            }
        } else {
            // Velocity nuance
            int v = (int) buf[idx].values[2] + (int) seqGenRandRange(37u) - 18;
            if (v < 48) v = 48;
            if (v > 122) v = 122;
            for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                buf[k].values[2] = (uint8_t) v;
            }
        }
    }
}

static void pruneRatchetsOnTrack(Sequencer *seq, uint8_t track, uint8_t st, uint16_t lim, uint8_t spice) {
    uint8_t seqId = seq->getInstrumentStepSeq(track);
    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    seq->unpackSequenceToGrid(seqId, buf, seqGen.uniqueCounter);
    pruneRatchetsInTrack(buf, st, lim, spice);
    seq->packGridToSequence(seqId, buf, st);
}

static void mutateSingleTrack(Sequencer *seq, uint8_t track, uint8_t mutPct, uint8_t spice, bool notesOnly, bool rhythmOnly, int seqIdOverride = -1) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    uint8_t seqId = (seqIdOverride >= 0 && seqIdOverride < SEQ_TRACK_SEQ_COUNT)
        ? (uint8_t) seqIdOverride
        : seq->getInstrumentStepSeq(track);
    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    seq->unpackSequenceToGrid(seqId, buf, seqGen.uniqueCounter);
    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();

    SeqTrackProfile prof = resolveTrackProfile(seq, track, buf, limitSub);

    // Dispatch 1: MOTIF (Hyperstep blocks)
    if (prof.family == SEQ_TRK_FAM_MOTIF) {
        mutateMotifTrack(buf, steps, limitSub, mutPct, spice, rhythmOnly);
        seq->packGridToSequence(seqId, buf, steps);
        seq->setStepActivatedById(seqId, seq->seqSequenceHasEvents(seqId));
        return;
    }

    // Always prune ratchets across all non-motif families when Spice is lowered
    if (prof.family != SEQ_TRK_FAM_MOTIF) {
        pruneRatchetsInTrack(buf, steps, limitSub, spice);
    }

    // Collect active 16th-note step starts
    uint8_t activeSteps[64];
    uint8_t activeCount = 0;
    for (uint8_t s = 0; s < steps; ++s) {
        uint16_t idx = (uint16_t) s * 4u;
        if (buf[idx].values[2] > 0u && buf[idx].values[3] > 0u && buf[idx].values[3] < SEQ_STEP_SUB_BASE) {
            if (idx == 0u || buf[idx].unique != buf[idx - 1u].unique) {
                activeSteps[activeCount++] = s;
            }
        }
    }

    if (activeCount == 0u) {
        // Nothing to mutate -> generate fresh track (only when targeting live track)
        if (seqIdOverride < 0) {
            generateSingleTrack(seq, track, seqGen.trackStyle, seqGen.density, spice);
        }
        return;
    }

    // Dispatch 2: PERC (Harm:Off / Drums)
    if (prof.family == SEQ_TRK_FAM_PERC) {
        mutatePercTrack(buf, steps, limitSub, activeSteps, activeCount, mutPct, spice, rhythmOnly);
        seq->packGridToSequence(seqId, buf, steps);
        seq->setStepActivatedById(seqId, seq->seqSequenceHasEvents(seqId));
        return;
    }

    // Dispatch 3: CHORD (Polyphonic voicings)
    if (prof.family == SEQ_TRK_FAM_CHORD) {
        mutateChordTrack(buf, steps, limitSub, activeSteps, activeCount, prof, root, scaleType, mutPct, rhythmOnly);
        seq->packGridToSequence(seqId, buf, steps);
        seq->setStepActivatedById(seqId, seq->seqSequenceHasEvents(seqId));
        return;
    }

    // Dispatch 4: MELODIC (Bass / Lead / Arp / Airy / Acid) — strictly bounded to prof.minPitch..prof.maxPitch
    if (rhythmOnly) {
        uint8_t rot = (uint8_t) (1u + seqGenRandRange((steps > 4u) ? 4u : steps));
        rotateStepsInPlace(buf, steps, rot);
        // Optionally flip 1-2 self-contained steps based on mutPct (never split multi-step ties/chords)
        uint8_t flips = (uint8_t) (1u + (mutPct / 25u));
        for (uint8_t f = 0; f < flips; ++f) {
            uint8_t a = (uint8_t) seqGenRandRange(steps);
            uint8_t b = (uint8_t) seqGenRandRange(steps);
            if (a != b && isStepSlotSwappable(buf, a, limitSub) && isStepSlotSwappable(buf, b, limitSub)) {
                for (uint8_t sub = 0; sub < 4u; ++sub) {
                    StepSeqValue sw = buf[a * 4u + sub];
                    buf[a * 4u + sub] = buf[b * 4u + sub];
                    buf[b * 4u + sub] = sw;
                }
            }
        }
        seq->packGridToSequence(seqId, buf, steps);
        seq->setStepActivatedById(seqId, seq->seqSequenceHasEvents(seqId));
        return;
    }

    // Determine how many events to touch (at least 1, capped for musical stability)
    uint8_t maxEdits = (uint8_t) (((uint16_t) steps * mutPct + 50u) / 100u);
    if (maxEdits < 1u) maxEdits = 1u;
    if (maxEdits > 12u) maxEdits = 12u;

    for (uint8_t e = 0; e < maxEdits; ++e) {
        uint32_t op = notesOnly ? seqGenRandRange(65u) : seqGenRandRange(100u);

        if (op < 45u) {
            // 1. Diatonic pitch shift (+-1 or +-2 scale degrees, bounded to track register!)
            uint8_t s = activeSteps[seqGenRandRange(activeCount)];
            uint16_t idx = (uint16_t) s * 4u;
            uint16_t uid = buf[idx].unique;
            int delta = (seqGenRandRange(2u) == 0u) ? 1 : -1;
            if (seqGenRandRange(100u) < (uint32_t) (25u + spice / 2u)) {
                delta *= 2;
            }
            for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                for (uint8_t n = 0; n < 5u; ++n) {
                    uint8_t p = buf[k].values[3u + n];
                    if (p > 0u && p < SEQ_STEP_SUB_BASE) {
                        buf[k].values[3u + n] = shiftNoteInScale(p, delta, root, scaleType, prof.minPitch, prof.maxPitch);
                    }
                }
            }
        } else if (op < 65u) {
            // 2. Velocity accent / ghost variation
            uint8_t s = activeSteps[seqGenRandRange(activeCount)];
            uint16_t idx = (uint16_t) s * 4u;
            uint16_t uid = buf[idx].unique;
            int v = (int) buf[idx].values[2] + (int) seqGenRandRange(41u) - 20;
            if (v < 35) v = 35;
            if (v > 127) v = 127;
            for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                buf[k].values[2] = (uint8_t) v;
            }
        } else if (op < 80u && activeCount >= 2u) {
            // 3. Swap two self-contained 16th-note step slots (never split multi-step ties/chords)
            uint8_t a = activeSteps[seqGenRandRange(activeCount)];
            uint8_t b = (uint8_t) seqGenRandRange(steps);
            if (a != b && isStepSlotSwappable(buf, a, limitSub) && isStepSlotSwappable(buf, b, limitSub)) {
                for (uint8_t sub = 0; sub < 4u; ++sub) {
                    StepSeqValue sw = buf[a * 4u + sub];
                    buf[a * 4u + sub] = buf[b * 4u + sub];
                    buf[b * 4u + sub] = sw;
                }
            }
        } else {
            // 4. Careful rhythmic flip (add neighbor diatonic note within track register, or mute weak step)
            uint8_t s = (uint8_t) seqGenRandRange(steps);
            uint16_t idx = (uint16_t) s * 4u;
            if (buf[idx].values[2] == 0u) {
                // Borrow pitch from an existing active step and shift +-1 degree
                uint8_t refStep = activeSteps[seqGenRandRange(activeCount)];
                uint8_t refPitch = buf[refStep * 4u].values[3];
                if (refPitch > 0u && refPitch < SEQ_STEP_SUB_BASE) {
                    int delta = (seqGenRandRange(2u) == 0u) ? 1 : -1;
                    uint8_t newNote = shiftNoteInScale(refPitch, delta, root, scaleType, prof.minPitch, prof.maxPitch);
                    uint8_t vel = (uint8_t) (60u + seqGenRandRange(45u));
                    writeStepEvent(buf, idx, 3u, limitSub, vel, &newNote, 1u);
                }
            } else if (activeCount > 2u) {
                uint16_t uid = buf[idx].unique;
                for (uint16_t k = idx; k < limitSub && buf[k].unique == uid; ++k) {
                    buf[k].full = 0u;
                }
            }
        }
    }

    seq->packGridToSequence(seqId, buf, steps);
    seq->setStepActivatedById(seqId, seq->seqSequenceHasEvents(seqId));
}

// ---------------------------------------------------------------------------
// Scene Arc Generator & Mutator (SEQ_SCENE_RECIPES)
// ---------------------------------------------------------------------------
static void applySceneArcRecipe(Sequencer *seq, uint8_t recipeIdx, uint8_t spice) {
    if (seq == 0) return;
    uint8_t baseRoot = seq->getScaleRoot();
    bool arpDetached = seq->isArpDetached();

    if (recipeIdx < SEQ_SCENE_RECIPE_COUNT) {
        const SceneArcRecipe &rec = sceneArcRecipes[recipeIdx];
        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            const SceneSlotSpec &sp = rec.slots[sc];
            SeqScene &dst = seqExtra.scenes[sc];
            uint8_t scRoot = (uint8_t) ((baseRoot + 12u + (sp.rootOffset % 12)) % 12u);
            dst.scalePacked = (uint8_t) ((scRoot << 4) | (sp.scaleType & 0x0Fu));
            dst.transpose = sp.trp;
            // Subtle Spice jitter on velocity/swing (+-8% max)
            int vel = (int) sp.velPct;
            if (spice >= 50u) {
                vel += (int) seqGenRandRange(17u) - 8;
                if (vel < 40) vel = 40;
                if (vel > 145) vel = 145;
            }
            dst.velPct = (uint8_t) vel;
            dst.tempoRatio = sp.speedIdx;
            dst.swing = sp.swing;
            dst.muteMask = sp.muteMask;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                dst.roles[t] = sp.roles[t];
                dst.seqId[t] = seq->getInstrumentStepSeq(t);
            }
            dst.hasArp = arpDetached ? 1u : 0u;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                for (uint8_t p = 0; p < SEQ_SCENE_ARP_PARAMS; ++p) {
                    dst.arp[t][p] = (t < 3u && rec.hasArp != 0u && arpDetached) ? sp.arp[t][p] : 0u;
                }
            }
            dst.valid = 1u;
        }
    } else {
        // Procedural "RandArc": coherent 4-scene harmonic & dynamic arc around baseRoot
        static const uint8_t modalPool[6] = { SC_PMAJ, SC_LYD, SC_DOR, SC_MIX, SC_MIN, SC_PHR };
        static const int8_t trpArcs[4][4] = {
            {  0,  4,  8, -3 }, // Mediants
            {  0,  0,  0,  0 }, // Fixed pedal
            {  0,  5,  7, -2 }, // 4th / 5th lift
            { -12, 0,  3, -12 } // Cathedral
        };
        uint8_t arcPick = (uint8_t) seqGenRandRange(4u);
        uint8_t velCurve[4] = { 72u, 92u, 118u, 58u };
        uint8_t spdCurve[4] = { SPD_X1, SPD_X1, SPD_X1, SPD_D2 };

        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            SeqScene &dst = seqExtra.scenes[sc];
            int8_t trp = trpArcs[arcPick][sc];
            uint8_t scRoot = (uint8_t) ((baseRoot + 24 + trp) % 12);
            uint8_t scType = modalPool[seqGenRandRange(6u)];
            dst.scalePacked = (uint8_t) ((scRoot << 4) | (scType & 0x0Fu));
            dst.transpose = trp;
            dst.velPct = (uint8_t) (velCurve[sc] + seqGenRandRange(15u) - 7u);
            dst.tempoRatio = spdCurve[sc];
            dst.swing = (spice >= 50u) ? (uint8_t) (50u + seqGenRandRange(8u)) : 50u;
            dst.muteMask = (sc == 3u && seqGenRandRange(2u) == 0u) ? 0x01u : 0x00u;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                dst.roles[t] = (sc == 2u && t == 0u) ? CPT_PART_EVEN
                             : ((sc == 2u && t == 1u) ? CPT_PART_ODD : CPT_PART_ALL);
                dst.seqId[t] = seq->getInstrumentStepSeq(t);
            }
            dst.hasArp = arpDetached ? 1u : 0u;
            memset(dst.arp, 0, sizeof(dst.arp));
            dst.valid = 1u;
        }
    }

    // Enable Bar-quantized scene switching and immediately recall S1
    seq->setSceneSyncMode(2u);
    seq->applyGeneratedScene(0u);
}

static void mutateExistingScenes(Sequencer *seq, uint8_t mutPct) {
    if (seq == 0) return;
    bool anyValid = false;
    for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
        if (seqExtra.scenes[sc].valid != 0u) {
            anyValid = true;
            break;
        }
    }
    if (!anyValid) {
        applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
        return;
    }

    static const uint8_t modalPool[6] = { SC_PMAJ, SC_LYD, SC_DOR, SC_MIX, SC_MIN, SC_PHR };
    for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
        SeqScene &s = seqExtra.scenes[sc];
        if (s.valid == 0u) continue;
        if (seqGenRandRange(100u) >= (uint32_t) (mutPct + 25u)) continue;

        uint8_t op = (uint8_t) seqGenRandRange(3u);
        if (op == 0u) {
            // Shift modal color while keeping root
            uint8_t r = (s.scalePacked >> 4) & 0x0Fu;
            uint8_t newSc = modalPool[seqGenRandRange(6u)];
            s.scalePacked = (uint8_t) ((r << 4) | newSc);
        } else if (op == 1u) {
            // Velocity nuance
            int v = (int) s.velPct + (int) seqGenRandRange(31u) - 15;
            if (v < 45) v = 45;
            if (v > 140) v = 140;
            s.velPct = (uint8_t) v;
        } else {
            // Subtle swing tweak
            int sw = (int) s.swing + (int) seqGenRandRange(7u) - 3;
            if (sw < 50) sw = 50;
            if (sw > 64) sw = 64;
            s.swing = (uint8_t) sw;
        }
    }

    uint8_t active = seq->getActiveScene();
    if (active < SEQ_SCENE_COUNT) {
        seq->applyGeneratedScene(active);
    }
}

// ---------------------------------------------------------------------------
// Public Lifecycle & Parameter Editing
// ---------------------------------------------------------------------------
void seqGenOnEnterMenu(Sequencer *seq, uint8_t currentTrack) {
    ensureInit();
    if (currentTrack < NUMBER_OF_TIMBRES && seqGen.target < NUMBER_OF_TIMBRES) {
        seqGen.target = currentTrack;
    }
    setLastActionMsg("Ready: Gen / Mut", 0);
    if (seq != 0) {
        // Capture initial anchor for tracks that don't have one yet
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if ((seqGen.anchorValidMask & (1u << t)) == 0u && trackHasNotes(seq, t)) {
                saveAnchorTrack(seq, t);
            }
        }
    }
}

void seqGenResetAll() {
    ensureInit();
    seqGen.undoValid = 0u;
    seqGen.undoSwapped = 0u;
    seqGen.undoTrackMask = 0u;
    seqGen.anchorValidMask = 0u;
    setLastActionMsg("", 0);
}

static uint8_t getActiveEvolveForTarget(Sequencer *seq, bool *isMixedOut = 0) {
    if (isMixedOut != 0) *isMixedOut = false;
    if (seq == 0) return SEQ_EVO_OFF;
    if (seqGen.target < NUMBER_OF_TIMBRES) {
        return seq->getTrackEvolveMode(seqGen.target);
    }
    uint8_t firstActive = SEQ_EVO_OFF;
    bool mixed = false;
    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
        uint8_t m = seq->getTrackEvolveMode(t);
        if (m != SEQ_EVO_OFF) {
            if (firstActive == SEQ_EVO_OFF) {
                firstActive = m;
            } else if (m != firstActive) {
                mixed = true;
            }
        } else if (firstActive != SEQ_EVO_OFF) {
            mixed = true;
        }
    }
    if (firstActive != SEQ_EVO_OFF && seq->getTrackEvolveMode(0u) == SEQ_EVO_OFF) {
        mixed = true;
    }
    if (isMixedOut != 0) *isMixedOut = mixed;
    return firstActive;
}

static void setEvolveForTarget(Sequencer *seq, uint8_t mode) {
    if (seq == 0) return;
    if (mode >= SEQ_EVO_COUNT) mode = SEQ_EVO_OFF;
    uint8_t startT = (seqGen.target < NUMBER_OF_TIMBRES) ? seqGen.target : 0u;
    uint8_t endT = (seqGen.target < NUMBER_OF_TIMBRES) ? (uint8_t) (seqGen.target + 1u) : NUMBER_OF_TIMBRES;
    for (uint8_t t = startT; t < endT; ++t) {
        seq->setTrackEvolveMutPct(t, seqGen.mutPct);
        seq->setTrackEvolveMode(t, mode);
    }
}

bool seqGenChangeParam(Sequencer *seq, int encoder, int ticks) {
    ensureInit();
    if (ticks == 0) return false;
    int delta = (ticks > 0) ? 1 : -1;

    switch (encoder) {
        case 0: { // E1: Target
            int next = (int) seqGen.target + delta;
            if (next < 0) next = 0;
            if (next >= SEQ_GEN_TARGET_COUNT) next = SEQ_GEN_TARGET_COUNT - 1;
            if (next == (int) seqGen.target) return false;
            seqGen.target = (uint8_t) next;
            return true;
        }
        case 1: { // E2: Style (Track Style or Scene Arc)
            if (seqGenIsTargetSceneMode()) {
                int next = (int) seqGen.sceneStyle + delta;
                if (next < 0) next = 0;
                if (next >= SEQ_SCENE_STYLE_COUNT) next = SEQ_SCENE_STYLE_COUNT - 1;
                if (next == (int) seqGen.sceneStyle) return false;
                seqGen.sceneStyle = (uint8_t) next;
                return true;
            } else {
                int next = (int) seqGen.trackStyle + delta;
                if (next < 0) next = 0;
                if (next >= SEQ_GEN_TRACK_STYLE_COUNT) next = SEQ_GEN_TRACK_STYLE_COUNT - 1;
                if (next == (int) seqGen.trackStyle) return false;
                seqGen.trackStyle = (uint8_t) next;
                return true;
            }
        }
        case 2: { // E3: Density (10..95%, step 5)
            int next = (int) seqGen.density + delta * 5;
            if (next < 10) next = 10;
            if (next > 95) next = 95;
            if (next == (int) seqGen.density) return false;
            seqGen.density = (uint8_t) next;
            return true;
        }
        case 3: { // E4: Mut% (5..60%, step 5)
            int next = (int) seqGen.mutPct + delta * 5;
            if (next < 5) next = 5;
            if (next > 60) next = 60;
            if (next == (int) seqGen.mutPct) return false;
            seqGen.mutPct = (uint8_t) next;
            if (seq != 0) {
                for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                    seq->setTrackEvolveMutPct(t, seqGen.mutPct);
                }
            }
            return true;
        }
        case 4: { // E5: Spice (0..100%, step 10)
            int next = (int) seqGen.spice + delta * 10;
            if (next < 0) next = 0;
            if (next > 100) next = 100;
            if (next == (int) seqGen.spice) return false;
            seqGen.spice = (uint8_t) next;
            // Immediately simplify ratchets on target track(s) AND saved anchors when dialing Spice down below 50
            if (seq != 0 && delta < 0 && seqGen.spice < 50u) {
                uint8_t startT = (seqGen.target < NUMBER_OF_TIMBRES) ? seqGen.target : 0u;
                uint8_t endT = (seqGen.target < NUMBER_OF_TIMBRES) ? (uint8_t) (seqGen.target + 1u) : NUMBER_OF_TIMBRES;
                for (uint8_t t = startT; t < endT; ++t) {
                    uint8_t st = seq->getNoteSteps(t);
                    uint16_t lim = (uint16_t) st * 4u;
                    if (lim > 256u) lim = 256u;
                    pruneRatchetsOnTrack(seq, t, st, lim, seqGen.spice);
                    if ((seqGen.anchorValidMask & (1u << t)) != 0u) {
                        pruneRatchetsInTrack(seqGen.anchorSteps[t], st, lim, seqGen.spice);
                    }
                }
            }
            return true;
        }
        case 5: { // E6: Evolve
            int cur = (int) getActiveEvolveForTarget(seq);
            int next = cur + delta;
            if (next < 0) next = 0;
            if (next >= SEQ_EVO_COUNT) next = SEQ_EVO_COUNT - 1;
            if (next == cur) return false;
            setEvolveForTarget(seq, (uint8_t) next);
            return true;
        }
        default:
            return false;
    }
}

// Generates a sparse, register-separated support layer on a secondary track sharing a MIDI channel
// highLayer = true  -> C5..C6 (72..84) singing ornament picked up by UPPER / SOPRANO roles
// highLayer = false -> C2..B2 (36..47) low bass articulation picked up by BASS / LOWER roles
static void generateRoleSupportTrack(Sequencer *seq, uint8_t track, bool highLayer, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();
    uint8_t genScale = (scaleType == 0u) ? (uint8_t) SC_PMAJ : scaleType;

    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    memset(buf, 0, sizeof(StepSeqValue) * 256u);

    uint8_t minPitch = highLayer ? 72u : 36u;
    uint8_t maxPitch = highLayer ? 86u : 47u;
    uint8_t scale[32];
    int scLen = buildScaleNotes(root, genScale, minPitch, maxPitch, scale, 32);

    // Sparse Euclidean rhythm (~22..35% density) so it complements rather than crowds the chord master
    uint8_t dens = highLayer ? (uint8_t) (20u + (spice / 6u)) : (uint8_t) (22u + (spice / 8u));
    uint8_t pulses = (uint8_t) (((uint16_t) steps * dens + 50u) / 100u);
    if (pulses < 2u && steps >= 4u) pulses = 2u;
    if (pulses > steps) pulses = steps;
    uint8_t rot = highLayer ? (uint8_t) (1u + seqGenRandRange(3u)) : 0u;
    uint8_t rMask[64];
    buildEuclideanMask(steps, pulses, rot, rMask);

    uint8_t trackDiv = seq->getNoteClockDiv(track);
    if (trackDiv < 1u) trackDiv = 1u;
    bool useChordTones = (seqGen.activeHarmEngine == HARM_TONNETZ
                          || seqGen.activeHarmEngine == HARM_JAZZ
                          || seqGen.activeHarmEngine == HARM_MESSIAEN);
    for (uint8_t s = 0; s < steps; ++s) {
        if (rMask[s] == 0u) continue;
        const SeqHarmonicSlot &hs = getHarmonicSlotForStep(seq, s, trackDiv);
        uint8_t note;
        if (useChordTones && hs.noteCount > 0u) {
            if (highLayer) {
                note = fitPitchToRange(hs.notes[seqGenRandRange(hs.noteCount)], minPitch, maxPitch);
            } else {
                uint8_t base = ((s & 3u) != 0u && seqGenRandRange(3u) == 0u) ? (uint8_t) (hs.rootMidi + 7u) : hs.rootMidi;
                note = fitPitchToRange(base, minPitch, maxPitch);
            }
        } else {
            int deg = (int) hs.scaleDeg;
            if (highLayer) {
                // Chord 3rd, 5th, or 9th color in high register
                static const int8_t hiOff[4] = { 0, 2, 4, 1 };
                deg += hiOff[seqGenRandRange(4u)];
            } else if ((s & 3u) != 0u) {
                // Bass root or 5th pickup
                deg += (seqGenRandRange(3u) == 0u) ? 4 : 0;
            }
            while (deg < 0) deg += scLen;
            deg %= scLen;
            note = scale[deg];
        }
        uint8_t vel = highLayer ? (uint8_t) (62u + seqGenRandRange(28u)) : (uint8_t) (92u + seqGenRandRange(24u));
        uint16_t gateSub = highLayer ? 4u : 3u;
        writeStepEvent(buf, (uint16_t) s * 4u, gateSub, limitSub, vel, &note, 1u);
    }
    seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
    setTrackProfile(seq, track, SEQ_TRK_FAM_MELODIC, minPitch, maxPitch, 0u);
    if (!seq->isTrackHarmFollow(track)) seq->setTrackHarmFollow(track, true);
    refreshTrackStepActivated(seq, track);
}

// Dedicated Drum / Percussion role generator (0=Kick, 1=Snare, 2=HiHat, 3=Perc)
// Automatically sets Harm:Off so percussion stays tuned across Scene transpositions.
static void generateDrumRoleTrack(Sequencer *seq, uint8_t track, uint8_t drumRole, uint8_t density, uint8_t spice) {
    if (seq == 0 || track >= NUMBER_OF_TIMBRES) return;
    seq->setTrackHarmFollow(track, false);
    seq->setNoteClockDiv(track, 1u);

    uint8_t steps = seq->getNoteSteps(track);
    uint16_t limitSub = (uint16_t) steps * 4u;
    if (limitSub > 256u) limitSub = 256u;

    if (seq->isTimbreSyrinx(track)) {
        generateSyrinxTrack(seq, track, density, spice);
        return;
    }
    if (seq->isTimbreDrum909(track) || seq->isTimbreDrum606(track) || seq->isTimbreEfm(track) || seq->isTimbreOrg(track)) {
        generateDrum909Track(seq, track, density, spice);
        return;
    }

    StepSeqValue *buf = seq->getSharedGridBridgeBuf();
    memset(buf, 0, sizeof(StepSeqValue) * 256u);

    for (uint8_t s = 0; s < steps; ++s) {
        uint8_t beatPos = s & 15u;
        bool inFill = (steps >= 8u && s >= (uint8_t) (steps - 2u));
        uint8_t note = 48u;
        uint8_t vel = 0u;
        bool doRatchet = false;

        if (drumRole == 0u) {
            // Kick: strong 4-on-the-floor or broken groove + syncopated 16th pickups
            note = 36u;
            if (beatPos == 0u || beatPos == 8u) {
                vel = (uint8_t) (116u + seqGenRandRange(11u));
            } else if ((beatPos == 4u || beatPos == 12u) && density >= 55u) {
                vel = (uint8_t) (108u + seqGenRandRange(14u));
            } else if ((beatPos == 6u || beatPos == 10u || beatPos == 14u) && seqGenRandRange(100u) < (uint32_t) (density / 2u)) {
                vel = (uint8_t) (86u + seqGenRandRange(24u));
            }
        } else if (drumRole == 1u) {
            // Snare / Clap: backbeat 2 & 4 + subtle ghost notes + fill ratchet
            note = 48u;
            if (beatPos == 4u || beatPos == 12u) {
                vel = (uint8_t) (112u + seqGenRandRange(15u));
            } else if ((beatPos == 7u || beatPos == 9u || beatPos == 15u) && density >= 45u && seqGenRandRange(100u) < (uint32_t) (30u + spice / 3u)) {
                vel = (uint8_t) (36u + seqGenRandRange(22u)); // Ghost note
            }
            if (inFill && spice >= 50u && seqGenRandRange(100u) < 45u) {
                vel = (uint8_t) (92u + seqGenRandRange(28u));
                doRatchet = true;
            }
        } else if (drumRole == 2u) {
            // Hi-Hat: 8th or 16th pulse with open/closed accent dynamics + roll ratchets
            note = 60u;
            if ((beatPos & 1u) == 0u) {
                bool offbeat = ((beatPos & 3u) == 2u);
                vel = offbeat ? (uint8_t) (96u + seqGenRandRange(22u)) : (uint8_t) (62u + seqGenRandRange(20u));
            } else if (density >= 50u && seqGenRandRange(100u) < (uint32_t) (density - 10u)) {
                vel = (uint8_t) (42u + seqGenRandRange(28u));
            }
            if (inFill && spice >= 60u && seqGenRandRange(100u) < 50u) {
                vel = (uint8_t) (95u + seqGenRandRange(25u));
                doRatchet = true;
            }
        } else {
            // Perc / Rim / Tom: syncopated Euclidean hits + wide dynamics + rare fill ratchet
            note = (uint8_t) (52u + (seqGenRandRange(3u) * 2u));
            if (((s * 5u) % 16u) < 5u && seqGenRandRange(100u) < (uint32_t) (35u + density / 2u)) {
                vel = (uint8_t) (48u + seqGenRandRange(70u));
                if (inFill && spice >= 60u && seqGenRandRange(100u) < 40u) {
                    doRatchet = true;
                }
            }
        }

        if (vel > 0u) {
            if (doRatchet) {
                writeRatchetEvent(buf, (uint16_t) s * 4u, limitSub, vel, note);
            } else {
                writeStepEvent(buf, (uint16_t) s * 4u, 2u, limitSub, vel, &note, 1u);
            }
        }
    }
    // High Spice (>= 75%) on Snare or Perc: trigger a 4-step percussive Sub fill at end of loop
    if (spice >= 75u && steps >= 16u && (drumRole == 1u || drumRole == 3u) && seqGenRandRange(100u) < 55u) {
        uint8_t subIdx = (drumRole == 1u) ? 3u : 4u; // Sub 4 (Snare fill) or Sub 5 (Perc fill)
        populateSubIfEmpty(seq, subIdx, SEQ_GEN_STYLE_PERC, 0u, 0u);
        uint16_t hsLen = 16u;
        uint16_t hsStart = (limitSub >= hsLen) ? (uint16_t) (limitSub - hsLen) : 0u;
        writeHyperstepEvent(buf, hsStart, hsLen, limitSub, subIdx, 0);
    }
    seq->packGridToSequence(seq->getInstrumentStepSeq(track), buf, steps);
    setTrackProfile(seq, track, SEQ_TRK_FAM_PERC, 36u, 64u, 0u);
    refreshTrackStepActivated(seq, track);
}

// Orchestrates all active timbres grouped by MIDI channel (shared-channel Voice Roles + solo tracks)
static void orchestrateActiveTracks(Sequencer *seq, bool sceneMode, uint8_t sceneBaseStyle) {
    bool anyActive = false;
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (seq->isTimbreActive(t)) {
            anyActive = true;
            break;
        }
    }

    uint8_t visitedMask = 0u;
    uint8_t soloRoleSlot = 0u;

    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((visitedMask & (1u << t)) != 0u) continue;
        if (anyActive && !seq->isTimbreActive(t)) continue;

        uint8_t ch = seq->getTimbreMidiChannel(t);
        uint8_t members[NUMBER_OF_TIMBRES];
        uint8_t groupSize = 0u;
        members[groupSize++] = t;
        visitedMask |= (uint8_t) (1u << t);

        // Group all active timbres sharing the same non-Omni MIDI channel (ch > 0)
        if (ch > 0u) {
            for (uint8_t other = (uint8_t) (t + 1u); other < NUMBER_OF_TIMBRES; ++other) {
                if ((visitedMask & (1u << other)) != 0u) continue;
                if (anyActive && !seq->isTimbreActive(other)) continue;
                if (seq->getTimbreMidiChannel(other) == ch) {
                    members[groupSize++] = other;
                    visitedMask |= (uint8_t) (1u << other);
                }
            }
        }

        if (groupSize >= 2u) {
            // Shared MIDI channel group: assign complementary Voice Roles & smart layer distribution
            bool useEvenOdd = (!sceneMode && groupSize == 2u && seqGen.spice >= 50u
                               && (seqGen.trackStyle == SEQ_GEN_STYLE_ARP || seqGen.trackStyle == SEQ_GEN_STYLE_AIRY));
            if (groupSize == 2u) {
                seq->setTimbreVoiceRole(members[0], useEvenOdd ? CPT_PART_EVEN : CPT_PART_LOWER);
                seq->setTimbreVoiceRole(members[1], useEvenOdd ? CPT_PART_ODD : CPT_PART_UPPER);
            } else if (groupSize == 3u) {
                seq->setTimbreVoiceRole(members[0], CPT_PART_BASS);
                seq->setTimbreVoiceRole(members[1], CPT_PART_INNER);
                seq->setTimbreVoiceRole(members[2], CPT_PART_SOPRANO);
            } else {
                for (uint8_t m = 0; m < groupSize; ++m) {
                    seq->setTimbreVoiceRole(members[m], CPT_PART_DIVISI);
                }
            }

            // Master track drives the polyphonic harmony (Chord or Airy) with slow harmonic NDiv
            uint8_t masterStyle = sceneMode
                ? sceneBaseStyle
                : ((seqGen.trackStyle == SEQ_GEN_STYLE_AUTO || seqGen.trackStyle == SEQ_GEN_STYLE_BASS)
                    ? (uint8_t) SEQ_GEN_STYLE_CHORD : seqGen.trackStyle);
            applyMusicalClockDiv(seq, members[0], masterStyle, true);
            generateSingleTrack(seq, members[0], masterStyle, seqGen.density, seqGen.spice);
            saveAnchorTrack(seq, members[0]);

            // Clear secondary tracks of the group first to avoid accidental collisions
            for (uint8_t m = 1u; m < groupSize; ++m) {
                clearTrackSteps(seq, members[m]);
                refreshTrackStepActivated(seq, members[m]);
            }

            // Discernment: add register-separated support layers only when useful to UPPER/SOPRANO or BASS roles
            if (!useEvenOdd && groupSize <= 3u && seqGen.spice >= 30u) {
                // High C5..C6 ornament layer on members[1] at /2 -> floats above slow chords
                seq->setNoteClockDiv(members[1], 2u);
                generateRoleSupportTrack(seq, members[1], true, seqGen.spice);
                saveAnchorTrack(seq, members[1]);
                if (groupSize == 3u && seqGen.spice >= 60u) {
                    // Low C2..B2 bass articulation on members[2] at /1 -> rhythmic anchor under chords
                    seq->setNoteClockDiv(members[2], 1u);
                    generateRoleSupportTrack(seq, members[2], false, seqGen.spice);
                    saveAnchorTrack(seq, members[2]);
                }
            }
        } else {
            // Dedicated MIDI channel (or Omni): solo track with its own role on the shared chord progression
            uint8_t st;
            if (sceneMode) {
                if (sceneBaseStyle == SEQ_GEN_STYLE_CHORD) {
                    st = (soloRoleSlot == 0u) ? SEQ_GEN_STYLE_CHORD
                       : ((soloRoleSlot == 1u) ? SEQ_GEN_STYLE_BASS : SEQ_GEN_STYLE_ARP);
                } else {
                    st = (soloRoleSlot == 0u) ? SEQ_GEN_STYLE_AIRY
                       : ((soloRoleSlot == 1u) ? SEQ_GEN_STYLE_CHORD : SEQ_GEN_STYLE_ARP);
                }
            } else {
                st = (seqGen.trackStyle == SEQ_GEN_STYLE_AUTO) ? resolveAutoStyle(soloRoleSlot) : seqGen.trackStyle;
            }
            if (!sceneMode || soloRoleSlot < 3u) {
                applyMusicalClockDiv(seq, t, st, true);
                generateSingleTrack(seq, t, st, seqGen.density, seqGen.spice);
                saveAnchorTrack(seq, t);
            }
            soloRoleSlot++;
        }
    }
}

// ---------------------------------------------------------------------------
// Button Actions (B1..B5)
// ---------------------------------------------------------------------------
static void generateMultiSceneVariations(Sequencer *seq) {
    if (seq == 0) return;
    // Generate distinct clip variations into S2..S4 (seqId = sc*6 + t) when pool has headroom
    for (uint8_t sc = 1u; sc < SEQ_SCENE_COUNT; ++sc) {
        SeqScene &dst = seqExtra.scenes[sc];
        for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
            uint8_t srcId = seqExtra.scenes[0].seqId[t];
            uint8_t dstId = (uint8_t) (sc * NUMBER_OF_TIMBRES + t);
            if (dstId != srcId && seq->seqSequenceHasEvents(srcId)
                    && seq->seqGetActiveEventCount() < (SEQ_EVENT_MAX - 180u)) {
                if (seq->seqCopySequence(srcId, dstId)) {
                    dst.seqId[t] = dstId;
                    uint8_t varMut = (uint8_t) (12u + sc * 6u + (seqGen.spice / 8u));
                    if (varMut > 60u) varMut = 60u;
                    mutateSingleTrack(seq, t, varMut, seqGen.spice, false, (sc == 1u), (int) dstId);
                } else {
                    dst.seqId[t] = srcId;
                }
            } else {
                dst.seqId[t] = srcId;
            }
        }
    }
}

void seqGenActionGen(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;

    uint8_t root = seq->getScaleRoot();
    uint8_t scaleType = seq->getScaleType();

    if (seqGen.target < NUMBER_OF_TIMBRES) {
        uint8_t t = seqGen.target;
        saveUndoTracks(seq, (uint8_t) (1u << t));
        // Cycle harmonic & counterpoint engines naturally for single-track variety
        seqGen.activeHarmEngine = (seqGen.trackStyle == SEQ_GEN_STYLE_AIRY) ? (uint8_t) HARM_QUARTAL
            : ((seqGen.trackStyle == SEQ_GEN_STYLE_CHORD) ? (uint8_t) seqGenRandRange(5u) : (uint8_t) HARM_MARKOV);
        seqGen.activeCpMode = (seqGen.trackStyle == SEQ_GEN_STYLE_LEAD || seqGen.trackStyle == SEQ_GEN_STYLE_AIRY)
            ? (uint8_t) (1u + seqGenRandRange(3u)) : (uint8_t) CP_CLOSE;
        seqGen.activePolyMode = POLY_STANDARD;
        applyMusicalClockDiv(seq, t, seqGen.trackStyle, false);
        if (!seq->isTimbreDrum909(t) && !seq->isTimbreDrum606(t) && !seq->isTimbreEfm(t) && !seq->isTimbreOrg(t) && !seq->isTimbreSyrinx(t) && seqGen.trackStyle != SEQ_GEN_STYLE_PERC && seq->getHarmonicGrid().valid == 0u) {
            uint8_t genScale = (scaleType == 0u) ? (uint8_t) ((seqGen.trackStyle == SEQ_GEN_STYLE_AIRY) ? SC_PMAJ : SC_DOR) : scaleType;
            uint16_t cycleReal = (uint16_t) seq->getNoteSteps(t) * (uint16_t) seq->getNoteClockDiv(t);
            buildHarmonicGrid(seq, root, genScale, seqGen.activeHarmEngine, seqGen.spice, cycleReal);
        }
        generateSingleTrack(seq, t, seqGen.trackStyle, seqGen.density, seqGen.spice);
        saveAnchorTrack(seq, t);
        static const char* const harmLabels[5] = { "Markov", "Tonnetz", "Quartal", "Jazz", "Messiaen" };
        setLastActionMsg("Gen: ", harmLabels[seqGen.activeHarmEngine % 5u]);
    } else if (seqGen.target == SEQ_GEN_TARGET_ALL6) {
        saveUndoTracks(seq, 0x3Fu);
        seqGen.activeHarmEngine = (uint8_t) seqGenRandRange(5u);
        seqGen.activeCpMode = CP_CONTRARY;
        seqGen.activePolyMode = POLY_STANDARD;
        uint8_t genScale = (scaleType == 0u) ? (uint8_t) SC_DOR : scaleType;
        uint16_t cycleReal = (seqGen.density < 45u) ? 128u : 64u;
        buildHarmonicGrid(seq, root, genScale, seqGen.activeHarmEngine, seqGen.spice, cycleReal);
        orchestrateActiveTracks(seq, false, SEQ_GEN_STYLE_CHORD);
        static const char* const harmLabels[5] = { "Markov", "Tonnetz", "Quartal", "Jazz", "Messiaen" };
        setLastActionMsg("All: ", harmLabels[seqGen.activeHarmEngine % 5u]);
    } else if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGen.undoValid = 0u;
        saveUndoScenes();
        applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
        setLastActionMsg("S1-S4: ", seqGenGetStyleLabel());
    } else { // SEQ_GEN_TARGET_ALL_AND_SCENES
        saveUndoTracks(seq, 0x3Fu);
        saveUndoScenes();
        uint8_t baseStyle = SEQ_GEN_STYLE_CHORD;
        uint8_t recipeScale = (scaleType == 0u) ? (uint8_t) SC_DOR : scaleType;
        if (seqGen.sceneStyle < SEQ_SCENE_RECIPE_COUNT) {
            const SceneArcRecipe &rec = sceneArcRecipes[seqGen.sceneStyle];
            baseStyle = rec.baseStyle;
            recipeScale = rec.slots[0].scaleType;
            seqGen.activeHarmEngine = rec.harmonicEngine;
            seqGen.activeCpMode = rec.counterpointMode;
            seqGen.activePolyMode = rec.polyMode;
        } else {
            seqGen.activeHarmEngine = (uint8_t) seqGenRandRange(5u);
            seqGen.activeCpMode = (uint8_t) seqGenRandRange(5u);
            seqGen.activePolyMode = POLY_STANDARD;
        }
        uint16_t cycleReal = (seqGen.density < 45u) ? 128u : 64u;
        buildHarmonicGrid(seq, root, recipeScale, seqGen.activeHarmEngine, seqGen.spice, cycleReal);
        // In Groove mode, build a dedicated Kick / Snare / Hat / Perc kit (+ Bass/Chord on tracks 5..6)
        if (seqGen.activePolyMode == POLY_GROOVE) {
            uint8_t drumSlot = 0u;
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                if (!seq->isTimbreActive(t) && drumSlot > 0u) continue;
                if (drumSlot < 4u) {
                    generateDrumRoleTrack(seq, t, drumSlot, seqGen.density, seqGen.spice);
                } else {
                    uint8_t st = (drumSlot == 4u) ? SEQ_GEN_STYLE_BASS : SEQ_GEN_STYLE_CHORD;
                    seq->setTrackHarmFollow(t, true);
                    applyMusicalClockDiv(seq, t, st, true);
                    generateSingleTrack(seq, t, st, seqGen.density, seqGen.spice);
                }
                saveAnchorTrack(seq, t);
                drumSlot++;
            }
            applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
            generateMultiSceneVariations(seq);
            setLastActionMsg("Kit: ", seqGenGetStyleLabel());
            return;
        }
        // In EnoPoly mode, assign coprime prime loop lengths (7/11/13/15/9/17) & staggered NDivs
        if (seqGen.activePolyMode == POLY_ENO) {
            static const uint8_t enoSteps[NUMBER_OF_TIMBRES] = { 12u, 7u, 11u, 13u, 15u, 9u };
            static const uint8_t enoDivs[NUMBER_OF_TIMBRES]  = {  4u, 2u,  3u,  2u,  5u, 3u };
            for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
                seq->setNoteSteps(t, enoSteps[t]);
                seq->setNoteClockDiv(t, enoDivs[t]);
            }
        }
        orchestrateActiveTracks(seq, true, baseStyle);
        applySceneArcRecipe(seq, seqGen.sceneStyle, seqGen.spice);
        generateMultiSceneVariations(seq);
        setLastActionMsg("Full: ", seqGenGetStyleLabel());
    }
}

void seqGenActionMutate(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;

    if (seqGen.target < NUMBER_OF_TIMBRES) {
        uint8_t t = seqGen.target;
        saveUndoTracks(seq, (uint8_t) (1u << t));
        mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, false);
        setLastActionMsg("Mutated track", 0);
    } else if (seqGen.target == SEQ_GEN_TARGET_ALL6) {
        saveUndoTracks(seq, 0x3Fu);
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if (trackHasNotes(seq, t)) {
                mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, false);
            }
        }
        setLastActionMsg("Mutated tracks", 0);
    } else if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGen.undoValid = 0u;
        saveUndoScenes();
        mutateExistingScenes(seq, seqGen.mutPct);
        setLastActionMsg("Mutated S1-S4", 0);
    } else { // All+Scn
        saveUndoTracks(seq, 0x3Fu);
        saveUndoScenes();
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if (trackHasNotes(seq, t)) {
                mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, false);
            }
        }
        mutateExistingScenes(seq, seqGen.mutPct);
        setLastActionMsg("Mutated All+Scn", 0);
    }
}

void seqGenActionNotes(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGenActionMutate(seq);
        return;
    }
    uint8_t mask = (seqGen.target < NUMBER_OF_TIMBRES) ? (uint8_t) (1u << seqGen.target) : 0x3Fu;
    saveUndoTracks(seq, mask);
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((mask & (1u << t)) != 0u && trackHasNotes(seq, t)) {
            mutateSingleTrack(seq, t, (uint8_t) (seqGen.mutPct + 15u), seqGen.spice, true, false);
        }
    }
    setLastActionMsg("Notes varied", 0);
}

void seqGenActionRhythm(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return;
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        seqGenActionMutate(seq);
        return;
    }
    uint8_t mask = (seqGen.target < NUMBER_OF_TIMBRES) ? (uint8_t) (1u << seqGen.target) : 0x3Fu;
    saveUndoTracks(seq, mask);
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if ((mask & (1u << t)) != 0u && trackHasNotes(seq, t)) {
            mutateSingleTrack(seq, t, seqGen.mutPct, seqGen.spice, false, true);
        }
    }
    setLastActionMsg("Rhythm shifted", 0);
}

void seqGenActionUndo(Sequencer *seq) {
    ensureInit();
    if (seq == 0 || seqGen.undoValid == 0u) return;

    if ((seqGen.undoValid & 1u) != 0u) {
        for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
            if ((seqGen.undoTrackMask & (1u << t)) != 0u) {
                uint8_t seqId = seq->getInstrumentStepSeq(t);
                StepSeqValue *bridge = seq->getSharedGridBridgeBuf();
                seq->unpackSequenceToGrid(seqId, bridge, seqGen.uniqueCounter);
                uint8_t packSteps = (seqGen.undoNoteSteps[t] >= 1u && seqGen.undoNoteSteps[t] <= 64u)
                    ? seqGen.undoNoteSteps[t]
                    : seq->getNoteSteps(t);
                seq->packGridToSequence(seqId, seqGen.undoSteps[t], packSteps);
                memcpy(seqGen.undoSteps[t], bridge, sizeof(StepSeqValue) * 256u);
                uint8_t curDiv = seq->getNoteClockDiv(t);
                seq->setNoteClockDiv(t, seqGen.undoNoteDiv[t]);
                seqGen.undoNoteDiv[t] = curDiv;
                uint8_t curSteps = seq->getNoteSteps(t);
                if (seqGen.undoNoteSteps[t] >= 1u && seqGen.undoNoteSteps[t] <= 64u) {
                    seq->setNoteSteps(t, seqGen.undoNoteSteps[t]);
                }
                seqGen.undoNoteSteps[t] = curSteps;
                uint8_t curHarm = seq->getTrackHarmMode(t);
                seq->setTrackHarmMode(t, seqGen.undoHarmMode[t]);
                seqGen.undoHarmMode[t] = curHarm;
                uint8_t curRole = seq->getTimbreVoiceRole(t);
                seq->setTimbreVoiceRole(t, seqGen.undoVoiceRole[t]);
                seqGen.undoVoiceRole[t] = curRole;
                SeqTrackProfile curProf = seq->getTrackProfile(t);
                seq->setTrackProfile(t, seqGen.undoProfiles[t]);
                seqGen.undoProfiles[t] = curProf;
                refreshTrackStepActivated(seq, t);
            }
        }
        SeqHarmonicGrid curGrid = seq->getHarmonicGrid();
        seq->setHarmonicGrid(seqGen.undoHarmGrid);
        seqGen.undoHarmGrid = curGrid;
    }
    if ((seqGen.undoValid & 2u) != 0u) {
        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            SeqScene tmp = seqExtra.scenes[sc];
            seqExtra.scenes[sc] = seqGen.undoScenes[sc];
            seqGen.undoScenes[sc] = tmp;
        }
        uint8_t active = seq->getActiveScene();
        if (active < SEQ_SCENE_COUNT && seqExtra.scenes[active].valid != 0u) {
            seq->applyGeneratedScene(active);
        }
    }
    seqGen.undoSwapped ^= 1u;
    setLastActionMsg(seqGen.undoSwapped ? "Orig restored" : "Re-applied", 0);
}

// ---------------------------------------------------------------------------
// Auto-Evolve Engine Hooks (Scheduled by Sequencer, Executed in Main Loop)
// ---------------------------------------------------------------------------
void seqGenCaptureAnchor(Sequencer *seq, uint8_t track) {
    ensureInit();
    if (seq != 0 && track < NUMBER_OF_TIMBRES && trackHasNotes(seq, track)) {
        saveAnchorTrack(seq, track);
    }
}

void seqGenInvalidateAnchor(uint8_t track) {
    if (!seqGenInitialized || track >= NUMBER_OF_TIMBRES) {
        return;
    }
    seqGen.anchorValidMask &= (uint8_t) (~(1u << track));
}

bool seqGenEvolveTrack(Sequencer *seq, uint8_t track, uint8_t mode, uint8_t mutPct) {
    ensureInit();
    if (seq == 0 || track >= NUMBER_OF_TIMBRES || mode == SEQ_EVO_OFF) {
        return false;
    }
    if (mode >= SEQ_EVO_ORBIT_1B) {
        // Orbit mode: restore anchor before applying fresh micro-mutation
        if ((seqGen.anchorValidMask & (1u << track)) != 0u) {
            uint8_t st = seq->getNoteSteps(track);
            uint16_t lim = (uint16_t) st * 4u;
            if (lim > 256u) lim = 256u;
            if (seqGen.spice < 50u) {
                pruneRatchetsInTrack(seqGen.anchorSteps[track], st, lim, seqGen.spice);
            }
            seq->packGridToSequence(seq->getInstrumentStepSeq(track), seqGen.anchorSteps[track], st);
        } else if (trackHasNotes(seq, track)) {
            saveAnchorTrack(seq, track);
        }
    } else {
        // Drift mode: capture anchor if missing, and apply gentle elastic pullback so low Mut%
        // doesn't accumulate unbounded mutations over time.
        if ((seqGen.anchorValidMask & (1u << track)) == 0u && trackHasNotes(seq, track)) {
            saveAnchorTrack(seq, track);
        }
        uint8_t steps = seq->getNoteSteps(track);
        uint16_t scaled = (uint16_t) steps * (uint16_t) mutPct;
        if (scaled < 100u && seqGenRandRange(100u) >= (uint32_t) scaled) {
            // Even when skipping a new mutation, clean excess ratchets if Spice was lowered
            uint16_t lim = (uint16_t) steps * 4u;
            if (lim > 256u) lim = 256u;
            pruneRatchetsOnTrack(seq, track, steps, lim, seqGen.spice);
            return false;
        }
        // Elastic drift: restore 1 self-contained 16th-note slot from anchor to prevent runaway drift
        if ((seqGen.anchorValidMask & (1u << track)) != 0u && steps > 0u) {
            uint8_t seqId = seq->getInstrumentStepSeq(track);
            StepSeqValue *buf = seq->getSharedGridBridgeBuf();
            seq->unpackSequenceToGrid(seqId, buf, seqGen.uniqueCounter);
            uint16_t lim = (uint16_t) steps * 4u;
            if (lim > 256u) lim = 256u;
            uint8_t s = (uint8_t) seqGenRandRange(steps);
            if (isStepSlotSwappable(buf, s, lim) && isStepSlotSwappable(seqGen.anchorSteps[track], s, lim)) {
                for (uint8_t sub = 0u; sub < 4u; ++sub) {
                    buf[s * 4u + sub] = seqGen.anchorSteps[track][s * 4u + sub];
                }
                seq->packGridToSequence(seqId, buf, steps);
            }
        }
    }
    if (!trackHasNotes(seq, track)) {
        return false;
    }
    mutateSingleTrack(seq, track, mutPct, seqGen.spice, false, false);
    // If user was viewing a restored Undo state (Redo pending), invalidate stale Redo
    // so pressing Undo/Redo never silently overwrites the fresh Auto-Evolve state.
    if (seqGen.undoSwapped != 0u && (seqGen.undoValid & 1u) != 0u
            && (seqGen.undoTrackMask & (1u << track)) != 0u) {
        seqGen.undoValid &= (uint8_t) (~1u);
        seqGen.undoSwapped = 0u;
    }
    return true;
}

// ---------------------------------------------------------------------------
// UI Query Helpers
// ---------------------------------------------------------------------------
uint8_t seqGenGetTarget() {
    ensureInit();
    return seqGen.target;
}

bool seqGenIsTargetSceneMode() {
    ensureInit();
    return (seqGen.target == SEQ_GEN_TARGET_SCENES || seqGen.target == SEQ_GEN_TARGET_ALL_AND_SCENES);
}

const char* seqGenGetTargetLabel(char *buf) {
    ensureInit();
    if (seqGen.target < NUMBER_OF_TIMBRES) {
        buf[0] = 'T';
        buf[1] = 'r';
        buf[2] = 'k';
        buf[3] = ' ';
        buf[4] = (char) ('1' + seqGen.target);
        buf[5] = '\0';
        return buf;
    }
    if (seqGen.target == SEQ_GEN_TARGET_ALL6) return "All 6";
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) return "Scenes";
    return "All+Scn";
}

const char* seqGenGetStyleLabel() {
    ensureInit();
    if (seqGenIsTargetSceneMode()) {
        if (seqGen.sceneStyle < SEQ_SCENE_RECIPE_COUNT) {
            return sceneArcRecipes[seqGen.sceneStyle].name;
        }
        return "RandArc";
    }
    uint8_t st = seqGen.trackStyle;
    if (st >= SEQ_GEN_TRACK_STYLE_COUNT) {
        st = SEQ_GEN_STYLE_AUTO;
        seqGen.trackStyle = st;
    }
    return trackStyleLabels[st];
}

uint8_t seqGenGetDensity() {
    ensureInit();
    return seqGen.density;
}

uint8_t seqGenGetMutPct() {
    ensureInit();
    return seqGen.mutPct;
}

uint8_t seqGenGetSpice() {
    ensureInit();
    return seqGen.spice;
}

const char* seqGenGetEvolveLabel(Sequencer *seq) {
    ensureInit();
    bool mixed = false;
    uint8_t mode = getActiveEvolveForTarget(seq, &mixed);
    if (mixed) return "Mix";
    return (mode < SEQ_EVO_COUNT) ? evolveLabels[mode] : "Off";
}

bool seqGenTargetHasData(Sequencer *seq) {
    ensureInit();
    if (seq == 0) return false;
    if (seqGen.target < NUMBER_OF_TIMBRES) {
        return trackHasNotes(seq, seqGen.target);
    }
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        for (uint8_t sc = 0; sc < SEQ_SCENE_COUNT; ++sc) {
            if (seq->isSceneValid(sc)) return true;
        }
        return false;
    }
    for (uint8_t t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (trackHasNotes(seq, t)) return true;
    }
    return false;
}

bool seqGenCanUndo() {
    ensureInit();
    return (seqGen.undoValid != 0u);
}

bool seqGenIsUndoSwapped() {
    ensureInit();
    return (seqGen.undoSwapped != 0u);
}

bool seqGenIsTargetScenesOnly() {
    ensureInit();
    return (seqGen.target == SEQ_GEN_TARGET_SCENES);
}

const char* seqGenGetStatusBadge(Sequencer *seq) {
    ensureInit();
    if (seqGen.target == SEQ_GEN_TARGET_SCENES) {
        return seqGenTargetHasData(seq) ? "SCNS" : "EMPTY";
    }
    return seqGenTargetHasData(seq) ? "DATA" : "EMPTY";
}

const char* seqGenGetLastActionMsg() {
    ensureInit();
    return seqGen.lastActionMsg;
}

void seqGenGetScaleLabel(Sequencer *seq, char *buf) {
    if (seq == 0) {
        buf[0] = '\0';
        return;
    }
    uint8_t r = seq->getScaleRoot() % 12u;
    uint8_t st = seq->getScaleType();
    if (st >= SEQ_SCALE_COUNT) st = 0u;
    const char *rn = genRootNames[r];
    const char *sn = genScaleNames[st];
    int i = 0;
    while (rn[i] != '\0' && i < 3) {
        buf[i] = rn[i];
        ++i;
    }
    buf[i++] = ' ';
    int j = 0;
    while (sn[j] != '\0' && i < 8) {
        buf[i++] = sn[j++];
    }
    buf[i] = '\0';
}

void seqGenGetPreviewStep(Sequencer *seq, uint8_t stepIdx, uint8_t &velOut, bool &isChordOut) {
    velOut = 0u;
    isChordOut = false;
    if (seq == 0 || stepIdx >= 16u) return;
    uint8_t t = (seqGen.target < NUMBER_OF_TIMBRES) ? seqGen.target : 0u;
    if (seqGen.target >= NUMBER_OF_TIMBRES) {
        // Preview the first active track that has notes (or track 0)
        for (uint8_t k = 0; k < NUMBER_OF_TIMBRES; ++k) {
            if (trackHasNotes(seq, k)) {
                t = k;
                break;
            }
        }
    }
    SeqEvent evs[2];
    int n = seq->seqCollectStepEvents(seq->getInstrumentStepSeq(t), stepIdx, evs, 0, 2);
    if (n <= 0) return;
    if (evs[0].note >= SEQ_STEP_SUB_BASE && evs[0].note < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT)) {
        velOut = 112u;
        isChordOut = true;
        return;
    }
    velOut = evs[0].vel;
    isChordOut = (n > 1);
}
