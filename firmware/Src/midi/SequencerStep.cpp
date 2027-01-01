/*
 * SequencerStep.cpp — SEQ V3 Unified Event Pool (SeqEvent), SeqPending Gate/Ratchet
 * Scheduler, Monotonic Horizon Playback, Elektron Micro-Timing, Digitakt II Trig
 * Conditions, Scale Quantizer, Hypersteps (Sub 1..6), & Step Tools.
 *
 * 0 bytes DTCMRAM: pools live in .ram_d3; Undo/Bridge buffers live in .ram_d1.
 */

#include "SequencerInternal.h"
#include "Synth.h"
#include "FMDisplaySequencer.h"
#include "ff.h"
#include "stm32h7xx_hal.h"
#include <string.h>

// ---------------------------------------------------------------------------
// ISR-Safe Critical Section (masks SysTick only — never masks Audio SAI DMA)
// ---------------------------------------------------------------------------
struct TickIntGuard {
    uint32_t saved;
    TickIntGuard() {
        saved = SysTick->CTRL & SysTick_CTRL_TICKINT_Msk;
        SysTick->CTRL &= ~SysTick_CTRL_TICKINT_Msk;
    }
    ~TickIntGuard() {
        if (saved != 0u) {
            SysTick->CTRL |= SysTick_CTRL_TICKINT_Msk;
        }
    }
};

// ---------------------------------------------------------------------------
// Scale Masks & Harmony Helpers
// ---------------------------------------------------------------------------
const uint16_t seqScaleMasks[SEQ_SCALE_COUNT] = {
    0x0FFFu, // 0: Chromatic (Off)
    0x0AB5u, // 1: Major          (0,2,4,5,7,9,11)
    0x05ADu, // 2: Natural Minor  (0,2,3,5,7,8,10)
    0x06ADu, // 3: Dorian         (0,2,3,5,7,9,10)
    0x05ABu, // 4: Phrygian       (0,1,3,5,7,8,10)
    0x0AC5u, // 5: Lydian         (0,2,4,6,7,9,11)
    0x06B5u, // 6: Mixolydian     (0,2,4,5,7,9,10)
    0x09ADu, // 7: Harmonic Minor (0,2,3,5,7,8,11)
    0x04A9u, // 8: Pentatonic Min (0,3,5,7,10)
    0x0295u  // 9: Pentatonic Maj (0,2,4,7,9)
};

static inline const SeqHarmonicSlot* getActiveLiveHarmonicSlot() {
    if (seqExtra.liveChordActive != 0u && seqExtra.liveChordSlot.noteCount > 0u) {
        return &seqExtra.liveChordSlot;
    }
    if (seqExtra.harmGrid.valid == 0u) {
        return 0;
    }
    uint16_t slotSteps = (seqExtra.harmGrid.slotRealSteps >= 4u) ? seqExtra.harmGrid.slotRealSteps : 16u;
    uint32_t realStep = seqExtra.absTick >> 6; // 64 absTicks = 1 sixteenth-note step
    uint8_t slotIdx = (uint8_t) ((realStep / (uint32_t) slotSteps) & 3u);
    return &seqExtra.harmGrid.slots[slotIdx];
}

static inline uint8_t quantizeNoteToScale(uint8_t instrument, int16_t pitch) {
    if (pitch < 1) pitch = 1;
    if (pitch > 126) pitch = 126;
    if (instrument >= NUMBER_OF_TIMBRES || seqExtra.tracks[instrument].harmFollow == SEQ_HARM_OFF) {
        return (uint8_t) pitch;
    }
    uint8_t hMode = seqExtra.tracks[instrument].harmFollow;
    uint8_t overrideRoot = 0xFFu;
    uint16_t overrideMask = 0u;

    if (seqExtra.liveChordActive != 0u && seqExtra.liveChordMask != 0u) {
        uint8_t rootPc = (uint8_t) (seqExtra.liveChordSlot.rootMidi % 12u);
        uint16_t absMask = seqExtra.liveChordMask & 0x0FFFu;
        uint16_t relChord = (uint16_t) (((absMask >> rootPc) | (absMask << (12u - rootPc))) & 0x0FFFu);

        if (hMode == SEQ_HARM_CHORD && seqExtra.liveChordSlot.noteCount >= 2u) {
            int pPc = (int) pitch % 12;
            if (absMask & (1u << pPc)) {
                return (uint8_t) pitch;
            }
            for (int d = 1; d <= 6; ++d) {
                int downPc = (pPc - d + 12) % 12;
                if ((absMask & (1u << downPc)) && (pitch - d >= 1)) {
                    return (uint8_t) (pitch - d);
                }
                int upPc = (pPc + d) % 12;
                if ((absMask & (1u << upPc)) && (pitch + d <= 126)) {
                    return (uint8_t) (pitch + d);
                }
            }
            return (uint8_t) pitch;
        }

        overrideRoot = rootPc;
        uint8_t st = seqExtra.globalScale & 0x0Fu;
        uint16_t baseScale = (st > 0u && st < SEQ_SCALE_COUNT) ? seqScaleMasks[st] : seqScaleMasks[1];
        if (seqExtra.liveChordSlot.noteCount >= 2u) {
            bool hasm3 = (relChord & (1u << 3)) != 0u;
            bool hasM3 = (relChord & (1u << 4)) != 0u;
            if (hasm3 && !hasM3 && (baseScale & (1u << 4))) {
                baseScale = seqScaleMasks[2];
            } else if (hasM3 && !hasm3 && (baseScale & (1u << 3))) {
                baseScale = seqScaleMasks[1];
            }
            overrideMask = (uint16_t) ((baseScale | relChord) & 0x0FFFu);
        } else {
            overrideMask = baseScale;
        }
    } else if (hMode == SEQ_HARM_CHORD) {
        const SeqHarmonicSlot *sl = getActiveLiveHarmonicSlot();
        if (sl != 0 && sl->noteCount > 0u) {
            int pPc = (int) pitch % 12;
            for (uint8_t i = 0u; i < sl->noteCount; ++i) {
                if (((int) sl->notes[i] % 12) == pPc) {
                    return (uint8_t) pitch;
                }
            }
        }
    }

    uint16_t mask = overrideMask;
    uint8_t root = overrideRoot;
    if (mask == 0u) {
        uint8_t packed = seqExtra.globalScale;
        uint8_t st = packed & 0x0Fu;
        if (st == 0 || st >= SEQ_SCALE_COUNT) {
            return (uint8_t) pitch;
        }
        mask = seqScaleMasks[st];
        root = (uint8_t) (((packed >> 4) & 0x0Fu) % 12u);
    }
    int pc = ((int) pitch - (int) root) % 12;
    if (pc < 0) pc += 12;
    if (mask & (1u << pc)) {
        return (uint8_t) pitch;
    }
    for (int d = 1; d <= 6; ++d) {
        int downPc = (pc - d + 12) % 12;
        if ((mask & (1u << downPc)) && (pitch - d >= 1)) {
            return (uint8_t) (pitch - d);
        }
        int upPc = (pc + d) % 12;
        if ((mask & (1u << upPc)) && (pitch + d <= 126)) {
            return (uint8_t) (pitch + d);
        }
    }
    return (uint8_t) pitch;
}

uint8_t Sequencer::applyTrackPitch(uint8_t instrument, uint8_t rawNote, int8_t extraTrp) const {
    // Preserve GM drum note mapping & Kick Sidechain (n7 == 35/36) on all kit engines
    if (isTimbreKitEngine(instrument)) {
        return rawNote;
    }
    uint8_t hMode = (instrument < NUMBER_OF_TIMBRES) ? seqExtra.tracks[instrument].harmFollow : (uint8_t) SEQ_HARM_OFF;
    int16_t sceneTrp = (hMode != SEQ_HARM_OFF) ? (int16_t) seqExtra.globalTranspose : 0;
    int16_t chordTrp = 0;
    bool followLive = (seqExtra.liveChordActive != 0u && seqExtra.liveChordMask != 0u && hMode != SEQ_HARM_OFF);
    if (hMode == SEQ_HARM_CHORD || followLive) {
        const SeqHarmonicSlot *sl = getActiveLiveHarmonicSlot();
        if (sl != 0) {
            int16_t refRoot = (seqExtra.harmGrid.valid != 0u && hMode == SEQ_HARM_CHORD)
                ? (int16_t) seqExtra.harmGrid.slots[0].rootMidi
                : (int16_t) (60u + (((seqExtra.globalScale >> 4) & 0x0Fu) % 12u));
            chordTrp = (int16_t) sl->rootMidi - refRoot;
            while (chordTrp > 6) chordTrp -= 12;
            while (chordTrp < -6) chordTrp += 12;
        }
    }
    int16_t pitch = (int16_t) rawNote + (int16_t) transpose_[instrument] + sceneTrp + chordTrp + (int16_t) extraTrp;
    return quantizeNoteToScale(instrument, pitch);
}

static inline uint8_t applyGlobalVel(uint8_t vel, int8_t ctrlAllVelOff) {
    if (vel == 0) return 0;
    int v = (int) vel + (int) ctrlAllVelOff;
    if (v < 1) v = 1;
    else if (v > 127) v = 127;
    uint8_t pct = seqExtra.globalVelPct;
    if (pct != 100u) {
        v = (v * (int) pct + 50) / 100;
        if (v < 1) v = 1;
        else if (v > 127) v = 127;
    }
    return (uint8_t) v;
}

// ---------------------------------------------------------------------------
// Gate Code <-> Ticks Conversion
//   0      -> 16 ticks (1/64)
//   1..8   -> code * 16 ticks (16..128, default 4 = 64 = 1/16 step)
//   9..61  -> (code - 6) * 64 ticks (3..55 sixteenths)
//   62     -> 4096 ticks (4 bars)
//   63     -> SEQ_GATE_TIE (legato slide / tie)
// ---------------------------------------------------------------------------
uint16_t seqGateCodeToTicks(uint8_t gateCode) {
    uint8_t c = gateCode & 0x3Fu;
    if (c == 0u) return 16u;
    if (c <= 8u) return (uint16_t) c * 16u;
    if (c <= 61u) return (uint16_t) (c - 6u) * 64u;
    return 4096u;
}

uint8_t seqTicksToGateCode(uint32_t ticks) {
    if (ticks <= 16u) return 1u;
    if (ticks <= 128u) {
        uint32_t c = (ticks + 8u) / 16u;
        return (uint8_t) (c < 1u ? 1u : (c > 8u ? 8u : c));
    }
    if (ticks <= 3520u) {
        uint32_t steps = (ticks + 32u) / 64u;
        uint32_t c = steps + 6u;
        return (uint8_t) (c < 9u ? 9u : (c > 61u ? 61u : c));
    }
    return 62u;
}

static inline int clampInt(int v, int lo, int hi) {
    return (v < lo) ? lo : ((v > hi) ? hi : v);
}

static inline bool isHyperstepNote(uint8_t note) {
    return (note >= SEQ_STEP_SUB_BASE && note < (SEQ_STEP_SUB_BASE + SEQ_SUB_COUNT));
}

// ---------------------------------------------------------------------------
// Shared .ram_d1 Bridge & Step Tools Undo Buffers (net delta: 0 B in .ram_d1)
// ---------------------------------------------------------------------------
static StepSeqValue seqGridBridgeBuf[256]   __attribute__((section(".ram_d1")));
static SeqDiskEvent seqToolsUndoEvents[256] __attribute__((section(".ram_d1")));
static uint8_t      seqToolsUndoSeqId = 0xFFu;
static uint16_t     seqToolsUndoCount = 0u;
static uint8_t      seqToolsUndoQuantGrid = 0u;
static uint8_t      seqToolsUndoQuantStr  = 100u;

StepSeqValue* Sequencer::getSharedGridBridgeBuf() {
    return seqGridBridgeBuf;
}

// ---------------------------------------------------------------------------
// SEQ V3 Unified Event Pool (O(1) Linked-List, Zombie-Safe)
// ---------------------------------------------------------------------------
void Sequencer::seqInitPool() {
    TickIntGuard g;
    memset(seqEvents, 0, sizeof(seqEvents));
    for (uint16_t i = 1u; i < SEQ_EVENT_POOL_SIZE; ++i) {
        seqEvents[i].next = (i + 1u < SEQ_EVENT_POOL_SIZE) ? (uint16_t) (i + 1u) : 0u;
        seqEvents[i].flags = SEQ_EVT_FLAG_ZOMBIE;
    }
    for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
        seqExtra.seqHead[s] = 0u;
    }
    seqExtra.seqFreeHead = 1u;
    seqExtra.seqActiveCount = 0u;
    seqExtra.seqZombieDirty = 0u;

    memset(seqPending, 0, sizeof(seqPending));
    for (uint8_t i = 1u; i < SEQ_PENDING_POOL_SIZE; ++i) {
        seqPending[i].next = (i + 1u < SEQ_PENDING_POOL_SIZE) ? (uint8_t) (i + 1u) : 0u;
    }
    seqExtra.seqPendingHead = 0u;
    seqExtra.seqPendingFreeHead = 1u;
}

void Sequencer::seqSweepZombies() {
    if (seqExtra.seqZombieDirty == 0u) {
        return;
    }
    TickIntGuard g;
    for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
        uint16_t prev = 0u;
        uint16_t cur = seqExtra.seqHead[s];
        while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
            uint16_t nxt = seqEvents[cur].next;
            if ((seqEvents[cur].flags & SEQ_EVT_FLAG_ZOMBIE) != 0u) {
                if (prev == 0u) {
                    seqExtra.seqHead[s] = nxt;
                } else {
                    seqEvents[prev].next = nxt;
                }
                seqEvents[cur].next = seqExtra.seqFreeHead;
                seqExtra.seqFreeHead = cur;
                if (seqExtra.seqActiveCount > 0u) {
                    seqExtra.seqActiveCount--;
                }
            } else {
                prev = cur;
            }
            cur = nxt;
        }
    }
    seqExtra.seqZombieDirty = 0u;
}

void Sequencer::seqClearSequence(uint8_t seqId) {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES) return;
    TickIntGuard g;
    uint16_t cur = seqExtra.seqHead[seqId];
    seqExtra.seqHead[seqId] = 0u;
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        uint16_t nxt = seqEvents[cur].next;
        seqEvents[cur].flags = SEQ_EVT_FLAG_ZOMBIE;
        seqEvents[cur].next = seqExtra.seqFreeHead;
        seqExtra.seqFreeHead = cur;
        if (seqExtra.seqActiveCount > 0u) {
            seqExtra.seqActiveCount--;
        }
        cur = nxt;
    }
    stepActivated_[seqId] = false;
}

static inline int eventSortCompare(uint8_t sA, int8_t mA, uint8_t nA,
                                   uint8_t sB, int8_t mB, uint8_t nB) {
    if (sA != sB) return (int) sA - (int) sB;
    if (mA != mB) return (int) mA - (int) mB;
    return (int) nA - (int) nB;
}

uint16_t Sequencer::seqAddEvent(uint8_t seqId, uint8_t step, int8_t microOffset, uint8_t note,
                                uint8_t vel, uint8_t gateFlags, uint8_t cond, uint8_t flags) {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES || step >= 64u || vel == 0u || note == 0u) {
        return 0u;
    }
    if (microOffset < -32) microOffset = -32;
    else if (microOffset > 32) microOffset = 32;
    if (vel > 127u) vel = 127u;
    if (note > 133u) note = 127u;

    if (seqExtra.seqFreeHead == 0u && seqExtra.seqZombieDirty != 0u) {
        seqSweepZombies();
    }

    TickIntGuard g;
    // Update existing non-zombie event on same (step, note) if microOffset is close (< 8 ticks)
    uint16_t scan = seqExtra.seqHead[seqId];
    while (scan != 0u && scan < SEQ_EVENT_POOL_SIZE) {
        SeqEvent &e = seqEvents[scan];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && e.step == step && e.note == note) {
            int diff = (int) e.microOffset - (int) microOffset;
            if (diff < 0) diff = -diff;
            if (diff < 8) {
                e.microOffset = microOffset;
                e.vel = vel;
                e.gateFlags = gateFlags;
                e.cond = cond;
                e.flags = (uint8_t) (flags & (uint8_t) ~SEQ_EVT_FLAG_ZOMBIE);
                return scan;
            }
        }
        if (e.step > step) break;
        scan = e.next;
    }

    uint16_t newIdx = seqExtra.seqFreeHead;
    if (newIdx == 0u || newIdx >= SEQ_EVENT_POOL_SIZE) {
        return 0u; // Pool full!
    }
    seqExtra.seqFreeHead = seqEvents[newIdx].next;

    // Populate all fields completely and issue memory barrier before linking
    SeqEvent &ev = seqEvents[newIdx];
    ev.step = step;
    ev.microOffset = microOffset;
    ev.note = note;
    ev.vel = vel;
    ev.gateFlags = gateFlags;
    ev.cond = cond;
    ev.flags = (uint8_t) (flags & (uint8_t) ~SEQ_EVT_FLAG_ZOMBIE);
    ev.reserved = 0u;

    // Insert sorted by (step, microOffset, note)
    uint16_t prev = 0u;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        const SeqEvent &ce = seqEvents[cur];
        if (eventSortCompare(step, microOffset, note, ce.step, ce.microOffset, ce.note) < 0) {
            break;
        }
        prev = cur;
        cur = ce.next;
    }
    ev.next = cur;
    __DMB();
    if (prev == 0u) {
        seqExtra.seqHead[seqId] = newIdx;
    } else {
        seqEvents[prev].next = newIdx;
    }
    seqExtra.seqActiveCount++;
    return newIdx;
}

bool Sequencer::seqRemoveEventAt(uint8_t seqId, uint8_t step, uint8_t noteFilter) {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES || step >= 64u) {
        return false;
    }
    bool removed = false;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        SeqEvent &ev = seqEvents[cur];
        if ((ev.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && ev.step == step) {
            if (noteFilter == 0xFFu || ev.note == noteFilter) {
                ev.flags |= SEQ_EVT_FLAG_ZOMBIE;
                seqExtra.seqZombieDirty = 1u;
                removed = true;
            }
        }
        if (ev.step > step) break;
        cur = ev.next;
    }
    if (removed) {
        seqSweepZombies();
        stepActivated_[seqId] = seqSequenceHasEvents(seqId);
    }
    return removed;
}

int Sequencer::seqCollectStepEvents(uint8_t seqId, uint8_t step, SeqEvent *outEvents,
                                    uint16_t *outIndices, int maxOut) const {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES || step >= 64u || maxOut <= 0) {
        return 0;
    }
    int count = 0;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE && count < maxOut) {
        const SeqEvent &ev = seqEvents[cur];
        if (ev.step > step) break;
        if (ev.step == step && (ev.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u) {
            if (outEvents != 0) outEvents[count] = ev;
            if (outIndices != 0) outIndices[count] = cur;
            count++;
        }
        cur = ev.next;
    }
    return count;
}

bool Sequencer::seqSequenceHasEvents(uint8_t seqId) const {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES) return false;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        if ((seqEvents[cur].flags & SEQ_EVT_FLAG_ZOMBIE) == 0u) {
            return true;
        }
        cur = seqEvents[cur].next;
    }
    return false;
}

uint16_t Sequencer::seqCountSequenceEvents(uint8_t seqId) const {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES) return 0u;
    uint16_t count = 0u;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        if ((seqEvents[cur].flags & SEQ_EVT_FLAG_ZOMBIE) == 0u) {
            count++;
        }
        cur = seqEvents[cur].next;
    }
    return count;
}

uint16_t Sequencer::seqGetActiveEventCount() const {
    return seqExtra.seqActiveCount;
}

uint16_t Sequencer::seqGetHead(uint8_t seqId) const {
    return (seqId < NUMBER_OF_STEP_SEQUENCES) ? seqExtra.seqHead[seqId] : 0u;
}

bool Sequencer::seqCopySequence(uint8_t srcSeqId, uint8_t dstSeqId) {
    if (srcSeqId >= NUMBER_OF_STEP_SEQUENCES || dstSeqId >= NUMBER_OF_STEP_SEQUENCES || srcSeqId == dstSeqId) {
        return false;
    }
    seqSweepZombies();
    seqClearSequence(dstSeqId);
    uint16_t cur = seqExtra.seqHead[srcSeqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        const SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u) {
            if (seqAddEvent(dstSeqId, e.step, e.microOffset, e.note, e.vel, e.gateFlags, e.cond, e.flags) == 0u) {
                stepActivated_[dstSeqId] = seqSequenceHasEvents(dstSeqId);
                return false;
            }
        }
        cur = e.next;
    }
    stepActivated_[dstSeqId] = seqSequenceHasEvents(dstSeqId);
    return true;
}

void Sequencer::seqRotateSequence(uint8_t seqId, int deltaSteps, uint8_t loopSteps) {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES || deltaSteps == 0 || loopSteps < 1u) {
        return;
    }
    if (loopSteps > 64u) loopSteps = 64u;
    seqSweepZombies();
    SeqDiskEvent *scratch = (SeqDiskEvent *) seqGridBridgeBuf;
    int count = 0;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE && count < 256) {
        const SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u) {
            int ns = ((int) e.step + deltaSteps) % (int) loopSteps;
            if (ns < 0) ns += (int) loopSteps;
            scratch[count].seqId = seqId;
            scratch[count].step = (uint8_t) ns;
            scratch[count].microOffset = e.microOffset;
            scratch[count].note = e.note;
            scratch[count].vel = e.vel;
            scratch[count].gateFlags = e.gateFlags;
            scratch[count].cond = e.cond;
            scratch[count].flags = e.flags;
            count++;
        }
        cur = e.next;
    }
    if (count == 0) return;
    seqClearSequence(seqId);
    for (int i = 0; i < count; ++i) {
        const SeqDiskEvent &d = scratch[i];
        seqAddEvent(seqId, d.step, d.microOffset, d.note, d.vel, d.gateFlags, d.cond, d.flags);
    }
    stepActivated_[seqId] = (count > 0);
}

// ---------------------------------------------------------------------------
// Grid Bridge (for SequencerGenerator & V1/V2 .seq Migration — main loop)
// ---------------------------------------------------------------------------
void Sequencer::unpackSequenceToGrid(uint8_t seqId, StepSeqValue outGrid[256], uint16_t &uidGen) const {
    memset(outGrid, 0, sizeof(StepSeqValue) * 256u);
    if (seqId >= NUMBER_OF_STEP_SEQUENCES) return;

    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        const SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && e.step < 64u && e.vel > 0u) {
            int subStart = (int) e.step * 4 + (int) ((e.microOffset + (e.microOffset >= 0 ? 8 : -8)) / 16);
            if (subStart < 0) subStart = 0;
            if (subStart > 255) subStart = 255;

            uint8_t gCode = (uint8_t) (e.gateFlags & 0x3Fu);
            uint8_t ratch = (uint8_t) ((e.gateFlags >> 6) & 0x03u);
            if (ratch > 0u) {
                // Expand ratchet into substeps so legacy generator helpers see it
                int nHits = (int) ratch + 1;
                int span = (gCode == SEQ_GATE_TIE) ? 4 : clampInt((int) (seqGateCodeToTicks(gCode) / 16u), 1, 16);
                int stride = (span / nHits);
                if (stride < 1) stride = 1;
                for (int h = 0; h < nHits; ++h) {
                    int pos = subStart + h * stride;
                    if (pos >= 256) break;
                    StepSeqValue &cell = outGrid[pos];
                    if (cell.values[2] == 0u) {
                        cell.unique = ++uidGen;
                        if (cell.unique == 0u) cell.unique = ++uidGen;
                        cell.values[2] = e.vel;
                    }
                    for (int n = 0; n < 5; ++n) {
                        if (cell.values[3 + n] == 0u) {
                            cell.values[3 + n] = e.note;
                            break;
                        }
                    }
                }
            } else {
                int lenSub = (gCode == SEQ_GATE_TIE) ? 4 : clampInt((int) (seqGateCodeToTicks(gCode) / 16u), 1, 64);
                // Merge chord notes into existing slot at subStart if compatible
                StepSeqValue &headCell = outGrid[subStart];
                uint16_t uid = headCell.unique;
                if (uid == 0u) {
                    uid = ++uidGen;
                    if (uid == 0u) uid = ++uidGen;
                }
                int noteSlot = -1;
                for (int n = 0; n < 5; ++n) {
                    if (headCell.values[3 + n] == e.note) { noteSlot = n; break; }
                    if (headCell.values[3 + n] == 0u && noteSlot < 0) { noteSlot = n; }
                }
                if (noteSlot >= 0) {
                    for (int k = 0; k < lenSub && (subStart + k) < 256; ++k) {
                        StepSeqValue &c = outGrid[subStart + k];
                        c.unique = uid;
                        if (c.values[2] == 0u) c.values[2] = e.vel;
                        c.values[3 + noteSlot] = e.note;
                    }
                }
            }
        }
        cur = e.next;
    }
}

void Sequencer::packGridToSequence(uint8_t seqId, const StepSeqValue inGrid[256], uint8_t maxSteps) {
    if (seqId >= NUMBER_OF_STEP_SEQUENCES) return;
    if (maxSteps < 1u) maxSteps = 1u;
    if (maxSteps > 64u) maxSteps = 64u;
    uint16_t lim = (uint16_t) maxSteps * 4u;
    if (lim > 256u) lim = 256u;

    seqClearSequence(seqId);

    uint16_t i = 0u;
    while (i < lim) {
        const StepSeqValue &c = inGrid[i];
        bool hasData = (c.values[2] > 0u && c.values[3] > 0u) || isHyperstepNote(c.values[3]);
        if (!hasData) {
            i++;
            continue;
        }
        uint16_t u = c.unique;
        uint16_t runEnd = (uint16_t) (i + 1u);
        while (runEnd < lim && inGrid[runEnd].unique == u && u != 0u) {
            runEnd++;
        }
        uint16_t runLenSub = (uint16_t) (runEnd - i);
        uint8_t step = (uint8_t) (i / 4u);
        uint8_t sub = (uint8_t) (i & 3u);
        int8_t micro = 0;
        if (sub == 1u) micro = 16;
        else if (sub == 2u) micro = 32;
        else if (sub == 3u) {
            // Preserve exact +48 tick groove as next step -16 ticks
            step = (uint8_t) ((step + 1u) % maxSteps);
            micro = -16;
        }

        uint8_t gateCode = seqTicksToGateCode((uint32_t) runLenSub * 16u);
        uint8_t vel = (c.values[2] > 0u) ? c.values[2] : 100u;
        if (isHyperstepNote(c.values[3])) {
            seqAddEvent(seqId, step, micro, c.values[3], vel, gateCode, 0u, 0u);
        } else {
            for (int n = 0; n < 5; ++n) {
                uint8_t note = c.values[3 + n];
                if (note > 0u && note < SEQ_STEP_SUB_BASE) {
                    seqAddEvent(seqId, step, micro, note, vel, gateCode, 0u, 0u);
                }
            }
        }
        i = runEnd;
    }
    stepActivated_[seqId] = seqSequenceHasEvents(seqId);
}

// ---------------------------------------------------------------------------
// V3 Binary Disk Format ("SEV3", FNV-1a checksum) & V1/V2 Legacy Migration
// ---------------------------------------------------------------------------
struct SeqV3PayloadHeader {
    uint32_t magic;      // 0x53455633u ("SEV3")
    uint16_t version;    // 3
    uint16_t eventCount; // 0..SEQ_EVENT_MAX
    uint32_t checksum;   // FNV-1a 32-bit over DiskEvent stream
    uint32_t reserved;   // 0
};
static_assert(sizeof(SeqV3PayloadHeader) == 16, "SeqV3PayloadHeader must be 16 bytes");

#define SEQ_V3_MAGIC 0x53455633u

static inline uint32_t fnv1aUpdate(uint32_t h, const uint8_t *data, UINT len) {
    for (UINT i = 0; i < len; ++i) {
        h ^= (uint32_t) data[i];
        h *= 16777619u;
    }
    return h;
}

bool Sequencer::saveEventsV3ToFile(void *filPtr, uint32_t *outBytesWritten) {
    FIL *file = (FIL *) filPtr;
    if (file == 0) return false;
    seqSweepZombies();

    DWORD startPos = f_tell(file);
    SeqV3PayloadHeader hdr;
    hdr.magic = SEQ_V3_MAGIC;
    hdr.version = 3u;
    hdr.eventCount = 0u;
    hdr.checksum = 0u;
    hdr.reserved = 0u;

    UINT bw = 0;
    if (f_write(file, &hdr, sizeof(hdr), &bw) != FR_OK || bw != sizeof(hdr)) {
        return false;
    }

    SeqDiskEvent chunk[32];
    int chunkPos = 0;
    uint16_t total = 0u;
    uint32_t hash = 2166136261u;

    for (uint8_t s = 0u; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
        uint16_t cur = seqExtra.seqHead[s];
        while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE && total < SEQ_EVENT_MAX) {
            const SeqEvent &e = seqEvents[cur];
            if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u) {
                SeqDiskEvent &d = chunk[chunkPos++];
                d.seqId = s;
                d.step = e.step;
                d.microOffset = e.microOffset;
                d.note = e.note;
                d.vel = e.vel;
                d.gateFlags = e.gateFlags;
                d.cond = e.cond;
                d.flags = (uint8_t) (e.flags & (uint8_t) ~SEQ_EVT_FLAG_ZOMBIE);
                total++;
                if (chunkPos == 32) {
                    UINT bytes = (UINT) (chunkPos * sizeof(SeqDiskEvent));
                    hash = fnv1aUpdate(hash, (const uint8_t *) chunk, bytes);
                    if (f_write(file, chunk, bytes, &bw) != FR_OK || bw != bytes) {
                        return false;
                    }
                    chunkPos = 0;
                }
            }
            cur = e.next;
        }
    }
    if (chunkPos > 0) {
        UINT bytes = (UINT) (chunkPos * sizeof(SeqDiskEvent));
        hash = fnv1aUpdate(hash, (const uint8_t *) chunk, bytes);
        if (f_write(file, chunk, bytes, &bw) != FR_OK || bw != bytes) {
            return false;
        }
    }

    DWORD endPos = f_tell(file);
    hdr.eventCount = total;
    hdr.checksum = hash;
    f_lseek(file, startPos);
    if (f_write(file, &hdr, sizeof(hdr), &bw) != FR_OK || bw != sizeof(hdr)) {
        return false;
    }
    f_lseek(file, endPos);
    if (outBytesWritten != 0) {
        *outBytesWritten = (uint32_t) sizeof(hdr) + (uint32_t) total * (uint32_t) sizeof(SeqDiskEvent);
    }
    return true;
}

bool Sequencer::loadEventsV3FromFile(void *filPtr) {
    FIL *file = (FIL *) filPtr;
    if (file == 0) return false;

    SeqV3PayloadHeader hdr;
    UINT br = 0;
    if (f_read(file, &hdr, sizeof(hdr), &br) != FR_OK || br != sizeof(hdr)) {
        return false;
    }
    if (hdr.magic != SEQ_V3_MAGIC || hdr.version != 3u || hdr.eventCount > SEQ_EVENT_MAX) {
        return false;
    }

    seqInitPool();
    for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
        stepActivated_[s] = false;
    }

    SeqDiskEvent chunk[32];
    uint16_t rem = hdr.eventCount;
    uint32_t hash = 2166136261u;
    while (rem > 0u) {
        uint16_t batch = (rem > 32u) ? 32u : rem;
        UINT bytes = (UINT) (batch * sizeof(SeqDiskEvent));
        if (f_read(file, chunk, bytes, &br) != FR_OK || br != bytes) {
            seqInitPool();
            for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
                stepActivated_[s] = false;
            }
            return false;
        }
        hash = fnv1aUpdate(hash, (const uint8_t *) chunk, bytes);
        for (uint16_t i = 0; i < batch; ++i) {
            const SeqDiskEvent &d = chunk[i];
            if (d.seqId < NUMBER_OF_STEP_SEQUENCES && d.step < 64u && d.note > 0u && d.note <= 133u && d.vel > 0u && d.vel <= 127u) {
                seqAddEvent(d.seqId, d.step, d.microOffset, d.note, d.vel, d.gateFlags, d.cond, d.flags);
                stepActivated_[d.seqId] = true;
            }
        }
        rem -= batch;
    }
    if (hash != hdr.checksum) {
        seqInitPool();
        for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
            stepActivated_[s] = false;
        }
        return false;
    }
    return true;
}

bool Sequencer::loadLegacyGridFromFile(void *filPtr, bool isV1) {
    FIL *file = (FIL *) filPtr;
    if (file == 0) return false;

    seqInitPool();
    for (int s = 0; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
        stepActivated_[s] = false;
    }

    const int slotCount = isV1 ? 6 : 12;
    const UINT slotBytes = isV1 ? (257u * sizeof(StepSeqValue)) : (256u * sizeof(StepSeqValue));
    UINT br = 0;
    for (int s = 0; s < slotCount; ++s) {
        memset(seqGridBridgeBuf, 0, sizeof(seqGridBridgeBuf));
        if (f_read(file, seqGridBridgeBuf, 256u * sizeof(StepSeqValue), &br) != FR_OK) {
            return false;
        }
        if (isV1 && slotBytes > 256u * sizeof(StepSeqValue)) {
            StepSeqValue dummy;
            f_read(file, &dummy, sizeof(dummy), &br);
        }
        // Remap legacy slots: 0..5 -> 0..5 (track clips A), 6..11 -> 24..29 (Hyperstep Sub1..6)
        uint8_t targetSeq = (s < NUMBER_OF_TIMBRES) ? (uint8_t) s : (uint8_t) (SEQ_SUB_SEQ_BASE + (s - NUMBER_OF_TIMBRES));
        uint8_t maxSteps = (s < NUMBER_OF_TIMBRES) ? getNoteSteps(s) : getSubSteps(s - NUMBER_OF_TIMBRES);
        packGridToSequence(targetSeq, seqGridBridgeBuf, maxSteps);
    }
    return true;
}

// ---------------------------------------------------------------------------
// SeqPending Scheduler (Gate NoteOff Priority + Ratchet + Safe Overflow)
// ---------------------------------------------------------------------------
void Sequencer::scheduleSeqPending(uint16_t whenTicks, uint8_t note, uint8_t vel, uint8_t tag) {
    if (tag >= NUMBER_OF_TIMBRES || note == 0u) return;
    if (whenTicks < 1u) whenTicks = 1u;

    uint8_t idx = seqExtra.seqPendingFreeHead;
    if (idx == 0u || idx >= SEQ_PENDING_POOL_SIZE) {
        if (vel > 0u) {
            return; // Safe to drop extra ratchet strike when full
        }
        // Never drop a NoteOff: evict & immediately emit the oldest pending NoteOff
        uint8_t bestPrev = 0u, bestIdx = 0u;
        uint16_t bestWhen = 0xFFFFu;
        uint8_t prev = 0u, cur = seqExtra.seqPendingHead;
        while (cur != 0u && cur < SEQ_PENDING_POOL_SIZE) {
            if (seqPending[cur].vel == 0u && seqPending[cur].when < bestWhen) {
                bestWhen = seqPending[cur].when;
                bestPrev = prev;
                bestIdx = cur;
            }
            prev = cur;
            cur = seqPending[cur].next;
        }
        if (bestIdx == 0u) return;
        if (synth_ != 0) {
            synth_->noteOffFromSequencer(seqPending[bestIdx].tag, (int16_t) seqPending[bestIdx].note);
        }
        if (bestPrev == 0u) seqExtra.seqPendingHead = seqPending[bestIdx].next;
        else seqPending[bestPrev].next = seqPending[bestIdx].next;
        idx = bestIdx;
    } else {
        seqExtra.seqPendingFreeHead = seqPending[idx].next;
    }

    SeqPending &p = seqPending[idx];
    p.when = whenTicks;
    p.note = note;
    p.vel = vel;
    p.tag = tag;
    p.next = seqExtra.seqPendingHead;
    seqExtra.seqPendingHead = idx;
}

void Sequencer::cancelSeqPendingNoteOff(uint8_t tag, uint8_t note) {
    uint8_t prev = 0u;
    uint8_t cur = seqExtra.seqPendingHead;
    while (cur != 0u && cur < SEQ_PENDING_POOL_SIZE) {
        uint8_t nxt = seqPending[cur].next;
        if (seqPending[cur].tag == tag && seqPending[cur].note == note && seqPending[cur].vel == 0u) {
            if (prev == 0u) seqExtra.seqPendingHead = nxt;
            else seqPending[prev].next = nxt;
            seqPending[cur].next = seqExtra.seqPendingFreeHead;
            seqExtra.seqPendingFreeHead = cur;
        } else {
            prev = cur;
        }
        cur = nxt;
    }
}

void Sequencer::purgeSeqPendingTrack(uint8_t tag, bool emitOff) {
    if (tag >= NUMBER_OF_TIMBRES) return;
    TickIntGuard g;
    uint8_t prev = 0u;
    uint8_t cur = seqExtra.seqPendingHead;
    while (cur != 0u && cur < SEQ_PENDING_POOL_SIZE) {
        uint8_t nxt = seqPending[cur].next;
        if (seqPending[cur].tag == tag) {
            if (emitOff && seqPending[cur].vel == 0u && synth_ != 0) {
                synth_->noteOffFromSequencer(tag, (int16_t) seqPending[cur].note);
            }
            if (prev == 0u) seqExtra.seqPendingHead = nxt;
            else seqPending[prev].next = nxt;
            seqPending[cur].next = seqExtra.seqPendingFreeHead;
            seqExtra.seqPendingFreeHead = cur;
        } else {
            prev = cur;
        }
        cur = nxt;
    }
    SeqTrackExtra &tr = seqExtra.tracks[tag];
    for (int k = 0; k < 6; ++k) {
        if (tr.tiedNotes[k] != 0u) {
            if (emitOff && synth_ != 0) {
                synth_->noteOffFromSequencer(tag, (int16_t) tr.tiedNotes[k]);
            }
            tr.tiedNotes[k] = 0u;
            tr.tiedExpireTicks[k] = 0u;
        }
    }
    emitTrackNoteOff(tag);
}

void Sequencer::tickSeqPending(uint16_t deltaAbsTicks) {
    if (deltaAbsTicks == 0u) return;

    // Auto-release stale tied notes if no subsequent note took over the tie
    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
        SeqTrackExtra &tr = seqExtra.tracks[t];
        for (int k = 0; k < 6; ++k) {
            if (tr.tiedNotes[k] != 0u && tr.tiedExpireTicks[k] > 0u) {
                if (tr.tiedExpireTicks[k] <= deltaAbsTicks) {
                    if (synth_ != 0) {
                        synth_->noteOffFromSequencer(t, (int16_t) tr.tiedNotes[k]);
                    }
                    tr.tiedNotes[k] = 0u;
                    tr.tiedExpireTicks[k] = 0u;
                } else {
                    tr.tiedExpireTicks[k] -= deltaAbsTicks;
                }
            }
        }
    }

    // Pass 1: NoteOffs FIRST (strict priority over simultaneous NoteOns!)
    uint8_t prev = 0u;
    uint8_t cur = seqExtra.seqPendingHead;
    while (cur != 0u && cur < SEQ_PENDING_POOL_SIZE) {
        uint8_t nxt = seqPending[cur].next;
        if (seqPending[cur].vel == 0u) {
            if (seqPending[cur].when <= deltaAbsTicks) {
                uint8_t tag = seqPending[cur].tag;
                uint8_t note = seqPending[cur].note;
                if (prev == 0u) seqExtra.seqPendingHead = nxt;
                else seqPending[prev].next = nxt;
                seqPending[cur].next = seqExtra.seqPendingFreeHead;
                seqExtra.seqPendingFreeHead = cur;
                if (tag < NUMBER_OF_TIMBRES) {
                    SeqTrackExtra &tr = seqExtra.tracks[tag];
                    for (int n = 0; n < 5; ++n) {
                        if (tr.soundingNotes[n] == note) tr.soundingNotes[n] = 0u;
                    }
                    bool isTied = false;
                    for (int k = 0; k < 6; ++k) {
                        if (tr.tiedNotes[k] == note) { isTied = true; break; }
                    }
                    if (!isTied && synth_ != 0) {
                        synth_->noteOffFromSequencer(tag, (int16_t) note);
                    }
                }
                cur = nxt;
                continue;
            }
            seqPending[cur].when -= deltaAbsTicks;
        }
        prev = cur;
        cur = nxt;
    }

    // Pass 2: Ratchet NoteOns
    prev = 0u;
    cur = seqExtra.seqPendingHead;
    while (cur != 0u && cur < SEQ_PENDING_POOL_SIZE) {
        uint8_t nxt = seqPending[cur].next;
        if (seqPending[cur].vel > 0u) {
            if (seqPending[cur].when <= deltaAbsTicks) {
                uint8_t tag = seqPending[cur].tag;
                uint8_t note = seqPending[cur].note;
                uint8_t vel = seqPending[cur].vel;
                if (prev == 0u) seqExtra.seqPendingHead = nxt;
                else seqPending[prev].next = nxt;
                seqPending[cur].next = seqExtra.seqPendingFreeHead;
                seqExtra.seqPendingFreeHead = cur;
                if (tag < NUMBER_OF_TIMBRES && !muted_[tag] && synth_ != 0) {
                    cancelSeqPendingNoteOff(tag, note);
                    synth_->noteOnFromSequencer(tag, (int16_t) note, vel);
                    uint8_t div = getNoteClockDiv(tag);
                    uint16_t rGate = (uint16_t) clampInt(20 * (int) div, 4, 600);
                    scheduleSeqPending(rGate, note, 0u, tag);
                }
                cur = nxt;
                continue;
            }
            seqPending[cur].when -= deltaAbsTicks;
        }
        prev = cur;
        cur = nxt;
    }
}

void Sequencer::emitTrackNoteOff(uint8_t instrument) {
    if (instrument >= NUMBER_OF_TIMBRES || synth_ == 0) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    for (int n = 0; n < 5; ++n) {
        uint8_t pitch = tr.soundingNotes[n];
        if (pitch != 0) {
            tr.soundingNotes[n] = 0;
            synth_->noteOffFromSequencer(instrument, (int16_t) pitch);
        }
    }
}

void Sequencer::emitStepCellNotes(int instrument, const StepSeqValue &cell, int8_t extraTrp) {
    uint8_t vel = applyGlobalVel(cell.values[2], seqExtra.ctrlAllVelOff);
    if (vel == 0 || instrument < 0 || instrument >= NUMBER_OF_TIMBRES || synth_ == 0) {
        return;
    }
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    int emitted = 0;
    for (int n = 0; n < 5; ++n) {
        uint8_t raw = cell.values[3 + n];
        if (raw == 0 || raw >= SEQ_STEP_SUB_BASE) continue;
        uint8_t pitch = applyTrackPitch((uint8_t) instrument, raw, extraTrp);
        bool dup = false;
        for (int k = 0; k < emitted; ++k) {
            if (tr.soundingNotes[k] == pitch) { dup = true; break; }
        }
        if (dup) continue;
        tr.soundingNotes[emitted++] = pitch;
        synth_->noteOnFromSequencer((uint8_t) instrument, (int16_t) pitch, vel);
    }
}

// ---------------------------------------------------------------------------
// Trig Conditions (Digitakt II compatible — ALWAYS never alters prevCondResult)
// ---------------------------------------------------------------------------
static const uint8_t kABTable[16][2] = {
    {1, 2}, {2, 2}, {1, 3}, {2, 3}, {3, 3},
    {1, 4}, {2, 4}, {3, 4}, {4, 4},
    {1, 8}, {2, 8}, {3, 8}, {4, 8}, {5, 8}, {6, 8}, {8, 8}
};

bool Sequencer::evalTrigCond(SeqTrackExtra &tr, const SeqEvent &ev, bool fillOn,
                             uint8_t &lastStepCond, uint8_t &lastStepCondCode, uint8_t &lastStepCondRes) {
    uint8_t c = ev.cond;
    if (c == 0u) {
        return true; // ALWAYS never touches prevCondResult
    }
    if (lastStepCond == ev.step && lastStepCondCode == c) {
        return (lastStepCondRes != 0u);
    }
    bool pass = true;
    if (c <= 99u) {
        tr.condRng = tr.condRng * 1664525u + 1013904223u;
        uint32_t pct = ((tr.condRng >> 24) * 100u) >> 8;
        pass = (pct < (uint32_t) c);
    } else if (c == 100u) {
        pass = fillOn;
    } else if (c == 101u) {
        pass = !fillOn;
    } else if (c == 102u) {
        pass = (tr.loopCount == 0u);
    } else if (c == 103u) {
        pass = (tr.loopCount > 0u);
    } else if (c == 104u) {
        pass = (tr.prevCondResult != 0u);
    } else if (c == 105u) {
        pass = (tr.prevCondResult == 0u);
    } else if (c >= 106u && c <= 121u) {
        uint8_t idx = (uint8_t) (c - 106u);
        uint8_t a = kABTable[idx][0];
        uint8_t b = kABTable[idx][1];
        pass = ((tr.loopCount % (uint16_t) b) == (uint16_t) (a - 1u));
    }
    tr.prevCondResult = pass ? 1u : 0u;
    lastStepCond = ev.step;
    lastStepCondCode = c;
    lastStepCondRes = pass ? 1u : 0u;
    return pass;
}

void Sequencer::fireSeqEvent(int instrument, const SeqEvent &ev, bool fillOn, uint16_t barPos) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES || synth_ == 0) return;
    SeqTrackExtra &tr = seqExtra.tracks[instrument];

    if (isHyperstepNote(ev.note)) {
        uint8_t subIdx = (uint8_t) (ev.note - SEQ_STEP_SUB_BASE);
        int16_t trp = (int16_t) ev.vel - (int16_t) SEQ_SUB_TRANSP_ZERO;
        if (trp < -24) trp = -24;
        else if (trp > 24) trp = 24;
        tr.activeSub = subIdx;
        tr.activeSubTranspose = (int8_t) trp;
        tr.activeSubStartTick = seqExtra.absTick;
        tr.activeSubIndex = 255;
        tr.activeSubLastUnique = 0;
        return;
    }

    tr.activeSub = 0xFFu;
    uint8_t vel = applyGlobalVel(ev.vel, seqExtra.ctrlAllVelOff);
    if (vel == 0u) return;
    if (unlikely(fillOn && barPos >= 512u)) {
        int v = ((int) vel * 112 + 50) / 100;
        vel = (uint8_t) (v > 127 ? 127 : v);
    }

    uint8_t isKit = isTimbreKitEngine((uint8_t) instrument) ? 1u : 0u;
    int8_t trpOff = isKit ? 0 : seqExtra.ctrlAllTrpOff;
    uint8_t pitch = applyTrackPitch((uint8_t) instrument, ev.note, trpOff);
    uint8_t gCode = (uint8_t) (ev.gateFlags & 0x3Fu);
    uint8_t ratch = (uint8_t) ((ev.gateFlags >> 6) & 0x03u);
    uint8_t div = getNoteClockDiv(instrument);
    if (div < 1u) div = 1u;

    tr.lastPlayedNotes[0] = ev.note;
    tr.lastPlayedVel = ev.vel;

    if (gCode == SEQ_GATE_TIE && !isKit) {
        // Legato TIE / SLIDE: NoteOn BEFORE releasing previous tied pitch (authentic TB-303/SH-101 slide!)
        cancelSeqPendingNoteOff((uint8_t) instrument, pitch);
        bool alreadyTied = false;
        int freeSlot = -1;
        for (int k = 0; k < 6; ++k) {
            if (tr.tiedNotes[k] == pitch) { alreadyTied = true; tr.tiedExpireTicks[k] = (uint16_t) clampInt(96 * (int) div, 64, 60000); }
            else if (tr.tiedNotes[k] == 0u && freeSlot < 0) freeSlot = k;
        }
        if (!alreadyTied) {
            synth_->noteOnFromSequencer((uint8_t) instrument, (int16_t) pitch, vel);
        }
        for (int k = 0; k < 6; ++k) {
            if (tr.tiedNotes[k] != 0u && tr.tiedNotes[k] != pitch) {
                synth_->noteOffFromSequencer((uint8_t) instrument, (int16_t) tr.tiedNotes[k]);
                tr.tiedNotes[k] = 0u;
                tr.tiedExpireTicks[k] = 0u;
            }
        }
        if (!alreadyTied && freeSlot >= 0) {
            tr.tiedNotes[freeSlot] = pitch;
            tr.tiedExpireTicks[freeSlot] = (uint16_t) clampInt(96 * (int) div, 64, 60000);
        }
        return;
    }

    // Normal gate NoteOn: cancel stale NoteOff for same pitch, emit NoteOn, release any other tied pitch
    cancelSeqPendingNoteOff((uint8_t) instrument, pitch);
    synth_->noteOnFromSequencer((uint8_t) instrument, (int16_t) pitch, vel);
    for (int k = 0; k < 6; ++k) {
        if (tr.tiedNotes[k] != 0u) {
            if (tr.tiedNotes[k] != pitch) {
                synth_->noteOffFromSequencer((uint8_t) instrument, (int16_t) tr.tiedNotes[k]);
            }
            tr.tiedNotes[k] = 0u;
            tr.tiedExpireTicks[k] = 0u;
        }
    }

    int effCode = clampInt((int) gCode + (int) seqExtra.ctrlAllGateOff, 1, 62);
    uint32_t absGate = (uint32_t) seqGateCodeToTicks((uint8_t) effCode) * (uint32_t) div;
    if (absGate < 4u) absGate = 4u;
    if (absGate > 65000u) absGate = 65000u;

    // 1-Bar Fill adds automatic 32nd-note ratchet burst in beat 4
    uint8_t nHits = (uint8_t) (ratch + 1u);
    if (unlikely(fillOn && barPos >= 896u && nHits < 2u)) {
        nHits = 2u;
    }

    if (nHits <= 1u) {
        scheduleSeqPending((uint16_t) absGate, pitch, 0u, (uint8_t) instrument);
    } else {
        uint16_t subDur = (uint16_t) clampInt((int) (absGate / (uint32_t) nHits), 4, 4000);
        scheduleSeqPending((uint16_t) (subDur > 2u ? subDur - 1u : 1u), pitch, 0u, (uint8_t) instrument);
        for (uint8_t h = 1u; h < nHits; ++h) {
            scheduleSeqPending((uint16_t) (subDur * h), pitch, vel, (uint8_t) instrument);
        }
    }
}

// ---------------------------------------------------------------------------
// Non-Destructive Quantize Helper (exact tick shift)
// ---------------------------------------------------------------------------
static inline int32_t applyNonDestructiveQuantize(int32_t rawTick, uint8_t gridMode, uint8_t strengthPct, int32_t loopTicks) {
    if (gridMode == 0u || strengthPct == 0u) return rawTick;
    int32_t gridTicks = 64;
    switch (gridMode) {
        case 1: gridTicks = 256; break; // 1/4
        case 2: gridTicks = 128; break; // 1/8
        case 3: gridTicks = 64;  break; // 1/16
        case 4: gridTicks = 32;  break; // 1/32
        case 5: gridTicks = 85;  break; // 1/8T (approx 256/3)
        case 6: gridTicks = 43;  break; // 1/16T (approx 256/6)
        default: return rawTick;
    }
    int32_t q = ((rawTick + gridTicks / 2) / gridTicks) * gridTicks;
    if (q >= loopTicks) q %= loopTicks;
    int32_t delta = q - rawTick;
    if (delta > loopTicks / 2) delta -= loopTicks;
    else if (delta < -loopTicks / 2) delta += loopTicks;
    int32_t shift = (delta * (int32_t) strengthPct + (delta >= 0 ? 50 : -50)) / 100;
    return rawTick + shift;
}

static inline bool tickInRange(int32_t t, int32_t loExcl, int32_t hiIncl, bool exactPoint) {
    return exactPoint ? (t == hiIncl) : (t > loExcl && t <= hiIncl);
}

void Sequencer::writeLiveStepCell(int instrument, uint8_t recIdx) {
    (void) instrument;
    (void) recIdx;
}

void Sequencer::processStepTrack(int instrument, uint16_t endTimer) {
    uint8_t seqId = instrumentStepSeq_[instrument];
    if (seqId >= NUMBER_OF_STEP_SEQUENCES) return;

    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    uint8_t noteSteps = getNoteSteps(instrument);
    int32_t loopTicks = (int32_t) noteSteps * 64;
    if (loopTicks <= 0) return;
    uint16_t prevH = tr.lastHorizonTick;

    if (muted_[instrument]) {
        if (prevH != 0xFFFFu && endTimer < prevH) {
            tr.loopCount++;
        }
        tr.lastHorizonTick = endTimer;
        instrumentStepIndex_[instrument] = (uint8_t) (endTimer >> 4);
        return;
    }

    if (!stepActivated_[seqId]) {
        tr.lastHorizonTick = endTimer;
        return;
    }

    bool freshStart = (prevH == 0xFFFFu);
    if (!freshStart && endTimer == prevH) {
        return;
    }
    bool wrapped = (!freshStart && endTimer < prevH);
    tr.lastHorizonTick = endTimer;
    instrumentStepIndex_[instrument] = (uint8_t) (endTimer >> 4);

    const bool fillOn = (seqExtra.fillActive != 0u && isTrackSceneFollow((uint8_t) instrument));
    const uint16_t barPos = (uint16_t) (seqExtra.absTick & 1023u);
    const bool isKit = isTimbreKitEngine((uint8_t) instrument);
    const uint16_t voiceMute = isKit ? seqExtra.kitVoiceMute[instrument] : 0u;
    const int32_t swingTicks = ((int32_t) getGlobalSwing() - 50) * 64 / 50;

    uint8_t lastStepCond = 0xFFu, lastStepCondCode = 0u, lastStepCondRes = 1u;
    uint16_t cur = seqExtra.seqHead[seqId];

    // Tail pass before loop wrap (or main pass when not wrapped)
    if (wrapped) {
        uint16_t scan = cur;
        while (scan != 0u && scan < SEQ_EVENT_POOL_SIZE) {
            const SeqEvent &ev = seqEvents[scan];
            if ((ev.flags & (SEQ_EVT_FLAG_ZOMBIE | SEQ_EVT_FLAG_MUTED)) == 0u && ev.step < noteSteps) {
                bool vm = false;
                if (voiceMute != 0u) {
                    int vi = findKitVoiceByMidiNote((uint8_t) instrument, ev.note);
                    if (vi >= 0 && (voiceMute & (1u << vi)) != 0u) vm = true;
                }
                if (!vm) {
                    int32_t micro = clampInt((int) ev.microOffset + (int) seqExtra.ctrlAllMicroOff, -32, 32);
                    int32_t qTick = applyNonDestructiveQuantize((int32_t) ev.step * 64 + micro, tr.quantGrid, tr.quantStrength, loopTicks);
                    int32_t swOff = (ev.step & 1u) ? swingTicks : 0;
                    int32_t eff = (qTick + swOff) % loopTicks;
                    if (eff < 0) eff += loopTicks;
                    if (tickInRange(eff, (int32_t) prevH, loopTicks - 1, false)) {
                        if (evalTrigCond(tr, ev, fillOn, lastStepCond, lastStepCondCode, lastStepCondRes)) {
                            fireSeqEvent(instrument, ev, fillOn, barPos);
                        }
                    }
                }
            }
            scan = ev.next;
        }
        tr.loopCount++;
        notifyTrackLoopWrap((uint8_t) instrument);
        lastStepCond = 0xFFu;
    }

    // Main / Head pass
    int32_t lo = wrapped ? -1 : (int32_t) prevH;
    int32_t hi = (int32_t) endTimer;
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        const SeqEvent &ev = seqEvents[cur];
        if ((ev.flags & (SEQ_EVT_FLAG_ZOMBIE | SEQ_EVT_FLAG_MUTED)) == 0u && ev.step < noteSteps) {
            bool vm = false;
            if (voiceMute != 0u) {
                int vi = findKitVoiceByMidiNote((uint8_t) instrument, ev.note);
                if (vi >= 0 && (voiceMute & (1u << vi)) != 0u) vm = true;
            }
            if (!vm) {
                int32_t micro = clampInt((int) ev.microOffset + (int) seqExtra.ctrlAllMicroOff, -32, 32);
                int32_t qTick = applyNonDestructiveQuantize((int32_t) ev.step * 64 + micro, tr.quantGrid, tr.quantStrength, loopTicks);
                int32_t swOff = (ev.step & 1u) ? swingTicks : 0;
                int32_t eff = (qTick + swOff) % loopTicks;
                if (eff < 0) eff += loopTicks;
                if (tickInRange(eff, lo, hi, freshStart)) {
                    if (evalTrigCond(tr, ev, fillOn, lastStepCond, lastStepCondCode, lastStepCondRes)) {
                        fireSeqEvent(instrument, ev, fillOn, barPos);
                    }
                }
            }
        }
        cur = ev.next;
    }
}

void Sequencer::processSubTrack(int instrument) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    SeqTrackExtra &tr = seqExtra.tracks[instrument];
    uint8_t subIdx = tr.activeSub;
    if (subIdx >= SEQ_SUB_COUNT || muted_[instrument]) return;

    uint8_t subLenSteps = getSubSteps(subIdx);
    int32_t subLoopTicks = (int32_t) subLenSteps * 64;
    if (subLoopTicks <= 0) return;

    uint8_t div = getSubClockDiv(subIdx);
    uint32_t elapsed = seqExtra.absTick - tr.activeSubStartTick;
    uint32_t divElapsed = (div > 1u) ? (elapsed / (uint32_t) div) : elapsed;
    uint16_t subTimer = (uint16_t) (divElapsed % (uint32_t) subLoopTicks);
    uint8_t curIdx = (uint8_t) (subTimer >> 4);
    if (tr.activeSubIndex == curIdx) return;

    uint8_t prevIdx = tr.activeSubIndex;
    tr.activeSubIndex = curIdx;
    int32_t prevTick = (prevIdx == 255u) ? (int32_t) subTimer : (int32_t) prevIdx * 16;
    bool fresh = (prevIdx == 255u);
    bool wrapped = (!fresh && (int32_t) subTimer < prevTick);

    uint8_t subSeqId = (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx);
    uint16_t cur = seqExtra.seqHead[subSeqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        const SeqEvent &ev = seqEvents[cur];
        if ((ev.flags & (SEQ_EVT_FLAG_ZOMBIE | SEQ_EVT_FLAG_MUTED)) == 0u && ev.step < subLenSteps && !isHyperstepNote(ev.note)) {
            int32_t eff = ((int32_t) ev.step * 64 + (int32_t) ev.microOffset) % subLoopTicks;
            if (eff < 0) eff += subLoopTicks;
            bool fire = fresh ? (eff == (int32_t) subTimer)
                      : (wrapped ? (eff > prevTick || eff <= (int32_t) subTimer)
                                 : (eff > prevTick && eff <= (int32_t) subTimer));
            if (fire && synth_ != 0) {
                uint8_t pitch = applyTrackPitch((uint8_t) instrument, ev.note, tr.activeSubTranspose);
                uint8_t vel = applyGlobalVel(ev.vel, seqExtra.ctrlAllVelOff);
                if (vel > 0u) {
                    emitTrackNoteOff((uint8_t) instrument);
                    tr.soundingNotes[0] = pitch;
                    synth_->noteOnFromSequencer((uint8_t) instrument, (int16_t) pitch, vel);
                    uint32_t absGate = (uint32_t) seqGateCodeToTicks((uint8_t) (ev.gateFlags & 0x3Fu)) * (uint32_t) div;
                    if (absGate < 4u) absGate = 4u;
                    if (absGate > 65000u) absGate = 65000u;
                    scheduleSeqPending((uint16_t) absGate, pitch, 0u, (uint8_t) instrument);
                }
            }
        }
        cur = ev.next;
    }
}

// ---------------------------------------------------------------------------
// Sub-sequence, Kit Voice Mute, Control All & Live Rec Accessors
// ---------------------------------------------------------------------------
uint8_t Sequencer::getSubSteps(int subIdx) const {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return 16;
    uint8_t s = seqExtra.subs[subIdx].steps;
    return (s < 1u) ? 1u : ((s > 64u) ? 64u : s);
}

void Sequencer::setSubSteps(int subIdx, uint8_t steps) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    seqExtra.subs[subIdx].steps = (uint8_t) clampInt(steps, 1, 64);
}

uint8_t Sequencer::getSubClockDiv(int subIdx) const {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return 1;
    uint8_t d = seqExtra.subs[subIdx].clockDiv;
    return (d < 1u) ? 1u : ((d > 32u) ? 32u : d);
}

void Sequencer::setSubClockDiv(int subIdx, uint8_t div) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    seqExtra.subs[subIdx].clockDiv = (uint8_t) clampInt(div, 1, 32);
}

uint16_t Sequencer::getKitVoiceMuteMask(uint8_t track) const {
    return (track < NUMBER_OF_TIMBRES) ? seqExtra.kitVoiceMute[track] : 0u;
}

void Sequencer::setKitVoiceMuteMask(uint8_t track, uint16_t mask) {
    if (track < NUMBER_OF_TIMBRES) seqExtra.kitVoiceMute[track] = mask;
}

void Sequencer::toggleKitVoiceMute(uint8_t track, uint8_t voiceIdx) {
    if (track < NUMBER_OF_TIMBRES && voiceIdx < 16u) {
        seqExtra.kitVoiceMute[track] ^= (uint16_t) (1u << voiceIdx);
    }
}

void Sequencer::setControlAll(int8_t velOff, int8_t gateOff, int8_t microOff, int8_t trpOff) {
    seqExtra.ctrlAllVelOff   = (int8_t) clampInt(velOff, -64, 63);
    seqExtra.ctrlAllGateOff  = (int8_t) clampInt(gateOff, -32, 32);
    seqExtra.ctrlAllMicroOff = (int8_t) clampInt(microOff, -32, 32);
    seqExtra.ctrlAllTrpOff   = (int8_t) clampInt(trpOff, -24, 24);
}

void Sequencer::getControlAll(int8_t &velOff, int8_t &gateOff, int8_t &microOff, int8_t &trpOff) const {
    velOff   = seqExtra.ctrlAllVelOff;
    gateOff  = seqExtra.ctrlAllGateOff;
    microOff = seqExtra.ctrlAllMicroOff;
    trpOff   = seqExtra.ctrlAllTrpOff;
}

void Sequencer::reloadControlAll() {
    seqExtra.ctrlAllVelOff   = 0;
    seqExtra.ctrlAllGateOff  = 0;
    seqExtra.ctrlAllMicroOff = 0;
    seqExtra.ctrlAllTrpOff   = 0;
}

void Sequencer::setStepActivatedById(uint8_t seqId, bool active) {
    if (seqId < NUMBER_OF_STEP_SEQUENCES) stepActivated_[seqId] = active;
}

bool Sequencer::isStepActivatedById(uint8_t seqId) const {
    return (seqId < NUMBER_OF_STEP_SEQUENCES) ? stepActivated_[seqId] : false;
}

bool Sequencer::isLiveStepRecording() const {
    return seqExtra.liveStepRec != 0;
}

void Sequencer::setLiveStepRecording(uint8_t instrument, bool enable) {
    seqResetLiveStepRec();
    if (enable && instrument < NUMBER_OF_TIMBRES) {
        seqExtra.liveStepRec = 1u;
        seqExtra.liveStepTrack = instrument;
    }
}

uint8_t Sequencer::getLivePlayheadIndex(uint8_t instrument) const {
    if (!running_ || instrument >= NUMBER_OF_TIMBRES) {
        return 0xFFu;
    }
    return (uint8_t) (getNoteTimerNow(instrument) >> 4);
}

bool Sequencer::consumeLiveStepDirty() {
    if (seqExtra.liveStepDirty != 0) {
        seqExtra.liveStepDirty = 0;
        return true;
    }
    return false;
}

// ---------------------------------------------------------------------------
// Step Editing API (step = 1/16th index 0..63)
// ---------------------------------------------------------------------------
static inline void markTrackAnchorDirty(int instrument) {
    if (instrument >= 0 && instrument < NUMBER_OF_TIMBRES) {
        seqExtra.tracks[instrument].anchorDirty = 1u;
    }
}

void Sequencer::setInstrumentStepSeq(int instrument, int index) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    uint8_t nextId = (uint8_t) clampInt(index, 0, SEQ_TRACK_SEQ_COUNT - 1);
    if (instrumentStepSeq_[instrument] == nextId) return;
    seqExtra.tracks[instrument].activeSub = 0xFFu;
    purgeSeqPendingTrack((uint8_t) instrument, true);
    instrumentStepSeq_[instrument] = nextId;
    seqExtra.tracks[instrument].lastHorizonTick = running_ ? getNoteTimerNow((uint8_t) instrument) : 0xFFFFu;
}

uint64_t Sequencer::getStepData(int instrument, int stepCursor) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return 0;
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    SeqEvent evs[5];
    int n = seqCollectStepEvents(instrumentStepSeq_[instrument], step, evs, 0, 5);
    StepSeqValue v;
    v.full = 0;
    if (n > 0) {
        v.unique = (uint16_t) (step + 1u);
        v.values[2] = evs[0].vel;
        for (int i = 0; i < n; ++i) {
            v.values[3 + i] = evs[i].note;
        }
    }
    return v.full;
}

uint64_t Sequencer::getSubStepData(int subIdx, int stepCursor) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return 0;
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    SeqEvent evs[5];
    int n = seqCollectStepEvents((uint8_t) (SEQ_SUB_SEQ_BASE + subIdx), step, evs, 0, 5);
    StepSeqValue v;
    v.full = 0;
    if (n > 0) {
        v.unique = (uint16_t) (step + 1u);
        v.values[2] = evs[0].vel;
        for (int i = 0; i < n; ++i) {
            v.values[3 + i] = evs[i].note;
        }
    }
    return v.full;
}

bool Sequencer::stepRecordNotes(int instrument, int stepCursor, int stepSize) {
    markTrackAnchorDirty(instrument);
    uint8_t seqId = instrumentStepSeq_[instrument];
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    uint8_t gateCode = (uint8_t) clampInt(stepSize * 4, 1, 62);
    uint8_t vel = (tmpStepValue_.values[2] > 0u) ? tmpStepValue_.values[2] : 100u;
    seqRemoveEventAt(seqId, step, 0xFFu);
    int added = 0;
    for (int n = 0; n < 5; ++n) {
        uint8_t note = tmpStepValue_.values[3 + n];
        if (note > 0u && note < 128u) {
            seqAddEvent(seqId, step, 0, note, vel, gateCode, 0u, 0u);
            added++;
        }
    }
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
    if (added > 0) stepActivated_[seqId] = true;
    return (added > 1);
}

bool Sequencer::subRecordNotes(int subIdx, int stepCursor, int stepSize) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return false;
    uint8_t seqId = (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx);
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    uint8_t gateCode = (uint8_t) clampInt(stepSize * 4, 1, 62);
    uint8_t vel = (tmpStepValue_.values[2] > 0u) ? tmpStepValue_.values[2] : 100u;
    seqRemoveEventAt(seqId, step, 0xFFu);
    int added = 0;
    for (int n = 0; n < 5; ++n) {
        uint8_t note = tmpStepValue_.values[3 + n];
        if (note > 0u && note < 128u) {
            seqAddEvent(seqId, step, 0, note, vel, gateCode, 0u, 0u);
            added++;
        }
    }
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
    if (added > 0) stepActivated_[seqId] = true;
    return (added > 1);
}

void Sequencer::stepClearPart(int instrument, int stepCursor, int stepSize) {
    (void) stepSize;
    markTrackAnchorDirty(instrument);
    uint8_t seqId = instrumentStepSeq_[instrument];
    seqRemoveEventAt(seqId, (uint8_t) clampInt(stepCursor, 0, 63), 0xFFu);
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
    if (!stepActivated_[seqId]) {
        seqExtra.tracks[instrument].activeSub = 0xFFu;
        purgeSeqPendingTrack((uint8_t) instrument, true);
    }
}

void Sequencer::subClearPart(int subIdx, int stepCursor, int stepSize) {
    (void) stepSize;
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    seqRemoveEventAt((uint8_t) (SEQ_SUB_SEQ_BASE + subIdx), (uint8_t) clampInt(stepCursor, 0, 63), 0xFFu);
    tmpStepValue_.full = 0l;
    stepNumberOfNotesOn_ = 0;
}

void Sequencer::stepClearAll(int instrument) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    markTrackAnchorDirty(instrument);
    uint8_t seqId = instrumentStepSeq_[instrument];
    seqExtra.tracks[instrument].activeSub = 0xFFu;
    purgeSeqPendingTrack((uint8_t) instrument, true);
    seqClearSequence(seqId);
    stepNumberOfNotesOn_ = 0;
    SeqTrackProfile empty = { SEQ_TRK_FAM_UNKNOWN, 0u, 0u, 0u };
    setTrackProfile((uint8_t) instrument, empty);
    setTrackEvolveMode((uint8_t) instrument, SEQ_EVO_OFF);
}

void Sequencer::subClearAll(int subIdx) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    seqClearSequence((uint8_t) (SEQ_SUB_SEQ_BASE + subIdx));
    for (int t = 0; t < NUMBER_OF_TIMBRES; ++t) {
        if (seqExtra.tracks[t].activeSub == (uint8_t) subIdx) {
            purgeSeqPendingTrack((uint8_t) t, true);
        }
    }
}

static void duplicateSeqInPlace(Sequencer *seq, uint8_t seqId, uint8_t curSteps) {
    SeqDiskEvent *scratch = (SeqDiskEvent *) seq->getSharedGridBridgeBuf();
    uint16_t cur = seq->seqGetHead(seqId);
    int n = 0;
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE && n < 128) {
        const SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && e.step < curSteps) {
            scratch[n].seqId = seqId;
            scratch[n].step = (uint8_t) (e.step + curSteps);
            scratch[n].microOffset = e.microOffset;
            scratch[n].note = e.note;
            scratch[n].vel = e.vel;
            scratch[n].gateFlags = e.gateFlags;
            scratch[n].cond = e.cond;
            scratch[n].flags = e.flags;
            n++;
        }
        cur = e.next;
    }
    for (int i = 0; i < n; ++i) {
        const SeqDiskEvent &d = scratch[i];
        if (d.step < 64u) {
            seq->seqAddEvent(seqId, d.step, d.microOffset, d.note, d.vel, d.gateFlags, d.cond, d.flags);
        }
    }
    if (n > 0) seq->setStepActivatedById(seqId, true);
}

bool Sequencer::stepDuplicate(int instrument) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return false;
    uint8_t curSteps = getNoteSteps(instrument);
    if (curSteps < 1u || curSteps > 32u) return false;
    duplicateSeqInPlace(this, instrumentStepSeq_[instrument], curSteps);
    setNoteSteps(instrument, (uint8_t) (curSteps * 2u));
    markTrackAnchorDirty(instrument);
    return true;
}

bool Sequencer::subDuplicate(int subIdx) {
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return false;
    uint8_t curSteps = getSubSteps(subIdx);
    if (curSteps < 1u || curSteps > 32u) return false;
    duplicateSeqInPlace(this, (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx), curSteps);
    setSubSteps(subIdx, (uint8_t) (curSteps * 2u));
    return true;
}

void Sequencer::changeCurrentNote(int instrument, int stepCursor, int stepSize, int ticks) {
    (void) stepSize;
    markTrackAnchorDirty(instrument);
    uint8_t seqId = instrumentStepSeq_[instrument];
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    SeqEvent evs[6];
    uint16_t idxs[6];
    int n = seqCollectStepEvents(seqId, step, evs, idxs, 6);

    if (n == 0) {
        if (ticks < 0) {
            seqAddEvent(seqId, step, 0, (uint8_t) SEQ_STEP_SUB_BASE, (uint8_t) SEQ_SUB_TRANSP_ZERO, 4u, 0u, 0u);
        } else {
            seqAddEvent(seqId, step, 0, 64u, 100u, 4u, 0u, 0u);
        }
        stepActivated_[seqId] = true;
        return;
    }

    if (isHyperstepNote(evs[0].note)) {
        int newSub = (int) (evs[0].note - SEQ_STEP_SUB_BASE) - (ticks > 0 ? 1 : -1);
        if (newSub < 0) {
            seqEvents[idxs[0]].note = 1u;
            seqEvents[idxs[0]].vel = 100u;
        } else {
            if (newSub >= SEQ_SUB_COUNT) newSub = SEQ_SUB_COUNT - 1;
            seqEvents[idxs[0]].note = (uint8_t) (SEQ_STEP_SUB_BASE + newSub);
        }
        return;
    }

    if (ticks < 0 && (int) evs[0].note + ticks <= 0) {
        seqRemoveEventAt(seqId, step, 0xFFu);
        seqAddEvent(seqId, step, 0, (uint8_t) SEQ_STEP_SUB_BASE, (uint8_t) SEQ_SUB_TRANSP_ZERO, 4u, 0u, 0u);
        stepActivated_[seqId] = true;
        return;
    }

    for (int i = 0; i < n; ++i) {
        int np = (int) seqEvents[idxs[i]].note + ticks;
        if (np < 1 || np > 127) return;
    }
    for (int i = 0; i < n; ++i) {
        seqEvents[idxs[i]].note = (uint8_t) ((int) seqEvents[idxs[i]].note + ticks);
    }
}

void Sequencer::changeCurrentVelocity(int instrument, int stepCursor, int stepSize, int ticks) {
    (void) stepSize;
    markTrackAnchorDirty(instrument);
    uint8_t seqId = instrumentStepSeq_[instrument];
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    SeqEvent evs[6];
    uint16_t idxs[6];
    int n = seqCollectStepEvents(seqId, step, evs, idxs, 6);
    if (n == 0) return;

    if (isHyperstepNote(evs[0].note)) {
        int trp = clampInt((int) evs[0].vel - (int) SEQ_SUB_TRANSP_ZERO + ticks, -24, 24);
        seqEvents[idxs[0]].vel = (uint8_t) (trp + (int) SEQ_SUB_TRANSP_ZERO);
        return;
    }
    for (int i = 0; i < n; ++i) {
        seqEvents[idxs[i]].vel = (uint8_t) clampInt((int) seqEvents[idxs[i]].vel + ticks, 1, 127);
    }
}

void Sequencer::subChangeCurrentNote(int subIdx, int stepCursor, int stepSize, int ticks) {
    (void) stepSize;
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    uint8_t seqId = (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx);
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    SeqEvent evs[6];
    uint16_t idxs[6];
    int n = seqCollectStepEvents(seqId, step, evs, idxs, 6);
    if (n == 0) {
        seqAddEvent(seqId, step, 0, 60u, 100u, 4u, 0u, 0u);
        stepActivated_[seqId] = true;
        return;
    }
    for (int i = 0; i < n; ++i) {
        int np = (int) seqEvents[idxs[i]].note + ticks;
        if (np < 1 || np > 127) return;
    }
    for (int i = 0; i < n; ++i) {
        seqEvents[idxs[i]].note = (uint8_t) ((int) seqEvents[idxs[i]].note + ticks);
    }
}

void Sequencer::subChangeCurrentVelocity(int subIdx, int stepCursor, int stepSize, int ticks) {
    (void) stepSize;
    if (subIdx < 0 || subIdx >= SEQ_SUB_COUNT) return;
    uint8_t seqId = (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx);
    uint8_t step = (uint8_t) clampInt(stepCursor, 0, 63);
    SeqEvent evs[6];
    uint16_t idxs[6];
    int n = seqCollectStepEvents(seqId, step, evs, idxs, 6);
    for (int i = 0; i < n; ++i) {
        seqEvents[idxs[i]].vel = (uint8_t) clampInt((int) seqEvents[idxs[i]].vel + ticks, 1, 127);
    }
}

void Sequencer::stepChangeGate(int instrument, int subIdx, int step, int delta) {
    bool isSub = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT);
    if (!isSub) markTrackAnchorDirty(instrument);
    uint8_t seqId = isSub ? (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx) : instrumentStepSeq_[instrument];
    SeqEvent evs[8];
    uint16_t idxs[8];
    int n = seqCollectStepEvents(seqId, (uint8_t) clampInt(step, 0, 63), evs, idxs, 8);
    for (int i = 0; i < n; ++i) {
        int g = clampInt((int) (evs[i].gateFlags & 0x3Fu) + delta, 1, 63);
        seqEvents[idxs[i]].gateFlags = (uint8_t) ((evs[i].gateFlags & 0xC0u) | (uint8_t) g);
    }
}

void Sequencer::stepSetMicroOffset(int seqId, int step, int noteFilter, int8_t micro) {
    if (seqId < 0 || seqId >= NUMBER_OF_STEP_SEQUENCES) return;
    int8_t m = (int8_t) clampInt((int) micro, -32, 32);
    SeqEvent evs[8];
    uint16_t idxs[8];
    int n = seqCollectStepEvents((uint8_t) seqId, (uint8_t) clampInt(step, 0, 63), evs, idxs, 8);
    for (int i = 0; i < n; ++i) {
        if (noteFilter < 0 || evs[i].note == (uint8_t) noteFilter) {
            seqEvents[idxs[i]].microOffset = m;
        }
    }
}

void Sequencer::stepSetGateFlags(int seqId, int step, int noteFilter, uint8_t gateFlags) {
    if (seqId < 0 || seqId >= NUMBER_OF_STEP_SEQUENCES) return;
    SeqEvent evs[8];
    uint16_t idxs[8];
    int n = seqCollectStepEvents((uint8_t) seqId, (uint8_t) clampInt(step, 0, 63), evs, idxs, 8);
    for (int i = 0; i < n; ++i) {
        if (noteFilter < 0 || evs[i].note == (uint8_t) noteFilter) {
            seqEvents[idxs[i]].gateFlags = gateFlags;
        }
    }
}

void Sequencer::stepSetCond(int seqId, int step, int noteFilter, uint8_t cond) {
    if (seqId < 0 || seqId >= NUMBER_OF_STEP_SEQUENCES) return;
    SeqEvent evs[8];
    uint16_t idxs[8];
    int n = seqCollectStepEvents((uint8_t) seqId, (uint8_t) clampInt(step, 0, 63), evs, idxs, 8);
    for (int i = 0; i < n; ++i) {
        if (noteFilter < 0 || evs[i].note == (uint8_t) noteFilter) {
            seqEvents[idxs[i]].cond = cond;
        }
    }
}

void Sequencer::stepSetEventVel(int seqId, int step, int noteFilter, uint8_t vel) {
    if (seqId < 0 || seqId >= NUMBER_OF_STEP_SEQUENCES) return;
    uint8_t v = (uint8_t) clampInt((int) vel, 1, 127);
    SeqEvent evs[8];
    uint16_t idxs[8];
    int n = seqCollectStepEvents((uint8_t) seqId, (uint8_t) clampInt(step, 0, 63), evs, idxs, 8);
    for (int i = 0; i < n; ++i) {
        if (noteFilter < 0 || evs[i].note == (uint8_t) noteFilter) {
            seqEvents[idxs[i]].vel = v;
        }
    }
}

void Sequencer::stepSetNoteAtSlot(int seqId, int step, int noteSlot, int ticks, uint8_t defaultGateCode) {
    if (seqId < 0 || seqId >= NUMBER_OF_STEP_SEQUENCES || noteSlot < 0 || noteSlot >= 6) return;
    uint8_t st = (uint8_t) clampInt(step, 0, 63);
    SeqEvent evs[6];
    uint16_t idxs[6];
    int n = seqCollectStepEvents((uint8_t) seqId, st, evs, idxs, 6);

    if (noteSlot < n) {
        uint8_t cur = evs[noteSlot].note;
        if (isHyperstepNote(cur)) return;
        int np = (int) cur + ticks;
        if (np <= 0) {
            seqEvents[idxs[noteSlot]].flags |= SEQ_EVT_FLAG_ZOMBIE;
            seqExtra.seqZombieDirty = 1u;
            seqSweepZombies();
            stepActivated_[seqId] = seqSequenceHasEvents((uint8_t) seqId);
        } else {
            seqEvents[idxs[noteSlot]].note = (uint8_t) clampInt(np, 1, 127);
        }
    } else if (ticks > 0) {
        int ref = 0;
        uint8_t vel = 100u;
        int8_t micro = 0;
        uint8_t gf = (uint8_t) clampInt(defaultGateCode, 1, 63);
        uint8_t cond = 0u;
        for (int i = 0; i < n; ++i) {
            if (!isHyperstepNote(evs[i].note) && (int) evs[i].note > ref) ref = (int) evs[i].note;
            if (i == 0) { vel = evs[0].vel; micro = evs[0].microOffset; gf = evs[0].gateFlags; cond = evs[0].cond; }
        }
        uint8_t newNote = (uint8_t) clampInt((ref > 0) ? (ref + 3) : 60, 1, 127);
        seqAddEvent((uint8_t) seqId, st, micro, newNote, vel, gf, cond, 0u);
        stepActivated_[seqId] = true;
    }
}

void Sequencer::kitToggleOrSetHit(int instrument, int step, uint8_t kitMidiNote, uint8_t vel, uint8_t defaultGateCode) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    markTrackAnchorDirty(instrument);
    uint8_t seqId = instrumentStepSeq_[instrument];
    uint8_t st = (uint8_t) clampInt(step, 0, 63);
    if (vel == 0u) {
        seqRemoveEventAt(seqId, st, kitMidiNote);
    } else {
        uint8_t gf = (uint8_t) clampInt(defaultGateCode, 1, 62);
        seqAddEvent(seqId, st, 0, kitMidiNote, (uint8_t) clampInt(vel, 1, 127), gf, 0u, 0u);
        stepActivated_[seqId] = true;
    }
}

void Sequencer::changeStepNoteSlot(int instrument, int subIdx, int stepCursor, int stepSize, int noteSlot, int ticks) {
    (void) stepSize;
    bool isSub = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT);
    if (!isSub) markTrackAnchorDirty(instrument);
    int seqId = isSub ? (SEQ_SUB_SEQ_BASE + subIdx) : (int) instrumentStepSeq_[instrument];
    stepSetNoteAtSlot(seqId, stepCursor, noteSlot, ticks, 4u);
}

void Sequencer::changeStepVelocity(int instrument, int subIdx, int stepCursor, int stepSize, int ticks) {
    (void) stepSize;
    bool isSub = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT);
    if (!isSub) markTrackAnchorDirty(instrument);
    uint8_t seqId = isSub ? (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx) : instrumentStepSeq_[instrument];
    SeqEvent evs[8];
    uint16_t idxs[8];
    int n = seqCollectStepEvents(seqId, (uint8_t) clampInt(stepCursor, 0, 63), evs, idxs, 8);
    for (int i = 0; i < n; ++i) {
        if (!isHyperstepNote(evs[i].note)) {
            seqEvents[idxs[i]].vel = (uint8_t) clampInt((int) evs[i].vel + ticks, 1, 127);
        }
    }
}

// =============================================================================
// Non-Destructive Grid Quantizer & Step Tools (Lossless on SeqEvent!)
// =============================================================================
static inline uint8_t getToolsSeqId(const Sequencer *seq, int instrument, int subIdx) {
    if (subIdx >= 0 && subIdx < SEQ_SUB_COUNT) {
        return (uint8_t) (SEQ_SUB_SEQ_BASE + subIdx);
    }
    return (instrument >= 0 && instrument < NUMBER_OF_TIMBRES)
        ? const_cast<Sequencer *>(seq)->getInstrumentStepSeq(instrument) : 0u;
}

uint8_t Sequencer::getTrackQuantGrid(uint8_t instrument) const {
    return (instrument < NUMBER_OF_TIMBRES) ? seqExtra.tracks[instrument].quantGrid : 0u;
}

void Sequencer::setTrackQuantGrid(uint8_t instrument, uint8_t gridMode) {
    if (instrument < NUMBER_OF_TIMBRES) seqExtra.tracks[instrument].quantGrid = (gridMode > 6u) ? 6u : gridMode;
}

uint8_t Sequencer::getTrackQuantStrength(uint8_t instrument) const {
    return (instrument < NUMBER_OF_TIMBRES) ? seqExtra.tracks[instrument].quantStrength : 100u;
}

void Sequencer::setTrackQuantStrength(uint8_t instrument, uint8_t strengthPct) {
    if (instrument < NUMBER_OF_TIMBRES) seqExtra.tracks[instrument].quantStrength = (strengthPct > 100u) ? 100u : strengthPct;
}

void Sequencer::captureStepToolsUndo(int instrument, int subIdx) {
    uint8_t seqId = getToolsSeqId(this, instrument, subIdx);
    seqSweepZombies();
    uint16_t count = 0u;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE && count < 256u) {
        const SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u) {
            SeqDiskEvent &d = seqToolsUndoEvents[count++];
            d.seqId = seqId;
            d.step = e.step;
            d.microOffset = e.microOffset;
            d.note = e.note;
            d.vel = e.vel;
            d.gateFlags = e.gateFlags;
            d.cond = e.cond;
            d.flags = e.flags;
        }
        cur = e.next;
    }
    seqToolsUndoSeqId = seqId;
    seqToolsUndoCount = count;
    if (instrument >= 0 && instrument < NUMBER_OF_TIMBRES) {
        seqToolsUndoQuantGrid = seqExtra.tracks[instrument].quantGrid;
        seqToolsUndoQuantStr  = seqExtra.tracks[instrument].quantStrength;
    }
}

bool Sequencer::hasStepToolsUndo(int instrument, int subIdx) const {
    return (seqToolsUndoSeqId == getToolsSeqId(this, instrument, subIdx));
}

bool Sequencer::restoreStepToolsUndo(int instrument, int subIdx) {
    if (!hasStepToolsUndo(instrument, subIdx)) return false;
    uint8_t seqId = seqToolsUndoSeqId;
    seqClearSequence(seqId);
    for (uint16_t i = 0u; i < seqToolsUndoCount; ++i) {
        const SeqDiskEvent &d = seqToolsUndoEvents[i];
        seqAddEvent(seqId, d.step, d.microOffset, d.note, d.vel, d.gateFlags, d.cond, d.flags);
    }
    stepActivated_[seqId] = (seqToolsUndoCount > 0u);
    if (instrument >= 0 && instrument < NUMBER_OF_TIMBRES) {
        seqExtra.tracks[instrument].quantGrid     = seqToolsUndoQuantGrid;
        seqExtra.tracks[instrument].quantStrength = seqToolsUndoQuantStr;
        markTrackAnchorDirty(instrument);
    }
    return true;
}

void Sequencer::commitGridQuantize(int instrument, int subIdx) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    uint8_t grid = seqExtra.tracks[instrument].quantGrid;
    uint8_t str  = seqExtra.tracks[instrument].quantStrength;
    if (grid == 0u || str == 0u) return;

    uint8_t seqId = getToolsSeqId(this, instrument, subIdx);
    uint8_t steps = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT) ? getSubSteps(subIdx) : getNoteSteps(instrument);
    int32_t loopTicks = (int32_t) steps * 64;
    seqSweepZombies();

    SeqDiskEvent *scratch = (SeqDiskEvent *) seqGridBridgeBuf;
    int n = 0;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE && n < 256) {
        const SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && e.step < steps) {
            int32_t qTick = applyNonDestructiveQuantize((int32_t) e.step * 64 + (int32_t) e.microOffset, grid, str, loopTicks);
            qTick %= loopTicks;
            if (qTick < 0) qTick += loopTicks;
            int newStep = (int) ((qTick + 32) / 64) % (int) steps;
            int newMicro = (int) qTick - newStep * 64;
            if (newMicro > loopTicks / 2) newMicro -= loopTicks;
            else if (newMicro < -loopTicks / 2) newMicro += loopTicks;
            newMicro = clampInt(newMicro, -32, 32);

            SeqDiskEvent &d = scratch[n++];
            d.seqId = seqId;
            d.step = (uint8_t) newStep;
            d.microOffset = (int8_t) newMicro;
            d.note = e.note;
            d.vel = e.vel;
            d.gateFlags = e.gateFlags;
            d.cond = e.cond;
            d.flags = e.flags;
        }
        cur = e.next;
    }
    seqClearSequence(seqId);
    for (int i = 0; i < n; ++i) {
        const SeqDiskEvent &d = scratch[i];
        seqAddEvent(seqId, d.step, d.microOffset, d.note, d.vel, d.gateFlags, d.cond, d.flags);
    }
    stepActivated_[seqId] = (n > 0);
    seqExtra.tracks[instrument].quantGrid = 0u;
    if (subIdx < 0) markTrackAnchorDirty(instrument);
}

void Sequencer::rotateStepSequence(int instrument, int subIdx, int deltaSteps) {
    if (deltaSteps == 0) return;
    uint8_t seqId = getToolsSeqId(this, instrument, subIdx);
    uint8_t steps = (subIdx >= 0 && subIdx < SEQ_SUB_COUNT) ? getSubSteps(subIdx) : getNoteSteps(instrument);
    seqRotateSequence(seqId, deltaSteps, steps);
    if (subIdx < 0) markTrackAnchorDirty(instrument);
}

void Sequencer::transposeStepSequence(int instrument, int subIdx, int deltaSemitones) {
    if (deltaSemitones == 0) return;
    if (subIdx < 0 && isTimbreKitEngine((uint8_t) instrument)) return; // Protect kit mapping!
    uint8_t seqId = getToolsSeqId(this, instrument, subIdx);
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && !isHyperstepNote(e.note)) {
            e.note = (uint8_t) clampInt((int) e.note + deltaSemitones, 1, 120);
        }
        cur = e.next;
    }
    if (subIdx < 0) markTrackAnchorDirty(instrument);
}

void Sequencer::scaleQuantizeStepSequence(int instrument, int subIdx) {
    if (instrument < 0 || instrument >= NUMBER_OF_TIMBRES) return;
    if (subIdx < 0 && isTimbreKitEngine((uint8_t) instrument)) return;
    uint8_t seqId = getToolsSeqId(this, instrument, subIdx);
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && !isHyperstepNote(e.note)) {
            e.note = quantizeNoteToScale((uint8_t) instrument, (int16_t) e.note);
        }
        cur = e.next;
    }
    if (subIdx < 0) markTrackAnchorDirty(instrument);
}

void Sequencer::humanizeStepSequenceVelocity(int instrument, int subIdx) {
    uint8_t seqId = getToolsSeqId(this, instrument, subIdx);
    static uint32_t humRng = 0x9E3779B9u;
    uint16_t cur = seqExtra.seqHead[seqId];
    while (cur != 0u && cur < SEQ_EVENT_POOL_SIZE) {
        SeqEvent &e = seqEvents[cur];
        if ((e.flags & SEQ_EVT_FLAG_ZOMBIE) == 0u && !isHyperstepNote(e.note)) {
            humRng = 1664525u * humRng + 1013904223u;
            int dVel = (int) ((humRng >> 24) % 21u) - 10;
            e.vel = (uint8_t) clampInt((int) e.vel + dVel, 12, 127);
            humRng = 1664525u * humRng + 1013904223u;
            int dMic = (int) ((humRng >> 24) % 9u) - 4; // subtle -4..+4 tick groove humanization
            e.microOffset = (int8_t) clampInt((int) e.microOffset + dMic, -32, 32);
        }
        cur = e.next;
    }
    if (subIdx < 0) markTrackAnchorDirty(instrument);
}
