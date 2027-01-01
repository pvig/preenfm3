/*
 * Copyright 2013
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

extern "C" {
#include "usb_midi.h"
}

#include "MidiDecoder.h"
#include "RingBuffer.h"
#include "Sequencer.h"

// Let's call it MidiOut despite USB spec
uint8_t usbMidiOutBuff[64];
uint8_t *usbMidiOutBuffWrt;

extern UART_HandleTypeDef huart1;

#define INV127 .00787401574803149606f
#define INV64  .015625f

static inline float ccToPercentFloat(unsigned char ccValue) {
    int percent = ((int) ccValue * 100 + 63) / 127;
    return (float) percent * 0.01f;
}

static inline int percentFloatToInt(float value) {
    return (value >= 0.0f) ? (int) (value * 100.0f + 0.5f) : (int) (value * 100.0f - 0.5f);
}

static inline float ccToDynamicsIndex(unsigned char ccValue) {
    return (ccValue < 7) ? (float) ccValue : (float) (((int) ccValue * 7) / 128);
}

RingBuffer<uint8_t, 64> usartBufferIn;
RingBuffer<uint8_t, 64> usartBufferOut;
RingBuffer<AsyncAction, 16> asyncActions;


// Let's have sysexBuffer in regular RAM.
#define SYSEX_BUFFER_SIZE 32
uint8_t sysexBuffer[SYSEX_BUFFER_SIZE];


extern SeqEvent seqEvents[SEQ_EVENT_POOL_SIZE];

struct SeqSysexState {
    uint32_t dumpSeqMask;      // Bitmask of seqIds (0..29) queued for event dump
    uint16_t dumpNodeCursor;   // Current pool node index when streaming dumpActiveSeqId (0 = idle)
    uint16_t dumpSentCount;    // Events sent so far for dumpActiveSeqId
    uint8_t  dumpActiveSeqId;  // 0..29 or 0xFF when idle
    uint8_t  dumpStateReq;     // 1 = send 0x81 global state packet
};
static SeqSysexState seqSysex __attribute__((section(".ram_d3")));

MidiDecoder::MidiDecoder() {
    seqSysex.dumpSeqMask = 0u;
    seqSysex.dumpNodeCursor = 0u;
    seqSysex.dumpSentCount = 0u;
    seqSysex.dumpActiveSeqId = 0xFFu;
    seqSysex.dumpStateReq = 0u;

    currentEventState.eventState = MIDI_EVENT_WAITING;
    currentEventState.index = 0;
    this->isExternalMidiClockStarted = false;
    this->midiClockCpt = 0;
    this->runningStatus = 0;
    for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
        omniOn[t] = false;
        bankNumber[t] = 0;
        bankNumberLSB[t] = 0;
    }

    for (int k = 0; k < 64; k++) {
        usbMidiOutBuff[k] = 0;
    }

    usbMidiOutBuffWrt = usbMidiOutBuff;
}

MidiDecoder::~MidiDecoder() {
}

void MidiDecoder::setSynth(Synth* synth) {
    this->synth = synth;
}

void MidiDecoder::setVisualInfo(VisualInfo *visualInfo) {
    this->visualInfo = visualInfo;
}

void MidiDecoder::newByte(unsigned char byte) {
    // Realtime first !
    if (byte >= 0xF8) {
        switch (byte) {
        case MIDI_CLOCK:
            this->midiClockCpt++;
            this->synth->midiTick(true);
            if (unlikely(this->midiClockCpt == 6)) {
                if (this->isExternalMidiClockStarted) {
                    this->songPosition++;
                }
                this->midiClockCpt = 0;
                this->synth->midiClockSongPositionStep(this->songPosition);

                if (unlikely((this->songPosition & 0x3) == 0)) {
                    this->visualInfo->midiClock(true);
                }
                if (unlikely((this->songPosition & 0x3) == 0x2)) {
                    this->visualInfo->midiClock(false);
                }
            }
            break;
        case MIDI_START:
            if (!this->isExternalMidiClockStarted) {
                this->isExternalMidiClockStarted = true;
                this->songPosition = 0;
                this->midiClockCpt = 0;
                this->synth->midiClockStart(true);
            }
            break;
        case MIDI_CONTINUE:
            if (!this->isExternalMidiClockStarted) {
                this->isExternalMidiClockStarted = true;
                this->midiClockCpt = 0;
                this->synth->midiClockContinue(this->songPosition, true);
            }
            break;
        case MIDI_STOP:
            if (this->isExternalMidiClockStarted) {
                this->isExternalMidiClockStarted = false;
                this->synth->midiClockStop(true);
                this->visualInfo->midiClock(false);
            }
            break;
        }
    } else {
        switch (currentEventState.eventState) {
        case MIDI_EVENT_WAITING:
            if (unlikely(byte >= 0x80)) {
                // Running status is cleared later in newMEssageType() if byte >= 0xF0
                this->runningStatus = byte;
                newMessageType(byte);
            } else {
                // midi source use running status...
                if (this->runningStatus > 0) {
                    newMessageType(this->runningStatus);
                    newMessageData(byte);
                }
            }
            break;
        case MIDI_EVENT_IN_PROGRESS:
            newMessageData(byte);
            break;
        case MIDI_EVENT_SYSEX:
            if (likely(currentEventState.index < SYSEX_BUFFER_SIZE)) {
                sysexBuffer[currentEventState.index++] = byte;
            }
            if (byte == MIDI_SYSEX_END) {
                if (currentEventState.index < SYSEX_BUFFER_SIZE) {
                    // End of sysex =>Analyse Sysex
                    if (this->analyseSysexBuffer(sysexBuffer, currentEventState.index) == 1) {
                        currentEventState.eventState = MIDI_EVENT_COMPLETE;
                    }
                }
                currentEventState.eventState = MIDI_EVENT_WAITING;
                currentEventState.index = 0;
            }
            break;
        default:
            break;
        }
    }
}

void MidiDecoder::newMessageData(unsigned char byte) {
    currentEvent.value[currentEventState.index++] = byte;
    if (currentEventState.index == currentEventState.numberOfBytes) {
        midiEventReceived(currentEvent);
        currentEventState.eventState = MIDI_EVENT_WAITING;
        currentEventState.index = 0;
    }
}

void MidiDecoder::newMessageType(unsigned char byte) {
    currentEvent.eventType = (EventType) (byte & 0xf0);
    currentEvent.channel = byte & 0x0f;

    switch (currentEvent.eventType) {
    case MIDI_NOTE_OFF:
    case MIDI_NOTE_ON:
    case MIDI_CONTROL_CHANGE:
    case MIDI_PITCH_BEND:
    case MIDI_POLY_AFTER_TOUCH:
        currentEventState.numberOfBytes = 2;
        currentEventState.eventState = MIDI_EVENT_IN_PROGRESS;
        break;
    case MIDI_AFTER_TOUCH:
    case MIDI_PROGRAM_CHANGE:
        currentEventState.numberOfBytes = 1;
        currentEventState.eventState = MIDI_EVENT_IN_PROGRESS;
        break;
    case MIDI_SYSTEM_COMMON:
        this->runningStatus = 0;
        switch (byte) {
        case MIDI_SYSEX:
            currentEventState.eventState = MIDI_EVENT_SYSEX;
            currentEventState.index = 0;
            break;
        case MIDI_SONG_POSITION:
            currentEvent.eventType = MIDI_SONG_POSITION;
            // Channel hack to make it accepted
            if (this->synthState_->mixerState.instrumentState_[0].midiChannel == 0) {
                currentEvent.channel = 0;
            } else {
                currentEvent.channel = this->synthState_->mixerState.instrumentState_[0].midiChannel - 1;
            }
            currentEventState.numberOfBytes = 2;
            currentEventState.eventState = MIDI_EVENT_IN_PROGRESS;
            break;
        default:
            break;
        }
        break;
    default:
        // Nothing to do...
        break;
    }
}



void MidiDecoder::midiEventReceived(MidiEvent& midiEvent) {
    int timbreIndex = 0;
    int timbres[6];
    bool isInst1MPE = this->synthState_->mixerState.MPE_inst1_ > 0;

    if (unlikely(isInst1MPE)) {
    	// Special MPE Case
    	midiEventForInstrument1MPE(midiEvent);
    }

    if (unlikely(midiEvent.channel == (this->synthState_->mixerState.globalChannel_ - 1))) {
        // Midi global => all timbres
    	// add instrument 1 if not MPE
    	if (likely(!isInst1MPE)) {
    			timbres[timbreIndex++] = 0;
    	}
        timbres[timbreIndex++] = 1;
        timbres[timbreIndex++] = 2;
        timbres[timbreIndex++] = 3;
        timbres[timbreIndex++] = 4;
        timbres[timbreIndex++] = 5;
    } else if (unlikely(midiEvent.channel == (this->synthState_->mixerState.currentChannel_ - 1))) {
        // Midi current
        timbres[timbreIndex++] = currentTimbre;
    } else {
        if (omniOn[0] || this->synthState_->mixerState.instrumentState_[0].midiChannel == 0
                || (this->synthState_->mixerState.instrumentState_[0].midiChannel - 1) == midiEvent.channel) {
        	if (likely(!isInst1MPE)) {
        		timbres[timbreIndex++] = 0;
        	}
        }
        if (omniOn[1] || this->synthState_->mixerState.instrumentState_[1].midiChannel == 0
                || (this->synthState_->mixerState.instrumentState_[1].midiChannel - 1) == midiEvent.channel) {
            timbres[timbreIndex++] = 1;
        }
        if (omniOn[2] || this->synthState_->mixerState.instrumentState_[2].midiChannel == 0
                || (this->synthState_->mixerState.instrumentState_[2].midiChannel - 1) == midiEvent.channel) {
            timbres[timbreIndex++] = 2;
        }
        if (omniOn[3] || this->synthState_->mixerState.instrumentState_[3].midiChannel == 0
                || (this->synthState_->mixerState.instrumentState_[3].midiChannel - 1) == midiEvent.channel) {
            timbres[timbreIndex++] = 3;
        }
        if (omniOn[4] || this->synthState_->mixerState.instrumentState_[4].midiChannel == 0
                || (this->synthState_->mixerState.instrumentState_[4].midiChannel - 1) == midiEvent.channel) {
            timbres[timbreIndex++] = 4;
        }
        if (omniOn[5] || this->synthState_->mixerState.instrumentState_[5].midiChannel == 0
                || (this->synthState_->mixerState.instrumentState_[5].midiChannel - 1) == midiEvent.channel) {
            timbres[timbreIndex++] = 5;
        }
    }

    if (timbreIndex == 0) {
        // No accurate channel
        return;
    }

    switch (midiEvent.eventType) {
    case MIDI_NOTE_OFF:
        if (this->synthState_->fullState.synthMode == SYNTH_MODE_SEQUENCER && this->synth != 0) {
            Sequencer *seq = this->synth->getSequencer();
            if (seq != 0) {
                seq->insertNote((uint8_t) currentTimbre, (uint8_t) midiEvent.value[0], 0);
            }
        }
        for (int tk = 0; tk < timbreIndex; tk++) {
            int timbre = timbres[tk];
            char note = midiEvent.value[0] + this->synthState_->mixerState.instrumentState_[timbre].shiftNote;
            if (likely(
                    midiEvent.value[0] >= this->synthState_->mixerState.instrumentState_[timbre].firstNote
                    && midiEvent.value[0] <= this->synthState_->mixerState.instrumentState_[timbre].lastNote)
                    && note >= 0 && note <= 127) {
                this->synth->noteOff(timbre, note);
            }
        }
        break;
    case MIDI_NOTE_ON:
        if (this->synthState_->fullState.synthMode == SYNTH_MODE_SEQUENCER && this->synth != 0) {
            Sequencer *seq = this->synth->getSequencer();
            if (seq != 0) {
                seq->insertNote((uint8_t) currentTimbre, (uint8_t) midiEvent.value[0], (uint8_t) midiEvent.value[1]);
            }
        }
        // Some keyboards send note-off this way
        for (int tk = 0; tk < timbreIndex; tk++) {
            int timbre = timbres[tk];
            char note = midiEvent.value[0] + this->synthState_->mixerState.instrumentState_[timbre].shiftNote;
            if (likely(
                    midiEvent.value[0] >= this->synthState_->mixerState.instrumentState_[timbre].firstNote
                    && midiEvent.value[0] <= this->synthState_->mixerState.instrumentState_[timbre].lastNote
                    && note >= 0 && note <= 127)) {
                if (midiEvent.value[1] == 0) {
                    this->synth->noteOff(timbre, note);
                } else {
                    this->synth->noteOn(timbre, note, midiEvent.value[1]);
                    visualInfo->noteOn(timbre, true);
                }
            }
        }
        break;
    case MIDI_CONTROL_CHANGE: {
        // When multiple timbres share a MIDI channel (layers / All / Global),
        // only dump one timbre per request (prefer currentTimbre if targeted).
        int dumpTimbre = timbres[0];
        for (int tk = 0; tk < timbreIndex; tk++) {
            if (timbres[tk] == currentTimbre) {
                dumpTimbre = currentTimbre;
                break;
            }
        }
        for (int tk = 0; tk < timbreIndex; tk++) {
            controlChange(timbres[tk], midiEvent, timbres[tk] == dumpTimbre);
        }
        break;
    }
    case MIDI_POLY_AFTER_TOUCH:
        for (int tk = 0; tk < timbreIndex; tk++) {
            int timbre = timbres[tk];
            char note = midiEvent.value[0] + this->synthState_->mixerState.instrumentState_[timbre].shiftNote;
            if (likely(note >= 0 && note <= 127)) {
                this->synth->getTimbre(timbres[tk])->setMatrixPolyAfterTouch(note, INV127 * midiEvent.value[1]);
            }
        }
        break;
    case MIDI_AFTER_TOUCH:
        for (int tk = 0; tk < timbreIndex; tk++) {
            this->synth->getTimbre(timbres[tk])->setMatrixSource(MATRIX_SOURCE_AFTERTOUCH, INV127 * midiEvent.value[0]);
        }
        break;
    case MIDI_PITCH_BEND: {
        int pb = ((int) midiEvent.value[1] << 7) + (int) midiEvent.value[0] - 8192;
        for (int tk = 0; tk < timbreIndex; tk++) {
            this->synth->getTimbre(timbres[tk])->setMatrixSource(MATRIX_SOURCE_PITCHBEND, (float) pb * .00012207031250000000f);
        }
        break;
    }
    case MIDI_PROGRAM_CHANGE:
        if (this->synthState_->fullState.midiConfigValue[MIDICONFIG_PROGRAM_CHANGE]) {
            AsyncAction newAction;
            newAction.fullBytes = 0l;
            newAction.action.actionType = LOAD_PRESET;
            for (int tk = 0; tk < timbreIndex; tk++) {
                newAction.action.timbre |= (1 << timbres[tk]);
            }
            newAction.action.param1 = bankNumber[timbres[0]];
            newAction.action.param2 = bankNumberLSB[timbres[0]];
            newAction.action.param3 = midiEvent.value[0];
            asyncActions.insert(newAction);
        }
        break;
    case MIDI_SONG_POSITION:
        this->songPosition = ((int) midiEvent.value[1] << 7) + midiEvent.value[0];
        this->synth->midiClockSetSongPosition(this->songPosition, true);
        break;
    default:
        break;
    }
}


void MidiDecoder::midiEventForInstrument1MPE(MidiEvent& midiEvent) {

	// MPE only available on instrument
	int timbre = 0;

	if (midiEvent.channel == 0) {
		// special case for global midi
    	// CC74 is per voice, the rest is only on channel 0
		switch (midiEvent.eventType) {
	    case MIDI_CONTROL_CHANGE: {
			controlChange(0, midiEvent);
	    }
		case MIDI_PITCH_BEND: {
			int pb = ((int) midiEvent.value[1] << 7) + (int) midiEvent.value[0] - 8192;
			// PITCH BEND in MPE mode we devide by 819.2 and not 8192 to have a x10 value
			this->synth->getTimbre(0)->setMatrixSource(MATRIX_SOURCE_PITCHBEND, (float) pb * .00012207031250000000f);
			break;
		}
	    case MIDI_AFTER_TOUCH: {
	        this->synth->getTimbre(0)->setMatrixSource(MATRIX_SOURCE_AFTERTOUCH, INV127 * midiEvent.value[0]);
	        break;
	    }
        default:
            break;
		}
		return;
	}


	switch (midiEvent.eventType) {
    case MIDI_NOTE_OFF: {
		char note = midiEvent.value[0] + this->synthState_->mixerState.instrumentState_[timbre].shiftNote;
		if (likely(
				midiEvent.value[0] >= this->synthState_->mixerState.instrumentState_[timbre].firstNote
				&& midiEvent.value[0] <= this->synthState_->mixerState.instrumentState_[timbre].lastNote)
				&& note >= 0 && note <= 127) {
			this->synth->getTimbre(0)->noteOffMPE(midiEvent.channel, note, midiEvent.value[1]);
		}
        break;
    }
    case MIDI_NOTE_ON: {
		char note = midiEvent.value[0] + this->synthState_->mixerState.instrumentState_[timbre].shiftNote;
		if (likely(
				midiEvent.value[0] >= this->synthState_->mixerState.instrumentState_[timbre].firstNote
				&& midiEvent.value[0] <= this->synthState_->mixerState.instrumentState_[timbre].lastNote
				&& note >= 0 && note <= 127)) {
			if (midiEvent.value[1] == 0) {
				this->synth->getTimbre(0)->noteOffMPE(midiEvent.channel, note, midiEvent.value[1]);
			} else {
				this->synth->getTimbre(0)->noteOnMPE(midiEvent.channel, note, midiEvent.value[1]);
				visualInfo->noteOn(0, true);
			}
		}
        break;
    }
    case MIDI_AFTER_TOUCH: {
        this->synth->getTimbre(0)->setMatrixSourceMPE(midiEvent.channel, MATRIX_SOURCE_AFTERTOUCH_MPE, INV127 * midiEvent.value[0]);
        break;
    }
    case MIDI_CONTROL_CHANGE:
		switch (midiEvent.value[0]) {
		case CC_MPE_SLIDE_CC74:
			this->synth->getTimbre(0)->setMatrixSourceMPE(midiEvent.channel, MATRIX_SOURCE_MPESLIDE, INV127 * midiEvent.value[1]);
		}
        break;
    case MIDI_PITCH_BEND: {
        int pb = ((int) midiEvent.value[1] << 7) + (int) midiEvent.value[0] - 8192;
        this->synth->getTimbre(0)->setMatrixSourceMPE(midiEvent.channel, MATRIX_SOURCE_PITCHBEND_MPE, (float) pb * .00012207031250000000f);
        break;
    }
    default:
        break;
	}
}



static uint8_t mapModWheelToDiscrete(uint8_t ccVal, uint8_t currentIdx, uint8_t count) {
    if (count <= 1) {
        return 0;
    }
    uint8_t rawIdx = (uint8_t) (((int) ccVal * (int) count) / 128);
    if (rawIdx >= count) {
        rawIdx = (uint8_t) (count - 1);
    }
    if (rawIdx == currentIdx) {
        return currentIdx;
    }
    // ±2 MIDI-unit hysteresis around bucket boundaries to prevent wheel jitter
    if (rawIdx == (uint8_t) (currentIdx + 1)) {
        int boundary = (((int) currentIdx + 1) * 128) / (int) count;
        if ((int) ccVal < boundary + 2) {
            return currentIdx;
        }
    } else if (currentIdx > 0 && rawIdx == (uint8_t) (currentIdx - 1)) {
        int boundary = ((int) currentIdx * 128) / (int) count;
        if ((int) ccVal > boundary - 2) {
            return currentIdx;
        }
    }
    return rawIdx;
}

void MidiDecoder::applyCCFromSequencer(uint8_t timbre, uint8_t cc, uint8_t value, uint8_t voiceDebounceBlocks) {
    if (timbre >= NUMBER_OF_TIMBRES || this->synth == 0) {
        return;
    }
    if (cc == SEQ_CC_VOICE_ROLE) {
        uint8_t next = (value < CPT_PART_COUNT) ? value : (uint8_t) (CPT_PART_COUNT - 1);
        uint8_t oldVal = this->synthState_->mixerState.instrumentState_[timbre].cptPart;
        if (oldVal != next) {
            this->synthState_->mixerState.instrumentState_[timbre].cptPart = next;
            this->synth->getTimbre(timbre)->updateCounterpointMode(voiceDebounceBlocks);
            this->synthState_->propagateNewMixerValueFromExternal(timbre, MIXER_VALUE_CPT_PART, (float) oldVal, (float) next);
        }
        return;
    }
    if (cc == SEQ_CC_VOICE_RULE) {
        uint8_t next = (value < CPT_RULE_COUNT) ? value : (uint8_t) (CPT_RULE_COUNT - 1);
        uint8_t oldVal = this->synthState_->mixerState.instrumentState_[timbre].cptRule;
        if (oldVal != next) {
            this->synthState_->mixerState.instrumentState_[timbre].cptRule = next;
            this->synth->getTimbre(timbre)->updateCounterpointMode(voiceDebounceBlocks);
            this->synthState_->propagateNewMixerValueFromExternal(timbre, MIXER_VALUE_CPT_RULE, (float) oldVal, (float) next);
        }
        return;
    }
    MidiEvent ev;
    ev.eventType = MIDI_CONTROL_CHANGE;
    int ch = this->synthState_->mixerState.instrumentState_[timbre].midiChannel - 1;
    ev.channel = (ch >= 0) ? (unsigned char) ch : 0;
    ev.value[0] = cc;
    ev.value[1] = value;
    controlChange((int) timbre, ev, false, true);
}

bool MidiDecoder::applyMatrixCCFloatFromSequencer(uint8_t timbre, uint8_t cc, float normValue) {
    if (timbre >= NUMBER_OF_TIMBRES || this->synth == 0) {
        return false;
    }
    if (normValue < 0.0f) normValue = 0.0f;
    else if (normValue > 1.0f) normValue = 1.0f;

    if (unlikely(this->synthState_->mixerState.userCC_[0] == cc)) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC1, normValue);
        return true;
    }
    if (unlikely(this->synthState_->mixerState.userCC_[1] == cc)) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC2, normValue);
        return true;
    }
    if (unlikely(this->synthState_->mixerState.userCC_[2] == cc)) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC3, normValue);
        return true;
    }
    if (unlikely(this->synthState_->mixerState.userCC_[3] == cc)) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC4, normValue);
        return true;
    }
    if (cc == CC_MODWHEEL) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_MODWHEEL, normValue);
        return true;
    }
    if (cc == CC_BREATH) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_BREATH, normValue);
        return true;
    }
    return false;
}

void MidiDecoder::controlChange(int timbre, MidiEvent& midiEvent, bool allowNrpnDump) {
    controlChange(timbre, midiEvent, allowNrpnDump, false);
}

void MidiDecoder::controlChange(int timbre, MidiEvent& midiEvent, bool allowNrpnDump, bool fromSequencer) {
    if (!fromSequencer && this->synth != 0) {
        Sequencer *seq = this->synth->getSequencer();
        // On Sequencer CC screen, ModWheel (CC1) can drive & record the selected CC/Arp layer
        if (seq != 0 && midiEvent.value[0] == CC_MODWHEEL
                && this->synthState_->fullState.synthMode == SYNTH_MODE_SEQUENCER
                && timbre == currentTimbre) {
            uint8_t mappedCC = seq->getModWheelTargetCC();
            if (mappedCC == SEQ_CC_VOICE_ROLE) {
                uint8_t curIdx = this->synthState_->mixerState.instrumentState_[timbre].cptPart;
                uint8_t idx = mapModWheelToDiscrete(midiEvent.value[1], curIdx, CPT_PART_COUNT);
                if (idx != curIdx) {
                    if (seq->isMotionRecording((uint8_t) timbre)) {
                        seq->insertCC((uint8_t) timbre, mappedCC, idx);
                    }
                    // ~50 ms audio debounce (75 blocks @ 48kHz/32) avoids rapid retrigs during wheel sweep
                    applyCCFromSequencer((uint8_t) timbre, mappedCC, idx, 75);
                }
                return;
            }
            if (mappedCC == SEQ_CC_VOICE_RULE) {
                uint8_t curIdx = this->synthState_->mixerState.instrumentState_[timbre].cptRule;
                uint8_t idx = mapModWheelToDiscrete(midiEvent.value[1], curIdx, CPT_RULE_COUNT);
                if (idx != curIdx) {
                    if (seq->isMotionRecording((uint8_t) timbre)) {
                        seq->insertCC((uint8_t) timbre, mappedCC, idx);
                    }
                    applyCCFromSequencer((uint8_t) timbre, mappedCC, idx, 75);
                }
                return;
            }
            if (mappedCC != CC_MODWHEEL) {
                if (seq->isMotionRecording((uint8_t) timbre)) {
                    seq->insertCC((uint8_t) timbre, mappedCC, midiEvent.value[1]);
                }
                applyCCFromSequencer((uint8_t) timbre, mappedCC, midiEvent.value[1]);
                return;
            }
        }
        if (seq != 0 && seq->isMotionRecording((uint8_t) timbre)) {
            uint8_t ccNum = midiEvent.value[0];
            bool isMotionSource = (ccNum == CC_MODWHEEL
                || ccNum == this->synthState_->mixerState.userCC_[0]
                || ccNum == this->synthState_->mixerState.userCC_[1]
                || ccNum == this->synthState_->mixerState.userCC_[2]
                || ccNum == this->synthState_->mixerState.userCC_[3]);
            if (isMotionSource) {
                seq->insertCC((uint8_t) timbre, ccNum, midiEvent.value[1]);
            }
        }
    }
    int receives = this->synthState_->fullState.midiConfigValue[MIDICONFIG_RECEIVES];

    // User CC are higher priority even if they hide some important preenfm3 CC
    if (unlikely(this->synthState_->mixerState.userCC_[0] == midiEvent.value[0])) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC1, INV127 * midiEvent.value[1]);
        return;
    }
    if (unlikely(this->synthState_->mixerState.userCC_[1] == midiEvent.value[0])) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC2, INV127 * midiEvent.value[1]);
        return;
    }
    if (unlikely(this->synthState_->mixerState.userCC_[2] == midiEvent.value[0])) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC3, INV127 * midiEvent.value[1]);
        return;
    }
    if (unlikely(this->synthState_->mixerState.userCC_[3] == midiEvent.value[0])) {
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_USER_CC4, INV127 * midiEvent.value[1]);
        return;
    }

    if (midiEvent.channel == this->synthState_->mixerState.globalChannel_ - 1) {
        // treat global channel CC
        switch (midiEvent.value[0])
        {
        case CC_TIMBRE_DRYWET:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_SEND, ccToPercentFloat(midiEvent.value[1]));
            return;
        case CC_TIMBRE_DYNAMICS:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_COMPRESSOR, ccToDynamicsIndex(midiEvent.value[1]));
            return;
        case CC_MFX_RETURN:
            if (timbre == 0) {
                this->synth->setNewMixerValueFromMidi(1, MIXER_VALUE_GLOBAL_SETTINGS_3, ccToPercentFloat(midiEvent.value[1]));
            }
            return;
        case CC_MFX_PRESET:
            if (timbre == 0) {
                this->synth->setNewMixerValueFromMidi(0, MIXER_VALUE_GLOBAL_SETTINGS_3, (float) midiEvent.value[1]);
            }
            return;
        }
    }
    
    // the following one should always been treated...
    switch (midiEvent.value[0]) {
    case CC_BANK_SELECT:
        bankNumber[timbre] = midiEvent.value[1];
        break;
    case CC_BANK_SELECT_LSB:
        bankNumberLSB[timbre] = midiEvent.value[1];
        break;
    case CC_MODWHEEL:
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_MODWHEEL, INV127 * midiEvent.value[1]);
        break;
    case CC_BREATH:
        this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_BREATH, INV127 * midiEvent.value[1]);
        break;
    case CC_ALL_NOTES_OFF:
        this->synth->stopArpegiator(timbre);
        this->synth->allNoteOff(timbre);
        break;
    case CC_ALL_SOUND_OFF:
        this->synth->allSoundOff(timbre);
        break;
    case CC_HOLD_PEDAL:
        this->synth->setHoldPedal(timbre, midiEvent.value[1]);
        break;
    case CC_OMNI_OFF:
        // Omni on && omni OFF only accepted on original channel
        if (this->synthState_->mixerState.instrumentState_[timbre].midiChannel == midiEvent.channel) {
            this->synth->stopArpegiator(timbre);
            this->synth->allNoteOff(timbre);
            omniOn[timbre] = false;
        }
        break;
    case CC_OMNI_ON:
        // Omni on && omni OFF only accepted on original channel
        if (this->synthState_->mixerState.instrumentState_[timbre].midiChannel == midiEvent.channel) {
            this->synth->stopArpegiator(timbre);
            this->synth->allNoteOff(timbre);
            omniOn[timbre] = true;
        }
        break;
    case CC_RESET:
        this->synth->stopArpegiator(timbre);
        this->synth->allNoteOff(timbre);
        this->runningStatus = 0;
        this->songPosition = 0;
        break;
    case CC_CURRENT_INSTRUMENT:
        this->synth->setCurrentInstrument(midiEvent.value[1]);
        break;
    }

    // Receive CC enabled?
    if (receives & 0x01) {
        switch (midiEvent.value[0]) {
        case CC_ALGO:
            this->synth->setNewValueFromMidi(timbre, ROW_ENGINE, ENCODER_ENGINE_ALGO, (float) midiEvent.value[1]);
            break;
        case CC_GLIDE:
            this->synth->setNewValueFromMidi(timbre, ROW_ENGINE, ENCODER_ENGINE_GLIDE_SPEED,
                    (float) midiEvent.value[1] * (12.0f * INV127));
            break;
        case CC_PLAY_MODE: {
            float mode = (midiEvent.value[1] < 3) ? (float) midiEvent.value[1] : (float) ((midiEvent.value[1] * 3) / 128);
            this->synth->setNewValueFromMidi(timbre, ROW_ENGINE, ENCODER_ENGINE_PLAY_MODE, mode);
            break;
        }
        case CC_ENGINE_DECIMATION: {
            int decim = midiEvent.value[1];
            if (decim > 20) {
                decim = 20;
            }
            this->synth->setNewValueFromMidi(timbre, ROW_ENGINE_DECIMATION, ENCODER_ENGINE_DECIMATION, (float) decim);
            break;
        }
        case CC_IM1:
        case CC_IM2:
            this->synth->setNewValueFromMidi(timbre, ROW_MODULATION1, ENCODER_ENGINE_IM1 + (midiEvent.value[0] - CC_IM1) * 2,
                    (float) midiEvent.value[1] * .1f);
            break;
        case CC_IM3:
        case CC_IM4:
            this->synth->setNewValueFromMidi(timbre, ROW_MODULATION2, ENCODER_ENGINE_IM3 + (midiEvent.value[0] - CC_IM3) * 2,
                    (float) midiEvent.value[1] * .1f);
            break;
        case CC_IM5:
            this->synth->setNewValueFromMidi(timbre, ROW_MODULATION3, ENCODER_ENGINE_IM5,
                    (float) midiEvent.value[1] * .1f);
            break;
        case CC_IM_FEEDBACK:
            this->synth->setNewValueFromMidi(timbre, ROW_MODULATION3, ENCODER_ENGINE_IM6,
                    (float) midiEvent.value[1] * INV127);
            break;
        case CC_MIX1:
        case CC_MIX2:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX1, ENCODER_ENGINE_MIX1 + (midiEvent.value[0] - CC_MIX1),
                    (float) midiEvent.value[1] * .00787401574803149606f);
            break;
        case CC_MIX3:
        case CC_MIX4:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX2, ENCODER_ENGINE_MIX3 + (midiEvent.value[0] - CC_MIX3),
                    (float) midiEvent.value[1] * .00787401574803149606f);
            break;
        case CC_PAN1:
        case CC_PAN2:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX1, ENCODER_ENGINE_PAN1 + (midiEvent.value[0] - CC_PAN1),
                    (float) midiEvent.value[1] * .00787401574803149606f * 2.0f - 1.0f);
            break;
        case CC_PAN3:
        case CC_PAN4:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX2, ENCODER_ENGINE_PAN3 + (midiEvent.value[0] - CC_PAN3),
                    (float) midiEvent.value[1] * .00787401574803149606f * 2.0f - 1.0f);
            break;
        case CC_MIX5:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX3, ENCODER_ENGINE_MIX5,
                    (float) midiEvent.value[1] * .00787401574803149606f);
            break;
        case CC_PAN5:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX3, ENCODER_ENGINE_PAN5,
                    (float) midiEvent.value[1] * .00787401574803149606f * 2.0f - 1.0f);
            break;
        case CC_MIX6:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX3, ENCODER_ENGINE_MIX6,
                    (float) midiEvent.value[1] * .00787401574803149606f);
            break;
        case CC_PAN6:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC_MIX3, ENCODER_ENGINE_PAN6,
                    (float) midiEvent.value[1] * .00787401574803149606f * 2.0f - 1.0f);
            break;
        case CC_OSC1_FREQ:
        case CC_OSC2_FREQ:
        case CC_OSC3_FREQ:
        case CC_OSC4_FREQ:
        case CC_OSC5_FREQ:
        case CC_OSC6_FREQ:
            this->synth->setNewValueFromMidi(timbre, ROW_OSC1 + midiEvent.value[0] - CC_OSC1_FREQ, ENCODER_OSC_FREQ,
                    (float) midiEvent.value[1] * .0833333333333333f);
            break;
        case CC_OSC1_WARP:
        case CC_OSC2_WARP:
        case CC_OSC3_WARP:
            this->synth->setNewValueFromMidi(timbre, ROW_OP_PHASE1 + midiEvent.value[0] - CC_OSC1_WARP, ENCODER_OSC_WARP,
                (float)midiEvent.value[1] * (8.0f * INV127) - 4.0f);
            break;
        case CC_OSC4_WARP:
        case CC_OSC5_WARP:
        case CC_OSC6_WARP:
            this->synth->setNewValueFromMidi(timbre, ROW_OP_PHASE4 + midiEvent.value[0] - CC_OSC4_WARP, ENCODER_OSC_WARP,
                (float)midiEvent.value[1] * (8.0f * INV127) - 4.0f);
            break;
        case CC_MATRIXROW1_MUL:
        case CC_MATRIXROW2_MUL:
        case CC_MATRIXROW3_MUL:
        case CC_MATRIXROW4_MUL:
            // cc.value[1] = newValue * 5.0f + 50.1f;
            this->synth->setNewValueFromMidi(timbre, ROW_MATRIX1 + midiEvent.value[0] - CC_MATRIXROW1_MUL, ENCODER_MATRIX_MUL,
                    (float) midiEvent.value[1] * .2f - 10.0f);
            break;
        case CC_LFO1_FREQ:
        case CC_LFO2_FREQ:
        case CC_LFO3_FREQ:
            // cc.value[1] = newValue * 5.0f + .1f;
            this->synth->setNewValueFromMidi(timbre, ROW_LFOOSC1 + midiEvent.value[0] - CC_LFO1_FREQ, ENCODER_LFO_FREQ,
                    (float) midiEvent.value[1] * .2f);
            break;
        case CC_LFO_ENV2_SILENCE:
            this->synth->setNewValueFromMidi(timbre, ROW_LFOENV2, ENCODER_LFO_ENV2_SILENCE, (float) midiEvent.value[1] * .125f);
            break;
        case CC_MATRIX_SOURCE_CC1:
        case CC_MATRIX_SOURCE_CC2:
        case CC_MATRIX_SOURCE_CC3:
        case CC_MATRIX_SOURCE_CC4:
            // cc.value[1] = newValue * 5.0f + 50.1f;
            this->synth->setNewValueFromMidi(timbre, ROW_PERFORMANCE1, midiEvent.value[0] - CC_MATRIX_SOURCE_CC1,
                    (float) (midiEvent.value[1] - 64) * INV127 * 2.0);
            break;
        case CC_FILTER_TYPE:
            this->synth->setNewValueFromMidi(timbre, ROW_EFFECT1, ENCODER_EFFECT_TYPE, (float) midiEvent.value[1]);
            break;
        case CC_FILTER_PARAM1:
        case CC_FILTER_PARAM2:
            this->synth->setNewValueFromMidi(timbre, ROW_EFFECT1, midiEvent.value[0] - CC_FILTER_PARAM1 + 1,
                    (float) midiEvent.value[1] * INV127);
            break;
        case CC_FILTER_GAIN:
            this->synth->setNewValueFromMidi(timbre, ROW_EFFECT1, midiEvent.value[0] - CC_FILTER_PARAM1 + 1,
                    (float) midiEvent.value[1] * .01f);
            break;

        case CC_FILTER2_TYPE:
            this->synth->setNewValueFromMidi(timbre, ROW_EFFECT2, ENCODER_EFFECT_TYPE, (float) midiEvent.value[1]);
            break;
        case CC_FILTER2_PARAM1:
        case CC_FILTER2_PARAM2:
            this->synth->setNewValueFromMidi(timbre, ROW_EFFECT2, midiEvent.value[0] - CC_FILTER2_PARAM1 + 1,
                    (float) midiEvent.value[1] * INV127);
            break;
        case CC_FILTER2_MIX:
            this->synth->setNewValueFromMidi(timbre, ROW_EFFECT2, midiEvent.value[0] - CC_FILTER2_PARAM1 + 1,
                    (float) midiEvent.value[1] * .01f);
            break;
        case CC_ENV_ATK_OP1:
            // ATK_OP1 is not consecutive to the other ones
            this->synth->setNewValueFromMidi(timbre, ROW_ENV1_TIME, ENCODER_ENV_A,
                    (float) midiEvent.value[1] * .01562500000000000000f);
            break;
        case CC_ENV_ATK_OP2:
        case CC_ENV_ATK_OP3:
        case CC_ENV_ATK_OP4:
        case CC_ENV_ATK_OP5:
        case CC_ENV_ATK_OP6:
            this->synth->setNewValueFromMidi(timbre, ROW_ENV2_TIME + (midiEvent.value[0] - CC_ENV_ATK_OP2), ENCODER_ENV_A,
            		(float) midiEvent.value[1] * .01562500000000000000f);
            break;
        case CC_ENV_ATK_ALL_CARRIER:
        case CC_ENV_ATK_ALL_MODULATOR: {
            int currentAlgo = (int) this->synthState_->params->engine1.algo;
            int type = midiEvent.value[0] == CC_ENV_ATK_ALL_CARRIER ? OPERATOR_CARRIER : OPERATOR_MODULATOR;
            for (int e = 0; e < NUMBER_OF_OPERATORS; e++) {
                if (algoOpInformation[currentAlgo][e] == type) {
                    this->synth->setNewValueFromMidi(timbre, ROW_ENV1_TIME + e, ENCODER_ENV_A,
                            (float) midiEvent.value[1] * .01562500000000000000f);
                }
            }
            break;
        }
        case CC_ENV_REL_OP1:
        case CC_ENV_REL_OP2:
        case CC_ENV_REL_OP3:
        case CC_ENV_REL_OP4:
        case CC_ENV_REL_OP5:
        case CC_ENV_REL_OP6:
            this->synth->setNewValueFromMidi(timbre, ROW_ENV1_TIME + (midiEvent.value[0] - CC_ENV_REL_OP1), ENCODER_ENV_R,
                    (float) midiEvent.value[1] * .03125000000000000000f);
            break;
        case CC_ENV_REL_ALL_MODULATOR:
        case CC_ENV_REL_ALL_CARRIER: {
            int currentAlgo = (int) this->synthState_->params->engine1.algo;
            int type = midiEvent.value[0] == CC_ENV_REL_ALL_CARRIER ? OPERATOR_CARRIER : OPERATOR_MODULATOR;
            for (int e = 0; e < NUMBER_OF_OPERATORS; e++) {
                if (algoOpInformation[currentAlgo][e] == type) {
                    this->synth->setNewValueFromMidi(timbre, ROW_ENV1_TIME + e, ENCODER_ENV_R,
                            (float) midiEvent.value[1] * .03125000000000000000f);
                }
            }
            break;
        }
        case CC_LFO1_PHASE:
        case CC_LFO2_PHASE:
        case CC_LFO3_PHASE:
            this->synth->setNewValueFromMidi(timbre, ROW_LFOPHASES, ENCODER_LFO_PHASE1 + midiEvent.value[0] - CC_LFO1_PHASE,
                -4.0f + (float) midiEvent.value[1] * (5.0f / 127.0f));
            break;
        case CC_LFO1_BIAS:
        case CC_LFO2_BIAS:
        case CC_LFO3_BIAS:
            this->synth->setNewValueFromMidi(timbre, ROW_LFOOSC1 + midiEvent.value[0] - CC_LFO1_BIAS, ENCODER_LFO_BIAS,
                    (float) midiEvent.value[1] * .01f);
            break;
        case CC_LFO1_SHAPE:
        case CC_LFO2_SHAPE:
        case CC_LFO3_SHAPE:
            this->synth->setNewValueFromMidi(timbre, ROW_LFOOSC1 + midiEvent.value[0] - CC_LFO1_SHAPE, ENCODER_LFO_SHAPE,
                    (float) midiEvent.value[1]);
            break;
        case CC_ARP_CLOCK:
            this->synth->setNewValueFromMidi(timbre, ROW_ARPEGGIATOR1, ENCODER_ARPEGGIATOR_CLOCK, (float) midiEvent.value[1]);
            break;
        case CC_ARP_DIRECTION:
            this->synth->setNewValueFromMidi(timbre, ROW_ARPEGGIATOR1, ENCODER_ARPEGGIATOR_DIRECTION, (float) midiEvent.value[1]);
            break;
        case CC_ARP_OCTAVE:
            this->synth->setNewValueFromMidi(timbre, ROW_ARPEGGIATOR1, ENCODER_ARPEGGIATOR_OCTAVE, (float) midiEvent.value[1]);
            break;
        case CC_ARP_PATTERN:
            this->synth->setNewValueFromMidi(timbre, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_PATTERN, (float) midiEvent.value[1]);
            break;
        case CC_ARP_DIVISION:
            this->synth->setNewValueFromMidi(timbre, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_DIVISION, (float) midiEvent.value[1]);
            break;
        case CC_ARP_DURATION:
            this->synth->setNewValueFromMidi(timbre, ROW_ARPEGGIATOR2, ENCODER_ARPEGGIATOR_DURATION, (float) midiEvent.value[1]);
            break;
        case CC_MIXER_VOLUME:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_VOLUME, (float) midiEvent.value[1] * INV127);
            break;
        case CC_MIXER_PAN:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_PAN, (float) midiEvent.value[1] - 63);
            break;
        case CC_TIMBRE_DRYWET:
        case CC_MIXER_SEND:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_SEND, ccToPercentFloat(midiEvent.value[1]));
            break;
        case CC_TIMBRE_DYNAMICS:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_COMPRESSOR, ccToDynamicsIndex(midiEvent.value[1]));
            break;
        case CC_MFX_RETURN:
            this->synth->setNewMixerValueFromMidi(1, MIXER_VALUE_GLOBAL_SETTINGS_3, ccToPercentFloat(midiEvent.value[1]));
            break;
        case CC_MFX_PRESET:
            this->synth->setNewMixerValueFromMidi(0, MIXER_VALUE_GLOBAL_SETTINGS_3, (float) midiEvent.value[1]);
            break;
        case CC_MPE_SLIDE_CC74:
        	// No CC74 on global midi channel
        	if (!(this->synthState_->mixerState.MPE_inst1_ > 0) || timbre != 0) {
        		this->synth->getTimbre(timbre)->setMatrixSource(MATRIX_SOURCE_MPESLIDE, INV127 * midiEvent.value[1]);
        	}
            break;
        case CC_UNISON_DETUNE:
            this->synth->setNewValueFromMidi(timbre, ROW_ENGINE2, ENCODER_ENGINE2_UNISON_DETUNE,
                    ((float)midiEvent.value[1]) * INV64 - 1.0f);
            break;
        case CC_UNISON_SPREAD:
            this->synth->setNewValueFromMidi(timbre, ROW_ENGINE2, ENCODER_ENGINE2_UNISON_SPREAD,
                    (float)midiEvent.value[1] * INV127);
            break;
        case CC_SEQ_START_ALL:
            this->synth->setNewSeqValueFromMidi(timbre, SEQ_VALUE_PLAY_ALL, midiEvent.value[1]);
            break;
        case CC_SEQ_START_INST:
            this->synth->setNewSeqValueFromMidi(timbre, SEQ_VALUE_PLAY_INST, midiEvent.value[1]);
            break;
        case CC_SEQ_RECORD_INST:
            this->synth->setNewSeqValueFromMidi(timbre, SEQ_VALUE_RECORD_INST, midiEvent.value[1]);
            break;
        case CC_SEQ_TRANSPOSE:
            this->synth->setNewSeqValueFromMidi(timbre, SEQ_VALUE_TRANSPOSE, midiEvent.value[1]);
            break;
        case CC_SEQ_SET_SEQUENCE:
            this->synth->setNewSeqValueFromMidi(timbre, SEQ_VALUE_SEQUENCE_NUMBER, midiEvent.value[1]);
            break;
        case CC_SEQ_SCENE:
            this->synth->setNewSeqValueFromMidi(timbre, SEQ_VALUE_SCENE, midiEvent.value[1]);
            break;

        }
    }

    // Do we accept NRPN in the menu
    if (receives & 0x02) {
        switch (midiEvent.value[0]) {
        case 99:
            this->currentNrpn[timbre].paramMSB = midiEvent.value[1];
            break;
        case 98:
            this->currentNrpn[timbre].paramLSB = midiEvent.value[1];
            break;
        case 6:
            this->currentNrpn[timbre].valueMSB = midiEvent.value[1];
            break;
        case 38:
            this->currentNrpn[timbre].valueLSB = midiEvent.value[1];
            this->currentNrpn[timbre].readyToSend = true;
            break;
        case 96:
            // nrpn increment
            if (this->currentNrpn[timbre].valueLSB == 127) {
                this->currentNrpn[timbre].valueLSB = 0;
                this->currentNrpn[timbre].valueMSB++;
            } else {
                this->currentNrpn[timbre].valueLSB++;
            }
            this->currentNrpn[timbre].readyToSend = true;
            break;
        case 97:
            // nrpn decremenet
            if (this->currentNrpn[timbre].valueLSB == 0) {
                this->currentNrpn[timbre].valueLSB = 127;
                this->currentNrpn[timbre].valueMSB--;
            } else {
                this->currentNrpn[timbre].valueLSB--;
            }
            this->currentNrpn[timbre].readyToSend = true;
            break;
        default:
            break;
        }

        if (this->currentNrpn[timbre].readyToSend) {
            decodeNrpn(timbre, midiEvent.channel, allowNrpnDump);
            this->currentNrpn[timbre].readyToSend = false;
        }
    }
}

void MidiDecoder::sendCurrentPatchAsNrpns(int timbre, int midiChannel) {
    struct MidiEvent cc;

    OneSynthParams * paramsToSend = this->synth->getTimbre(timbre)->getParamRaw();

    cc.eventType = MIDI_CONTROL_CHANGE;
    int channel = midiChannel;
    if (channel < 0 || channel > 15) {
        // Si channel = ALL envoie sur 1
        channel = this->synthState_->mixerState.instrumentState_[timbre].midiChannel - 1;
        if (channel == -1) {
            channel = 0;
        }
    }
    cc.channel = channel;

    // Send the title
    for (int k = 0; k < 12; k++) {
        int valueToSend = paramsToSend->presetName[k];
        cc.value[0] = 99;
        cc.value[1] = 1;
        writeMidiCCOut(&cc);
        cc.value[0] = 98;
        cc.value[1] = 100 + k;
        writeMidiCCOut(&cc);
        cc.value[0] = 6;
        cc.value[1] = (unsigned char) (valueToSend >> 7);
        writeMidiCCOut(&cc);
        cc.value[0] = 38;
        cc.value[1] = (unsigned char) (valueToSend & 0x7f);
        writeMidiCCOut(&cc);

        sendMidiDin5Out();
        sendMidiUsbOutIfBufferFull();
        // Wait for midi (USART) to be all sent
        while (usartBufferOut.getCount() > 0) {
        }
    }

    // flush all parameters
    for (int currentrow = 0; currentrow < NUMBER_OF_ROWS_FOR_EDITOR; currentrow++) {
        for (int encoder = 0; encoder < NUMBER_OF_ENCODERS_PFM2; encoder++) {
            struct ParameterDisplay* param = &allParameterRows.row[currentrow]->params[encoder];
            int memoryIndex = currentrow * NUMBER_OF_ENCODERS_PFM2 + encoder;
            float floatValue = ((float*) paramsToSend)[memoryIndex];

            int valueToSend;

            if (param->displayType == DISPLAY_TYPE_FLOAT || param->displayType == DISPLAY_TYPE_FLOAT_OSC_FREQUENCY
                    || param->displayType == DISPLAY_TYPE_FLOAT_LFO_FREQUENCY || param->displayType == DISPLAY_TYPE_LFO_KSYN) {
                valueToSend = (floatValue - param->minValue) * 100.0f + .1f;
            } else {
                valueToSend = floatValue + .1f;
            }
            // MSB / LSB
            int midiIndex = getMidiIndexFromMemory(memoryIndex);
            // Value to send must be positive

            // NRPN is 4 control change
            cc.value[0] = 99;
            cc.value[1] = (unsigned char) (midiIndex >> 7);
            writeMidiCCOut(&cc);
            cc.value[0] = 98;
            cc.value[1] = (unsigned char) (midiIndex & 0x7F);
            writeMidiCCOut(&cc);
            cc.value[0] = 6;
            cc.value[1] = (unsigned char) (valueToSend >> 7);
            writeMidiCCOut(&cc);
            cc.value[0] = 38;
            cc.value[1] = (unsigned char) (valueToSend & 0x7F);
            writeMidiCCOut(&cc);

            sendMidiDin5Out();
            sendMidiUsbOutIfBufferFull();
            // Wait for midi (USART) to be all sent
            while (usartBufferOut.getCount() > 0) {
            }
        }
    }

    // Step Seq
    for (int whichStepSeq = 0; whichStepSeq < 2; whichStepSeq++) {
        StepSequencerSteps * seqSteps = &((StepSequencerSteps *) (&paramsToSend->lfoSteps1))[whichStepSeq];
        for (int step = 0; step < 16; step++) {
            // Step value (MSB = 2 / 3, LSB = 0..15)
            cc.value[0] = 99;
            cc.value[1] = whichStepSeq + 2;
            writeMidiCCOut(&cc);
            cc.value[0] = 98;
            cc.value[1] = step;
            writeMidiCCOut(&cc);
            cc.value[0] = 6;
            cc.value[1] = 0;
            writeMidiCCOut(&cc);
            cc.value[0] = 38;
            cc.value[1] = seqSteps->steps[step] & 0x0F;
            writeMidiCCOut(&cc);

            sendMidiDin5Out();
            sendMidiUsbOutIfBufferFull();
            while (usartBufferOut.getCount() > 0) {
            }

            // Step mode (MSB = 5 / 6, LSB = 0..15)
            uint8_t mode = (((uint8_t) seqSteps->steps[step]) >> 4) & 0x0F;
            if (mode >= STEPSEQ_MODE_COUNT) {
                mode = STEPSEQ_MODE_NORM;
            }
            cc.value[0] = 99;
            cc.value[1] = whichStepSeq + 5;
            writeMidiCCOut(&cc);
            cc.value[0] = 98;
            cc.value[1] = step;
            writeMidiCCOut(&cc);
            cc.value[0] = 6;
            cc.value[1] = 0;
            writeMidiCCOut(&cc);
            cc.value[0] = 38;
            cc.value[1] = mode;
            writeMidiCCOut(&cc);

            sendMidiDin5Out();
            sendMidiUsbOutIfBufferFull();
            // Wait for midi (USART) to be all sent
            while (usartBufferOut.getCount() > 0) {
            }
        }

        // Loop length (MSB = 5 / 6, LSB = 16)
        const StepSequencerParams *seqParams = &((StepSequencerParams *) (&paramsToSend->lfoSeq1))[whichStepSeq];
        int loopLen = (int) seqParams->loopLength;
        if (loopLen < 1 || loopLen > 16) {
            loopLen = 16;
        }
        cc.value[0] = 99;
        cc.value[1] = whichStepSeq + 5;
        writeMidiCCOut(&cc);
        cc.value[0] = 98;
        cc.value[1] = 16;
        writeMidiCCOut(&cc);
        cc.value[0] = 6;
        cc.value[1] = 0;
        writeMidiCCOut(&cc);
        cc.value[0] = 38;
        cc.value[1] = (unsigned char) loopLen;
        writeMidiCCOut(&cc);
        sendMidiDin5Out();
        sendMidiUsbOutIfBufferFull();
        while (usartBufferOut.getCount() > 0) {
        }
    }

    // Timbre, Master FX & Arp NRPNs: MSB = 4, LSB = 0..8 (index 512..520)
    // 512: TIMBRE_DRYWET (0..100), 513: TIMBRE_DYNAMICS (0..6),
    // 514: MFX_RETURN (0..100), 515: MFX_PRESET (0..18),
    // 516: ARP_EUCLIDEAN_SEED (0..15), 517..520: ARP_USER_PATTERN1..4_LEN (1..16)
    const int mixerNrpnVals[9] = {
        percentFloatToInt(this->synthState_->mixerState.instrumentState_[timbre].send),
        (int) this->synthState_->mixerState.instrumentState_[timbre].compressorType,
        percentFloatToInt(this->synthState_->mixerState.reverbLevel_),
        (int) this->synthState_->mixerState.reverbPreset_,
        getArpEuclideanSeed(paramsToSend),
        getArpUserPatternLength(paramsToSend, 0),
        getArpUserPatternLength(paramsToSend, 1),
        getArpUserPatternLength(paramsToSend, 2),
        getArpUserPatternLength(paramsToSend, 3)
    };
    for (int i = 0; i < 9; i++) {
        int val = mixerNrpnVals[i];
        if (val < 0) {
            val = 0;
        } else if (val > 16383) {
            val = 16383;
        }
        cc.value[0] = 99;
        cc.value[1] = 4;
        writeMidiCCOut(&cc);
        cc.value[0] = 98;
        cc.value[1] = (unsigned char) i;
        writeMidiCCOut(&cc);
        cc.value[0] = 6;
        cc.value[1] = (unsigned char) (val >> 7);
        writeMidiCCOut(&cc);
        cc.value[0] = 38;
        cc.value[1] = (unsigned char) (val & 0x7F);
        writeMidiCCOut(&cc);

        sendMidiDin5Out();
        sendMidiUsbOutIfBufferFull();
        while (usartBufferOut.getCount() > 0) {
        }
    }

    // Arp User Patterns (Usr1..Usr4): MSB = 7..10
    // LSB = 0..15: step state (0=Off, 1=On, 2=Accent)
    // LSB = 16..31: step mode (0=Norm, 1=Tie, 2=Oct+, 3=Rt*2, 4=Chrd, 5=Slap, 6=Dyad, 7=Oct-)
    for (int userIdx = 0; userIdx < ARPEGGIATOR_USER_PATTERN_COUNT; userIdx++) {
        arp_pattern_t pattern = paramsToSend->engineArpUserPatterns.patterns[userIdx];
        uint16_t mask = ARP_PATTERN_GETMASK(pattern);
        uint16_t accent = ARP_PATTERN_GETACCENT(pattern);
        for (int step = 0; step < 16; step++) {
            uint16_t bit = (uint16_t) (0x1u << step);
            unsigned char stepState = ((mask & bit) == 0) ? 0 : (((accent & bit) != 0) ? 2 : 1);
            cc.value[0] = 99;
            cc.value[1] = (unsigned char) (7 + userIdx);
            writeMidiCCOut(&cc);
            cc.value[0] = 98;
            cc.value[1] = (unsigned char) step;
            writeMidiCCOut(&cc);
            cc.value[0] = 6;
            cc.value[1] = 0;
            writeMidiCCOut(&cc);
            cc.value[0] = 38;
            cc.value[1] = stepState;
            writeMidiCCOut(&cc);
            sendMidiDin5Out();
            sendMidiUsbOutIfBufferFull();
            while (usartBufferOut.getCount() > 0) {
            }

            unsigned char stepMode = (unsigned char) getArpUserStepMode(paramsToSend, userIdx, step);
            cc.value[0] = 99;
            cc.value[1] = (unsigned char) (7 + userIdx);
            writeMidiCCOut(&cc);
            cc.value[0] = 98;
            cc.value[1] = (unsigned char) (16 + step);
            writeMidiCCOut(&cc);
            cc.value[0] = 6;
            cc.value[1] = 0;
            writeMidiCCOut(&cc);
            cc.value[0] = 38;
            cc.value[1] = stepMode;
            writeMidiCCOut(&cc);
            sendMidiDin5Out();
            sendMidiUsbOutIfBufferFull();
            while (usartBufferOut.getCount() > 0) {
            }
        }
    }

    // send Usb Anyway
    sendMidiUsbOut();
}

void MidiDecoder::decodeNrpn(int timbre, int midiChannel, bool allowDump) {
    float value = (this->currentNrpn[timbre].valueMSB << 7) + this->currentNrpn[timbre].valueLSB;
    int index = (this->currentNrpn[timbre].paramMSB << 7) + this->currentNrpn[timbre].paramLSB;

    // Commande spéciale : dump patch
    if (this->currentNrpn[timbre].paramMSB == 127 && this->currentNrpn[timbre].paramLSB == 127) {
        if (allowDump) {
            AsyncAction asyncAction;
            asyncAction.fullBytes = 0l;
            asyncAction.action.actionType = SEND_PATCH_AS_NRPN;
            asyncAction.action.timbre = timbre;
            // Store requester MIDI channel + 1 so 0 keeps fallback to timbre channel
            asyncAction.action.param1 = (midiChannel >= 0 && midiChannel < 16) ? (uint8_t) (midiChannel + 1) : 0;
            asyncActions.insert(asyncAction);
        }
        return;
    }

    // Nom de patch : 228-239
    if (index >= 228 && index < 240) {
        this->synth->setNewSymbolInPresetName(timbre, index - 228, (char)value);
        if (index == 239) {
            this->synthState_->propagateNewPresetName(timbre);
        }
        return;
    }

    // Courbes d'enveloppe : 300-323 (6 enveloppes × 4 segments)
    if (index >= 300 && index < 324) {
        int envIndex = index - 300;
        int envNum = envIndex / 4; // 0: env1, 1: env2, ...
        int pointNum = envIndex % 4; // 0:attack, 1:decay, 2:sustain, 3:release
        this->synth->setEnvelopeCurvePointFromMidi(timbre, envNum, pointNum, value);
        return;
    }

    // Timbre, Master FX & Arp : MSB = 4, LSB = 0..8 (index 512..520)
    if (this->currentNrpn[timbre].paramMSB == 4) {
        switch (this->currentNrpn[timbre].paramLSB) {
        case 0:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_SEND, value * 0.01f);
            break;
        case 1:
            this->synth->setNewMixerValueFromMidi(timbre, MIXER_VALUE_COMPRESSOR, value);
            break;
        case 2:
            this->synth->setNewMixerValueFromMidi(1, MIXER_VALUE_GLOBAL_SETTINGS_3, value * 0.01f);
            break;
        case 3:
            this->synth->setNewMixerValueFromMidi(0, MIXER_VALUE_GLOBAL_SETTINGS_3, value);
            break;
        case 4:
            this->synth->setNewArpEuclideanSeedFromMidi(timbre, value);
            break;
        case 5:
        case 6:
        case 7:
        case 8:
            this->synth->setNewArpUserPatternLengthFromMidi(timbre, this->currentNrpn[timbre].paramLSB - 5, value);
            break;
        default:
            break;
        }
        return;
    }

    // Step sequencer : MSB = 2 ou 3, et LSB = 0 à 15 (valeurs des pas 0-15)
    if ((this->currentNrpn[timbre].paramMSB == 2 || this->currentNrpn[timbre].paramMSB == 3)
            && this->currentNrpn[timbre].paramLSB < 16) {
        unsigned int whichStepSeq = this->currentNrpn[timbre].paramMSB - 2;
        unsigned int step = this->currentNrpn[timbre].paramLSB;
        unsigned int v = this->currentNrpn[timbre].valueLSB;
        this->synth->setNewStepValueFromMidi(timbre, whichStepSeq, step, v);
        return;
    }

    // Step sequencer modes & loop length : MSB = 5 ou 6
    // LSB = 0..15 : mode du pas (0=Norm, 1..3=Gld1..3, 4=Mute, 5=Pass, 6..8=Lfo1..3, 9..11=1/32..1/64, 12=Alt2, 13=Alt3)
    // LSB = 16    : longueur de boucle (1..16, ou 0 -> 16)
    if (this->currentNrpn[timbre].paramMSB == 5 || this->currentNrpn[timbre].paramMSB == 6) {
        unsigned int whichStepSeq = this->currentNrpn[timbre].paramMSB - 5;
        unsigned int lsb = this->currentNrpn[timbre].paramLSB;
        unsigned int v = this->currentNrpn[timbre].valueLSB;
        if (lsb < 16) {
            this->synth->setNewStepModeFromMidi(timbre, whichStepSeq, lsb, v);
        } else if (lsb == 16) {
            this->synth->setNewStepSeqLoopLengthFromMidi(timbre, whichStepSeq, v);
        }
        return;
    }

    // Arp User Patterns (Usr1..Usr4): MSB = 7..10
    // LSB = 0..15: step state (0=Off, 1=On, 2=Accent)
    // LSB = 16..31: step mode (0=Norm, 1=Tie, 2=Oct+, 3=Rt*2, 4=Chrd, 5=Slap, 6=Dyad, 7=Oct-)
    if (this->currentNrpn[timbre].paramMSB >= 7 && this->currentNrpn[timbre].paramMSB <= 10) {
        int userIdx = this->currentNrpn[timbre].paramMSB - 7;
        unsigned int lsb = this->currentNrpn[timbre].paramLSB;
        int v = this->currentNrpn[timbre].valueLSB;
        if (lsb < 16) {
            this->synth->setNewArpUserStepStateFromMidi(timbre, userIdx, (int) lsb, v);
        } else if (lsb < 32) {
            this->synth->setNewArpUserStepModeFromMidi(timbre, userIdx, (int) (lsb - 16), v);
        }
        return;
    }

    // Tous les paramètres de synthèse (y compris paramMSB >= 2 pour les nouvelles rows)
    int memoryIndex = getMemoryIndexFromMidi(index);
    int row = memoryIndex >> 2;
    int encoder = memoryIndex % 4;
    if (row < NUMBER_OF_ROWS_FOR_EDITOR) {
        struct ParameterDisplay* param = &(allParameterRows.row[row]->params[encoder]);
        if (param->displayType == DISPLAY_TYPE_FLOAT || param->displayType == DISPLAY_TYPE_FLOAT_OSC_FREQUENCY
                || param->displayType == DISPLAY_TYPE_FLOAT_LFO_FREQUENCY || param->displayType == DISPLAY_TYPE_LFO_KSYN) {
            value = value * .01f + param->minValue;
        }
        this->synth->setNewValueFromMidi(timbre, row, encoder, value);
    }
}

void MidiDecoder::newParamValueFromExternal(int timbre, int currentrow, int encoder, ParameterDisplay* param, float oldValue,
        float newValue) {
    // Nothing to do
}

void MidiDecoder::sendGlobalMidiCCOut(uint8_t ccNum, uint8_t value) {
    if (this->synthState_->fullState.midiConfigValue[MIDICONFIG_SENDS] == 0) {
        return;
    }
    int channel = this->synthState_->mixerState.globalChannel_ - 1;
    if (channel < 0) {
        channel = this->synthState_->mixerState.instrumentState_[this->synthState_->getCurrentTimbre()].midiChannel - 1;
    }
    if (channel < 0) {
        channel = 0;
    }
    struct MidiEvent cc;
    cc.eventType = MIDI_CONTROL_CHANGE;
    cc.channel = (unsigned char) channel;
    cc.value[0] = ccNum;
    cc.value[1] = value;
    writeMidiCCOut(&cc);
    sendMidiDin5Out();
    sendMidiUsbOut();
}

void MidiDecoder::newMixerValueFromExternal(int timbre, int mixerValueType, float oldValue, float newValue) {
    // Nothing to do
}

void MidiDecoder::newMixerValue(uint8_t valueType, uint8_t timbre, float oldValue, float newValue) {
    int sendCCOrNRPN = this->synthState_->fullState.midiConfigValue[MIDICONFIG_SENDS];
    if (sendCCOrNRPN == 0) {
        return;
    }

    int channel;
    if (valueType == MIXER_VALUE_GLOBAL_SETTINGS_3) {
        channel = this->synthState_->mixerState.globalChannel_ - 1;
        if (channel < 0) {
            channel = this->synthState_->mixerState.instrumentState_[this->synthState_->getCurrentTimbre()].midiChannel - 1;
        }
    } else {
        channel = this->synthState_->mixerState.instrumentState_[timbre].midiChannel - 1;
    }
    if (channel < 0) {
        channel = 0;
    }

    struct MidiEvent cc;
    cc.eventType = MIDI_CONTROL_CHANGE;
    cc.channel = channel;
    cc.value[0] = 0;
    int ccVal = 0;

    // Emit NRPN 512..515 (MSB=4, LSB=0..3) when MIDI Sends = NRPN (2) for Timbre & Master FX
    if (sendCCOrNRPN == 2) {
        int nrpnLsb = -1;
        int nrpnVal = 0;
        switch (valueType) {
        case MIXER_VALUE_SEND:
            nrpnLsb = 0;
            nrpnVal = percentFloatToInt(newValue);
            break;
        case MIXER_VALUE_COMPRESSOR:
            nrpnLsb = 1;
            nrpnVal = (int) (newValue + 0.1f);
            break;
        case MIXER_VALUE_GLOBAL_SETTINGS_3:
            if (timbre == 0) {
                nrpnLsb = 3;
                nrpnVal = (int) (newValue + 0.1f);
            } else if (timbre == 1) {
                nrpnLsb = 2;
                nrpnVal = percentFloatToInt(newValue);
            }
            break;
        default:
            break;
        }
        if (nrpnLsb >= 0) {
            if (nrpnVal < 0) nrpnVal = 0;
            else if (nrpnVal > 16383) nrpnVal = 16383;
            cc.value[0] = 99;
            cc.value[1] = 4;
            writeMidiCCOut(&cc);
            cc.value[0] = 98;
            cc.value[1] = (unsigned char) nrpnLsb;
            writeMidiCCOut(&cc);
            cc.value[0] = 6;
            cc.value[1] = (unsigned char) (nrpnVal >> 7);
            writeMidiCCOut(&cc);
            cc.value[0] = 38;
            cc.value[1] = (unsigned char) (nrpnVal & 0x7F);
            writeMidiCCOut(&cc);
            sendMidiDin5Out();
            sendMidiUsbOut();
            return;
        }
    }

    switch (valueType) {
    case MIXER_VALUE_VOLUME:
        cc.value[0] = CC_MIXER_VOLUME;
        ccVal = (int) (newValue * 127.0f + 0.1f);
        break;
    case MIXER_VALUE_PAN:
        cc.value[0] = CC_MIXER_PAN;
        ccVal = (int) (newValue + 63.5f);
        break;
    case MIXER_VALUE_SEND:
        cc.value[0] = CC_TIMBRE_DRYWET;
        ccVal = (int) (newValue * 127.0f + 0.1f);
        break;
    case MIXER_VALUE_COMPRESSOR:
        cc.value[0] = CC_TIMBRE_DYNAMICS;
        ccVal = (int) (newValue * (127.0f / 6.0f) + 0.1f);
        break;
    case MIXER_VALUE_GLOBAL_SETTINGS_3:
        // timbre encodes the global FX encoder index here (0: MFX preset, 1: MFX return)
        if (timbre == 0) {
            cc.value[0] = CC_MFX_PRESET;
            ccVal = (int) (newValue + 0.1f);
        } else if (timbre == 1) {
            cc.value[0] = CC_MFX_RETURN;
            ccVal = (int) (newValue * 127.0f + 0.1f);
        } else {
            return;
        }
        break;
    default:
        return;
    }

    if (cc.value[0] != 0) {
        if (ccVal < 0) {
            ccVal = 0;
        } else if (ccVal > 127) {
            ccVal = 127;
        }
        cc.value[1] = (unsigned char) ccVal;
        writeMidiCCOut(&cc);
        sendMidiDin5Out();
        sendMidiUsbOut();
    }
}

void MidiDecoder::newParamValue(int timbre, int currentrow, int encoder, ParameterDisplay* param, float oldValue, float newValue) {
    int sendCCOrNRPN = this->synthState_->fullState.midiConfigValue[MIDICONFIG_SENDS];
    int channel = this->synthState_->mixerState.instrumentState_[timbre].midiChannel -1;

    struct MidiEvent cc;
    cc.eventType = MIDI_CONTROL_CHANGE;
    // Si channel = ALL envoie sur 1
    if (channel == -1) {
        channel = 0;
    }
    cc.channel = channel;

    // Do we send NRPN ?
    if (sendCCOrNRPN == 2) {
        // Special case for Step sequencer
        if ((currentrow == ROW_LFOSEQ1 || currentrow == ROW_LFOSEQ2) && encoder >= 2) {
            if (encoder == 2) {
                return;
            }
            if (encoder == 3 || encoder == ENCODER_STEPSEQ_MODE || encoder == ENCODER_STEPSEQ_LEN) {
                // Step value (MSB=2/3, LSB=step), mode (MSB=5/6, LSB=step), or loop length (MSB=5/6, LSB=16)
                int currentStepSeq = currentrow - ROW_LFOSEQ1;
                // NRPN is 4 control change
                cc.value[0] = 99;
                cc.value[1] = currentStepSeq + ((encoder == ENCODER_STEPSEQ_MODE || encoder == ENCODER_STEPSEQ_LEN) ? 5 : 2);
                writeMidiCCOut(&cc);
                cc.value[0] = 98;
                cc.value[1] = (encoder == ENCODER_STEPSEQ_LEN) ? 16 : this->synthState_->stepSelect[currentStepSeq];
                writeMidiCCOut(&cc);
                cc.value[0] = 6;
                cc.value[1] = 0;
                writeMidiCCOut(&cc);
                cc.value[0] = 38;
                cc.value[1] = (unsigned char) newValue;
                writeMidiCCOut(&cc);

                sendMidiDin5Out();
                sendMidiUsbOut();
            }
        } else if (currentrow == ROW_ARPEGGIATOR3) {
            int pattern = (int) this->synthState_->params->engineArp2.pattern;
            unsigned char msb = 0;
            unsigned char lsb = 0;
            bool valid = false;
            if (encoder == 3) {
                if (pattern < ARPEGGIATOR_PRESET_PATTERN_COUNT) {
                    msb = 4;
                    lsb = 4;
                    valid = true;
                } else {
                    int userIdx = pattern - ARPEGGIATOR_PRESET_PATTERN_COUNT;
                    if (userIdx >= 0 && userIdx < ARPEGGIATOR_USER_PATTERN_COUNT) {
                        msb = 4;
                        lsb = (unsigned char) (5 + userIdx);
                        valid = true;
                    }
                }
            } else if (encoder == 1 || encoder == 2) {
                int userIdx = pattern - ARPEGGIATOR_PRESET_PATTERN_COUNT;
                if (userIdx >= 0 && userIdx < ARPEGGIATOR_USER_PATTERN_COUNT) {
                    msb = (unsigned char) (7 + userIdx);
                    lsb = (unsigned char) ((encoder == 1) ? this->synthState_->patternSelect
                                                          : (16 + this->synthState_->patternSelect));
                    valid = true;
                }
            }
            if (valid) {
                cc.value[0] = 99;
                cc.value[1] = msb;
                writeMidiCCOut(&cc);
                cc.value[0] = 98;
                cc.value[1] = lsb;
                writeMidiCCOut(&cc);
                cc.value[0] = 6;
                cc.value[1] = 0;
                writeMidiCCOut(&cc);
                cc.value[0] = 38;
                cc.value[1] = (unsigned char) newValue;
                writeMidiCCOut(&cc);

                sendMidiDin5Out();
                sendMidiUsbOut();
            }
        } else {
            int valueToSend;

            if (param->displayType == DISPLAY_TYPE_FLOAT || param->displayType == DISPLAY_TYPE_FLOAT_OSC_FREQUENCY
                    || param->displayType == DISPLAY_TYPE_FLOAT_LFO_FREQUENCY || param->displayType == DISPLAY_TYPE_LFO_KSYN
                    || param->displayType == DISPLAY_TYPE_LFO_DELAY) {
                valueToSend = (newValue - param->minValue) * 100.0f + .1f;
            } else {
                valueToSend = newValue + .1f;
            }
            // MSB / LSB
            int midiIndex = getMidiIndexFromMemory(currentrow * NUMBER_OF_ENCODERS_PFM2 + encoder);

            // NRPN is 4 control change
            cc.value[0] = 99;
            cc.value[1] = (unsigned char) (midiIndex >> 7);
            writeMidiCCOut(&cc);
            cc.value[0] = 98;
            cc.value[1] = (unsigned char) (midiIndex & 0x7F);
            writeMidiCCOut(&cc);
            cc.value[0] = 6;
            cc.value[1] = (unsigned char) (valueToSend >> 7);
            writeMidiCCOut(&cc);
            cc.value[0] = 38;
            cc.value[1] = (unsigned char) (valueToSend & 0x7F);
            writeMidiCCOut(&cc);

            sendMidiDin5Out();
            sendMidiUsbOut();
        }
    }

    // Do we send control change
    if (sendCCOrNRPN == 1) {
        cc.value[0] = 0;

        switch (currentrow) {
        case ROW_ENGINE:
            if (encoder == ENCODER_ENGINE_ALGO) {
                cc.value[1] = newValue;
                cc.value[0] = CC_ALGO;
            } else if (encoder == ENCODER_ENGINE_PLAY_MODE) {
                cc.value[0] = CC_PLAY_MODE;
                cc.value[1] = newValue * (127.0f / 2.0f) + .1f;
            } else if (encoder == ENCODER_ENGINE_GLIDE_SPEED) {
                cc.value[0] = CC_GLIDE;
                cc.value[1] = newValue * (127.0f / 12.0f) + .1f;
            }
            break;
        case ROW_ENGINE_DECIMATION:
            if (encoder == ENCODER_ENGINE_DECIMATION) {
                cc.value[0] = CC_ENGINE_DECIMATION;
                cc.value[1] = newValue;
            }
            break;
        case ROW_MODULATION1:
            if ((encoder & 0x1) == 0) {
                cc.value[1] = newValue * 10 + .001f;
                cc.value[0] = CC_IM1 + (encoder >> 1);
            }
            break;
        case ROW_MODULATION2:
            if ((encoder & 0x1) == 0) {
                cc.value[1] = newValue * 10 + .001f;
                cc.value[0] = CC_IM3 + (encoder >> 1);
            }
            break;
        case ROW_MODULATION3:
            if ((encoder & 0x1) == 0) {
                if (encoder == 0) {
                    cc.value[1] = newValue * 10 + .001f;
                    cc.value[0] = CC_IM5;
                } else {
                    cc.value[1] = newValue * 127.0f + .1f;
                    cc.value[0] = CC_IM_FEEDBACK;
                }
            }
            break;
        case ROW_OSC_MIX1:
            cc.value[0] = CC_MIX1 + encoder;
            if ((encoder & 0x1) == 0) {
                // mix
                cc.value[1] = newValue * 100.0f + .1f;
            } else {
                cc.value[1] = (newValue + 1.0f) * 50.0f + .1f;
            }
            break;
        case ROW_OSC_MIX2:
            cc.value[0] = CC_MIX3 + encoder;
            if ((encoder & 0x1) == 0) {
                // mix
                cc.value[1] = newValue * 100.0f + .1f;
            } else {
                cc.value[1] = (newValue + 1.0f) * 50.0f + .1f;
            }
            break;
        case ROW_OSC_MIX3:
            switch (encoder) {
            case ENCODER_ENGINE_MIX5:
                cc.value[0] = CC_MIX5;
                cc.value[1] = newValue * 100.0f + .1f;
                break;
            case ENCODER_ENGINE_PAN5:
                cc.value[0] = CC_PAN5;
                cc.value[1] = (newValue + 1.0f) * 50.0f + .1f;
                break;
            case ENCODER_ENGINE_MIX6:
                cc.value[0] = CC_MIX6;
                cc.value[1] = newValue * 100.0f + .1f;
                break;
            case ENCODER_ENGINE_PAN6:
                cc.value[0] = CC_PAN6;
                cc.value[1] = (newValue + 1.0f) * 50.0f + .1f;
                break;
            }
            break;
        case ROW_OSC_FIRST ... ROW_OSC_LAST:
            if (encoder == ENCODER_OSC_FREQ) {
                cc.value[0] = CC_OSC1_FREQ + (currentrow - ROW_OSC_FIRST);
                cc.value[1] = newValue * 12.0f + .1f;
            }
            break;
        case ROW_OP_PHASE1:
        case ROW_OP_PHASE2:
        case ROW_OP_PHASE3:
        case ROW_OP_PHASE4:
        case ROW_OP_PHASE5:
        case ROW_OP_PHASE6:
            if (encoder == ENCODER_OSC_WARP) {
                int op = currentrow - ROW_OP_PHASE1;
                if (op < 3) {
                    cc.value[0] = CC_OSC1_WARP + op;
                } else {
                    cc.value[0] = CC_OSC4_WARP + (op - 3);
                }
                cc.value[1] = (newValue + 4.0f) * (127.0f / 8.0f) + .1f;
            }
            break;
        case ROW_MATRIX_FIRST ... ROW_MATRIX4:
            if (encoder == ENCODER_MATRIX_MUL) {
                cc.value[0] = CC_MATRIXROW1_MUL + currentrow - ROW_MATRIX_FIRST;
                cc.value[1] = newValue * 5.0f + 50.1f;
            }
            break;
        case ROW_LFO_FIRST ... ROW_LFOOSC3:
            switch (encoder) {
            case ENCODER_LFO_SHAPE:
                cc.value[0] = CC_LFO1_SHAPE + (currentrow - ROW_LFO_FIRST);
                cc.value[1] = newValue + .1f;
                break;
            case ENCODER_LFO_FREQ:
                cc.value[0] = CC_LFO1_FREQ + (currentrow - ROW_LFO_FIRST);
                cc.value[1] = newValue * 5.0f + .1f;
                break;
            case ENCODER_LFO_BIAS:
                cc.value[0] = CC_LFO1_BIAS + (currentrow - ROW_LFO_FIRST);
                cc.value[1] = newValue * 100.0f + .1f;
                break;
            }
            break;
        case ROW_LFOENV2:
            if (encoder == ENCODER_LFO_ENV2_SILENCE) {
                cc.value[0] = CC_LFO_ENV2_SILENCE;
                cc.value[1] = newValue * 8.0f + .1f;
            }
            break;
        case ROW_EFFECT1:
            if (encoder == ENCODER_EFFECT_TYPE) {
                cc.value[0] = CC_FILTER_TYPE;
                cc.value[1] = newValue + .1f;
            } else {
                cc.value[0] = CC_FILTER_PARAM1 + encoder - 1;
                if (encoder == ENCODER_EFFECT_PARAM3) {
                    cc.value[1] = newValue * 100.0f + .1f;
                } else {
                    cc.value[1] = newValue * 128.0f + .1f;
                }
            }
            break;
        case ROW_EFFECT2:
            if (encoder == ENCODER_EFFECT_TYPE) {
                cc.value[0] = CC_FILTER2_TYPE;
                cc.value[1] = newValue + .1f;
            } else {
                cc.value[0] = CC_FILTER2_PARAM1 + encoder - 1;
                if (encoder == ENCODER_EFFECT_PARAM3) {
                    cc.value[1] = newValue * 100.0f + .1f;
                } else {
                    cc.value[1] = newValue * 128.0f + .1f;
                }
            }
            break;
        case ROW_ENV1_TIME:
            if (encoder == ENCODER_ENV_A) {
                // CC_ENV_ATK_OP1 is separate from the rest
                cc.value[0] = CC_ENV_ATK_OP1;
                cc.value[1] = newValue * 64.0f + .1f;
            } else  if (encoder == ENCODER_ENV_R) {
                cc.value[0] = CC_ENV_REL_OP1;
                cc.value[1] = newValue * 32.0f + .1f;
            }
            break;
        case ROW_ENV2_TIME:
        case ROW_ENV3_TIME:
        case ROW_ENV4_TIME:
        case ROW_ENV5_TIME:
        case ROW_ENV6_TIME:
            if (encoder == ENCODER_ENV_A) {
                cc.value[0] = CC_ENV_ATK_OP2 + (currentrow - ROW_ENV2_TIME);
                cc.value[1] = newValue * 64.0f + .1f;
            } else  if (encoder == ENCODER_ENV_R) {
                cc.value[0] = CC_ENV_REL_OP2 + (currentrow - ROW_ENV2_TIME);
                cc.value[1] = newValue * 32.0f + .1f;
            }
            break;
        case ROW_LFOPHASES:
            cc.value[0] = CC_LFO1_PHASE + encoder;
            cc.value[1] = (newValue + 4.0f) * (127.0f / 5.0f) + .1f;
            if (cc.value[1] < 0) {
                cc.value[1] = 0;
            } else if (cc.value[1] > 127) {
                cc.value[1] = 127;
            }
            break;
        case ROW_ARPEGGIATOR1:
            switch (encoder) {
            case ENCODER_ARPEGGIATOR_CLOCK:
                cc.value[0] = CC_ARP_CLOCK;
                cc.value[1] = newValue + .1f;
                break;
            case ENCODER_ARPEGGIATOR_DIRECTION:
                cc.value[0] = CC_ARP_DIRECTION;
                cc.value[1] = newValue + .1f;
                break;
            case ENCODER_ARPEGGIATOR_OCTAVE:
                cc.value[0] = CC_ARP_OCTAVE;
                cc.value[1] = newValue + .1f;
                break;
            }
            break;
        case ROW_ARPEGGIATOR2:
            switch (encoder) {
            case ENCODER_ARPEGGIATOR_PATTERN:
                cc.value[0] = CC_ARP_PATTERN;
                cc.value[1] = newValue + .1f;
                break;
            case ENCODER_ARPEGGIATOR_DIVISION:
                cc.value[0] = CC_ARP_DIVISION;
                cc.value[1] = newValue + .1f;
                break;
            case ENCODER_ARPEGGIATOR_DURATION:
                cc.value[0] = CC_ARP_DURATION;
                cc.value[1] = newValue + .1f;
                break;
            }
        }

        if (cc.value[0] != 0) {
            // CC limited to 127
            if (cc.value[1] > 127) {
                cc.value[1] = 127;
            }

            if (lastSentCC.value[1] != cc.value[1] || lastSentCC.value[0] != cc.value[0] || lastSentCC.channel != cc.channel) {
                writeMidiCCOut(&cc);
                sendMidiDin5Out();
                sendMidiUsbOut();
                lastSentCC = cc;
            }
        }
    }
}

/** Only send control change */
void MidiDecoder::writeMidiCCOut(struct MidiEvent *toSend) {

    // We don't send midi to both USB and USART at the same time...
    if (this->synthState_->fullState.midiConfigValue[MIDICONFIG_USB] == USBMIDI_IN_AND_OUT) {
        if ((usbMidiOutBuffWrt - usbMidiOutBuff) > 60) {
            sendMidiUsbOut();
        }
        if ((usbMidiOutBuffWrt - usbMidiOutBuff) > 60) {
            usbMidiOutBuffWrt = usbMidiOutBuff;
        }
        // usbBuf[0] = [number of cable on 4 bits] [event type on 4 bites]
        *usbMidiOutBuffWrt++ = 0x00 | (toSend->eventType >> 4);
        *usbMidiOutBuffWrt++ = toSend->eventType + toSend->channel;
        *usbMidiOutBuffWrt++ = toSend->value[0];
        *usbMidiOutBuffWrt++ = toSend->value[1];

    }

    // usartBufferOut is also written by the USB ISR (midiThru path).
    // Disable the USB IRQ for the duration of these three inserts to prevent
    // a concurrent write from corrupting the ring buffer's tail pointer.
    HAL_NVIC_DisableIRQ(OTG_FS_IRQn);
    usartBufferOut.insert(toSend->eventType + toSend->channel);
    usartBufferOut.insert(toSend->value[0]);
    usartBufferOut.insert(toSend->value[1]);
    HAL_NVIC_EnableIRQ(OTG_FS_IRQn);
}

void MidiDecoder::sendMidiDin5Out() {
    // Enable interupt to send Midi buffer :
    SET_BIT(huart1.Instance->CR1, USART_CR1_TXEIE_TXFNFIE);
}


void MidiDecoder::sendMidiUsbOutIfBufferFull() {
	if ((usbMidiOutBuffWrt - usbMidiOutBuff) >= 64) {
		sendMidiUsbOut();
	}
}


void MidiDecoder::sendMidiUsbOut() {
    if (usbMidiOutBuffWrt != usbMidiOutBuff && this->synthState_->fullState.midiConfigValue[MIDICONFIG_USB] == USBMIDI_IN_AND_OUT) {
        usbMidiQueuePackets(usbMidiOutBuff, (uint32_t) (usbMidiOutBuffWrt - usbMidiOutBuff));
        // go back to begining of buffer
        usbMidiOutBuffWrt = usbMidiOutBuff;
    }
}

/*
 * Allow to conserve same MIDI nrpn even when order are changed
 */
int MidiDecoder::getMidiIndexFromMemory(int index) {
    int paramRow = index >> 2;
    int encoder = index % 4;

    switch (paramRow) {
    case ROW_LFOPHASES:
        // Move after ROW_LFOSEQ2
        paramRow += 4;
        break;
    case ROW_LFOENV1:
    case ROW_LFOENV2:
    case ROW_LFOSEQ1:
    case ROW_LFOSEQ2:
        // Move before ROW_LFOPHASE
        paramRow -= 1;
        break;
    // TIME and LEVEL have been grouped in december 2022
    case ROW_ENV1_TIME:
    case ROW_ENV2_TIME:
    case ROW_ENV3_TIME:
    case ROW_ENV4_TIME:
    case ROW_ENV5_TIME:
    case ROW_ENV6_TIME:
        paramRow = ROW_ENV1_TIME + (paramRow - ROW_ENV1_TIME) * 2;
        encoder *= 2;
        break;
    case ROW_ENV1_LEVEL:
    case ROW_ENV2_LEVEL:
    case ROW_ENV3_LEVEL:
    case ROW_ENV4_LEVEL:
    case ROW_ENV5_LEVEL:
    case ROW_ENV6_LEVEL:
        paramRow = ROW_ENV1_TIME + (paramRow - ROW_ENV1_LEVEL) * 2;
        encoder = encoder * 2 + 1;
        break;
    }

    return paramRow  * NUMBER_OF_ENCODERS_PFM2 + encoder;
}

int MidiDecoder::getMemoryIndexFromMidi(int index) {
    int row = index >> 2;
    int encoder = index % 4;
    // Move back row
    switch (row) {
    case ROW_LFOPHASES + 4:
        row = ROW_LFOPHASES;
        break;
    case ROW_LFOENV1 - 1:
    case ROW_LFOENV2 - 1:
    case ROW_LFOSEQ1 - 1:
    case ROW_LFOSEQ2 - 1:
        row++;
        break;
    case ROW_ENV1_TIME:
    case ROW_ENV2_TIME:
    case ROW_ENV3_TIME:
    case ROW_ENV4_TIME:
    case ROW_ENV5_TIME:
    case ROW_ENV6_TIME:
    case ROW_ENV1_LEVEL:
    case ROW_ENV2_LEVEL:
    case ROW_ENV3_LEVEL:
    case ROW_ENV4_LEVEL:
    case ROW_ENV5_LEVEL:
    case ROW_ENV6_LEVEL: {
        bool isLevel = encoder & 0x1;
        if (isLevel)
            encoder --;
        // num is the number of the value.. More than 4 => next operator
        int num = (row - ROW_ENV1_TIME) * 2  + (encoder >> 1);
        // Convert to new row/encoder
        row = (isLevel ? ROW_ENV1_LEVEL : ROW_ENV1_TIME) + (num >> 2);
        encoder = num % 4;
        break;
    }
    }
    return row * 4 + encoder;
}


static void sendUsbSysex(const uint8_t *msg, uint16_t len) {
    uint8_t pktBuf[64];
    uint16_t pktBytes = 0;
    uint16_t i = 0;
    while (i < len) {
        uint16_t rem = (uint16_t) (len - i);
        if (rem > 3u) {
            pktBuf[pktBytes++] = 0x04u; // SysEx start or continue (3 bytes)
            pktBuf[pktBytes++] = msg[i++];
            pktBuf[pktBytes++] = msg[i++];
            pktBuf[pktBytes++] = msg[i++];
        } else if (rem == 3u) {
            pktBuf[pktBytes++] = 0x07u; // SysEx ends with 3 bytes
            pktBuf[pktBytes++] = msg[i++];
            pktBuf[pktBytes++] = msg[i++];
            pktBuf[pktBytes++] = msg[i++];
        } else if (rem == 2u) {
            pktBuf[pktBytes++] = 0x06u; // SysEx ends with 2 bytes
            pktBuf[pktBytes++] = msg[i++];
            pktBuf[pktBytes++] = msg[i++];
            pktBuf[pktBytes++] = 0x00u;
        } else {
            pktBuf[pktBytes++] = 0x05u; // SysEx ends with 1 byte (0xF7)
            pktBuf[pktBytes++] = msg[i++];
            pktBuf[pktBytes++] = 0x00u;
            pktBuf[pktBytes++] = 0x00u;
        }
        if (pktBytes >= 48u) {
            usbMidiQueuePackets(pktBuf, pktBytes);
            usbMidiPump();
            pktBytes = 0;
        }
    }
    if (pktBytes > 0u) {
        usbMidiQueuePackets(pktBuf, pktBytes);
        usbMidiPump();
    }
}

uint8_t MidiDecoder::analyseSysexBuffer(uint8_t *sysexBuffer, uint16_t size) {
    if (size < 3 || sysexBuffer[0] != 0x7d) {
        return 0;
    }
    // Legacy mixer volume control: F0 7D <1..6> <vol> F7
    switch (sysexBuffer[1]) {
    case 1:
    case 2:
    case 3:
    case 4:
    case 5:
    case 6:
        if (size >= 4) {
            this->synth->setNewMixerValueFromMidi(sysexBuffer[1] - 1, MIXER_VALUE_VOLUME, (float) sysexBuffer[2] * INV127);
            return 1;
        }
        return 0;
    }

    // Sequencer V3 Unified SysEx protocol: F0 7D 53 <cmd> ... F7
    if (size >= 4 && sysexBuffer[1] == 0x53u) {
        Sequencer *seq = (this->synth != 0) ? this->synth->getSequencer() : 0;
        if (seq == 0) {
            return 0;
        }
        uint8_t cmd = sysexBuffer[2];
        switch (cmd) {
        case 0x01: // Request global state dump (0x81)
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x02: // Transport: <0=stop | 1=start>
            if (size < 5) return 0;
            if (sysexBuffer[3] != 0u) {
                seq->start();
            } else {
                seq->stop();
            }
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x03: // Mute: <track 0..5> <0=unmute|1=mute|2=toggle|3=queue>
            if (size < 6 || sysexBuffer[3] >= NUMBER_OF_TIMBRES) return 0;
            switch (sysexBuffer[4]) {
            case 0: seq->setMuted(sysexBuffer[3], false); break;
            case 1: seq->setMuted(sysexBuffer[3], true); break;
            case 2: seq->toggleMuted(sysexBuffer[3]); break;
            case 3: seq->toggleMuteOrQueue(sysexBuffer[3]); break;
            default: break;
            }
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x04: // Scene: <scene 0..3> <0=recall|1=store>
            if (size < 6 || sysexBuffer[3] >= 4u) return 0;
            if (sysexBuffer[4] == 0u) {
                seq->recallScene(sysexBuffer[3], false);
            } else if (sysexBuffer[4] == 1u) {
                seq->storeCurrentToScene(sysexBuffer[3]);
            }
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x05: // Fill: <0|1>
            if (size < 5) return 0;
            if (sysexBuffer[3] != 0u) {
                if (!seq->isFillActive()) seq->toggleFill();
            } else {
                seq->clearFill();
            }
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x06: // Mute sync bar: <0=Imm|1=Bar>
            if (size < 5) return 0;
            if ((sysexBuffer[3] != 0u) != seq->isMuteSyncBar()) {
                seq->toggleMuteSyncBar();
            }
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x07: // Track volume: <track 0..5> <vol 0..127>
            if (size < 6 || sysexBuffer[3] >= NUMBER_OF_TIMBRES) return 0;
            this->synth->setNewMixerValueFromMidi(sysexBuffer[3], MIXER_VALUE_VOLUME, (float) (sysexBuffer[4] & 0x7Fu) * INV127);
            return 1;
        case 0x08: // Sidechain duck/release: <duck 0..127> <rel 0..127>
            if (size < 6) return 0;
            this->synthState_->mixerState.scDuckDepth_ = (float) (sysexBuffer[3] & 0x7Fu) * INV127;
            this->synthState_->mixerState.scDuckRelease_ = (float) (sysexBuffer[4] & 0x7Fu) * INV127;
            return 1;
        case 0x09: { // Tempo BPM: <bpmHi> <bpmLo>
            if (size < 6) return 0;
            int bpm = ((int) (sysexBuffer[3] & 0x7Fu) << 7) | (int) (sysexBuffer[4] & 0x7Fu);
            if (bpm < 10) bpm = 10;
            if (bpm > 255) bpm = 255;
            seq->setTempo((float) bpm);
            return 1;
        }
        case 0x0A: // Assign active clip: <track 0..5> <seqId 0..23>
            if (size < 6 || sysexBuffer[3] >= NUMBER_OF_TIMBRES || sysexBuffer[4] >= SEQ_TRACK_SEQ_COUNT) return 0;
            seq->setInstrumentStepSeq(sysexBuffer[3], sysexBuffer[4]);
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x0B: { // Track len/div + global swing: <track 0..5> <len 1..64> <div 1..32> <swing 50..75>
            if (size < 8 || sysexBuffer[3] >= NUMBER_OF_TIMBRES) return 0;
            uint8_t t = sysexBuffer[3];
            uint8_t len = sysexBuffer[4] & 0x7Fu;
            uint8_t div = sysexBuffer[5] & 0x7Fu;
            uint8_t sw  = sysexBuffer[6] & 0x7Fu;
            if (len < 1u) len = 1u;
            if (len > 64u) len = 64u;
            if (div < 1u) div = 1u;
            if (div > 32u) div = 32u;
            if (sw < 50u) sw = 50u;
            if (sw > 75u) sw = 75u;
            seq->setNoteSteps(t, len);
            seq->setNoteClockDiv(t, div);
            seq->setGlobalSwing(sw);
            seqSysex.dumpStateReq = 1u;
            return 1;
        }
        case 0x0C: // Toggle kit voice mute: <track 0..5> <voiceIdx 0..10>
            if (size < 6 || sysexBuffer[3] >= NUMBER_OF_TIMBRES) return 0;
            seq->toggleKitVoiceMute(sysexBuffer[3], sysexBuffer[4] & 0x7Fu);
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x0D: // Assign scene clip ref: <scene 0..3> <track 0..5> <seqId 0..23>
            if (size < 7 || sysexBuffer[3] >= 4u || sysexBuffer[4] >= NUMBER_OF_TIMBRES || sysexBuffer[5] >= SEQ_TRACK_SEQ_COUNT) return 0;
            seq->setSceneSeqId(sysexBuffer[3], sysexBuffer[4], sysexBuffer[5]);
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x10: // Request event dump for sequence: <seqId 0..29>
            if (size < 5 || sysexBuffer[3] >= NUMBER_OF_STEP_SEQUENCES) return 0;
            seqSysex.dumpSeqMask |= (1u << sysexBuffer[3]);
            return 1;
        case 0x11: { // Upsert/delete event: <seqId> <step> <micro+64> <note> <vel> <gfHi> <gfLo> <cond>
            if (size < 12) return 0;
            uint8_t seqId = sysexBuffer[3] & 0x7Fu;
            uint8_t step  = sysexBuffer[4] & 0x7Fu;
            int mRaw      = (int) (sysexBuffer[5] & 0x7Fu) - 64;
            uint8_t note  = sysexBuffer[6] & 0x7Fu;
            uint8_t vel   = sysexBuffer[7] & 0x7Fu;
            uint8_t gf    = (uint8_t) (((sysexBuffer[8] & 0x01u) << 7) | (sysexBuffer[9] & 0x7Fu));
            uint8_t cond  = sysexBuffer[10] & 0x7Fu;
            if (seqId >= NUMBER_OF_STEP_SEQUENCES || step >= 64u || note == 0u || note > 127u) return 0;
            if (mRaw < -32) mRaw = -32;
            if (mRaw > 32) mRaw = 32;
            seq->seqRemoveEventAt(seqId, step, note);
            if (vel > 0u) {
                seq->seqAddEvent(seqId, step, (int8_t) mRaw, note, vel, gf, cond, 0u);
                seq->setStepActivatedById(seqId, true);
            } else {
                seq->setStepActivatedById(seqId, seq->seqSequenceHasEvents(seqId));
            }
            return 1;
        }
        case 0x12: // Clear sequence: <seqId 0..29>
            if (size < 5 || sysexBuffer[3] >= NUMBER_OF_STEP_SEQUENCES) return 0;
            seq->seqClearSequence(sysexBuffer[3]);
            seqSysex.dumpStateReq = 1u;
            return 1;
        case 0x13: { // Rotate sequence: <seqId 0..29> <dir 0=left|1=right>
            if (size < 6 || sysexBuffer[3] >= NUMBER_OF_STEP_SEQUENCES) return 0;
            uint8_t seqId = sysexBuffer[3];
            uint8_t loopSteps = 16u;
            if (seqId < SEQ_TRACK_SEQ_COUNT) {
                uint8_t owner = (uint8_t) (seqId % NUMBER_OF_TIMBRES);
                for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
                    if (seq->getInstrumentStepSeq(t) == seqId) {
                        owner = t;
                        break;
                    }
                }
                loopSteps = seq->getNoteSteps(owner);
            } else {
                loopSteps = seq->getSubSteps((int) (seqId - SEQ_SUB_SEQ_BASE));
            }
            seq->seqRotateSequence(seqId, (sysexBuffer[4] != 0u) ? 1 : -1, loopSteps);
            seqSysex.dumpSeqMask |= (1u << seqId);
            return 1;
        }
        case 0x14: { // Control All: <velOff+64> <gateOff+64> <microOff+64> <trpOff+64>
            if (size < 8) return 0;
            uint8_t b3 = sysexBuffer[3] & 0x7Fu;
            uint8_t b4 = sysexBuffer[4] & 0x7Fu;
            uint8_t b5 = sysexBuffer[5] & 0x7Fu;
            uint8_t b6 = sysexBuffer[6] & 0x7Fu;
            if (b3 == 64u && b4 == 64u && b5 == 64u && b6 == 64u) {
                seq->reloadControlAll();
            } else {
                seq->setControlAll((int8_t) ((int) b3 - 64), (int8_t) ((int) b4 - 64),
                                   (int8_t) ((int) b5 - 64), (int8_t) ((int) b6 - 64));
            }
            return 1;
        }
        default:
            return 0;
        }
    }
    return 0;
}


// SPSC lock-free ring buffer for Sequencer Note MIDI Out (ISR -> main loop, 0 bytes DTCMRAM)
struct SeqMidiOutMsg {
    uint8_t status;
    uint8_t data1;
    uint8_t data2;
};
static SeqMidiOutMsg seqMidiOutQueue[64] __attribute__((section(".ram_d3")));
static volatile uint8_t seqMidiOutWrt = 0u;
static volatile uint8_t seqMidiOutRd = 0u;

void MidiDecoder::enqueueSequencerNote(uint8_t channel0to15, bool isZeroVoice, bool isNoteOn, uint8_t note, uint8_t velocity) {
    if (this->synthState_ == 0) {
        return;
    }
    uint8_t outMode = this->synthState_->fullState.midiConfigValue[MIDICONFIG_SEQ_MIDI_OUT];
    if (outMode == SEQ_MIDIOUT_OFF) {
        return;
    }
    uint8_t filtMode = this->synthState_->fullState.midiConfigValue[MIDICONFIG_SEQ_MIDI_MODE];
    if ((filtMode == SEQ_MIDIFILT_V0_ONLY && !isZeroVoice)
            || (filtMode == SEQ_MIDIFILT_VPOS_ONLY && isZeroVoice)) {
        return;
    }
    // Guard against concurrent main-loop (Mute/Stop/Clear) vs SysTick ISR (internal clock)
    // without ever masking Audio SAI DMA, USB, or UART interrupts.
    uint32_t tickInt = SysTick->CTRL & SysTick_CTRL_TICKINT_Msk;
    SysTick->CTRL &= ~SysTick_CTRL_TICKINT_Msk;
    uint8_t w = seqMidiOutWrt;
    uint8_t r = seqMidiOutRd;
    if ((uint8_t) (w - r) < 64u) {
        SeqMidiOutMsg &m = seqMidiOutQueue[w & 63u];
        m.status = (uint8_t) ((isNoteOn ? 0x90u : 0x80u) | (channel0to15 & 0x0Fu));
        m.data1 = (uint8_t) (note & 0x7Fu);
        m.data2 = isNoteOn ? (uint8_t) (velocity & 0x7Fu) : 0u;
        asm volatile("" ::: "memory");
        seqMidiOutWrt = (uint8_t) (w + 1u);
    }
    if (tickInt != 0u) {
        SysTick->CTRL |= SysTick_CTRL_TICKINT_Msk;
    }
}

void MidiDecoder::flushSequencerMidiOut() {
    uint8_t r = seqMidiOutRd;
    uint8_t w = seqMidiOutWrt;
    if (r == w || this->synthState_ == 0) {
        return;
    }
    uint8_t mode = this->synthState_->fullState.midiConfigValue[MIDICONFIG_SEQ_MIDI_OUT];
    bool wantDin5 = (mode == SEQ_MIDIOUT_DIN5 || mode == SEQ_MIDIOUT_BOTH);
    bool wantUsb = (mode == SEQ_MIDIOUT_USB || mode == SEQ_MIDIOUT_BOTH)
                   && (this->synthState_->fullState.midiConfigValue[MIDICONFIG_USB] == USBMIDI_IN_AND_OUT);
    bool dinDirty = false;
    bool usbDirty = false;

    while (r != w) {
        // Never overflow the 64-byte DIN5 UART ring buffer mid-message (keep >= 6 bytes headroom)
        if (wantDin5 && usartBufferOut.getCount() > 58) {
            break;
        }
        const SeqMidiOutMsg &m = seqMidiOutQueue[r & 63u];
        if (wantDin5) {
            HAL_NVIC_DisableIRQ(OTG_FS_IRQn);
            usartBufferOut.insert(m.status);
            usartBufferOut.insert(m.data1);
            usartBufferOut.insert(m.data2);
            HAL_NVIC_EnableIRQ(OTG_FS_IRQn);
            dinDirty = true;
        }
        if (wantUsb) {
            if ((usbMidiOutBuffWrt - usbMidiOutBuff) > 60) {
                sendMidiUsbOut();
            }
            if ((usbMidiOutBuffWrt - usbMidiOutBuff) > 60) {
                usbMidiOutBuffWrt = usbMidiOutBuff;
            }
            *usbMidiOutBuffWrt++ = (uint8_t) (m.status >> 4);
            *usbMidiOutBuffWrt++ = m.status;
            *usbMidiOutBuffWrt++ = m.data1;
            *usbMidiOutBuffWrt++ = m.data2;
            usbDirty = true;
        }
        r = (uint8_t) (r + 1u);
    }
    asm volatile("" ::: "memory");
    seqMidiOutRd = r;

    if (dinDirty) {
        sendMidiDin5Out();
    }
    if (usbDirty) {
        sendMidiUsbOut();
    }
}

/**
 * Here we process the actions that cannot be executed inside the main midi loop
 */
void MidiDecoder::processAsyncActions() {
    flushSequencerMidiOut();

    // Non-blocking Sequencer V3 USB-MIDI SysEx responses (independent of MIDICONFIG_SEQ_MIDI_OUT)
    if (this->synthState_ != 0 && this->synth != 0
            && this->synthState_->fullState.midiConfigValue[MIDICONFIG_USB] != USBMIDI_OFF) {
        Sequencer *seq = this->synth->getSequencer();
        if (seq != 0) {
            if (seqSysex.dumpStateReq != 0u) {
                seqSysex.dumpStateReq = 0u;
                uint8_t msg[84];
                int p = 0;
                msg[p++] = 0xF0u;
                msg[p++] = 0x7Du;
                msg[p++] = 0x53u;
                msg[p++] = 0x81u;
                msg[p++] = seq->isRunning() ? 1u : 0u;
                int bpm = (int) seq->getTempo();
                if (bpm < 0) bpm = 0;
                if (bpm > 16383) bpm = 16383;
                msg[p++] = (uint8_t) ((bpm >> 7) & 0x7Fu);
                msg[p++] = (uint8_t) (bpm & 0x7Fu);
                uint8_t actSc = seq->getActiveScene();
                uint8_t pndSc = seq->getPendingScene();
                msg[p++] = (actSc < 4u) ? actSc : 0x7Fu;
                msg[p++] = (pndSc < 4u) ? pndSc : 0x7Fu;
                uint8_t muteMask = 0u;
                for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
                    if (seq->isMuted(t)) muteMask |= (uint8_t) (1u << t);
                }
                msg[p++] = muteMask & 0x3Fu;
                msg[p++] = seq->getMutePendingMask() & 0x3Fu;
                msg[p++] = seq->isFillActive() ? 1u : 0u;
                msg[p++] = seq->isMuteSyncBar() ? 1u : 0u;
                msg[p++] = seq->getGlobalSwing() & 0x7Fu;
                uint32_t poolPct = ((uint32_t) seq->seqGetActiveEventCount() * 100u) / (uint32_t) SEQ_EVENT_MAX;
                if (poolPct > 100u) poolPct = 100u;
                msg[p++] = (uint8_t) (poolPct & 0x7Fu);
                int duck = (int) (this->synthState_->mixerState.scDuckDepth_ * 127.0f + 0.5f);
                int rel  = (int) (this->synthState_->mixerState.scDuckRelease_ * 127.0f + 0.5f);
                if (duck < 0) duck = 0; else if (duck > 127) duck = 127;
                if (rel < 0) rel = 0; else if (rel > 127) rel = 127;
                msg[p++] = (uint8_t) duck;
                msg[p++] = (uint8_t) rel;
                for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
                    const MixerInstrumentState &st = this->synthState_->mixerState.instrumentState_[t];
                    int vol = (int) (st.volume * 127.0f + 0.5f);
                    if (vol < 0) vol = 0; else if (vol > 127) vol = 127;
                    uint16_t km = seq->getKitVoiceMuteMask(t);
                    msg[p++] = st.engineType & 0x7Fu;
                    msg[p++] = seq->getInstrumentStepSeq(t) & 0x7Fu;
                    msg[p++] = seq->getNoteSteps(t) & 0x7Fu;
                    msg[p++] = seq->getNoteClockDiv(t) & 0x7Fu;
                    msg[p++] = (uint8_t) vol;
                    msg[p++] = (uint8_t) (km & 0x7Fu);
                    msg[p++] = (uint8_t) ((km >> 7) & 0x7Fu);
                }
                for (uint8_t sc = 0u; sc < 4u; ++sc) {
                    for (uint8_t t = 0u; t < NUMBER_OF_TIMBRES; ++t) {
                        msg[p++] = seq->getSceneSeqId(sc, t) & 0x7Fu;
                    }
                }
                msg[p++] = 0xF7u;
                sendUsbSysex(msg, (uint16_t) p);
            } else if (seqSysex.dumpActiveSeqId < NUMBER_OF_STEP_SEQUENCES || seqSysex.dumpSeqMask != 0u) {
                if (seqSysex.dumpActiveSeqId >= NUMBER_OF_STEP_SEQUENCES) {
                    for (uint8_t s = 0u; s < NUMBER_OF_STEP_SEQUENCES; ++s) {
                        if ((seqSysex.dumpSeqMask & (1u << s)) != 0u) {
                            seqSysex.dumpSeqMask &= ~(1u << s);
                            seqSysex.dumpActiveSeqId = s;
                            seqSysex.dumpNodeCursor = seq->seqGetHead(s);
                            seqSysex.dumpSentCount = 0u;
                            break;
                        }
                    }
                }
                if (seqSysex.dumpActiveSeqId < NUMBER_OF_STEP_SEQUENCES) {
                    int sentThisPass = 0;
                    while (seqSysex.dumpNodeCursor != 0u && seqSysex.dumpNodeCursor < SEQ_EVENT_POOL_SIZE && sentThisPass < 4) {
                        const SeqEvent &ev = seqEvents[seqSysex.dumpNodeCursor];
                        seqSysex.dumpNodeCursor = ev.next;
                        if ((ev.flags & SEQ_EVT_FLAG_ZOMBIE) != 0u) {
                            continue;
                        }
                        int mEnc = (int) ev.microOffset + 64;
                        if (mEnc < 0) mEnc = 0;
                        if (mEnc > 127) mEnc = 127;
                        uint8_t emsg[14] = {
                            0xF0u, 0x7Du, 0x53u, 0x90u,
                            (uint8_t) (seqSysex.dumpActiveSeqId & 0x7Fu),
                            (uint8_t) (ev.step & 0x3Fu),
                            (uint8_t) (mEnc & 0x7Fu),
                            (uint8_t) (ev.note & 0x7Fu),
                            (uint8_t) (ev.vel & 0x7Fu),
                            (uint8_t) ((ev.gateFlags >> 7) & 0x01u),
                            (uint8_t) (ev.gateFlags & 0x7Fu),
                            (uint8_t) (ev.cond & 0x7Fu),
                            (uint8_t) (ev.flags & 0x7Fu),
                            0xF7u
                        };
                        sendUsbSysex(emsg, sizeof(emsg));
                        seqSysex.dumpSentCount++;
                        sentThisPass++;
                    }
                    if (seqSysex.dumpNodeCursor == 0u || seqSysex.dumpNodeCursor >= SEQ_EVENT_POOL_SIZE) {
                        uint8_t doneMsg[8] = {
                            0xF0u, 0x7Du, 0x53u, 0x91u,
                            (uint8_t) (seqSysex.dumpActiveSeqId & 0x7Fu),
                            (uint8_t) ((seqSysex.dumpSentCount >> 7) & 0x7Fu),
                            (uint8_t) (seqSysex.dumpSentCount & 0x7Fu),
                            0xF7u
                        };
                        sendUsbSysex(doneMsg, sizeof(doneMsg));
                        seqSysex.dumpActiveSeqId = 0xFFu;
                        seqSysex.dumpNodeCursor = 0u;
                    }
                }
            }
        }
    }

    while (asyncActions.getCount() > 0) {
        AsyncAction asyncAction = asyncActions.remove();
        switch (asyncAction.action.actionType) {
            case LOAD_PRESET:
                for (int t = 0; t < NUMBER_OF_TIMBRES; t++) {
                    if (((1 << t) & asyncAction.action.timbre)  > 0) {
                        synth->loadPreenFMPatchFromMidi(t, asyncAction.action.param1, asyncAction.action.param2, asyncAction.action.param3);
                    }
                }
                break;
            case SEND_PATCH_AS_NRPN: {
                int replyChannel = asyncAction.action.param1 > 0 ? (int) asyncAction.action.param1 - 1 : -1;
                sendCurrentPatchAsNrpns(asyncAction.action.timbre, replyChannel);
                break;
            }
        }
    }
}

