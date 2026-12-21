#ifndef USB_MIDI_H
#define USB_MIDI_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Queue raw MIDI bytes for the host. */
void usbMidiQueue(const uint8_t* buf, uint32_t len);
/* Queue pre-formatted 4-byte USB-MIDI event packets ([CIN, status, d1, d2]) for the host. */
void usbMidiQueuePackets(const uint8_t* buf, uint32_t len);
/* Pump TX and RX; call from the main loop (via usbTask). */
void usbMidiTask(void);
/* Pump USB and the MIDI TX ring without running the whole USB task. */
void usbMidiPump(void);

#ifdef __cplusplus
}
#endif

#endif /* USB_MIDI_H */