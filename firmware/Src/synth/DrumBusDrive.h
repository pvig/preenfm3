/*
 * DrumBusDrive.h — Shared bass-preserving analog Drum Bus saturation for kit engines.
 * Used by TR-606 (48 kHz), TR-909 (48 kHz), EFM (24 kHz), and ORG (24 kHz).
 *
 * Signal flow per stereo sample:
 *   1. 1-pole split (~110 Hz): preserves kick sub from crushing hats/cymbals.
 *   2. Sub (<110 Hz): gentle glue soft-clip (1.0x .. 1.35x).
 *   3. Mid/High (>110 Hz): asymmetric console/tape saturation (even+odd warmth)
 *      with automatic gain compensation + ~25 Hz DC blocker.
 *   4. Re-sum + subtle ~11 kHz air smoothing proportional to drive.
 */
#ifndef SYNTH_DRUM_BUS_DRIVE_H_
#define SYNTH_DRUM_BUS_DRIVE_H_

static inline float dbdSoftClip(float x) {
    if (x > 3.0f) return 1.0f;
    if (x < -3.0f) return -1.0f;
    float x2 = x * x;
    return x * (27.0f + x2) / (27.0f + 9.0f * x2);
}

struct DrumBusDriveState {
    float lowL, lowR;
    float dcL, dcR;
    float lpL, lpR;
    float envFast, envSlow; // Dual-envelope transient shaper ("Punch")

    void reset() {
        lowL = lowR = 0.0f;
        dcL = dcR = 0.0f;
        lpL = lpR = 0.0f;
        envFast = envSlow = 0.0f;
    }

    // Call once per sample; pass sampleRate48k = true for ~48 kHz, false for ~24 kHz.
    inline void processStereo(float &mixL, float &mixR,
                              float driveAmt, float lowGlue, float invDrive, float lpBlend,
                              bool sampleRate48k) {
        const float aLow  = sampleRate48k ? 0.0143f : 0.0282f; // ~110 Hz
        const float aDc   = sampleRate48k ? 0.0033f : 0.0065f; // ~25 Hz
        const float aLp   = sampleRate48k ? 0.5900f : 0.7400f; // ~11 kHz / ~9 kHz air smooth
        const float aFast = sampleRate48k ? 0.0104f : 0.0206f; // ~2 ms attack detector
        const float aSlow = sampleRate48k ? 0.0007f : 0.0014f; // ~30 ms sustain detector

        lowL += aLow * (mixL - lowL);
        lowR += aLow * (mixR - lowR);
        float hiL = mixL - lowL;
        float hiR = mixR - lowR;

        float loL = dbdSoftClip(lowL * lowGlue);
        float loR = dbdSoftClip(lowR * lowGlue);

        float dL = hiL * driveAmt;
        float dR = hiR * driveAmt;
        float satL = dbdSoftClip(dL + 0.11f * dL * dL) * invDrive;
        float satR = dbdSoftClip(dR + 0.11f * dR * dR) * invDrive;
        dcL += aDc * (satL - dcL);
        dcR += aDc * (satR - dcR);
        satL -= dcL;
        satR -= dcR;

        float outL = loL + satL;
        float outR = loR + satR;
        lpL += aLp * (outL - lpL);
        lpR += aLp * (outR - lpR);
        outL += lpBlend * (lpL - outL);
        outR += lpBlend * (lpR - outR);

        // SPL-style Transient Shaper ("Punch"): restores crisp attack snap lost in saturation
        float absL = (outL < 0.0f) ? -outL : outL;
        float absR = (outR < 0.0f) ? -outR : outR;
        float envIn = 0.5f * (absL + absR);
        envFast += aFast * (envIn - envFast);
        envSlow += aSlow * (envIn - envSlow);
        float diff = envFast - envSlow;
        if (diff > 0.0f) {
            float punchAmt = (driveAmt - 1.0f) * (1.0f / 3.2f);
            if (punchAmt > 1.0f) punchAmt = 1.0f;
            float dNorm = diff * 2.5f;
            if (dNorm > 1.0f) dNorm = 1.0f;
            float tGain = 1.0f + (0.25f + 0.65f * punchAmt) * dNorm;
            outL *= tGain;
            outR *= tGain;
        }

        mixL = outL;
        mixR = outR;
    }
};

#endif /* SYNTH_DRUM_BUS_DRIVE_H_ */
