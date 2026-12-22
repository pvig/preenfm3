/*
 * Copyright 2021  - Patrice Vigouroux
 *
 * Author: Patrice Vigouroux (Toltekradiation)
 * Forum discussion : http://ixox.fr/forum/index.php?topic=69835.0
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


#include <math.h>
#include <string.h>
#include "FxBus.h"

#if defined(__GNUC__) && !defined(DEBUG)
#pragma GCC push_options
#pragma GCC optimize ("Ofast", "fast-math")
#endif

inline float fold(float x4) {
    // https://www.desmos.com/calculator/ge2wvg2wgj
    // x4 : x / 4
    return (fabsf(x4 + 0.25f - roundf(x4 + 0.25f)) - 0.25f);
}
inline
int modulo(int d, int max) {
    return unlikely(d >= max) ? d - max : d;
}
inline
int moduloNeg(int d, int max) {
    return unlikely(d < 0) ? d + max : d;
}
inline
float modulo2(float readPos, int bufferLen) {
    float fLen = (float)bufferLen;
    if (unlikely(readPos < 0.0f)) {
        readPos += fLen;
    }
    if (unlikely(readPos >= fLen)) {
        readPos -= fLen;
        if (unlikely(readPos >= fLen)) {
            readPos = 0.0f;
        }
    }
    return readPos;
}
inline
float clamp(float d, float min, float max) {
    const float t = unlikely(d < min) ? min : d;
    return unlikely(t > max) ? max : t;
}
inline
float sqrt3(const float x)
{
    union
    {
        int i;
        float x;
    } u;

    u.x = x;
    u.i = (1 << 29) + (u.i >> 1) - (1 << 22);
    return u.x;
}
inline
float fastroot(float f, int n)
{
    union {
        float f;
        int32_t i;
    } u;
    u.f = f;
    u.i -= 0x3F800000;
    u.i >>= (n - 1);
    u.i += 0x3F800000;
    return u.f;
}
inline
float sigmoid(float x)
{
    return x * (1.5f - 0.5f * x * x);
}
//***------------***------------***------------***------------***----- FxBus -------***------------***------------***------------

float FxBus::delay1Buffer[delay1BufferSize] __attribute__((section(".ram_d1")));
float FxBus::delay2Buffer[delay2BufferSize] __attribute__((section(".ram_d1")));
float FxBus::delay3Buffer[delay3BufferSize] __attribute__((section(".ram_d2")));
float FxBus::delay4Buffer[delay4BufferSize] __attribute__((section(".ram_d2")));

float FxBus::predelayBuffer[predelayBufferSize] __attribute__((section(".ram_d2")));

float FxBus::inputBuffer1[inputBufferLen1] __attribute__((section(".ram_d2")));
float FxBus::inputBuffer2[inputBufferLen2] __attribute__((section(".ram_d2")));
float FxBus::inputBuffer3[inputBufferLen3] __attribute__((section(".ram_d2")));
float FxBus::inputBuffer4[inputBufferLen4] __attribute__((section(".ram_d2")));

float FxBus::diffuserBuffer1[diffuserBufferLen1] __attribute__((section(".ram_d2")));
float FxBus::diffuserBuffer2[diffuserBufferLen2] __attribute__((section(".ram_d2")));
float FxBus::diffuserBuffer3[diffuserBufferLen3] __attribute__((section(".ram_d2b_cached")));
float FxBus::diffuserBuffer4[diffuserBufferLen4] __attribute__((section(".ram_d2b_cached")));

FxBus::FxBus() {}

void FxBus::init() {

    for (int s = 0; s < predelayBufferSize; s++) {
        predelayBuffer[s] = 0;
    }
    for (int s = 0; s < delay1BufferSize; s++) {
        delay1Buffer[ s ] = 0;
    }
    for (int s = 0; s < delay2BufferSize; s++) {
        delay2Buffer[ s ] = 0;
    }
    for (int s = 0; s < delay3BufferSize; s++) {
        delay3Buffer[ s ] = 0;
    }
    for (int s = 0; s < delay4BufferSize; s++) {
        delay4Buffer[ s ] = 0;
    }

    for (int s = 0; s < inputBufferLen1; s++) {
        inputBuffer1[ s ] = 0;
    }
    for (int s = 0; s < inputBufferLen2; s++) {
        inputBuffer2[ s ] = 0;
    }
    for (int s = 0; s < inputBufferLen3; s++) {
        inputBuffer3[ s ] = 0;
    }
    for (int s = 0; s < inputBufferLen4; s++) {
        inputBuffer4[ s ] = 0;
    }

    for (int s = 0; s < diffuserBufferLen1; s++) {
        diffuserBuffer1[ s ] = 0;
    }
    for (int s = 0; s < diffuserBufferLen2; s++) {
        diffuserBuffer2[ s ] = 0;
    }
    for (int s = 0; s < diffuserBufferLen3; s++) {
        diffuserBuffer3[ s ] = 0;
    }
    for (int s = 0; s < diffuserBufferLen4; s++) {
        diffuserBuffer4[ s ] = 0;
    }
    setDefaultValue();
    paramChanged();
}


void FxBus::setDefaultValue() {
    // Master FX default value
    masterfxConfig[GLOBALFX_PREDELAYTIME] = GLOBALFX_PREDELAYTIME_DEFAULT;
    masterfxConfig[GLOBALFX_PREDELAYMIX] = GLOBALFX_PREDELAYMIX_DEFAULT;
    masterfxConfig[GLOBALFX_SIZE] = GLOBALFX_SIZE_DEFAULT;
    masterfxConfig[GLOBALFX_DIFFUSION] = GLOBALFX_DIFFUSION_DEFAULT;
    masterfxConfig[GLOBALFX_DAMPING] = GLOBALFX_DAMPING_DEFAULT;
    masterfxConfig[GLOBALFX_DECAY] = GLOBALFX_DECAY_DEFAULT;
    masterfxConfig[GLOBALFX_LFODEPTH] = GLOBALFX_LFODEPTH_DEFAULT;
    masterfxConfig[GLOBALFX_LFOSPEED] = GLOBALFX_LFOSPEED_DEFAULT;
    masterfxConfig[GLOBALFX_INPUTBASE] = GLOBALFX_INPUTBASE_DEFAULT;
    masterfxConfig[GLOBALFX_INPUTWIDTH] = GLOBALFX_INPUTWIDTH_DEFAULT;
    masterfxConfig[GLOBALFX_NOTCHBASE] = GLOBALFX_NOTCHBASE_DEFAULT;
    masterfxConfig[GLOBALFX_NOTCHSPREAD] = GLOBALFX_NOTCHSPREAD_DEFAULT;
    masterfxConfig[GLOBALFX_LOOPHP] = GLOBALFX_LOOPHP_DEFAULT;
}

static float fxPresetFadeGain __attribute__((section(".ram_d3"))) = 1.0f;
static uint8_t fxPresetFadeState __attribute__((section(".ram_d3"))) = 0u; // 0=idle, 1=fadeOut, 2..4=clearBuffers, 5=fadeIn
static float fxPrevOutL __attribute__((section(".ram_d3"))) = 0.0f;
static float fxPrevOutR __attribute__((section(".ram_d3"))) = 0.0f;

/**
 * init before timbres summing
 */
void FxBus::mixSumInit() {

    if (somethingChanged) {
        if (waitCountBeforeChange-- <= 0) {
            somethingChanged = false;
            if (currentPresetNum != nextPresetNum) {
                fxPresetFadeState = 1u; // Smoothly fade out before switching delay/diffuser read lengths
            } else {
                paramChanged();
            }
        }
    }

    if (unlikely(fxPresetFadeState != 0u)) {
        if (fxPresetFadeState == 1u) {
            fxPresetFadeGain -= 0.05f; // ~20 blocks (~13 ms) fade-out
            if (fxPresetFadeGain <= 0.0f) {
                fxPresetFadeGain = 0.0f;
                presetChanged(nextPresetNum);
                int1 = int2 = int3 = int4 = 0.0f;
                feedbackInL = feedbackInR = 0.0f;
                hp1_x0 = hp1_y0 = hp1_y1 = hp1_x1 = 0.0f;
                hp2_x0 = hp2_y0 = hp2_y1 = hp2_x1 = 0.0f;
                hp_in_x0 = hp_in_y0 = hp_in_y1 = hp_in_x1 = 0.0f;
                tankLp1a = tankLp2a = inLpF = 0.0f;
                lowL = bandL = lowL2 = bandL2 = lowL3 = bandL3 = lowL4 = bandL4 = 0.0f;
                fxPrevOutL = fxPrevOutR = 0.0f;
                memset(inputBuffer1, 0, sizeof(inputBuffer1));
                memset(inputBuffer2, 0, sizeof(inputBuffer2));
                memset(inputBuffer3, 0, sizeof(inputBuffer3));
                memset(inputBuffer4, 0, sizeof(inputBuffer4));
                fxPresetFadeState = 2u;
            }
        } else if (fxPresetFadeState == 2u) {
            memset(diffuserBuffer1, 0, sizeof(diffuserBuffer1));
            memset(diffuserBuffer2, 0, sizeof(diffuserBuffer2));
            memset(diffuserBuffer3, 0, sizeof(diffuserBuffer3));
            memset(diffuserBuffer4, 0, sizeof(diffuserBuffer4));
            fxPresetFadeState = 3u;
        } else if (fxPresetFadeState == 3u) {
            memset(delay1Buffer, 0, sizeof(delay1Buffer));
            memset(delay2Buffer, 0, sizeof(delay2Buffer));
            fxPresetFadeState = 4u;
        } else if (fxPresetFadeState == 4u) {
            memset(delay3Buffer, 0, sizeof(delay3Buffer));
            memset(delay4Buffer, 0, sizeof(delay4Buffer));
            fxPresetFadeState = 5u;
        } else {
            fxPresetFadeGain += 0.05f; // ~20 blocks (~13 ms) fade-in
            if (fxPresetFadeGain >= 1.0f) {
                fxPresetFadeGain = 1.0f;
                fxPresetFadeState = 0u;
            }
        }
    }

    if (totalSent == 0.0f) {
        return;
    }

    sample = getSampleBlock();

    for (int s = 0; s < 8; s++) {
        *(sample++) = 0;
        *(sample++) = 0;
        *(sample++) = 0;
        *(sample++) = 0;
        *(sample++) = 0;
        *(sample++) = 0;
        *(sample++) = 0;
        *(sample++) = 0;
    }

    totalSent = 0.0f;
}

void FxBus::slowParamChange() {
    somethingChanged = true;
    waitCountBeforeChange = 100;
}

void FxBus::presetChanged(int presetNum) {
    setDefaultValue();
    if (presetNum < 15)
    {
        int size = presetNum * 0.333333333f;
        int brightness = presetNum % 3;

        switch (size)
        {
        case 0:
            masterfxConfig[GLOBALFX_NOTCHBASE] = 0.57f;
            masterfxConfig[GLOBALFX_LFOSPEED] = 0.1f;
            masterfxConfig[GLOBALFX_LFODEPTH] = 0.9;
            masterfxConfig[GLOBALFX_LOOPHP] = 0.55f;

            switch (presetNum)
            {
            case 0:
                masterfxConfig[GLOBALFX_SIZE] = 0.1f;
                masterfxConfig[GLOBALFX_DECAY] = 0.04f;
                masterfxConfig[GLOBALFX_DIFFUSION] = 0.68f;
                break;
            case 1:
                masterfxConfig[GLOBALFX_SIZE] = 0.13f;
                masterfxConfig[GLOBALFX_DECAY] = 0.02f;
                masterfxConfig[GLOBALFX_DIFFUSION] = 0.86f;
                break;
            case 2:
                masterfxConfig[GLOBALFX_SIZE] = 0.23f;
                masterfxConfig[GLOBALFX_DECAY] = 0.08f;
                masterfxConfig[GLOBALFX_DIFFUSION] = 1;
                break;
            default:
                break;
            }
            break;
            case 1:
                //small
                masterfxConfig[GLOBALFX_SIZE] = 0.26f;
                masterfxConfig[GLOBALFX_DECAY] = 0.1f;
                masterfxConfig[GLOBALFX_DIFFUSION] = 0.68f;
                masterfxConfig[GLOBALFX_LFOSPEED] = 0.55f;
                masterfxConfig[GLOBALFX_LFODEPTH] = 0.35f;
                masterfxConfig[GLOBALFX_NOTCHBASE] = 0.05f;
                masterfxConfig[GLOBALFX_LOOPHP] = 0.3f;
                break;
            case 2:
                //medium
                masterfxConfig[GLOBALFX_SIZE] = 0.465f;
                masterfxConfig[GLOBALFX_DECAY] = 0.18f;
                masterfxConfig[GLOBALFX_DIFFUSION] = 0.57f;
                masterfxConfig[GLOBALFX_LFOSPEED] = 0.57f;
                masterfxConfig[GLOBALFX_LFODEPTH] = 0.28f;
                masterfxConfig[GLOBALFX_NOTCHBASE] = 0.22f;
                masterfxConfig[GLOBALFX_LOOPHP] = 0.3f;
                break;
            case 3:
                //large
                masterfxConfig[GLOBALFX_SIZE] = 0.775f;
                masterfxConfig[GLOBALFX_DECAY] = 0.38f;
                masterfxConfig[GLOBALFX_DIFFUSION] = 0.56f;
                masterfxConfig[GLOBALFX_LFOSPEED] = 0.57f;
                masterfxConfig[GLOBALFX_LFODEPTH] = 0.21f;
                masterfxConfig[GLOBALFX_NOTCHBASE] = 0.05f;
                masterfxConfig[GLOBALFX_LOOPHP] = 0.3f;
                break;
            case 4:
                //xtra large
                masterfxConfig[GLOBALFX_SIZE] = 0.87f;
                masterfxConfig[GLOBALFX_DECAY] = 0.72f;
                masterfxConfig[GLOBALFX_DIFFUSION] = 0.68f;
                masterfxConfig[GLOBALFX_LFOSPEED] = 0.57f;
                masterfxConfig[GLOBALFX_LFODEPTH] = 0.21f;
                masterfxConfig[GLOBALFX_NOTCHBASE] = 0.02f;
                masterfxConfig[GLOBALFX_LOOPHP] = 0.35f;
                break;
            default:
                break;
        }

        switch (brightness)
        {
        case 0:
            masterfxConfig[GLOBALFX_DAMPING] = 0.19f;
            break;
        case 1:
            masterfxConfig[GLOBALFX_DAMPING] = 0.42f * (1 - masterfxConfig[GLOBALFX_SIZE] * 0.06f);
            break;
        case 2:
            masterfxConfig[GLOBALFX_DAMPING] = 0.8f * (1 - masterfxConfig[GLOBALFX_SIZE] * 0.15f);
            break;
        default:
            break;
        }

    }
    else
    {
        switch (presetNum)
        {
        case 15:
            //freeze
            masterfxConfig[GLOBALFX_DAMPING] = 0.96f;
            masterfxConfig[GLOBALFX_LFOSPEED] = 0.91f;
            masterfxConfig[GLOBALFX_LFODEPTH] = 0.05f;
            masterfxConfig[GLOBALFX_SIZE] = 1;
            masterfxConfig[GLOBALFX_DECAY] = 0.943f;
            masterfxConfig[GLOBALFX_DIFFUSION] = 0.96f;
            masterfxConfig[GLOBALFX_NOTCHBASE] = 0.245f;
            masterfxConfig[GLOBALFX_LOOPHP] = 0.1f;
            break;
        case 16:
            //hall
            masterfxConfig[GLOBALFX_DAMPING] = 0.57f;
            masterfxConfig[GLOBALFX_LFOSPEED] = 0.28f;
            masterfxConfig[GLOBALFX_LFODEPTH] = 0.27f;
            masterfxConfig[GLOBALFX_SIZE] = 0.72f;
            masterfxConfig[GLOBALFX_DECAY] = 0.49f;
            masterfxConfig[GLOBALFX_DIFFUSION] = 0.66f;
            masterfxConfig[GLOBALFX_NOTCHBASE] = 0.06f;
            masterfxConfig[GLOBALFX_LOOPHP] = 0.15f;
            break;
        case 17:
            //cave
            masterfxConfig[GLOBALFX_DAMPING] = 0.38f;
            masterfxConfig[GLOBALFX_LFOSPEED] = 0.37f;
            masterfxConfig[GLOBALFX_LFODEPTH] = 0.33f;
            masterfxConfig[GLOBALFX_SIZE] = 0.94f;
            masterfxConfig[GLOBALFX_DECAY] = 0.43f;
            masterfxConfig[GLOBALFX_DIFFUSION] = 0.8f;
            masterfxConfig[GLOBALFX_NOTCHBASE] = 0.11f;
            masterfxConfig[GLOBALFX_LOOPHP] = 0.29f;
            break;
        case 18:
            //apartment
            masterfxConfig[GLOBALFX_DAMPING] = 0.44f;
            masterfxConfig[GLOBALFX_LFOSPEED] = 0.33f;
            masterfxConfig[GLOBALFX_LFODEPTH] = 0.33f;
            masterfxConfig[GLOBALFX_SIZE] = 0.6f;
            masterfxConfig[GLOBALFX_DECAY] = 0.22f;
            masterfxConfig[GLOBALFX_DIFFUSION] = 0.72f;
            masterfxConfig[GLOBALFX_NOTCHBASE] = 0.15f;
            masterfxConfig[GLOBALFX_LOOPHP] = 0.34f;
            break;
        default:
            break;
        }
    }
    currentPresetNum = presetNum;
    nextPresetNum = presetNum;

    paramChanged();
}


void FxBus::paramChanged() {
    float temp;

    inputWidth         =     masterfxConfig[GLOBALFX_INPUTWIDTH];
    float filterBase = masterfxConfig[GLOBALFX_INPUTBASE];

    if (prevFilterBase != filterBase || prevInputWidth != inputWidth)
    {
        float filterB2     = filterBase * filterBase;
        float filterB     = (filterB2 * filterB2 * 0.5f);

        // input hp coefs calc :
        _in_b1 = (1 - filterB);// expf(-_2M_PI * _cutoffFreq * _1_sampleRate)
        _in_a0 = (1 + _in_b1 * _in_b1 * _in_b1) * 0.5f;
        _in_a1 = -_in_a0;

        // input lp coefs calc :
        float lpFilterBase = clamp(filterBase + inputWidth, 0, 1);
        float filterA2     = lpFilterBase * lpFilterBase;
        float filterA     = (filterA2 * filterA2 * 0.5f);

        _in_lp_b = 1 - filterA;
        _in_lp_a = 1 - _in_lp_b;
    }
    prevFilterBase = filterBase;
    prevInputWidth = inputWidth;

    float loopHp = masterfxConfig[GLOBALFX_LOOPHP];
    if (prevLoopHp != loopHp)
    {
        float filterB2     = loopHp * loopHp;
        float filterB     = (filterB2 * filterB2 * 0.5f);

        // tank hp coefs calc :
        _b1 = (1 - filterB);
        _a0 = (1 + _b1 * _b1 * _b1) * 0.5f;
        _a1 = -_a0;
    }
    prevLoopHp = loopHp;


    fxTimeLinear = masterfxConfig[GLOBALFX_PREDELAYTIME];
    if (prevFxTimeLinear != fxTimeLinear)
    {
        fxTime     = clamp(fxTimeLinear, 0.0003f, 0.9996f);
        fxTime     *= fxTime * fxTime;
        predelaySize = fxTimeLinear * predelayBufferSizeM1;
   }
    prevFxTimeLinear = fxTimeLinear;

    predelayMixLevel = masterfxConfig[GLOBALFX_PREDELAYMIX];
    predelayMixAttn = predelayMixLevel * (1 - (predelayMixLevel * predelayMixLevel * 0.1f));

    lfoSpeedLinear = masterfxConfig[GLOBALFX_LFOSPEED];
    if (prevLfoSpeedLinear != lfoSpeedLinear)
    {
        temp = lfoSpeedLinear;
        temp *= temp * temp;
        lfoSpeed = temp;
    }
    prevLfoSpeedLinear = lfoSpeedLinear;

    // ------ page 2

    sizeParam     = clamp(masterfxConfig[GLOBALFX_SIZE], 0.03f, 1);

    temp = masterfxConfig[GLOBALFX_LFODEPTH];
    temp = temp * (1 - lfoSpeedLinear * 0.5f) * (1 - sizeParam * 0.5f);
    lfoDepth = temp;

    diffusion         =     masterfxConfig[GLOBALFX_DIFFUSION];
    damping         =     masterfxConfig[GLOBALFX_DAMPING];

    decayVal         =     masterfxConfig[GLOBALFX_DECAY ];
    notchBase         =     masterfxConfig[GLOBALFX_NOTCHBASE ];
    notchSpread     =     masterfxConfig[GLOBALFX_NOTCHSPREAD];

    //------- some process

    if(damping != prevDamping) {
        // Pre-combine the two cascaded 1-pole evaluations on the same state variable:
        // y'' = a*x + b*(a*x + b*y) = (1 - b^2)*x + b^2*y
        float b = 1.0f - damping * damping;
        damp_b = b * b;
        damp_a = 1.0f - damp_b;
    }
    prevDamping = damping;

    if(prevDecayVal != decayVal) {
        decayFdbck =  fastroot(decayVal, 3) * decayMaxVal;

        float decayValSquare = decayVal * decayVal;

        headRoomMultiplier = (1 - decayValSquare * 0.5f) * 5.5f;
        sampleMultipler = headRoomMultiplier * (float) 0x7fffff;
    }
    prevDecayVal = decayVal;

    if(notchBase != prevNotchBase || notchSpread != prevNotchSpread) {
        float notchB =  notchBase * 0.25f;
        float offset = (notchSpread) * 0.125f;
        float range = 0.67f;

        f1L = clamp( fold(notchB + offset)             * range, windowMin, windowMax);
        f2L = clamp( fold(notchB - offset)             * range, windowMin, windowMax);
        f3L = clamp( fold(notchB + offset * 1.5f)     * range, windowMin, windowMax);
        f4L = clamp( fold(notchB + offset * 1.8f)     * range, windowMin, windowMax);

        coef1L = (1.0f - f1L) / (1.0f + f1L);
        coef2L = (1.0f - f2L) / (1.0f + f2L);
        coef3L = (1.0f - f3L) / (1.0f + f3L);
        coef4L = (1.0f - f4L) / (1.0f + f4L);
    }
    prevNotchBase = notchBase;
    prevNotchSpread = notchSpread;

    if(sizeParam != prevSizeParam) {
        float sizeSqrt = sqrt3(sizeParam);

        float sizeParamInpt = 0.1f + sizeSqrt * 0.9f;
        inputBuffer1ReadLen = (int)((inputBufferLen1 - 1) * sizeParamInpt);
        inputBuffer2ReadLen = (int)((inputBufferLen2 - 1) * sizeParamInpt);
        inputBuffer3ReadLen = (int)((inputBufferLen3 - 1) * sizeParamInpt);
        inputBuffer4ReadLen = (int)((inputBufferLen4 - 1) * sizeParamInpt);

        delay1ReadLen = (int)(1 + delay1BufferSizeM1 * (1 - sizeParam));
        delay2ReadLen = (int)(1 + delay2BufferSizeM1 * (1 - sizeParam));
        delay3ReadLen = (int)(1 + delay3BufferSizeM1 * (1 - sizeParam));
        delay4ReadLen = (int)(1 + delay4BufferSizeM1 * (1 - sizeParam));

        diffuserBuffer1ReadLen = -1 + diffuserBufferLen1M1 * sizeParam;
        diffuserBuffer2ReadLen = -1 + diffuserBufferLen2M1 * sizeParam;
        diffuserBuffer3ReadLen = -1 + diffuserBufferLen3M1 * sizeParam;
        diffuserBuffer4ReadLen = -1 + diffuserBufferLen4M1 * sizeParam;

        diffuserBuffer1ReadLen_b = diffuserBuffer1ReadLen * (0.1333f     * 1.5f);
        diffuserBuffer2ReadLen_b = diffuserBuffer2ReadLen * (0.2237f     * 1.5f);
        diffuserBuffer3ReadLen_b = diffuserBuffer3ReadLen * (0.18f         * 1.5f);
        diffuserBuffer4ReadLen_b = diffuserBuffer4ReadLen * (0.4237f     * 1.5f);
    }
    prevSizeParam = sizeParam;

}

/**
 * add timbre block to bus mix
 */
__attribute__((section(".itcm_text")))
void FxBus::mixAdd(float *inStereo, float send, float reverbLevel) {
    if (send > 0) {
        const float level = - panTable[(int)(send * 255)] * 0.0625f * reverbLevel;
        
        totalSent += level;

        sample = getSampleBlock();
        for (int s = 0; s < 8; s++) {
            *(sample++) += *inStereo++ * level;
            *(sample++) += *inStereo++ * level;
            *(sample++) += *inStereo++ * level;
            *(sample++) += *inStereo++ * level;
            *(sample++) += *inStereo++ * level;
            *(sample++) += *inStereo++ * level;
            *(sample++) += *inStereo++ * level;
            *(sample++) += *inStereo++ * level;
        }
    }
}

inline float FxBus::delayAllpassInterpolation(float readPos, float buffer[], int bufferLenM1, float prevVal) {
    //v[n] = VoiceL[i + 1] + (1 - frac)  * VoiceL[i] - (1 - frac)  * v[n - 1]
    int readPosInt = (int)readPos;
    float y1 = buffer[readPosInt];
    float y0 = buffer[(unlikely(readPosInt <= 0) ? readPosInt + bufferLenM1 : readPosInt - 1)];
    float x = 1.0f - (readPos - (float)readPosInt);
    return y1 + x * (y0 - prevVal);
}

inline float FxBus::delayInterpolation(float readPos, float buffer[], int bufferLenM1) {
    int readPosInt = (int)readPos;
    float y1 = buffer[readPosInt];
    float y0 = buffer[(unlikely(readPosInt <= 0) ? readPosInt + bufferLenM1 : readPosInt - 1)];
    float x = 1.0f - (readPos - (float)readPosInt);
    return y0 + x * (y1 - y0);
}

inline void FxBus::lfoProcess(float *lfo, float *lfotri, float *lfoInc) {
    *lfotri += *lfoInc * (lfoSpeed * (float)BLOCK_SIZE);
    if (unlikely(*lfotri >= 1.0f)) {
        *lfotri = 1.0f;
        *lfoInc = -*lfoInc;
    }
    if (unlikely(*lfotri <= 0.0f)) {
        *lfotri = 0.0f;
        *lfoInc = -*lfoInc;
    }
    *lfo = (*lfo * lfoLpCoef1 + *lfotri) * lfoLpCoef2;
}

/**
 * process fx on bus mix
 */
static uint16_t fxTailSilentBlocks = 400u;

__attribute__((section(".itcm_text")))
void FxBus::processBlock(int32_t *outBuff) {
    if (totalSent != 0.0f) {
        fxTailSilentBlocks = 0u;
    }
    if (fxTailSilentBlocks >= 400u || unlikely(fxPresetFadeGain <= 0.0f)) {
        fxPrevOutL = 0.0f;
        fxPrevOutR = 0.0f;
        return;
    }

    sample = getSampleBlock();

    const float oneMinusPredelayMixAttn = 1.0f - predelayMixAttn;
    const float oneMinusDiffusion = 1.0f - diffusion;

    const float diff1Base = (float)diffuserBufferLen1 - diffuserBuffer1ReadLen;
    const float diff2Base = (float)diffuserBufferLen2 - diffuserBuffer2ReadLen;
    const float diff3Base = (float)diffuserBufferLen3 - diffuserBuffer3ReadLen;
    const float diff4Base = (float)diffuserBufferLen4 - diffuserBuffer4ReadLen;

    const float diff1Mod = lfoDepth * diffuserBuffer1ReadLen_b;
    const float diff2Mod = lfoDepth * diffuserBuffer2ReadLen_b;
    const float diff3Mod = lfoDepth * diffuserBuffer3ReadLen_b;
    const float diff4Mod = lfoDepth * diffuserBuffer4ReadLen_b;

    // Update tank modulation LFOs once per 32-sample block (~1.5 kHz control rate for <2 Hz LFOs)
    lfoProcess(&lfo1, &lfo1tri, &lfo1Inc);
    lfoProcess(&lfo2, &lfo2tri, &lfo2Inc);
    lfoProcess(&lfo3, &lfo3tri, &lfo3Inc);
    lfoProcess(&lfo4, &lfo4tri, &lfo4Inc);

    timeCvControl1 = clamp(diff1Base + lfo1 * diff1Mod, -diffuserBufferLen1M1, diffuserBufferLen1M1);
    timeCvControl2 = clamp(diff2Base + lfo2 * diff2Mod, -diffuserBufferLen2M1, diffuserBufferLen2M1);
    timeCvControl3 = clamp(diff3Base + lfo3 * diff3Mod, -diffuserBufferLen3M1, diffuserBufferLen3M1);
    timeCvControl4 = clamp(diff4Base + lfo4 * diff4Mod, -diffuserBufferLen4M1, diffuserBufferLen4M1);

    const float blockOutMult = sampleMultipler * fxPresetFadeGain;
    float tailPeak = 0.0f;
    const float blockInGain = (fxPresetFadeState == 1u) ? fxPresetFadeGain : 1.0f;

    // 24 kHz half-rate Dattorro tank (16 iterations/block with 2x box-filter input & linear output upsampling)
    for (int s = 0; s < BLOCK_SIZE / 2; s++) {

        // --- audio in (average of 2 stereo pairs for 2x anti-aliasing)

        monoIn = (sample[0] + sample[1] + sample[2] + sample[3]) * (0.5f * blockInGain);


        // allpass / notch

        lowL = coef1L     * (lowL + monoIn) - bandL;
        bandL = monoIn;
        lowL2 = coef2L     * (lowL2 + lowL) - bandL2;
        bandL2 = lowL;
        lowL3 = coef3L     * (lowL3 + lowL2) - bandL3;
        bandL3 = lowL2;
        lowL4 = coef4L     * (lowL4 + lowL3) - bandL4;
        bandL4 = lowL3;

        monoIn += lowL4;

        // --- hi pass

        hp_in_x0     = monoIn;
        hp_in_y0     = _in_a0 * hp_in_x0 + _in_a1 * hp_in_x1 + _in_b1 * hp_in_y1;
        hp_in_y1     = hp_in_y0;
        hp_in_x1     = hp_in_x0;
        monoIn         = hp_in_y0;

        // --- low pass

        inLpF =  _in_lp_a * monoIn + inLpF * _in_lp_b;
        monoIn = inLpF;

        //--- pre delay

        predelayBuffer[predelayWritePos] = monoIn;

        int predelayReadIdx = moduloNeg(predelayWritePos - predelaySize, predelayBufferSize);
        preDelayOut = predelayBuffer[predelayReadIdx];
        monoIn = predelayMixAttn * preDelayOut + oneMinusPredelayMixAttn * monoIn;

        // --- input diffuser

        // ---- diffuser 1

        inputReadPos1     = moduloNeg(inputWritePos1 - inputBuffer1ReadLen, inputBufferLen1);
        float in_apSum1 = monoIn + inputBuffer1[inputReadPos1] * inputCoef1;
        diff1Out         = inputBuffer1[inputReadPos1] - in_apSum1 * inputCoef1;
        inputBuffer1[inputWritePos1] = in_apSum1;

        // ---- diffuser 2

        inputReadPos2     = moduloNeg(inputWritePos2 - inputBuffer2ReadLen, inputBufferLen2);
        float in_apSum2 = diff1Out + inputBuffer2[inputReadPos2] * inputCoef1;
        diff2Out         = inputBuffer2[inputReadPos2] - in_apSum2 * inputCoef1;
        inputBuffer2[inputWritePos2]         = in_apSum2;

        // ---- diffuser 3

        inputReadPos3     = moduloNeg(inputWritePos3 - inputBuffer3ReadLen, inputBufferLen3);
        float in_apSum3 = diff2Out + inputBuffer3[inputReadPos3] * inputCoef2;
        diff3Out         = inputBuffer3[inputReadPos3] - in_apSum3 * inputCoef2;
        inputBuffer3[inputWritePos3]         = in_apSum3;

        // ---- diffuser 4

        inputReadPos4     = moduloNeg(inputWritePos4 - inputBuffer4ReadLen, inputBufferLen4);
        float in_apSum4 = diff3Out + inputBuffer4[inputReadPos4] * inputCoef2;
        diff4Out         = inputBuffer4[inputReadPos4] - in_apSum4 * inputCoef2;
        inputBuffer4[inputWritePos4]         = in_apSum4;

        monoIn = monoIn * oneMinusDiffusion + diff4Out * diffusion;

        // ---- ap 1

        ap1In = monoIn + feedbackInL * decayFdbck;

        diffuserReadPos1 = modulo2(diffuserWritePos1 - timeCvControl1, diffuserBufferLen1);

        float inSum1     =     ap1In + int1 * diffuserCoef1;
        ap1Out             =     int1 - inSum1 * diffuserCoef1;
        diffuserBuffer1[diffuserWritePos1]         = inSum1;
        int1 = delayAllpassInterpolation(diffuserReadPos1, diffuserBuffer1, diffuserBufferLen1M1, int1);

        // ----------------------------------------------< inject in delay1
        delay1Buffer[ delay1WritePos ]         = ap1Out;
        // ----------------------------------------------> read delay1
        ap2In = delay1Buffer[ delay1ReadPos ];

        // ---------------------------------------------------- filter

        hp1_x0     = ap2In;                                        // hipass
        hp1_y0     = _a0 * hp1_x0 + _a1 * hp1_x1 + _b1 * hp1_y1;
        hp1_y1     = hp1_y0;
        hp1_x1     = hp1_x0;
        ap2In     = hp1_y0;

        tankLp1a = damp_a * ap2In + tankLp1a * damp_b;            // lowpass (pre-combined 2x)

        ap2In     = tankLp1a * decayFdbck;

        // ---- ap 2

        diffuserReadPos2 = modulo2(diffuserWritePos2 - timeCvControl2, diffuserBufferLen2);

        float inSum2     =     ap2In + int2 * diffuserCoef2;
        ap2Out             =     int2 - inSum2 * diffuserCoef2;
        diffuserBuffer2[diffuserWritePos2]         = inSum2;
        int2 = delayAllpassInterpolation(diffuserReadPos2, diffuserBuffer2, diffuserBufferLen2M1, int2);

        // ----------------------------------------------< inject in delay2
        delay2Buffer[ delay2WritePos ]         = ap2Out;
        // ----------------------------------------------> read delay2

        ap2Out = delay2Buffer[ delay2ReadPos ];

        // ---- ap 3

        ap3In = monoIn + feedbackInR * decayFdbck;

        diffuserReadPos3 = modulo2(diffuserWritePos3 - timeCvControl3, diffuserBufferLen3);

        float inSum3     =     ap3In + int3 * diffuserCoef1;
        ap3Out             =     int3 - inSum3 * diffuserCoef1;
        diffuserBuffer3[diffuserWritePos3]         = inSum3;
        int3 = delayAllpassInterpolation(diffuserReadPos3, diffuserBuffer3, diffuserBufferLen3M1, int3);

        // ----------------------------------------------< inject in delay3
        delay3Buffer[ delay3WritePos ]         = ap3Out;
        // ----------------------------------------------> read delay3
        ap4In = delay3Buffer[ delay3ReadPos ];

        // ---------------------------------------------------- filter

        hp2_x0     = ap4In;                                        // hipass
        hp2_y0     = _a0 * hp2_x0 + _a1 * hp2_x1 + _b1 * hp2_y1;
        hp2_y1     = hp2_y0;
        hp2_x1     = hp2_x0;
        ap4In     = hp2_y0;

        tankLp2a = damp_a * ap4In + tankLp2a * damp_b;            // lowpass (pre-combined 2x)

        ap4In = tankLp2a * decayFdbck;                // decay

        // ---- ap 4

        diffuserReadPos4 = modulo2(diffuserWritePos4 - timeCvControl4, diffuserBufferLen4);

        float inSum4     =     ap4In + int4 * diffuserCoef2;
        ap4Out             =     int4 - inSum4 * diffuserCoef2;
        diffuserBuffer4[diffuserWritePos4]         = inSum4;
        int4 = delayAllpassInterpolation(diffuserReadPos4, diffuserBuffer4, diffuserBufferLen4M1, int4);

        // ----------------------------------------------< inject in delay4
        delay4Buffer[ delay4WritePos ]         = ap4Out;
        // ----------------------------------------------> read delay4
        ap4Out = delay4Buffer[ delay4ReadPos ];

        // ================================================  mix out

        feedbackInL = ap4Out;
        feedbackInR = ap2Out;

        outL = ap1Out;
        outL += delay1Buffer[         modulo(_kLeftTaps[0] + delay1WritePos,         delay1BufferSize)        ];
        outL += delay1Buffer[         modulo(_kLeftTaps[1] + delay1WritePos,         delay1BufferSize)        ];
        outL -= diffuserBuffer2[     modulo(_kLeftTaps[2] + diffuserWritePos2,     diffuserBufferLen2)        ];
        outL += delay2Buffer[         modulo(_kLeftTaps[3] + delay2WritePos,         delay2BufferSize)        ];
        outL -= delay3Buffer[         modulo(_kLeftTaps[4] + delay3WritePos,         delay3BufferSize)        ];
        outL -= diffuserBuffer4[     modulo(_kLeftTaps[5] + diffuserWritePos4,     diffuserBufferLen4)        ];
        outL -= delay4Buffer[         modulo(_kLeftTaps[6] + delay4WritePos,         delay4BufferSize)        ];

        outR = ap3Out;
        outR += delay3Buffer[         modulo(_kRightTaps[0] + delay3WritePos,     delay3BufferSize)         ];
        outR += delay3Buffer[         modulo(_kRightTaps[1] + delay3WritePos,     delay3BufferSize)         ];
        outR -= diffuserBuffer4[     modulo(_kRightTaps[2] + diffuserWritePos4,     diffuserBufferLen4)     ];
        outR += delay4Buffer[         modulo(_kRightTaps[3] + delay4WritePos,     delay4BufferSize)         ];
        outR -= delay1Buffer[         modulo(_kRightTaps[4] + delay1WritePos,     delay1BufferSize)         ];
        outR -= diffuserBuffer2[     modulo(_kRightTaps[5] + diffuserWritePos2,     diffuserBufferLen2)     ];
        outR -= delay2Buffer[         modulo(_kRightTaps[6] + delay2WritePos,     delay2BufferSize)         ];

        float midL = 0.5f * (fxPrevOutL + outL);
        float midR = 0.5f * (fxPrevOutR + outR);
        fxPrevOutL = outL;
        fxPrevOutR = outR;
        float absSum = fabsf(outL) + fabsf(outR);
        if (absSum > tailPeak) tailPeak = absSum;

        *(outBuff++) += (int32_t) ( midL * blockOutMult);
        *(outBuff++) += (int32_t) ( midR * blockOutMult);
        *(outBuff++) += (int32_t) ( outL * blockOutMult);
        *(outBuff++) += (int32_t) ( outR * blockOutMult);

        // ================================================ index increment

        sample += 4;

        inputWritePos1        = modulo(inputWritePos1 + 1 , inputBufferLen1);
        inputWritePos2        = modulo(inputWritePos2 + 1 , inputBufferLen2);
        inputWritePos3        = modulo(inputWritePos3 + 1 , inputBufferLen3);
        inputWritePos4        = modulo(inputWritePos4 + 1 , inputBufferLen4);

        predelayWritePos    = modulo(predelayWritePos + 1 , predelayBufferSize);

        diffuserWritePos1    = modulo(diffuserWritePos1 + 1 , diffuserBufferLen1);
        diffuserWritePos2    = modulo(diffuserWritePos2 + 1 , diffuserBufferLen2);
        diffuserWritePos3    = modulo(diffuserWritePos3 + 1 , diffuserBufferLen3);
        diffuserWritePos4    = modulo(diffuserWritePos4 + 1 , diffuserBufferLen4);

        delay1WritePos        = modulo(delay1WritePos + 1 , delay1BufferSize);
        delay2WritePos        = modulo(delay2WritePos + 1 , delay2BufferSize);
        delay3WritePos        = modulo(delay3WritePos + 1 , delay3BufferSize);
        delay4WritePos        = modulo(delay4WritePos + 1 , delay4BufferSize);

        delay1ReadPos         = modulo(delay1WritePos + delay1ReadLen, delay1BufferSize);
        delay2ReadPos         = modulo(delay2WritePos + delay2ReadLen, delay2BufferSize);
        delay3ReadPos         = modulo(delay3WritePos + delay3ReadLen, delay3BufferSize);
        delay4ReadPos         = modulo(delay4WritePos + delay4ReadLen, delay4BufferSize);
    }

    if (totalSent == 0.0f && tailPeak < 0.0001f) {
        if (fxTailSilentBlocks < 400u) {
            ++fxTailSilentBlocks;
        }
    } else {
        fxTailSilentBlocks = 0u;
    }
}

static inline float fastInvSqrt(float u) {
    union { float f; uint32_t i; } conv = { u };
    conv.i = 0x5f3759dfu - (conv.i >> 1);
    float y = conv.f;
    return y * (1.5f - 0.5f * u * y * y);
}

static inline float hwSqrtf(float x) {
#if defined(__ARM_FP)
    float res;
    __asm__ ("vsqrt.f32 %0, %1" : "=t"(res) : "t"(x));
    return res;
#else
    return sqrtf(x);
#endif
}

static float satAdaaState[NUMBER_OF_TIMBRES][2][2] __attribute__((section(".ram_d1")));
static uint8_t satLastMode[NUMBER_OF_TIMBRES] __attribute__((section(".ram_d1")));

void FxBus::applyWarmSaturation(float *samples, int mode, int timbre) {
    // Note on gain-staging:
    // PreenFM3 voices are attenuated by x0.2 (voicesToTimbre) to prevent polyphonic clipping.
    // To reach the actual non-linear sweet-spot, we scale up into the saturation curve,
    // then scale back down to the timbre bus nominal level (~0.18-0.20 max).
    if (timbre < 0 || timbre >= NUMBER_OF_TIMBRES) {
        timbre = 0;
    }
    const float *end = samples + (BLOCK_SIZE * 2);
    if (mode != SATURATION_WARM && mode != SATURATION_FUZZ) {
        satLastMode[timbre] = (uint8_t) mode;
    }
    switch (mode) {
        case SATURATION_PUNCH: {
            // Punch / VCA Transistor model (Distressor / 1176 style):
            // Preserves high-crest transient impact (wide headroom) + punchy asymmetric bite on body
            while (samples < end) {
                float x_in = 3.6f * *samples;
                float x_d = x_in + 0.12f * x_in * fabsf(x_in);
                *samples++ = 0.25f * x_d * fastInvSqrt(1.0f + 0.28f * x_d * x_d);
            }
            break;
        }
        case SATURATION_TUBE: {
            // Triode valve model: branchless dynamic asymmetric triode curve
            // Transparent on soft touches (preserving HF sparkle), rich H2 bloom and warm headroom on hard hits
            while (samples < end) {
                float x_in = 3.8f * *samples;
                float x2 = x_in * x_in;
                float x_d = x_in + 0.05f * x2 + 0.11f * x_in * fabsf(x_in);
                *samples++ = 0.28f * x_d * fastInvSqrt(1.0f + 0.38f * x_d * x_d);
            }
            break;
        }
        case SATURATION_WARM: {
            // Analog console bus glue with trapezoidal 2-tap smoothing via fastInvSqrt (0 vsqrt, 0 vdiv)
            const float k = 0.15f;
            float *stL = satAdaaState[timbre][0];
            float *stR = satAdaaState[timbre][1];
            if (satLastMode[timbre] != SATURATION_WARM) {
                float uL = 2.2f * samples[0];
                float uR = 2.2f * samples[1];
                stL[0] = uL * fastInvSqrt(1.0f + k * uL * uL);
                stR[0] = uR * fastInvSqrt(1.0f + k * uR * uR);
                satLastMode[timbre] = SATURATION_WARM;
            }
            float yPrevL = stL[0];
            float yPrevR = stR[0];
            while (samples < end) {
                float uL = 2.2f * samples[0];
                float yL = uL * fastInvSqrt(1.0f + k * uL * uL);
                samples[0] = 0.225f * (yL + yPrevL);
                yPrevL = yL;

                float uR = 2.2f * samples[1];
                float yR = uR * fastInvSqrt(1.0f + k * uR * uR);
                samples[1] = 0.225f * (yR + yPrevR);
                yPrevR = yR;

                samples += 2;
            }
            stL[0] = yPrevL;
            stR[0] = yPrevR;
            break;
        }
        case SATURATION_DRIVE: {
            // Transparent 2nd-Stage Safety Peak Limiter:
            // Bit-transparent below 0.72 (-2.85 dBFS, 0% THD on normal polyphonic chords);
            // smooth C1 asymptotic ceiling at 0.95 (-0.45 dBFS) to catch only genuine over-peaks.
            const float thresh = 0.72f;
            const float margin = 0.23f;
            while (samples < end) {
                float x = *samples;
                float ax = fabsf(x);
                if (unlikely(ax > thresh)) {
                    float diff = ax - thresh;
                    float y = thresh + margin * (diff / (margin + diff));
                    x = (x > 0.0f) ? y : -y;
                }
                *samples++ = x;
            }
            break;
        }
        case SATURATION_FUZZ: {
            // Parallel Studio Fuzz / Pentode Grit with trapezoidal 2-tap smoothing via fastInvSqrt (0 vsqrt, 0 vdiv)
            const float bias = 0.22f;
            const float dc = 0.21486f;
            float *stL = satAdaaState[timbre][0];
            float *stR = satAdaaState[timbre][1];
            if (satLastMode[timbre] != SATURATION_FUZZ) {
                float uL = 7.5f * samples[0] + bias;
                float uR = 7.5f * samples[1] + bias;
                stL[0] = samples[0]; stL[1] = uL * fastInvSqrt(1.0f + uL * uL);
                stR[0] = samples[1]; stR[1] = uR * fastInvSqrt(1.0f + uR * uR);
                satLastMode[timbre] = SATURATION_FUZZ;
            }
            float sPrevL = stL[0], yPrevL = stL[1];
            float sPrevR = stR[0], yPrevR = stR[1];
            while (samples < end) {
                float sL = samples[0];
                float uL = 7.5f * sL + bias;
                float yL = uL * fastInvSqrt(1.0f + uL * uL);
                float wetL = 0.5f * (yL + yPrevL) - dc;
                float dryL = 0.5f * (sL + sPrevL);
                sPrevL = sL; yPrevL = yL;
                samples[0] = 0.45f * dryL + 0.11f * wetL;

                float sR = samples[1];
                float uR = 7.5f * sR + bias;
                float yR = uR * fastInvSqrt(1.0f + uR * uR);
                float wetR = 0.5f * (yR + yPrevR) - dc;
                float dryR = 0.5f * (sR + sPrevR);
                sPrevR = sR; yPrevR = yR;
                samples[1] = 0.45f * dryR + 0.11f * wetR;

                samples += 2;
            }
            stL[0] = sPrevL; stL[1] = yPrevL;
            stR[0] = sPrevR; stR[1] = yPrevR;
            break;
        }
        case SATURATION_OVERDRIVE: {
            // Dynamic Preamp / Tape Overdrive (Neve / Studer style):
            // Zero-centered H2 + H3 harmonic drive (no DC shift on attacks) + C-infinity ceiling + 12% transient blend.
            while (samples < end) {
                float s = *samples;
                float x_in = 4.8f * s;
                float x2 = x_in * x_in;
                float x_d = x_in + 0.08f * x2 + 0.18f * x_in * fabsf(x_in);
                float wet = x_d * fastInvSqrt(1.0f + 0.55f * x_d * x_d);
                *samples++ = 0.12f * s + 0.21f * wet;
            }
            break;
        }
        default:
            satLastMode[timbre] = (uint8_t) mode;
            break;
    }
}

#if defined(__GNUC__) && !defined(DEBUG)
#pragma GCC pop_options
#endif
