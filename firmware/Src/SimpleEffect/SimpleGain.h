/*
 *	Gain Functions (header)
 *
 *  File		: SimpleGain.h
 *	Library		: SimpleSource
 *  Version		: 1.12
 *  Class		: 
 *
 *	� 2006, ChunkWare Music Software, OPEN-SOURCE
 *
 *	Permission is hereby granted, free of charge, to any person obtaining a
 *	copy of this software and associated documentation files (the "Software"),
 *	to deal in the Software without restriction, including without limitation
 *	the rights to use, copy, modify, merge, publish, distribute, sublicense,
 *	and/or sell copies of the Software, and to permit persons to whom the
 *	Software is furnished to do so, subject to the following conditions:
 *
 *	The above copyright notice and this permission notice shall be included in
 *	all copies or substantial portions of the Software.
 *
 *	THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 *	IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 *	FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
 *	THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 *	LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
 *	FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
 *	DEALINGS IN THE SOFTWARE.
 */


#ifndef __SIMPLE_GAIN_H__
#define __SIMPLE_GAIN_H__

#include <stdint.h>
#include "SimpleHeader.h"		// common header

namespace chunkware_simple
{
	//-------------------------------------------------------------
	// gain functions
	//-------------------------------------------------------------

	// linear -> dB conversion
	// linear -> dB conversion (fast IEEE-754 log2 polynomial, <0.003 dB error, zero libm logf)
	static INLINE float lin2dB( float lin ) {
		union { float f; uint32_t u; } v = { lin };
		int exp = (int)((v.u >> 23) & 0xFFu) - 127;
		v.u = (v.u & 0x007FFFFFu) | 0x3F800000u;
		float m = v.f - 1.0f;
		float log2m = m * (1.4425449f + m * (-0.7181452f + m * (0.4575491f - 0.1819488f * m)));
		return ((float)exp + log2m) * 6.020599913f;
	}

	// dB -> linear conversion (fast IEEE-754 exp2 polynomial, <0.001 dB error, zero libm expf)
	static INLINE float dB2lin( float dB ) {
		float x = dB * 0.1660964047f;
		if (x < -16.0f) return 0.0f;
		if (x > 16.0f)  x = 16.0f;
		float xi = floorf(x);
		float f = x - xi;
		float p = 1.0f + f * (0.6931472f + f * (0.2402265f + f * 0.0666263f));
		union { float fl; uint32_t u; } v;
		v.u = (uint32_t)((int32_t)xi + 127) << 23;
		return p * v.fl;
	}

}	// end namespace chunkware_simple

#endif	// end __SIMPLE_GAIN_H__
