/* SPDX-License-Identifier: LGPL-2.1-only (as the Codec 2 files it serves) */
/* RadioFoundry: float approximations for the decoder's hot loops (RFOUNDRY_CODEC2, README.RadioFoundry).
   On the Cortex-M4, newlib's powf, sinf, cosf and atan2f made a 3200 decode take about as long as an encode:
   the LPC post filter's 256 powf a sub-frame and the phase synthesis' five per harmonic. Errors: powf about
   1e-4 relative, sin and cos about 2e-6, atan2 about 1e-5 rad; the decoded speech differs by under -80 dB. */
#ifndef RF_FASTMATH_H
#define RF_FASTMATH_H
#include <math.h>
#include <stdint.h>

/* x^y for x > 0, by log2 and exp2 on the float's bits */
static inline float rf_powf(float x, float y) {
  union { float f; int32_t i; } u = {x};
  if (!(x > 0.0f)) return x == 0.0f ? 0.0f : powf(x, y);
  int32_t e = ((u.i >> 23) & 0xFF) - 127;
  u.i = (u.i & 0x007FFFFF) | 0x3F800000; /* the mantissa, in [1, 2) */
  float m = u.f, t = (m - 1.0f) / (m + 1.0f), t2 = t * t;
  float l = (float)e + t * (2.8853901f + t2 * (0.9617967f + t2 * (0.5770780f + t2 * 0.4121983f)));
  float v = l * y;
  if (v < -126.0f) return 0.0f;
  if (v > 127.0f) return powf(x, y);
  float fl = floorf(v), r = v - fl;
  float p = 1.0f + r * (0.6931472f + r * (0.2402265f + r * (0.0555041f + r * (0.0096181f + r * 0.0013334f))));
  u.f = p;
  u.i += (int32_t)fl << 23;
  return u.f;
}

/* sin and cos of any angle: reduced to [-pi/4, pi/4] by quarter turns, then their Taylor polynomials */
static inline void rf_sincosf(float x, float *s, float *c) {
  float q = floorf(x * 0.63661977f + 0.5f); /* quarter turns, 2/pi */
  float r = (x - q * 1.5707964f) + q * 4.3711388e-8f; /* pi/2 in two parts */
  float r2 = r * r;
  float sr = r * (1.0f + r2 * (-1.6666667e-1f + r2 * (8.3333333e-3f + r2 * (-1.9841270e-4f + r2 * 2.7557319e-6f))));
  float cr = 1.0f + r2 * (-0.5f + r2 * (4.1666667e-2f + r2 * (-1.3888889e-3f + r2 * (2.4801587e-5f - r2 * 2.7557319e-7f))));
  switch ((int32_t)q & 3) {
    case 0: *s = sr; *c = cr; break;
    case 1: *s = cr; *c = -sr; break;
    case 2: *s = -sr; *c = -cr; break;
    default: *s = -cr; *c = sr; break;
  }
}

/* atan2: the octant, then atan on [0, 1] by a minimax polynomial in t^2 */
static inline float rf_atan2f(float y, float x) {
  float ax = fabsf(x), ay = fabsf(y), mx = ax > ay ? ax : ay, mn = ax > ay ? ay : ax;
  if (mx == 0.0f) return 0.0f;
  float t = mn / mx, t2 = t * t;
  float a = t * (0.99997726f + t2 * (-0.33262347f + t2 * (0.19354346f + t2 * (-0.11643287f + t2 * (0.05265332f - t2 * 0.01172120f)))));
  if (ay > ax) a = 1.5707964f - a;
  if (x < 0.0f) a = 3.1415927f - a;
  return y < 0.0f ? -a : a;
}
#endif
