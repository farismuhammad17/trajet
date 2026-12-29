// Copyright (c) 2026 Faris Muhammad
// SPDX-License-Identifier: MIT

#ifndef PARSE_H
#define PARSE_H

#ifndef _GNU_SOURCE
    #define _GNU_SOURCE
#endif

#include <locale.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef __APPLE__
    #include <xlocale.h>
#endif

// strtod_l on POSIX, _strtod_l on Windows
#ifdef _WIN32
    typedef _locale_t tj_locale_t;
    #define TJ_C_LOCALE()                   _create_locale(LC_ALL, "C")
    #define TJ_STRTOD_L(text, end, locale)  _strtod_l(text, end, locale)
#else
    typedef locale_t tj_locale_t;
    #define TJ_C_LOCALE()                   newlocale(LC_ALL_MASK, "C", (locale_t) 0)
    #define TJ_STRTOD_L(text, end, locale)  strtod_l(text, end, locale)
#endif

#define likely(x)       __builtin_expect(!!(x), 1)
#define unlikely(x)     __builtin_expect(!!(x), 0)
#define RARE_FUNC       __attribute__((cold, noinline))
#define ALWAYS_INLINE   inline __attribute__((always_inline))

// clang on Windows has the GNU extensions but no __GNUC__
#if (defined(__GNUC__) || defined(__clang__)) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    #define TJ_HAVE_SWAR    1
#else
    #define TJ_HAVE_SWAR    0
#endif

#if TJ_HAVE_SWAR && defined(__SSE2__)
    #include <emmintrin.h>
#elif TJ_HAVE_SWAR && defined(__ARM_NEON) && defined(__aarch64__)
    #include <arm_neon.h>
#endif

#define MAX_DIGITS      19              // Significant digits a uint64_t always holds
#define MAX_EXACT       (1ULL << 53)    // Largest mantissa a double holds exactly
#define MAX_POW10       22              // Largest power of ten a double holds exactly

static const double pow10_exact[MAX_POW10 + 1] = {
    1e0,  1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,  1e8,  1e9,  1e10, 1e11,
    1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22,
};

// "C" locale, so '.' is the decimal point whatever the process locale
static tj_locale_t c_locale;

__attribute__((constructor)) static void init_c_locale(void) {
    c_locale = TJ_C_LOCALE();
}

static const uint64_t pow10_u64[9] = {
    1, 10, 100, 1000, 10000, 100000, 1000000, 10000000, 100000000,
};

static inline int is_digit(char c) {
    return (unsigned char) (c - '0') < 10;
}

/* Space, tab, CR or newline: what ends a token in a row */
static inline int is_sep(char c) {
    unsigned char u = (unsigned char) c;
    return u <= ' ' && ((0x100002600ULL >> u) & 1);
}

/* An open token's end: its first separator, or stop */
static inline const char* find_end(const char* token, const char* stop) {
    while (token < stop && !is_sep(*token)) token++;
    return token;
}

/* Whether p is past the last byte of the token */
static inline int at_end(const char* p, const char* stop, int open) {
    return p == stop || (open && is_sep(*p));
}

#if TJ_HAVE_SWAR

#define ZEROS       0x3030303030303030ULL       // "00000000": x ^ ZEROS makes digits 0..9

/* The top bit of every byte of t that is over 9 */
static ALWAYS_INLINE uint64_t not_digits(uint64_t t) {
    return (((t & 0x7F7F7F7F7F7F7F7FULL) + 0x7676767676767676ULL) | t) & 0x8080808080808080ULL;
}

/* The number whose 8 digits are the bytes of d, first digit lowest: pairs, fours, all eight */
static ALWAYS_INLINE uint64_t eight_digits(uint64_t d) {
    d = d * 10 + (d >> 8);
    d = (((d & 0x000000FF000000FFULL) * (100 + (1000000ULL << 32)))
       + (((d >> 16) & 0x000000FF000000FFULL) * (1 + (10000ULL << 32)))) >> 32;
    return (uint32_t) d;
}

/* Digits at the start of the 8 bytes at p, at most max, and their value. Reads all 8 bytes. */
static inline int digit_run(const char* p, int64_t max, uint64_t* value) {
    uint64_t x;
    memcpy(&x, p, 8);

    uint64_t t     = x ^ ZEROS;
    uint64_t flags = not_digits(t);

    int run = flags ? __builtin_ctzll(flags) / 8 : 8;
    if (run > max) run = (int) max;
    if (run == 0) return 0;

    *value = eight_digits(t << (8 * (8 - run)));
    return run;
}

#endif

/* Digits into mantissa, 8 at a time where 8 are readable; -1 past MAX_DIGITS */
static inline int64_t read_digits(const char** pp, const char* token_end, const char* limit,
                                  uint64_t* mantissa, int* digits) {
    (void) limit;   // Unused without SWAR
    const char* p     = *pp;
    const char* first = p;
    uint64_t m = *mantissa;
    int d = *digits;

    while (p < token_end) {
#if TJ_HAVE_SWAR
        if ((m != 0 || *p != '0') && limit - p >= 8) {
            uint64_t chunk;
            int run = digit_run(p, token_end - p, &chunk);
            if (run == 0) break;
            if (unlikely(d + run > MAX_DIGITS)) return -1;

            m = m * pow10_u64[run] + chunk;
            d += run;
            p += run;
            if (run < 8) break;
            continue;
        }
#endif
        if (!is_digit(*p)) break;
        if (m != 0 || *p != '0') {
            if (unlikely(d == MAX_DIGITS)) return -1;
            m = m * 10 + (uint64_t) (*p - '0');
            d++;
        }
        p++;
    }

    *pp       = p;
    *mantissa = m;
    *digits   = d;
    return p - first;
}

/* strtod_l in the C locale; the token is copied only for its NUL */
static RARE_FUNC int parse_f64_slow(const char* token, const char* token_end, double* value) {
    char small[64];
    size_t n = (size_t) (token_end - token);
    if (n == 0) return 0;

    char* buf = n < sizeof(small) ? small : malloc(n + 1);
    if (!buf) return 0;

    memcpy(buf, token, n);
    buf[n] = 0;

    char* stop;
    *value = c_locale ? TJ_STRTOD_L(buf, &stop, c_locale) : strtod(buf, &stop);
    int ok = (stop == buf + n);

    if (buf != small) free(buf);
    return ok;
}

/* parse_f64_slow, finding an open token's end first */
static RARE_FUNC int parse_f64_rare(const char* token, const char* stop, int open,
                                    double* value) {
    return parse_f64_slow(token, open ? find_end(token, stop) : stop, value);
}

#if defined(__SIZEOF_INT128__)

#define TJ_HAVE_EISEL_LEMIRE    1

#include "pow5.h"

typedef unsigned __int128 u128_t;

// Lets tests/fuzz_parse.c count decisions
#ifndef TJ_EISEL_LEMIRE_SEEN
    #define TJ_EISEL_LEMIRE_SEEN(decided)
#endif

/*
Eisel-Lemire, as in fast_float: the double nearest w * 10^q, from w times a 128-bit 5^q
(pow5.h). Gives up (0) wherever the original paper's check would, and strtod takes over.
*/
static inline int eisel_lemire(uint64_t w, int64_t q, int negative, double* value) {
    uint64_t sign = (uint64_t) negative << 63;
    uint64_t bits;

    if (q < POW5_SMALLEST) {
        // Below 10^-343: under half the smallest subnormal even for w = 10^19 - 1
        bits = sign;
        memcpy(value, &bits, sizeof(bits));
        return 1;
    }
    if (q > POW5_LARGEST) {
        bits = sign | 0x7FF0000000000000ULL;    // At least 10^309: past the largest double
        memcpy(value, &bits, sizeof(bits));
        return 1;
    }

    int lz = __builtin_clzll(w);
    w <<= lz;

    // Top 55 bits of the product, and whether the bits below could carry into them
    const uint64_t* power = &pow5_128[2 * (q - POW5_SMALLEST)];
    const uint64_t precision_mask = 0xFFFFFFFFFFFFFFFFULL >> 55;
    u128_t first = (u128_t) w * power[0];
    uint64_t high = (uint64_t) (first >> 64);
    uint64_t low  = (uint64_t) first;
    if ((high & precision_mask) == precision_mask) {
        uint64_t second_high = (uint64_t) (((u128_t) w * power[1]) >> 64);
        low += second_high;
        if (second_high > low) high++;
    }
    if (unlikely(low == 0xFFFFFFFFFFFFFFFFULL && (q < -27 || q > 55))) {
        TJ_EISEL_LEMIRE_SEEN(0);
        return 0;
    }
    TJ_EISEL_LEMIRE_SEEN(1);

    int upperbit = (int) (high >> 63);
    int shift = upperbit + 64 - 52 - 3;
    uint64_t mantissa = high >> shift;
    int32_t power2 = (int32_t) (((((152170 + 65536) * (int32_t) q) >> 16) + 63) + upperbit - lz
                                + 1023);

    if (power2 <= 0) {
        if (-power2 + 1 >= 64) {
            bits = sign;
            memcpy(value, &bits, sizeof(bits));
            return 1;
        }
        mantissa >>= -power2 + 1;
        mantissa += mantissa & 1;
        mantissa >>= 1;
        // Rounding up can make it the smallest normal
        power2 = mantissa < (1ULL << 52) ? 0 : 1;
        bits = sign | mantissa | ((uint64_t) power2 << 52);
        memcpy(value, &bits, sizeof(bits));
        return 1;
    }

    // Exactly halfway: round to even
    if (low <= 1 && q >= -4 && q <= 23 && (mantissa & 3) == 1 && (mantissa << shift) == high) {
        mantissa &= ~1ULL;
    }

    mantissa += mantissa & 1;
    mantissa >>= 1;
    if (mantissa >= (2ULL << 52)) {
        mantissa = 1ULL << 52;
        power2++;
    }
    mantissa &= ~(1ULL << 52);
    if (power2 >= 0x7FF) {
        power2 = 0x7FF;
        mantissa = 0;
    }

    bits = sign | mantissa | ((uint64_t) power2 << 52);
    memcpy(value, &bits, sizeof(bits));
    return 1;
}

#else
    #define TJ_HAVE_EISEL_LEMIRE    0
#endif

/*
Parses the float token whole, bit for bit as strtod in the C locale, or fails. Clinger for
at most 19 digits that fit 2^53 with 10^22 at most (one exact multiply or divide), then
Eisel-Lemire for other short mantissas, then strtod.

Closed, stop is the token's end. Open, the token ends at its first separator and stop is
how far bytes may be read; nothing is read past the separator but the 8-byte digit chunks.
*/
static ALWAYS_INLINE int parse_f64_to(const char* token, const char* stop, int open,
                                      double* value) {
    const char* p = token;
    int negative = 0;
    if (p < stop && (*p == '-' || *p == '+')) {
        negative = (*p == '-');
        p++;
    }

    uint64_t mantissa = 0;
    int digits = 0;

    int64_t whole = read_digits(&p, stop, stop, &mantissa, &digits);
    if (unlikely(whole < 0)) return parse_f64_rare(token, stop, open, value);

    int64_t fraction = 0;
    if (p < stop && *p == '.') {
        p++;
        fraction = read_digits(&p, stop, stop, &mantissa, &digits);
        if (unlikely(fraction < 0)) return parse_f64_rare(token, stop, open, value);
    }
    if (unlikely(whole + fraction == 0)) return parse_f64_rare(token, stop, open, value);

    int64_t exponent = -fraction;
    if (p < stop && (*p == 'e' || *p == 'E')) {
        p++;
        int exp_negative = 0;
        if (p < stop && (*p == '-' || *p == '+')) {
            exp_negative = (*p == '-');
            p++;
        }
        if (unlikely(p == stop || !is_digit(*p))) {
            return parse_f64_rare(token, stop, open, value);
        }

        int64_t e = 0;
        for (; p < stop && is_digit(*p); p++) {
            if (e < 100000) e = e * 10 + (*p - '0');
        }
        exponent += exp_negative ? -e : e;
    }
    if (unlikely(!at_end(p, stop, open))) return parse_f64_rare(token, stop, open, value);

    if (mantissa == 0) {
        *value = negative ? -0.0 : 0.0;
        return 1;
    }
    if (unlikely(mantissa > MAX_EXACT || exponent < -MAX_POW10 || exponent > MAX_POW10)) {
#if TJ_HAVE_EISEL_LEMIRE
        if (eisel_lemire(mantissa, exponent, negative, value)) return 1;
#endif
        return parse_f64_rare(token, stop, open, value);
    }

    double v = (double) mantissa;
    v = exponent < 0 ? v / pow10_exact[-exponent] : v * pow10_exact[exponent];
    *value = negative ? -v : v;
    return 1;
}

#if TJ_HAVE_SWAR

#define SHORT_ROOM      40      // Bytes the short parsers may read from a token's start

/*
The numbers dumps are full of: up to 7 digits, then maybe a point and up to 16 more, then
maybe an exponent, as in -0.839798 or 1.5e-05. The point is slid out of the first 8 bytes, so
the digits on both sides of it are converted as one number. The value comes from the same
steps as parse_f64_to, so the same bits. 0 for anything else, good or bad, which
parse_f64_to decides.
*/
static ALWAYS_INLINE int short_f64(const char* token, double* value) {
    int negative = (*token == '-');
    const char* p = token + negative;

    uint64_t x;
    memcpy(&x, p, 8);
    uint64_t t     = x ^ ZEROS;
    uint64_t flags = not_digits(t);
    if (unlikely(!flags)) return 0;

    int whole = __builtin_ctzll(flags) >> 3;
    if (unlikely(whole == 0)) return 0;

    uint64_t mantissa, part;
    int fraction = 0;
    if (p[whole] == '.') {
        uint64_t rest   = flags & (flags - 1);
        uint64_t below  = ((flags & (0 - flags)) >> 7) - 1;
        uint64_t digits = (t & below) | ((t >> 8) & ~below);    // The point slid out

        if (rest) {     // Ends in these 8 bytes: all its digits converted as one number
            int end = __builtin_ctzll(rest) >> 3;
            fraction = end - whole - 1;
            mantissa = eight_digits(digits << (8 * (9 - end)));
            p += end;
            if (likely(is_sep(*p) && fraction > 0)) {
                double v = (double) (int64_t) mantissa / pow10_exact[fraction];
                *value = negative ? -v : v;
                return 1;
            }
        } else {        // Goes on at p + 8, known before the point is found
            fraction = 7 - whole;
            mantissa = eight_digits(digits << 8);
            p += 8;
            int more = digit_run(p, 8, &part);
            if (more > 0) {
                mantissa = mantissa * pow10_u64[more] + part;
                fraction += more;
                p += more;
            }
            if (likely(is_sep(*p) && fraction > 0)) {   // At most 15 digits: always exact
                double v = (double) (int64_t) mantissa / pow10_exact[fraction];
                *value = negative ? -v : v;
                return 1;
            }
            if (more == 8) {
                more = digit_run(p, 8, &part);
                if (more > 0) {
                    if (unlikely(whole + fraction + more > MAX_DIGITS)) return 0;
                    mantissa = mantissa * pow10_u64[more] + part;
                    fraction += more;
                    p += more;
                }
            }
        }
        if (unlikely(fraction == 0)) return 0;
    } else {
        mantissa = eight_digits(t << (8 * (8 - whole)));
        p += whole;
    }

    int exponent = -fraction;
    if (*p == 'e') {
        int down = (p[1] == '-');
        p += 1 + (down || p[1] == '+');
        int run = digit_run(p, 8, &part);
        if (unlikely(run == 0 || run > 3)) return 0;
        exponent += down ? -(int) part : (int) part;
        p += run;
    }
    if (unlikely(!is_sep(*p))) return 0;

    double v = (double) (int64_t) mantissa;
    if (unlikely(mantissa > MAX_EXACT || exponent < -MAX_POW10 || exponent > MAX_POW10)) {
#if TJ_HAVE_EISEL_LEMIRE
        if (mantissa != 0) return eisel_lemire(mantissa, exponent, negative, value);
#else
        return 0;
#endif
    } else {
        v = exponent <= 0 ? v / pow10_exact[-exponent] : v * pow10_exact[exponent];
    }
    *value = negative ? -v : v;
    return 1;
}

/* Up to 8 digits, maybe after a minus; 0 for anything else, which parse_i64_to decides */
static ALWAYS_INLINE int short_i64(const char* token, int64_t* value) {
    int negative = (*token == '-');
    uint64_t v;
    int run = digit_run(token + negative, 8, &v);
    if (unlikely(run == 0 || !is_sep(token[negative + run]))) return 0;

    *value = negative ? -(int64_t) v : (int64_t) v;
    return 1;
}

#endif

#if TJ_HAVE_SWAR && (defined(__SSE2__) || (defined(__ARM_NEON) && defined(__aarch64__)))
    #define TJ_HAVE_PAIRS   1
#else
    #define TJ_HAVE_PAIRS   0
#endif

#if TJ_HAVE_PAIRS

/*
Parsers for a token whose end is known, as the next token's start gives it away. They look for
no end, only check that every character is one a number has. 0 for anything they do not take,
good or bad, which parse_f64_open decides. Values are one division, or multiplication, of exact
doubles, or Eisel-Lemire: the same bits as parse_f64_to. They may read 36 bytes before the end.
*/

typedef uint8_t  pair8_t  __attribute__((vector_size(16)));
typedef uint16_t pair16_t __attribute__((vector_size(16)));
typedef uint32_t pair32_t __attribute__((vector_size(16)));
typedef uint64_t pair64_t __attribute__((vector_size(16)));
typedef double   pairf_t  __attribute__((vector_size(16)));

/* Four numbers of 8 digits each, first digit lowest: pairs of digits, fours, all eight */
static ALWAYS_INLINE pair32_t four_numbers(pair64_t a, pair64_t b) {
#if defined(__SSE2__)
    pair16_t x = (pair16_t) a, y = (pair16_t) b;
    x = (x & 0xFF) * 10 + (x >> 8);
    y = (y & 0xFF) * 10 + (y >> 8);
    pair16_t twos  = (pair16_t) _mm_packus_epi16((__m128i) x, (__m128i) y);
    pair16_t fours = (twos & 0xFF) * 100 + (twos >> 8);
    return (pair32_t) _mm_madd_epi16((__m128i) fours, _mm_set1_epi32(10000 | 1 << 16));
#else
    uint8x16_t tens = vuzp1q_u8((uint8x16_t) a, (uint8x16_t) b);
    uint8x16_t ones = vuzp2q_u8((uint8x16_t) a, (uint8x16_t) b);
    uint16x8_t twos = vreinterpretq_u16_u8(vmlaq_u8(ones, tens, vdupq_n_u8(10)));
    uint32x4_t fours = vreinterpretq_u32_u16(vmlaq_n_u16(vshrq_n_u16(twos, 8),
                                             vandq_u16(twos, vdupq_n_u16(0xFF)), 100));
    return (pair32_t) vmlaq_n_u32(vshrq_n_u32(fours, 16),
                                  vandq_u32(fours, vdupq_n_u32(0xFFFF)), 10000);
#endif
}

/* The first two, or the last two, as doubles */
static ALWAYS_INLINE pairf_t low_doubles(pair32_t v) {
#if defined(__SSE2__)
    return (pairf_t) _mm_cvtepi32_pd((__m128i) v);
#else
    return (pairf_t) vcvtq_f64_u64(vmovl_u32(vget_low_u32((uint32x4_t) v)));
#endif
}

static ALWAYS_INLINE pairf_t high_doubles(pair32_t v) {
#if defined(__SSE2__)
    return low_doubles((pair32_t) _mm_unpackhi_epi64((__m128i) v, (__m128i) v));
#else
    return (pairf_t) vcvtq_f64_u64(vmovl_high_u32((uint32x4_t) v));
#endif
}

static ALWAYS_INLINE int all_zero(pair64_t v) {
#if defined(__SSE2__)
    return _mm_movemask_epi8(_mm_cmpeq_epi8((__m128i) v, _mm_setzero_si128())) == 0xFFFF;
#else
    uint32x4_t u = (uint32x4_t) v;
    return vgetq_lane_u64(vreinterpretq_u64_u32(vpmaxq_u32(u, u)), 0) == 0;
#endif
}

/* v[0] and v[1] with the signs of minus_a and minus_b */
static ALWAYS_INLINE pairf_t with_signs(pairf_t v, uint64_t minus_a, uint64_t minus_b) {
    pair64_t signs = {minus_a, minus_b};
    return (pairf_t) ((pair64_t) v | signs << 63);
}

/*
A number's 1 to 8 characters after any minus, less '0', at the top of the 8 bytes with zeros
before them. wrong gets a bit over 7 for any other length.
*/
static ALWAYS_INLINE uint64_t last_eight(const char* token, const char* end, uint64_t* minus,
                                         uint64_t* wrong) {
    *minus = (*token == '-');
    token += *minus;

    uint64_t length = (uint64_t) (end - token);
    *wrong |= length - 1;

    uint64_t x;
    memcpy(&x, token, 8);
    return (x ^ ZEROS) << ((0 - 8 * length) & 63);
}

/*
Two numbers of at most 8 characters after any minus, as %g mostly prints, with a point or not.
Reads 9 bytes from each start.

    2.51164   digits 0251164, power 0100000: 251164 / 10^5
*/
static ALWAYS_INLINE int pair_f64(const char* a, const char* end_a, const char* b,
                                  const char* end_b, double* value_a, double* value_b) {
    uint64_t minus_a, minus_b, wrong = 0;
    uint64_t low  = last_eight(a, end_a, &minus_a, &wrong);
    uint64_t high = last_eight(b, end_b, &minus_b, &wrong);
    pair64_t t = {low, high};

    pair64_t point = (pair64_t) ((pair8_t) t == ('.' ^ '0'));
    pair64_t one   = point & 0x0101010101010101ULL;
    pair64_t whole = (point - 1) & ~point;              // Bytes before the point; all with none
    // The digits after the point slide over it, and a 1 is left where the units are
    pair64_t digits = (t & whole) | ((t >> 8) & ~whole);

    // No digit, as a second point is, or a point first or last, rare and left to the others
    pair64_t bad = (pair64_t) ((pair8_t) digits > 9) | (one & 0xFF000000000000FFULL);

    pair32_t v = four_numbers(digits, one >> 8);
#if defined(__SSE2__)
    v |= (pair32_t) (v == 0) & (pair32_t) {0, 0, 1, 1};
#else
    v = (pair32_t) vmaxq_u32((uint32x4_t) v, (uint32x4_t) {0, 0, 1, 1});    // No point: over 1
#endif
    pairf_t values = with_signs(low_doubles(v) / high_doubles(v), minus_a, minus_b);
    *value_a = values[0];
    *value_b = values[1];
    return all_zero(bad) & (wrong < 8);
}

// The 16 bytes from last + n are 0xFF in the last n, for n up to 16
static const uint8_t last[48] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255,
    255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255,
};

static ALWAYS_INLINE pair8_t load_pair8(const void* p) {
    pair8_t x;
    memcpy(&x, p, 16);
    return x;
}

/* v a byte later, with a 0 first */
static ALWAYS_INLINE pair8_t byte_later(pair8_t v) {
#if defined(__SSE2__)
    return (pair8_t) _mm_slli_si128((__m128i) v, 1);
#else
    return (pair8_t) vextq_u8(vdupq_n_u8(0), (uint8x16_t) v, 15);
#endif
}

/* Bytes after the last 0xFF one of the 16, each 0 or 0xFF; 16 when there is none */
static ALWAYS_INLINE int bytes_after(pair8_t found) {
#if defined(__SSE2__)
    return __builtin_clz((uint32_t) _mm_movemask_epi8((__m128i) found) << 16 | 0x8000);
#else
    uint8x8_t nibbles = vshrn_n_u16((uint16x8_t) found, 4);     // 4 bits for each byte
    uint64_t bits = vget_lane_u64(vreinterpret_u64_u8(nibbles), 0);
    return (__builtin_clzll(bits | 1) + 1) >> 2;    // 64 / 4 for none, with no branch
#endif
}

/*
A number's 1 to 16 characters after any minus, less '0', as 16 digits with the point slid out.
after is how many are after the point, 16 with none. wrong and bad get bits for what is no
number, wrong some over 15.
*/
static ALWAYS_INLINE pair8_t last_sixteen(const char* token, const char* end, int* after,
                                          uint64_t* wrong, pair64_t* bad) {
    uint64_t length = (uint64_t) (end - token);
    *wrong |= length - 1;

    pair8_t t = (load_pair8(end - 16) ^ '0') & load_pair8(last + (length & 31));
    *after = bytes_after((pair8_t) (t == ('.' ^ '0')));
    *wrong |= (uint64_t) (*after == 0) << 32;           // A point last, or alone

    pair8_t fraction = load_pair8(last + *after);
    t = (t & fraction) | (byte_later(t) & ~fraction);
    *bad |= (pair64_t) (t > 9);
    return t;
}

// By digits after the point, 16 standing for no point
static const double after_point[17] = {
    1e0, 1e1, 1e2,  1e3,  1e4,  1e5,  1e6,  1e7, 1e8,
    1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e0,
};

/* 10^k for k from -22 to 22, as what to multiply by and what to divide by, one of them 1 */
#define UP(k)       {1e##k, 1.0}
#define DOWN(k)     {1.0, 1e##k}
static const double scales[2 * MAX_POW10 + 1][2] = {
    DOWN(22), DOWN(21), DOWN(20), DOWN(19), DOWN(18), DOWN(17), DOWN(16), DOWN(15), DOWN(14),
    DOWN(13), DOWN(12), DOWN(11), DOWN(10), DOWN(9),  DOWN(8),  DOWN(7),  DOWN(6),  DOWN(5),
    DOWN(4),  DOWN(3),  DOWN(2),  DOWN(1),  UP(0),    UP(1),    UP(2),    UP(3),    UP(4),
    UP(5),    UP(6),    UP(7),    UP(8),    UP(9),    UP(10),   UP(11),   UP(12),   UP(13),
    UP(14),   UP(15),   UP(16),   UP(17),   UP(18),   UP(19),   UP(20),   UP(21),   UP(22),
};
#undef UP
#undef DOWN

/*
Takes an exponent of two digits, as in 1.5e-05, off the end of a token: its value, or 0 with
none. wrong gets a bit over 15 for a bad one.
*/
static ALWAYS_INLINE int64_t take_exponent(const char* token, const char** end, uint64_t* wrong) {
    uint32_t x;
    memcpy(&x, *end - 4, 4);
    int64_t some = ((x & 0xFF) == 'e') & (*end - token > 4);
    uint32_t sign = (x >> 8) & 0xFF, tens = ((x >> 16) & 0xFF) - '0', ones = (x >> 24) - '0';
    int good = ((sign == '-') | (sign == '+')) & (tens < 10) & (ones < 10);

    *wrong |= (uint64_t) (some & !good) << 32;
    *end -= 4 * some;
    int64_t e = (int64_t) (tens * 10 + ones);
    return (sign == '-' ? -e : e) & -some;
}

/*
Two numbers of at most 16 characters after any minus, as 12.17652817, before the exponents that
exponents allows. At most 16 digits, and 16 of them only below 2^53.
*/
static ALWAYS_INLINE int wide_pair_f64(const char* a, const char* end_a, const char* b,
                                       const char* end_b, int exponents, double* value_a,
                                       double* value_b) {
    uint64_t minus_a = (*a == '-'), minus_b = (*b == '-'), wrong = 0;
    a += minus_a;
    b += minus_b;

    int64_t exponent_a = 0, exponent_b = 0;
    if (exponents) {
        exponent_a = take_exponent(a, &end_a, &wrong);
        exponent_b = take_exponent(b, &end_b, &wrong);
    }

    int after_a, after_b;
    pair64_t bad = {0, 0};
    pair8_t digits_a = last_sixteen(a, end_a, &after_a, &wrong, &bad);
    pair8_t digits_b = last_sixteen(b, end_b, &after_b, &wrong, &bad);

    pair32_t v = four_numbers((pair64_t) digits_a, (pair64_t) digits_b);
#if defined(__SSE2__)
    pair64_t halves = (pair64_t) v;
    pair64_t mantissas = (pair64_t) _mm_mul_epu32((__m128i) halves, _mm_set1_epi64x(100000000))
                       + (halves >> 32);
    pairf_t numbers = {(double) (int64_t) mantissas[0], (double) (int64_t) mantissas[1]};
#else
    uint32x4_t u = (uint32x4_t) v;
    uint64x2_t mantissas = vmlal_n_u32(vshrq_n_u64((uint64x2_t) v, 32),
                                       vmovn_u64((uint64x2_t) u), 100000000);
    pairf_t numbers = (pairf_t) vcvtq_f64_u64(mantissas);
#endif

    if (exponents) {
        int64_t up_a = exponent_a - (after_a & 15) + MAX_POW10;
        int64_t up_b = exponent_b - (after_b & 15) + MAX_POW10;
        int outside = ((uint64_t) up_a > 2 * MAX_POW10) | ((uint64_t) up_b > 2 * MAX_POW10);
        wrong |= (uint64_t) outside << 32;
        const double* scale_a = scales[outside ? 0 : up_a];
        const double* scale_b = scales[outside ? 0 : up_b];
        numbers = numbers * (pairf_t) {scale_a[0], scale_b[0]}
                          / (pairf_t) {scale_a[1], scale_b[1]};
    } else {
        numbers = numbers / (pairf_t) {after_point[after_a], after_point[after_b]};
    }

    // Only 16 digits with no point can be past 2^53
    wrong |= (uint64_t) ((uint64_t) mantissas[0] > MAX_EXACT) << 32;
    wrong |= (uint64_t) ((uint64_t) mantissas[1] > MAX_EXACT) << 32;

    numbers = with_signs(numbers, minus_a, minus_b);
    *value_a = numbers[0];
    *value_b = numbers[1];
    return all_zero(bad) & (wrong < 16);
}

// The 32 bytes from last_long + n are 0xFF in the last n, for n up to 32
static const uint8_t last_long[64 + 16] = {
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255,
    255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255,
    255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255,
};

/*
The digits of a number of 1 to 32 characters after any minus, before an exponent of two
digits that exponents allows: at most 19 after the zeros at its start, times 10^exponent. 0
for any others.
*/
static ALWAYS_INLINE int long_digits(const char* token, const char* end, int exponents,
                                     uint64_t* minus, uint64_t* mantissa, int64_t* exponent) {
    uint64_t wrong = 0;
    *minus = (*token == '-');
    token += *minus;
    *exponent = exponents ? take_exponent(token, &end, &wrong) : 0;

    uint64_t length = (uint64_t) (end - token);
    wrong |= length - 1;
    const uint8_t* inside = last_long + (length & 63 & (0 - (uint64_t) (length <= 32)));
    pair8_t high = (load_pair8(end - 32) ^ '0') & load_pair8(inside);
    pair8_t low  = (load_pair8(end - 16) ^ '0') & load_pair8(inside + 16);

    // After the point; 32 with none
    int after_low  = bytes_after((pair8_t) (low == ('.' ^ '0')));
    int after_high = bytes_after((pair8_t) (high == ('.' ^ '0')));
    int after = after_low + (after_high & -(after_low >> 4));       // No branch to guess wrong
    wrong |= (uint64_t) (after == 0) << 32;

    pair8_t fraction_high = load_pair8(last_long + after);
    pair8_t fraction_low  = load_pair8(last_long + after + 16);
#if defined(__SSE2__)
    pair8_t later_low = byte_later(low) | (pair8_t) _mm_srli_si128((__m128i) high, 15);
#else
    pair8_t later_low = (pair8_t) vextq_u8((uint8x16_t) high, (uint8x16_t) low, 15);
#endif
    high = (high & fraction_high) | (byte_later(high) & ~fraction_high);
    low  = (low & fraction_low) | (later_low & ~fraction_low);

    pair32_t v = four_numbers((pair64_t) high, (pair64_t) low);
    uint64_t top = ((pair64_t) v)[0], rest = ((pair64_t) v)[1];
    uint64_t ten8 = 100000000;
    *mantissa = ((top >> 32) * ten8 + (uint32_t) rest) * ten8 + (rest >> 32);
    *exponent -= after & 31;

    // The first 8 digits 0, and 3 more at most
    wrong |= (uint64_t) ((uint32_t) top != 0 || (top >> 32) >= 1000) << 32;
    return all_zero((pair64_t) (high > 9) | (pair64_t) (low > 9)) & (wrong < 32);
}

/* mantissa * 10^exponent with that sign, or 0 for parse_f64_open to decide */
static ALWAYS_INLINE int scaled_f64(uint64_t minus, uint64_t mantissa, int64_t exponent,
                                    double* value) {
    if (mantissa <= MAX_EXACT && exponent >= -MAX_POW10 && exponent <= MAX_POW10) {
        const double* scale = scales[exponent + MAX_POW10];
        double number = (double) (int64_t) mantissa * scale[0] / scale[1];
        *value = minus ? -number : number;
        return 1;
    }
#if TJ_HAVE_EISEL_LEMIRE
    if (mantissa != 0) return eisel_lemire(mantissa, exponent, (int) minus, value);
#endif
    return 0;
}

/* One number that long_digits takes: %.17g, %.16e */
static ALWAYS_INLINE int long_f64(const char* token, const char* end, double* value) {
    uint64_t minus, mantissa;
    int64_t exponent;
    return long_digits(token, end, 1, &minus, &mantissa, &exponent)
        && scaled_f64(minus, mantissa, exponent, value);
}

/*
Two of them. On arm64, which always has fused multiply-adds, two divisions do for both when
the exponents are -20 to 0. With m the mantissa, h the double nearest it, and q = 10^k:

    r = h / q rounded,  d = m - r * q exactly,  value = r + d / q rounded

d is exact: a multiple of ulp(r) * 2^k, and under 1.5 * ulp(r) * q, so under 2^53 of them. d / q
is off by at most 2^-104.4 of the value. The value is a halfway point between two doubles, and
then d / q is exact, or at least 1 / (2^54 * 5^k) of itself from one, 2^-100.5 for k = 20. So
no halfway point lies between it and what is rounded: the double nearest, ties to even.
*/
static ALWAYS_INLINE int long_pair_f64(const char* a, const char* end_a, const char* b,
                                       const char* end_b, int exponents, double* value_a,
                                       double* value_b) {
#if defined(__ARM_NEON) && defined(__aarch64__)
    uint64_t minus_a, minus_b, m_a, m_b;
    int64_t e_a, e_b;
    int good = long_digits(a, end_a, exponents, &minus_a, &m_a, &e_a)
             & long_digits(b, end_b, exponents, &minus_b, &m_b, &e_b);
    if (unlikely(!good)) return 0;
    if (unlikely((uint64_t) -e_a > 20 || (uint64_t) -e_b > 20)) {
        return scaled_f64(minus_a, m_a, e_a, value_a) && scaled_f64(minus_b, m_b, e_b, value_b);
    }

    uint64x2_t  m = {m_a, m_b};
    float64x2_t q = {pow10_exact[-e_a], pow10_exact[-e_b]};
    float64x2_t h = vcvtq_f64_u64(m);
    float64x2_t l = vcvtq_f64_s64(vreinterpretq_s64_u64(vsubq_u64(m, vcvtq_u64_f64(h))));
    float64x2_t r = vdivq_f64(h, q);
    float64x2_t d = vaddq_f64(vfmsq_f64(h, r, q), l);
    pairf_t v = with_signs((pairf_t) vaddq_f64(r, vdivq_f64(d, q)), minus_a, minus_b);
    *value_a = v[0];
    *value_b = v[1];
    return 1;
#else
    (void) exponents;
    return long_f64(a, end_a, value_a) && long_f64(b, end_b, value_b);
#endif
}

/* The end of the token before next, past which there are at most 15 separators */
static ALWAYS_INLINE const char* end_before(const char* next) {
    pair8_t x = load_pair8(next - 16);
    return next - bytes_after((pair8_t) ~((x == ' ') | (x == '\n') | (x == '\t') | (x == '\r')));
}

/*
Four integers of 1 to 8 digits, at base + token[0], token[stride] and so on, each a byte before
the next token's start; 0 for any others.
*/
static ALWAYS_INLINE int four_ids(const char* base, const uint16_t* token, int stride,
                                  int64_t* value) {
    uint64_t x[4], wrong = 0;
    for (int k = 0; k < 4; k++, token += stride) {
        uint64_t length = (uint64_t) token[1] - 1 - token[0];
        wrong |= length - 1;
        memcpy(&x[k], base + token[0], 8);
        x[k] = (x[k] ^ ZEROS) << ((0 - 8 * length) & 63);
    }

    pair64_t a = {x[0], x[1]}, b = {x[2], x[3]};
    pair32_t v = four_numbers(a, b);
    for (int k = 0; k < 4; k++) value[k] = v[k];
    return all_zero((pair64_t) ((pair8_t) a > 9) | (pair64_t) ((pair8_t) b > 9)) & (wrong < 8);
}

#endif

/* The token from token to token_end */
static inline int parse_f64(const char* token, const char* token_end, double* value) {
    return parse_f64_to(token, token_end, 0, value);
}

/* Out of line, so the row loops hold only the short parser */
static __attribute__((noinline)) int parse_f64_long(const char* token, const char* limit,
                                                    double* value) {
    return parse_f64_to(token, limit, 1, value);
}

/* The token at token, ending at its first separator; bytes up to limit may be read */
static inline int parse_f64_open(const char* token, const char* limit, double* value) {
#if TJ_HAVE_SWAR
    if (likely(limit - token >= SHORT_ROOM && short_f64(token, value))) return 1;
#endif
    return parse_f64_long(token, limit, value);
}

/* Parses the integer token whole, exact for every int64, or fails on overflow; open as above */
static ALWAYS_INLINE int parse_i64_to(const char* token, const char* stop, int open,
                                      int64_t* value) {
    const char* p = token;
    int negative = 0;
    if (p < stop && (*p == '-' || *p == '+')) {
        negative = (*p == '-');
        p++;
    }

    const char* first = p;
    uint64_t v = 0;
    while (p < stop) {
#if TJ_HAVE_SWAR
        if (stop - p >= 8) {
            uint64_t chunk;
            int run = digit_run(p, stop - p, &chunk);
            if (run == 0) break;

            // Only v * 10^run + chunk can overflow
            if (unlikely(__builtin_mul_overflow(v, pow10_u64[run], &v))) return 0;
            if (unlikely(__builtin_add_overflow(v, chunk, &v))) return 0;
            p += run;
            if (run < 8) break;
            continue;
        }
#endif
        if (!is_digit(*p)) break;
        if (unlikely(__builtin_mul_overflow(v, 10, &v))) return 0;
        if (unlikely(__builtin_add_overflow(v, (uint64_t) (*p - '0'), &v))) return 0;
        p++;
    }
    if (unlikely(p == first || !at_end(p, stop, open))) return 0;

    uint64_t limit_value = negative ? (1ULL << 63) : (1ULL << 63) - 1;
    if (unlikely(v > limit_value)) return 0;

    *value = negative ? (int64_t) (0 - v) : (int64_t) v;
    return 1;
}

/* The token from token to token_end */
static inline int parse_i64(const char* token, const char* token_end, int64_t* value) {
    return parse_i64_to(token, token_end, 0, value);
}

static __attribute__((noinline)) int parse_i64_long(const char* token, const char* limit,
                                                    int64_t* value) {
    return parse_i64_to(token, limit, 1, value);
}

/* The token at token, ending at its first separator; bytes up to limit may be read */
static inline int parse_i64_open(const char* token, const char* limit, int64_t* value) {
#if TJ_HAVE_SWAR
    if (likely(limit - token >= SHORT_ROOM && short_i64(token, value))) return 1;
#endif
    return parse_i64_long(token, limit, value);
}

#endif
