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
