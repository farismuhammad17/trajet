// Copyright (c) 2026 Faris Muhammad
// SPDX-License-Identifier: MIT

#ifndef SCAN_H
#define SCAN_H

#include <stdint.h>
#include <string.h>

/*
Two row scanners that must agree byte for byte. The scalar one walks a byte at a time.
The SIMD one turns 64 bytes into separator and newline bitmasks and reads tokens off the
bits; GCC vector extensions give NEON on arm64 and SSE2 on x86-64, so no run-time CPU check.
Both give only where tokens start; the parsers find where they end.
*/

// clang on Windows has the GNU extensions but no __GNUC__
#if (defined(__GNUC__) || defined(__clang__)) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    #define TJ_HAVE_SIMD    1
#else
    #define TJ_HAVE_SIMD    0
#endif

#define BLOCK           64

#if TJ_HAVE_SIMD && defined(__SSE2__)
    #include <emmintrin.h>
#elif TJ_HAVE_SIMD && defined(__ARM_NEON) && (defined(__aarch64__) || defined(_M_ARM64))
    #include <arm_neon.h>
#endif
static int simd_enabled = TJ_HAVE_SIMD;

#define SCAN_SLACK      8   // Slots past cap the SIMD scanner may write

// gcc leaves the scanner out of the row loops otherwise, which costs about 5% of a read
#define SCAN_INLINE     inline __attribute__((always_inline))

static inline const char* line_end(const char* p, const char* end) {
    const char* newline = memchr(p, '\n', (size_t) (end - p));
    return newline ? newline : end;
}

static inline int is_ws(char c) {
    return c == ' ' || c == '\t' || c == '\r';
}

static const char* next_token(const char* p, const char* eol, const char** token_end) {
    while (p < eol && is_ws(*p)) p++;
    if (p >= eol) return NULL;

    const char* q = p;
    while (q < eol && !is_ws(*q)) q++;

    *token_end = q;
    return p;
}

/* Walks a frame's atom rows one at a time */
typedef struct {
    const char* p;          // Scalar: next row. SIMD: next block
    const char* end;
    int         simd;

    const char* block;
    uint64_t    starts;     // Not yet handed out
    uint64_t    newlines;   // Rows not yet ended
    int         after_sep;  // Byte before the next block is a separator
    int         padded;     // Last, newline-padded block read
} scanner_t;

/* Returns the row's token count, which can be more than cap */
static int scan_row_scalar(scanner_t* sc, const char** starts, int cap) {
    const char* eol = line_end(sc->p, sc->end);
    const char* token = sc->p;
    const char* token_end;
    int count = 0;

    while ((token = next_token(token, eol, &token_end))) {
        if (count < cap) starts[count] = token;
        count++;
        token = token_end;
    }

    sc->p = eol + 1;
    return count;
}

static inline void classify_scalar(const char* p, uint64_t* sep, uint64_t* newline) {
    uint64_t s = 0, n = 0;
    for (int k = 0; k < BLOCK; k++) {
        uint64_t bit = 1ULL << k;
        if (p[k] == '\n') n |= bit;
        if (p[k] == '\n' || is_ws(p[k])) s |= bit;
    }
    *sep     = s;
    *newline = n;
}

#if TJ_HAVE_SIMD

typedef uint8_t v16u_t __attribute__((vector_size(16)));
typedef int8_t  v16s_t __attribute__((vector_size(16)));

/*
One bit per byte of four compares (bytes 0 or -1), in byte order: SSE2's movemask, or on
arm64 bit weights summed by pairwise adds; elsewhere one multiply per 8 bytes gathers them.
*/
#if defined(__SSE2__)

static inline uint64_t mask64(const v16s_t m[4]) {
    uint64_t bits = 0;
    for (int k = 0; k < 4; k++) {
        bits |= (uint64_t) (uint16_t) _mm_movemask_epi8((__m128i) m[k]) << (16 * k);
    }
    return bits;
}

#elif defined(__ARM_NEON) && (defined(__aarch64__) || defined(_M_ARM64))

static inline uint64_t mask64(const v16s_t m[4]) {
    const uint8x16_t weight = {1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128};
    uint8x16_t a = vandq_u8((uint8x16_t) m[0], weight);
    uint8x16_t b = vandq_u8((uint8x16_t) m[1], weight);
    uint8x16_t c = vandq_u8((uint8x16_t) m[2], weight);
    uint8x16_t d = vandq_u8((uint8x16_t) m[3], weight);

    uint8x16_t sum = vpaddq_u8(vpaddq_u8(a, b), vpaddq_u8(c, d));
    sum = vpaddq_u8(sum, sum);
    return vgetq_lane_u64(vreinterpretq_u64_u8(sum), 0);
}

#else

static inline uint64_t mask64(const v16s_t m[4]) {
    uint64_t bits = 0;
    for (int k = 0; k < 8; k++) {
        uint64_t half;
        memcpy(&half, (const char*) m + 8 * k, 8);
        bits |= ((half & 0x8080808080808080ULL) * 0x0002040810204081ULL) >> 56 << (8 * k);
    }
    return bits;
}

#endif

static inline void classify(const char* p, uint64_t* sep, uint64_t* newline) {
    v16s_t is_newline[4], is_sep[4];
    for (int k = 0; k < BLOCK / 16; k++) {
        v16u_t x;
        memcpy(&x, p + 16 * k, 16);

        is_newline[k] = (v16s_t) (x == '\n');
        is_sep[k]     = is_newline[k] | (v16s_t) ((x == ' ') | (x == '\t') | (x == '\r'));
    }
    *sep     = mask64(is_sep);
    *newline = mask64(is_newline);
}

#else

#define classify classify_scalar

#endif

/* Next block's bits; the last block is copied and padded with newlines */
static SCAN_INLINE int next_block(scanner_t* sc) {
    if (sc->padded) return 0;

    uint64_t sep, newline;
    if (sc->end - sc->p >= BLOCK) {
        classify(sc->p, &sep, &newline);
    } else {
        char tail[BLOCK];
        size_t n = (size_t) (sc->end - sc->p);
        memset(tail, '\n', sizeof(tail));
        memcpy(tail, sc->p, n);
        classify(tail, &sep, &newline);
        sc->padded = 1;
    }

    uint64_t sep_before = (sep << 1) | (uint64_t) sc->after_sep;

    sc->block     = sc->p;
    sc->starts    = ~sep & sep_before;
    sc->newlines  = newline;
    sc->after_sep = (int) (sep >> 63);
    sc->p        += BLOCK;
    return 1;
}

/*
The first starts in bits go to starts[count...], in order, up to cap in all; the rest are
only counted. They go 4 at a time, with no test per token, writing up to 3 slots past the
last; starts holds cap + SCAN_SLACK.
*/
static inline int take_starts(const char* block, uint64_t bits, const char** starts, int count,
                              int cap) {
    int n = __builtin_popcountll(bits);
    int wanted = n < cap - count ? n : cap - count;     // Below 0 once the row has given cap

    const char** out = starts + count;
    for (int i = 0; i < wanted; i += 4) {
        for (int j = 0; j < 4; j++) {
            // The top bit makes ctz defined once bits runs out; those slots are spare
            out[i + j] = block + __builtin_ctzll(bits | (1ULL << 63));
            bits &= bits - 1;
        }
    }
    return count + n;
}

/* Separator bits of the 64 bytes at p */
static inline uint64_t separators(const char* p) {
#if defined(__ARM_NEON) && defined(__aarch64__)
    // One lookup for the three below 16, any other byte leaving the compare with a space
    const uint8x16_t set = {0, 0, 0, 0, 0, 0, 0, 0, 0, 255, 255, 0, 0, 255, 0, 0};
    v16s_t is_sep[4];
    for (int k = 0; k < BLOCK / 16; k++) {
        uint8x16_t x = vld1q_u8((const uint8_t*) p + 16 * k);
        is_sep[k] = (v16s_t) vqtbx1q_u8(vceqq_u8(x, vdupq_n_u8(' ')), set, x);
    }
    return mask64(is_sep);
#else
    uint64_t sep, newline;
    classify(p, &sep, &newline);
    return sep;
#endif
}

/* A row's starts go out a block at a time: those before its newline, or the whole block */
static SCAN_INLINE int scan_row_simd(scanner_t* sc, const char** starts, int cap) {
    int count = 0;

    while (1) {
        const char* block = sc->block;
        uint64_t bits     = sc->starts;
        uint64_t newlines = sc->newlines;

        if (newlines) {
            uint64_t before = (newlines & (0 - newlines)) - 1;
            sc->starts   = bits & ~before;
            sc->newlines = newlines & (newlines - 1);
            return take_starts(block, bits & before, starts, count, cap);
        }

        sc->starts = 0;
        count = take_starts(block, bits, starts, count, cap);
        if (!next_block(sc)) return count;
    }
}

/*
Lists every token's start, whatever its row, for batches of rows: as offsets from base, two
bytes each, so eight are written at once.
*/
typedef struct {
    const char* p;          // Next block
    const char* end;
    const char* readable;   // At least end: how far bytes may be read
    const char* base;
    int         simd;
    int         after_sep;
    int         have;       // Starts listed
    int         used;       // Of those, done with
} tokens_t;

#define TOKENS_SLACK    80      // Slots past those asked for that next_tokens may write
#define MAX_SPAN        65000   // Bytes from base that offsets reach, less a block

// The places of a byte's set bits, in order, a byte each
static uint64_t bit_places[256];

__attribute__((constructor)) static void init_bit_places(void) {
    for (int byte = 0; byte < 256; byte++) {
        int n = 0;
        for (int bit = 0; bit < 8; bit++) {
            if (byte >> bit & 1) bit_places[byte] |= (uint64_t) bit << (8 * n++);
        }
    }
}

static void tokens_init(tokens_t* t, const char* p, const char* end, const char* readable) {
    *t = (tokens_t) {.p = p, .end = end, .readable = readable, .base = p, .simd = simd_enabled,
                     .after_sep = 1};
}

/* The separator bits of the block at p, those past the end set */
static SCAN_INLINE uint64_t token_block(const char* p, const char* end, const char* readable,
                                        int simd) {
    char tail[BLOCK];
    const char* from = p;
    if (__builtin_expect(readable - p < BLOCK, 0)) {
        memset(tail, '\n', sizeof(tail));
        memcpy(tail, p, (size_t) (end - p));
        from = tail;
    }

    uint64_t sep;
#if TJ_HAVE_SIMD
    if (simd) {
        sep = separators(from);
    } else
#endif
    {
        (void) simd;
        uint64_t newline;
        classify_scalar(from, &sep, &newline);
    }
    if (end - p < BLOCK) sep |= ~0ULL << (end - p);
    return sep;
}

/* Writes the places of the set bits, plus from, and returns how many; up to 8 more slots */
static SCAN_INLINE int list_bits(uint64_t bits, unsigned from, uint16_t* out) {
#if TJ_HAVE_SIMD && (defined(__SSE2__) || (defined(__ARM_NEON) && defined(__aarch64__)))
    // How many are in each byte, then in those up to it
#if defined(__SSE2__)
    uint64_t counts = bits - ((bits >> 1) & 0x5555555555555555ULL);
    counts = (counts & 0x3333333333333333ULL) + ((counts >> 2) & 0x3333333333333333ULL);
    counts = (counts + (counts >> 4)) & 0x0F0F0F0F0F0F0F0FULL;
    __m128i offset = _mm_set1_epi16((short) from);
#else
    uint64_t counts = vget_lane_u64(vreinterpret_u64_u8(vcnt_u8(vcreate_u8(bits))), 0);
    uint16x8_t offset = vdupq_n_u16((uint16_t) from);
#endif
    counts *= 0x0101010101010101ULL;

    uint64_t before = counts << 9;      // Two bytes for each
    for (int k = 0; k < 8; k++) {
        const uint64_t* places = &bit_places[(bits >> (8 * k)) & 0xFF];
        uint16_t* to = (uint16_t*) ((char*) out + ((before >> (8 * k)) & 0xFF));
#if defined(__SSE2__)
        __m128i wide = _mm_unpacklo_epi8(_mm_loadl_epi64((const __m128i*) places),
                                         _mm_setzero_si128());
        _mm_storeu_si128((__m128i*) to, _mm_add_epi16(offset, wide));
        offset = _mm_add_epi16(offset, _mm_set1_epi16(8));
#else
        vst1q_u16(to, vaddw_u8(offset, vcreate_u8(*places)));
        offset = vaddq_u16(offset, vdupq_n_u16(8));
#endif
    }
    return (int) (counts >> 56);
#else
    int n = 0;
    for (; bits; bits &= bits - 1) out[n++] = (uint16_t) (from + __builtin_ctzll(bits));
    return n;
#endif
}

/* Lists starts until there are at least want, or no more, or none in reach of base */
static SCAN_INLINE void next_tokens(tokens_t* t, uint16_t* starts, int want) {
    // Copies: a block that had to wait for the last one's stores would take twice as long
    const char* p = t->p;
    const char* base = t->base;
    const char* stop = t->end - base < MAX_SPAN ? t->end : base + MAX_SPAN;
    uint64_t after_sep = (uint64_t) t->after_sep;
    int have = t->have;

    // Whole blocks, then those at the end or without SIMD
#if TJ_HAVE_SIMD
    const char* whole = t->end - BLOCK < stop ? t->end - BLOCK : stop - 1;
    while (t->simd && have < want && p <= whole) {
        uint64_t sep = separators(p);
        have     += list_bits(~sep & ((sep << 1) | after_sep), (unsigned) (p - base),
                              starts + have);
        after_sep = sep >> 63;
        p        += BLOCK;
    }
#endif
    while (have < want && p < stop) {
        uint64_t sep = token_block(p, t->end, t->readable, t->simd);
        have     += list_bits(~sep & ((sep << 1) | after_sep), (unsigned) (p - base),
                              starts + have);
        after_sep = sep >> 63;
        p        += BLOCK;
    }

    t->p         = p;
    t->after_sep = (int) after_sep;
    t->have      = have;
}

/* Moves base up to the first start not used, and the starts from there to the front */
static SCAN_INLINE void drop_used(tokens_t* t, uint16_t* starts) {
    const char* base = t->used < t->have ? t->base + starts[t->used] : t->p;
    uint16_t by = (uint16_t) (base - t->base);
    t->have -= t->used;
    for (int k = 0; k < t->have; k++) starts[k] = (uint16_t) (starts[t->used + k] - by);
    t->used = 0;
    t->base = base;
}

/* Skips n lines; found says how many there were */
static const char* skip_lines_scalar(const char* p, const char* end, int64_t n, int64_t* found) {
    int64_t k = 0;
    while (k < n && p < end) {
        const char* newline = memchr(p, '\n', (size_t) (end - p));
        if (!newline) break;
        p = newline + 1;
        k++;
    }
    *found = k;
    return p;
}

#if TJ_HAVE_SIMD

static inline uint64_t newline_bits(const char* p) {
    v16s_t is_newline[4];
    for (int k = 0; k < BLOCK / 16; k++) {
        v16u_t x;
        memcpy(&x, p + 16 * k, 16);
        is_newline[k] = (v16s_t) (x == '\n');
    }
    return mask64(is_newline);
}

#define SPAN            (4 * BLOCK)     // Bytes skip_lines counts in one go

/*
Newlines in the SPAN bytes at p, with no bitmask: a compare is -1 in every newline's lane,
so 16 of them added make each lane minus its count (at most 16), and the lanes add up.
*/
static inline int64_t newline_count(const char* p) {
    v16s_t sum = {0};
    for (int k = 0; k < SPAN / 16; k++) {
        v16u_t x;
        memcpy(&x, p + 16 * k, 16);
        sum += (v16s_t) (x == '\n');
    }

    v16s_t count = -sum;
    uint64_t lo, hi;
    memcpy(&lo, &count, 8);
    memcpy(&hi, (const char*) &count + 8, 8);

    uint64_t s = lo + hi;                                                   // 8 lanes, 32 at most
    s = (s & 0x00FF00FF00FF00FFULL) + ((s >> 8) & 0x00FF00FF00FF00FFULL);   // 4 lanes, 64 at most
    s += s >> 16;
    s += s >> 32;
    return (int64_t) (s & 0xFFFF);
}

/*
Spans are counted until the one with the n-th newline, which is searched a block at a time.
Running out of whole blocks, the scalar reference finishes; with no newline there, the end is
just after the last newline seen.
*/
static const char* skip_lines_simd(const char* p, const char* end, int64_t n, int64_t* found) {
    const char* after_last = p;
    const char* last_span  = NULL;  // Holds the last newline seen, when no block since has one
    int64_t k = 0;

    while (k < n && end - p >= SPAN) {
        int64_t count = newline_count(p);
        if (k + count >= n) break;

        if (count) last_span = p;
        k += count;
        p += SPAN;
    }

    while (k < n && end - p >= BLOCK) {
        uint64_t bits = newline_bits(p);
        int64_t count = __builtin_popcountll(bits);

        if (k + count < n) {
            if (count) {
                after_last = p + BLOCK - __builtin_clzll(bits);
                last_span  = NULL;
            }
            k += count;
            p += BLOCK;
            continue;
        }

        for (int64_t skip = n - k - 1; skip > 0; skip--) bits &= bits - 1;
        *found = n;
        return p + __builtin_ctzll(bits) + 1;
    }

    int64_t rest = 0;
    const char* q = (k < n) ? skip_lines_scalar(p, end, n - k, &rest) : p;
    *found = k + rest;
    if (rest) return q;

    for (int b = SPAN / BLOCK - 1; last_span && b >= 0; b--) {
        uint64_t bits = newline_bits(last_span + b * BLOCK);
        if (bits) {
            after_last = last_span + b * BLOCK + BLOCK - __builtin_clzll(bits);
            break;
        }
    }
    return after_last;
}

#endif

static void scanner_init(scanner_t* sc, const char* p, const char* end) {
    memset(sc, 0, sizeof(*sc));
    sc->p         = p;
    sc->end       = end;
    sc->simd      = simd_enabled;
    sc->after_sep = 1;
}

static inline const char* skip_lines(const char* p, const char* end, int64_t n, int64_t* found) {
#if TJ_HAVE_SIMD
    if (simd_enabled) return skip_lines_simd(p, end, n, found);
#endif
    return skip_lines_scalar(p, end, n, found);
}

/* Newlines in [p, end) */
static int64_t count_lines(const char* p, const char* end) {
    int64_t n = 0;
#if TJ_HAVE_SIMD
    if (simd_enabled) {
        for (; end - p >= SPAN; p += SPAN) n += newline_count(p);
    }
#endif
    while (p < end) {
        const char* newline = memchr(p, '\n', (size_t) (end - p));
        if (!newline) break;
        p = newline + 1;
        n++;
    }
    return n;
}

/*
skip_lines, given counts[b], the newlines in bytes [b * block, (b + 1) * block) after base.
Whole blocks are stepped over by their counts, and only the block with the n-th newline is
searched. Running out, the end is found again in the stretch with the last newline.
*/
static const char* skip_lines_counted(const char* base, const int64_t* counts, int64_t block,
                                      const char* p, const char* end, int64_t n,
                                      int64_t* found) {
    const char* start = p;
    const char* last  = NULL;   // Last stretch stepped over that held a newline
    int64_t last_k = 0;         // Newlines before it
    int64_t k = 0;
    int64_t b = (p - base) / block;

    while (p < end) {
        const char* next = base + (b + 1) * block;
        if (next > end) next = end;

        int64_t count = (p == base + b * block && next - p == block) ? counts[b]
                                                                    : count_lines(p, next);
        if (k + count >= n) {
            int64_t rest;
            const char* q = skip_lines(p, end, n - k, &rest);
            *found = k + rest;
            return q;
        }
        if (count) {
            last   = p;
            last_k = k;
        }
        k += count;
        p = next;
        b++;
    }

    if (!last) {
        *found = 0;
        return start;
    }
    int64_t rest;
    const char* q = skip_lines(last, end, n - last_k, &rest);
    *found = last_k + rest;
    return q;
}

static inline int scan_row(scanner_t* sc, const char** starts, int cap) {
#if TJ_HAVE_SIMD
    if (sc->simd) return scan_row_simd(sc, starts, cap);
#endif
    return scan_row_scalar(sc, starts, cap);
}

#endif
