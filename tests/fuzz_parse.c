// Copyright (c) 2026 Faris Muhammad
// SPDX-License-Identifier: MIT

/*
parse_f64 against strtod_l and parse_i64 against strtoll, bit for bit. Each string is also
read open, as in a row, with random bytes after it: the same as reading it to its separator.
The parsers for pairs, which are told where tokens end, may refuse any, but what they take has
the same bits.

    tests/fuzz_parse [count] [dump files...]
*/

#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static long long el_decided = 0, el_gave_up = 0;
#define TJ_EISEL_LEMIRE_SEEN(decided) ((decided) ? el_decided++ : el_gave_up++)

#include "../src/parse.h"

#define MAX_REPORTS 20

static uint64_t rng_state = 0x9E3779B97F4A7C15ULL;
static int64_t  n_checked = 0;
static int64_t  n_failed  = 0;
static int64_t  n_short   = 0;
static int64_t  n_paired[5];    // By kind, as pair_kinds
static int64_t  n_ids     = 0;

static uint64_t next_random(void) {
    rng_state ^= rng_state >> 12;
    rng_state ^= rng_state << 25;
    rng_state ^= rng_state >> 27;
    return rng_state * 0x2545F4914F6CDD1DULL;
}

static int below(int n) {
    return (int) (next_random() % (uint64_t) n);
}

static void report(const char* kind, const char* s, int ok, int ref_ok, const void* got,
                   const void* want) {
    n_failed++;
    if (n_failed > MAX_REPORTS) return;

    uint64_t a = 0, b = 0;
    memcpy(&a, got, 8);
    memcpy(&b, want, 8);
    printf("MISMATCH %s \"%s\": ours ok=%d bits=%016llx, reference ok=%d bits=%016llx\n",
           kind, s, ok, (unsigned long long) a, ref_ok, (unsigned long long) b);
}

/* Random bytes after s, mostly digits, half the time from a separator; returns where they end */
static const char* with_tail(const char* s, size_t n, char* buf) {
    static const char tail_bytes[] = "0123456789012345678901234567890123456789 .eE+-\n\t\r";
    static const char separators[] = " \t\r\n";
    memcpy(buf, s, n);
    int tail = below(2) ? below(17) : SHORT_ROOM + below(24);   // With room for short_f64, too
    for (int k = 0; k < tail; k++) buf[n + k] = tail_bytes[below((int) sizeof(tail_bytes) - 1)];
    if (tail > 0 && below(2)) buf[n] = separators[below(4)];
    return buf + n + tail;
}

/* Where a row's token at s ends: its first space, tab, CR or newline */
static const char* token_end(const char* s, const char* limit) {
    while (s < limit && *s != ' ' && *s != '\t' && *s != '\r' && *s != '\n') s++;
    return s;
}

#if TJ_HAVE_PAIRS

static const char* pair_kinds[5] = {"pair_f64", "wide_pair_f64", "with exponents",
                                    "long_pair_f64", "with exponents"};

static int read_kind(int kind, const char* a, const char* end_a, const char* b,
                     const char* end_b, double* value_a, double* value_b) {
    switch (kind) {
        case 0 : return pair_f64(a, end_a, b, end_b, value_a, value_b);
        case 1 : return wide_pair_f64(a, end_a, b, end_b, 0, value_a, value_b);
        case 2 : return wide_pair_f64(a, end_a, b, end_b, 1, value_a, value_b);
        case 3 : return long_pair_f64(a, end_a, b, end_b, 0, value_a, value_b);
        default: return long_pair_f64(a, end_a, b, end_b, 1, value_a, value_b);
    }
}

#define BEFORE      64      // Bytes in front of a token, as in a dump
#define MAX_TOKEN   500

typedef struct {
    char   bytes[BEFORE + MAX_TOKEN + 80];
    size_t length;
} row_token_t;

/* s with random bytes around it, its end at a separator; returns the next token's start */
static const char* in_row(const char* s, size_t n, row_token_t* t) {
    static const char around[] = "0123456789012345678901234567890123456789..eE+-  \n\t\r";
    static const char separators[] = "       \n\t\r";
    for (int k = 0; k < BEFORE; k++) t->bytes[k] = around[below((int) sizeof(around) - 1)];
    t->bytes[BEFORE - 1] = ' ';
    memcpy(t->bytes + BEFORE, s, n);
    t->length = n;

    char* p = t->bytes + BEFORE + n;
    int count = below(4) ? 1 : 1 + below(15);
    for (int k = 0; k < count; k++) *p++ = separators[below((int) sizeof(separators) - 1)];
    const char* next = p;
    *p++ = '7';
    while (p < t->bytes + sizeof(t->bytes)) *p++ = around[below((int) sizeof(around) - 1)];
    return next;
}

/* Every kind on the last token it took and this one, either way round */
static void check_pairs(const char* s, size_t n) {
    static row_token_t last[5];
    if (n < 1 || n > MAX_TOKEN || token_end(s, s + n) != s + n) return;     // No token of a row

    row_token_t now;
    const char* next = in_row(s, n, &now);
    const char* token = now.bytes + BEFORE;
    const char* end   = token + n;
    if (end_before(next) != end) {
        report("end_before", s, 1, 1, &next, &end);
        return;
    }

    double want[2] = {0.0, 0.0};
    int ok_now = parse_f64(token, end, &want[0]);
    for (int kind = 0; kind < 5; kind++) {
        const char* other     = last[kind].bytes + BEFORE;
        const char* other_end = other + last[kind].length;
        int ok_other = last[kind].length > 0 && parse_f64(other, other_end, &want[1]);

        for (int turn = 0; turn < 2 && last[kind].length > 0; turn++) {
            double got[2] = {0.0, 0.0};
            int took = turn ? read_kind(kind, other, other_end, token, end, &got[1], &got[0])
                            : read_kind(kind, token, end, other, other_end, &got[0], &got[1]);
            if (!took) continue;
            n_paired[kind]++;
            if (!ok_now || memcmp(&got[0], &want[0], sizeof(double)) != 0) {
                report(pair_kinds[kind], s, 1, ok_now, &got[0], &want[0]);
            }
            if (!ok_other || memcmp(&got[1], &want[1], sizeof(double)) != 0) {
                report(pair_kinds[kind], "(the one before)", 1, ok_other, &got[1], &want[1]);
            }
        }

        // A pair needs two good ones, so those are mostly kept
        double unused[2];
        if (read_kind(kind, token, end, token, end, &unused[0], &unused[1]) || !below(16)) {
            last[kind] = now;
        }
    }

    // Among three good ids
    char row[BEFORE + 4 * (MAX_TOKEN + 1) + 8];
    uint16_t starts[8];
    int64_t value[4], id = 0;
    int at = 0, place = below(4);
    for (int k = 0; k < 4; k++) {
        starts[2 * k] = (uint16_t) at;
        if (k == place) {
            memcpy(row + at, s, n);
            at += (int) n;
        } else {
            at += sprintf(row + at, "%d", below(100000000));
        }
        row[at++] = ' ';
        starts[2 * k + 1] = (uint16_t) at;
    }
    memset(row + at, '3', 8);
    if (four_ids(row, starts, 2, value)) {
        n_ids++;
        int ok = parse_i64(s, s + n, &id);
        if (!ok || value[place] != id) report("four_ids", s, 1, ok, &value[place], &id);
    }
}

#endif

static void check_f64(const char* s) {
    size_t n = strlen(s);
    double got = 0.0, want = 0.0;

    int ok = parse_f64(s, s + n, &got);

    // Open, as in a row: the same as the token from s to its first separator
    char buf[1100];
    if (n < 1000) {
        const char* limit = with_tail(s, n, buf);
        double got_open = 0.0, got_closed = 0.0;
        int ok_open   = parse_f64_open(buf, limit, &got_open);
        if (limit - buf >= SHORT_ROOM) {
            double got_short;
            n_short += short_f64(buf, &got_short);
        }
        int ok_closed = parse_f64(buf, token_end(buf, limit), &got_closed);
        if (ok_open != ok_closed
            || (ok_open && memcmp(&got_open, &got_closed, sizeof(double)) != 0)) {
            report("f64 open", s, ok_open, ok_closed, &got_open, &got_closed);
        }
    }

#if TJ_HAVE_PAIRS
    check_pairs(s, n);
#endif

    char* stop;
    want = strtod_l(s, &stop, c_locale);
    int ref_ok = (n > 0 && stop == s + n);

    n_checked++;
    if (ok != ref_ok || (ok && memcmp(&got, &want, sizeof(double)) != 0)) {
        report("f64", s, ok, ref_ok, &got, &want);
    }
}

static void check_i64(const char* s) {
    size_t n = strlen(s);
    int64_t got = 0, want = 0;

    int ok = parse_i64(s, s + n, &got);

    char buf[1100];
    if (n < 1000) {
        const char* limit = with_tail(s, n, buf);
        int64_t got_open = 0, got_closed = 0;
        int ok_open   = parse_i64_open(buf, limit, &got_open);
        int ok_closed = parse_i64(buf, token_end(buf, limit), &got_closed);
        if (ok_open != ok_closed || (ok_open && got_open != got_closed)) {
            report("i64 open", s, ok_open, ok_closed, &got_open, &got_closed);
        }
    }

    char* stop;
    errno = 0;
    want = strtoll(s, &stop, 10);
    int ref_ok = (n > 0 && stop == s + n && errno == 0 && !isspace((unsigned char) s[0]));

    n_checked++;
    if (ok != ref_ok || (ok && got != want)) report("i64", s, ok, ref_ok, &got, &want);
}

static void append_digits(char* buf, int count) {
    size_t at = strlen(buf);
    for (int i = 0; i < count; i++) buf[at++] = (char) ('0' + below(10));
    buf[at] = 0;
}

static void random_decimal(char* buf) {
    static const char* signs[] = {"", "", "+", "-"};
    strcpy(buf, signs[below(4)]);

    if (below(4) == 0) strcat(buf, "000");
    append_digits(buf, below(4) == 0 ? below(25) : below(8));

    if (below(3)) {
        strcat(buf, ".");
        append_digits(buf, below(4) == 0 ? below(25) : below(9));
    }

    if (below(2)) {
        strcat(buf, below(2) ? "e" : "E");
        strcat(buf, signs[below(4)]);
        int e = below(4) == 0 ? below(400) : below(30);
        sprintf(buf + strlen(buf), "%d", e);
    }
}

static void random_printed(char* buf) {
    static const char* formats[] = {"%g", "%.6g", "%.8g", "%.10g", "%.15g", "%.16g", "%.17g",
                                    "%e", "%.12e", "%.16e", "%f", "%.3f"};
    double v;
    if (below(2)) {
        uint64_t bits = next_random();
        memcpy(&v, &bits, sizeof(v));
        if (!isfinite(v)) v = 1.5;
    } else {
        v = ((double) (next_random() >> 11) / 9007199254740992.0 - 0.5) * 200.0;
    }

    const char* format = formats[below(12)];
    if (format[strlen(format) - 1] == 'f' && fabs(v) > 1e30) format = "%g";
    snprintf(buf, 400, format, v);
}

/* What the pairs' parsers take, and what they only just refuse: digits around a point */
static void random_short(char* buf) {
    static const char odd[] = "..-+e/:0 9";
    size_t n = (size_t) (1 + below(below(2) ? 10 : below(2) ? 18 : 34));
    strcpy(buf, below(2) ? "-" : "");
    append_digits(buf, (int) n);

    char* first = buf + strlen(buf) - n;
    first[below((int) n)] = '.';
    if (below(8) == 0) first[below((int) n)] = odd[below((int) sizeof(odd) - 1)];
    if (below(4) == 0) sprintf(buf + strlen(buf), "e%c%02d", below(2) ? '-' : '+', below(40));
}

#if defined(__SIZEOF_INT128__)

/*
Halfway between two doubles, or the decimals next to it, with up to 22 digits after the point
and 19 in all: where a value that is off by anything rounds the wrong way.
*/
static void random_halfway(char* buf) {
    int k = below(23);
    unsigned __int128 scaled = (next_random() >> 11 | 1ULL << 52) * 2 + 1;     // 54 bits
    for (int i = 0; i < k; i++) scaled *= 10;

    // Halved until it has 54 to 63 bits
    int bits = 0;
    for (unsigned __int128 v = scaled; v; v >>= 1) bits++;
    int less = bits - 54 - below(10);
    if (less < 0) less = 0;
    uint64_t m = (uint64_t) (scaled >> less) + (uint64_t) below(3) - (less == 0);

    char digits[48];
    int n = sprintf(digits, "%0*llu", k + 1, (unsigned long long) m);
    strcpy(buf, below(2) ? "-" : "");
    if (below(2)) {
        sprintf(buf + strlen(buf), "%.*s.%s", n - k, digits, digits + n - k);
    } else {
        n = sprintf(digits, "%llu", (unsigned long long) m);
        sprintf(buf + strlen(buf), "%c.%se%+03d", digits[0], digits + 1, n - 1 - k);
    }
}

#endif

/* Edges of the fast path */
static void random_boundary(char* buf) {
    static const char* mantissas[] = {"9007199254740991", "9007199254740992", "9007199254740993",
                                      "1", "4503599627370497", "9999999999999999999",
                                      "1844674407370955161", "18446744073709551615"};
    static const int exponents[] = {-23, -22, -21, -1, 0, 1, 21, 22, 23, -308, -323, -324, 308, 309};
    sprintf(buf, "%s%se%d", below(2) ? "" : "-", mantissas[below(8)], exponents[below(14)]);
}

/* Near misses: / and :, digits with the high bit set, and the like */
static void random_near_miss(char* buf) {
    static const unsigned char odd[] = {'/', ':', 0x30 | 0x80, 0x39 | 0x80, 0x20, 0x00 + '0' - 16,
                                        '0' + 16, 0xFF, 0x7F, 0x2F, 0x3A, 0x3F, 0x40, 0x10};
    switch (below(3)) {
        case 0 : random_decimal(buf); break;
        case 1 : random_printed(buf); break;
        default: sprintf(buf, "%lld", (long long) next_random()); break;
    }
    size_t n = strlen(buf);
    if (n == 0) return;
    buf[below((int) n)] = (char) odd[below((int) sizeof(odd))];
    buf[strlen(buf)] = 0;
}

/* Eisel-Lemire cases: long mantissas, subnormals, halfway points, %.17g */
static void random_eisel(char* buf) {
    switch (below(3)) {
        case 0: {
            int digits = 16 + below(4);
            char mantissa[24];
            mantissa[0] = (char) ('1' + below(9));
            for (int k = 1; k < digits; k++) mantissa[k] = (char) ('0' + below(10));
            mantissa[digits] = 0;

            int q = below(4) == 0 ? -345 + below(40) : -330 + below(650);
            if (below(2)) sprintf(buf, "%s%se%d", below(2) ? "" : "-", mantissa, q);
            else sprintf(buf, "%c.%se%d", mantissa[0], mantissa + 1, q + digits - 1);
            break;
        }
        case 1: {
            uint64_t n = (1ULL << 53) + (next_random() % (10000000000000000000ULL - (1ULL << 53)));
            double d = (double) n;
            double up = nextafter(d, INFINITY);
            uint64_t a = (uint64_t) d, b = (uint64_t) up;
            if (b <= a || b >= 10000000000000000000ULL) {
                sprintf(buf, "%llu", (unsigned long long) n);
                break;
            }
            uint64_t half = a / 2 + b / 2;
            half += (uint64_t) below(3) - 1;

            int k = 0;
            while (half % 10 == 0 && half > 0 && below(2)) {
                half /= 10;
                k++;
            }
            sprintf(buf, k ? "%llue%d" : "%llu", (unsigned long long) half, k);
            break;
        }
        default: {
            uint64_t bits = next_random();
            double v;
            memcpy(&v, &bits, sizeof(v));
            if (!isfinite(v)) v = 1e-310;
            snprintf(buf, 400, below(2) ? "%.17g" : "%.16e", v);
            break;
        }
    }
}

static const char* special[] = {
    // Around the smallest normal
    "2.2250738585072011e-308", "2.2250738585072012e-308", "2.2250738585072013e-308",
    "2.225073858507201136057409796709131975934819546351645648e-308",
    "2.2250738585072009e-308", "2.2250738585072014e-308", "-2.2250738585072012e-308",
    "22250738585072012e-324", "2225073858507201e-323", "4.9406564584124654e-324",
    "2.4703282292062327e-324", "2.4703282292062328e-324", "7.4109846876186982e-324",
    // Around the largest double, and halfway points above 2^53
    "1.7976931348623157e308", "1.7976931348623158e308", "1.7976931348623159e308",
    "9007199254740993", "9007199254740995", "18014398509481986", "18014398509481990",
    "9223372036854775807", "9223372036854775808e0", "1844674407370955161e1",
    "inf", "-inf", "+inf", "INF", "Inf", "infinity", "-Infinity", "infin",
    "nan", "-nan", "+nan", "NaN", "NAN", "nan(123)", "nan()", "nanx",
    "0x1p3", "-0x1.8p-2", "0X10", "0x",
    "1e", "1e+", "1e-", "e5", "E5", ".", "-", "+", "+-1", "--1", "1.2.3", "1,5", "1..2",
    ".5", "5.", "-.5", "+.5", "-5.", ".e5", "5.e5", ".5e-5", "0.", "-0", "-0.0", "+0", "0e0",
    "0e99999", "-0e-99999", "00000000000000000000000000000001", "1e-05", "1E+300", "1e308",
    "1e309", "-1e309", "1e-324", "1e-400", "4.9406564584124654e-324",
    "2.2250738585072014e-308", "2.2250738585072011e-308", "1.7976931348623157e308",
    "0.000000000000000000000000000001", "123456789012345678901234567890",
    "1.00000000000000000000000000001", "9223372036854775807", "9223372036854775808",
    "-9223372036854775808", "-9223372036854775809", "18446744073709551616", "007", "-007",
    " 1", "1 ", "1\t", "",
};

static void check_file(const char* path) {
    FILE* f = fopen(path, "r");
    if (!f) {
        printf("cannot open %s\n", path);
        n_failed++;
        return;
    }

    char token[512];
    int64_t before = n_checked;
    while (fscanf(f, "%511s", token) == 1) {
        check_f64(token);
        check_i64(token);
    }
    fclose(f);
    printf("%s: %lld tokens checked\n", path, (long long) ((n_checked - before) / 2));
}

int main(int argc, char** argv) {
    int64_t count = argc > 1 ? atoll(argv[1]) : 10000000;
    char buf[512];

    for (size_t i = 0; i < sizeof(special) / sizeof(special[0]); i++) {
        check_f64(special[i]);
        check_i64(special[i]);
    }

    for (int64_t i = 0; i < count; i++) {
        switch (below(9)) {
            case 0 : random_decimal(buf);   break;
            case 1 : random_printed(buf);   break;
            case 2 : random_boundary(buf);  break;
            case 3 : random_near_miss(buf); break;
            case 4 : random_eisel(buf);     break;
            case 5 :
            case 6 : random_short(buf);     break;
#if defined(__SIZEOF_INT128__)
            case 7 : random_halfway(buf);   break;
#endif
            default:
                sprintf(buf, "%lld", (long long) next_random() >> below(64));
                if (below(4) == 0) buf[0] = '-';
                break;
        }
        check_f64(buf);
        check_i64(buf);
    }
    printf("random: %lld strings checked\n", (long long) count);

    for (int i = 2; i < argc; i++) check_file(argv[i]);

    printf("short_f64 took %lld tokens\n", (long long) n_short);
#if TJ_HAVE_PAIRS
    for (int kind = 0; kind < 5; kind++) {
        printf("%s took %lld pairs\n", pair_kinds[kind], (long long) n_paired[kind]);
    }
    printf("four_ids took %lld tokens\n", (long long) n_ids);
#endif
    printf("Eisel-Lemire decided %lld tokens and gave %lld to strtod\n", el_decided, el_gave_up);
    printf("%lld checks, %lld mismatches\n", (long long) n_checked, (long long) n_failed);
    return n_failed ? 1 : 0;
}
