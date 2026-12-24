// Copyright (c) 2026 Faris Muhammad
// SPDX-License-Identifier: MIT

/*
parse_f64 against strtod_l and parse_i64 against strtoll, bit for bit. Each string is also
read open, as in a row, with random bytes after it: the same as reading it to its separator.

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
static int64_t  n_paired  = 0;
static int64_t  n_wide    = 0;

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

/* pair_f64 on the last token and this one, either way round: what it takes, parse_f64 gives */
static void check_pair(const char* s, const char* token, const char* limit) {
    static char last[1100];
    static size_t last_size = 0;
    size_t size = (size_t) (limit - token);

    if (last_size >= SHORT_ROOM && size >= SHORT_ROOM) {
        const char* ends[2]   = {last + last_size, limit};
        const char* tokens[2] = {last, token};
        for (int first = 0; first < 2; first++) {
            double got[2] = {0.0, 0.0};
            if (!pair_f64(tokens[first], tokens[!first], &got[0], &got[1])) continue;
            n_paired++;
            for (int k = 0; k < 2; k++) {
                int i = k ? !first : first;
                double want = 0.0;
                int ok = parse_f64(tokens[i], token_end(tokens[i], ends[i]), &want);
                if (!ok || memcmp(&got[k], &want, sizeof(double)) != 0) {
                    const char* name = i ? s : "(the one before)";
                    report("f64 pair", name, 1, ok, &got[k], &want);
                }
            }
        }
    }

    // A pair needs two good ones, so those are mostly kept
    double unused[2];
    int good = size >= SHORT_ROOM && pair_f64(token, token, &unused[0], &unused[1]);
    if (!good && below(16)) return;
    memcpy(last, token, size);
    last_size = size;
}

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
        check_pair(s, buf, limit);

        double got_wide = 0.0;
        if (limit - buf >= SHORT_ROOM && wide_f64(buf, &got_wide)) {
            n_wide++;
            double want_wide = 0.0;
            int ok_wide = parse_f64(buf, token_end(buf, limit), &want_wide);
            if (!ok_wide || memcmp(&got_wide, &want_wide, sizeof(double)) != 0) {
                report("f64 wide", s, 1, ok_wide, &got_wide, &want_wide);
            }
        }
        int ok_closed = parse_f64(buf, token_end(buf, limit), &got_closed);
        if (ok_open != ok_closed
            || (ok_open && memcmp(&got_open, &got_closed, sizeof(double)) != 0)) {
            report("f64 open", s, ok_open, ok_closed, &got_open, &got_closed);
        }
    }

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
        int64_t id = limit - buf >= SHORT_ROOM ? short_id(buf) : 0;
        if (id && (!ok_closed || id != got_closed)) {
            report("i64 id", s, 1, ok_closed, &id, &got_closed);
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

/* What pair_f64 and wide_f64 take, and what they only just refuse: digits around a point */
static void random_short(char* buf) {
    static const char odd[] = "..-+e/:0 9";
    size_t n = (size_t) (1 + below(below(2) ? 10 : 18));
    strcpy(buf, below(2) ? "-" : "");
    append_digits(buf, (int) n);

    char* first = buf + strlen(buf) - n;
    first[below((int) n)] = '.';
    if (below(8) == 0) first[below((int) n)] = odd[below((int) sizeof(odd) - 1)];
}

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
        switch (below(8)) {
            case 0 : random_decimal(buf);   break;
            case 1 : random_printed(buf);   break;
            case 2 : random_boundary(buf);  break;
            case 3 : random_near_miss(buf); break;
            case 4 : random_eisel(buf);     break;
            case 5 :
            case 6 : random_short(buf);     break;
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
    printf("pair_f64 took %lld pairs\n", (long long) n_paired);
    printf("wide_f64 took %lld tokens\n", (long long) n_wide);
    printf("Eisel-Lemire decided %lld tokens and gave %lld to strtod\n", el_decided, el_gave_up);
    printf("%lld checks, %lld mismatches\n", (long long) n_checked, (long long) n_failed);
    return n_failed ? 1 : 0;
}
