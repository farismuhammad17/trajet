// Copyright (c) 2026 Faris Muhammad
// SPDX-License-Identifier: MIT

/*
The SIMD row scanner against the scalar one: same rows, token starts and skip_lines results. And
next_tokens, which lists every token whatever its row, against the scalar one's tokens.
Each buffer ends right before an unreadable page, so any overread crashes.

    tests/fuzz_scan [count]
*/

#define _GNU_SOURCE

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

#include "../src/scan.h"

#define MAX_LEN         1024
#define MAX_REPORTS     20
#define MAX_CAP         16
#define CANARY          8   // Slots past the SIMD scanner's slack that must stay untouched

static uint64_t rng_state = 0x2545F4914F6CDD1DULL;
static int64_t  n_failed  = 0;

static uint64_t next_random(void) {
    rng_state ^= rng_state >> 12;
    rng_state ^= rng_state << 25;
    rng_state ^= rng_state >> 27;
    return rng_state * 0x2545F4914F6CDD1DULL;
}

static int below(int n) {
    return (int) (next_random() % (uint64_t) n);
}

static void report(const char* what, const char* buf, size_t len, int64_t row) {
    n_failed++;
    if (n_failed > MAX_REPORTS) return;

    printf("MISMATCH %s, row %lld of a %zu byte buffer:", what, (long long) row, len);
    for (size_t k = 0; k < len && k < 160; k++) printf(" %02x", (unsigned char) buf[k]);
    printf("\n");
}

static char random_byte(int style) {
    static const char dump_bytes[] = "0123456789.-+eE    \t\n";
    static const char edge_bytes[] = {' ', '\t', '\r', '\n', '\v', '\f', '\0', 'x', (char) 0x80,
                                      (char) 0xff, (char) 0x20, (char) 0x0a, (char) 0x09};

    switch (style) {
        case 0 : return dump_bytes[below((int) sizeof(dump_bytes) - 1)];
        case 1 : return edge_bytes[below((int) sizeof(edge_bytes))];
        default: return (char) below(256);
    }
}

/* Dump-like rows: numbers, runs of spaces, CRLF, blank lines */
static void dump_like(char* buf, size_t len) {
    size_t k = 0;
    while (k < len) {
        int kind = below(10);
        if (kind < 6) {
            int digits = 1 + below(12);
            for (int d = 0; d < digits && k < len; d++) buf[k++] = (char) ('0' + below(10));
        } else if (kind < 8) {
            int spaces = 1 + below(3);
            for (int d = 0; d < spaces && k < len; d++) buf[k++] = below(8) ? ' ' : '\t';
        } else if (kind == 8) {
            if (below(3) == 0 && k < len) buf[k++] = '\r';
            if (k < len) buf[k++] = '\n';
        } else {
            buf[k++] = below(2) ? '.' : '-';
        }
    }
}

static void check_buffer(const char* p, size_t len) {
    int64_t rows = 0;
    for (size_t k = 0; k < len; k++) rows += (p[k] == '\n');
    if (len > 0 && p[len - 1] != '\n') rows++;

    scanner_t scalar, simd;
    scanner_init(&scalar, p, p + len);
    scanner_init(&simd, p, p + len);
    scalar.simd = 0;
    simd.simd   = 1;

    const char* starts_a[MAX_CAP];
    const char* starts_b[MAX_CAP + SCAN_SLACK + CANARY];

    for (int64_t r = 0; r < rows; r++) {
        int cap = below(MAX_CAP + 1);
        for (int t = cap + SCAN_SLACK; t < cap + SCAN_SLACK + CANARY; t++) starts_b[t] = p;

        int a = scan_row_scalar(&scalar, starts_a, cap);
        int b = scan_row_simd(&simd, starts_b, cap);

        for (int t = cap + SCAN_SLACK; t < cap + SCAN_SLACK + CANARY; t++) {
            if (starts_b[t] != p) {
                report("write past the slack", p, len, r);
                return;
            }
        }

        if (a != b) {
            report("token count", p, len, r);
            return;
        }
        for (int t = 0; t < a && t < cap; t++) {
            if (starts_a[t] != starts_b[t]) {
                report("token position", p, len, r);
                return;
            }
        }
    }
}

/* Batches of random sizes, dropped as next_batch does, with and without bytes past the end */
static void check_tokens(const char* p, size_t len, size_t readable) {
    if (len == 0 || p[len - 1] != '\n') return;     // What scan_row_scalar needs to see the end

    static uint16_t starts[MAX_LEN + TOKENS_SLACK + CANARY];
    tokens_t t;
    tokens_init(&t, p, p + len, p + len + readable);
    t.simd = below(4) != 0;

    const char* q = p;
    const char* end = p + len;
    const char* token_end = p;
    int more = 1;
    while (more) {
        drop_used(&t, starts);
        int want = 1 + below(200);
        int most = t.have > want ? t.have : want;
        for (int k = 0; k < CANARY; k++) starts[most + TOKENS_SLACK + k] = 0xABCD;
        next_tokens(&t, starts, want);
        for (int k = 0; k < CANARY; k++) {
            if (starts[most + TOKENS_SLACK + k] != 0xABCD) {
                report("next_tokens writes past the slack", p, len, k);
                return;
            }
        }

        more = t.have >= want;
        t.used = more ? 1 + below(t.have) : t.have;
        for (int k = 0; k < t.used; k++) {
            while (q < end && (is_ws(*q) || *q == '\n')) q++;
            if (q == end || t.base + starts[k] != q) {
                report("next_tokens", p, len, k);
                return;
            }
            for (token_end = q; token_end < end && !is_ws(*token_end) && *token_end != '\n';) {
                token_end++;
            }
            q = token_end;
        }
    }
    while (q < end && (is_ws(*q) || *q == '\n')) q++;
    if (q != end) report("next_tokens stops early", p, len, 0);
}

static void check_skip(const char* p, size_t len) {
    int64_t lines = 0;
    for (size_t k = 0; k < len; k++) lines += (p[k] == '\n');

    // Every count for a few lines; for many, the last few and 40 at random
    int64_t tries = lines <= 40 ? lines + 3 : 45;
    for (int64_t t = 0; t < tries; t++) {
        int64_t n = lines <= 40 ? t : t < 5 ? lines - 2 + t : below((int) lines + 3);
        int64_t found_a, found_b;
        const char* a = skip_lines_scalar(p, p + len, n, &found_a);
        const char* b = skip_lines_simd(p, p + len, n, &found_b);
        if (a != b || found_a != found_b) {
            report("skip_lines", p, len, n);
            return;
        }
    }
}

/* count_lines, and skip_lines stepping over blocks of a random size from a random start */
static void check_counted(const char* p, size_t len) {
    int64_t block = 1 + below(below(2) ? 64 : 2048);
    int64_t n_blocks = (int64_t) len / block + 1;
    int64_t* counts = malloc((size_t) n_blocks * sizeof(int64_t));
    if (!counts) return;

    for (int64_t b = 0; b < n_blocks; b++) {
        int64_t lo = b * block, hi = lo + block < (int64_t) len ? lo + block : (int64_t) len;
        counts[b] = 0;
        for (int64_t k = lo; k < hi; k++) counts[b] += (p[k] == '\n');
    }

    for (int t = 0; t < 12; t++) {
        size_t from = len ? (size_t) below((int) len + 1) : 0;
        size_t to   = from + (len > from ? (size_t) below((int) (len - from) + 1) : 0);
        int64_t lines = 0;
        for (size_t k = from; k < to; k++) lines += (p[k] == '\n');
        if (count_lines(p + from, p + to) != lines) {
            report("count_lines", p, len, (int64_t) from);
            break;
        }

        int64_t n = below(4) ? below((int) lines + 3) : lines - 1 + below(3);
        if (n < 0) n = 0;
        int64_t found_a, found_b;
        const char* a = skip_lines_scalar(p + from, p + to, n, &found_a);
        const char* b = skip_lines_counted(p, counts, block, p + from, p + to, n, &found_b);
        if (a != b || found_a != found_b) {
            report("skip_lines_counted", p, len, n);
            break;
        }
    }
    free(counts);
}

static void check_classify(const char* p) {
    uint64_t sep_a, newline_a, sep_b, newline_b;
    classify_scalar(p, &sep_a, &newline_a);
    classify(p, &sep_b, &newline_b);

    if (sep_a != sep_b || newline_a != newline_b) report("classify", p, BLOCK, 0);
    if (TJ_HAVE_SIMD && separators(p) != sep_a) report("separators", p, BLOCK, 0);
}

int main(int argc, char** argv) {
    int64_t count = argc > 1 ? atoll(argv[1]) : 2000000;

    if (!TJ_HAVE_SIMD) {
        printf("no SIMD scanner in this build, nothing to compare\n");
        return 0;
    }

    // Followed by a page that faults on any access
    long page = sysconf(_SC_PAGESIZE);
    size_t area = ((MAX_LEN + BLOCK) / (size_t) page + 1) * (size_t) page;
    char* map = mmap(NULL, area + (size_t) page, PROT_READ | PROT_WRITE,
                     MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (map == MAP_FAILED || mprotect(map + area, (size_t) page, PROT_NONE) != 0) {
        printf("cannot set up the guard page\n");
        return 1;
    }
    char* guard = map + area;

    static const size_t edge_lengths[] = {0, 1, 2, 31, 32, 33, 63, 64, 65, 127, 128, 129, 191,
                                          192, 193, 255, 256, 257};

    int n_edges = (int) (sizeof(edge_lengths) / sizeof(edge_lengths[0]));

    for (int64_t i = 0; i < count; i++) {
        size_t len = below(4) == 0 ? edge_lengths[below(n_edges)] : (size_t) below(MAX_LEN + 1);

        char* p = guard - len - (below(2) ? 0 : (size_t) below(BLOCK));
        for (char* q = p + len; q < guard; q++) *q = random_byte(0);

        // 4 and 5 fill skip_lines' byte lanes: mostly newlines, then nothing else
        int style = below(6);
        if (style == 3) {
            dump_like(p, len);
        } else if (style == 4) {
            for (size_t k = 0; k < len; k++) p[k] = below(16) ? '\n' : random_byte(0);
        } else if (style == 5) {
            memset(p, '\n', len);
        } else {
            for (size_t k = 0; k < len; k++) p[k] = random_byte(style);
        }
        if (len > 0 && below(2)) p[len - 1] = '\n';

        check_buffer(p, len);
        check_tokens(p, len, below(2) ? 0 : (size_t) (guard - p) - len);
        check_skip(p, len);
        check_counted(p, len);

        if (i % 4 == 0) {
            char block[BLOCK];
            int style2 = below(3);
            for (int k = 0; k < BLOCK; k++) block[k] = random_byte(style2);
            check_classify(block);
        }
    }

    printf("%lld buffers checked, %lld mismatches\n", (long long) count, (long long) n_failed);
    munmap(map, area + (size_t) page);
    return n_failed ? 1 : 0;
}
