// Copyright (c) 2026 Faris Muhammad
// SPDX-License-Identifier: MIT

#define _GNU_SOURCE

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <time.h>

#include "parse.h"
#include "platform.h"
#include "scan.h"

#include "trajet.h"

#define INDEX_MAGIC     "TJINDEX2"     // 1.0 read general triclinic boxes wrongly
#define INDEX_MIN_AGE   2       // Seconds unchanged before an index is saved
#define COUNT_BLOCK     65536   // Bytes per newline count, for the threaded index pass
// Blocks a thread maps, counts and releases together, 4 MB: threads releasing pages at once
// hold each other up, for seconds with 1 MB pieces, and larger ones only take more memory
#define STRIP_BLOCKS    64

typedef struct {
    int64_t offset;         // First byte of the frame
    int64_t atoms_offset;   // First byte of the atom rows
    int64_t atoms_line;     // From 1
    int64_t end;            // One past the last atom row
    int64_t timestep;
    int64_t n_atoms;
    int64_t cols_offset;    // After "ITEM: ATOMS"
    int64_t cols_len;
    double  box[9];         // (lo, hi, tilt) for x, y, z
    int     triclinic;
} tj_frame_t;

struct tj_file {
    const char* data;
    int64_t     size;
    tj_frame_t* frames;
    int64_t     n_frames;
    int64_t     capacity;
    int64_t     n_truncated;
    int64_t     error_line;
    int64_t     page_size;
    int         mapped;     // 0 for memory from tj_open_memory, which page hints must not touch
};

typedef struct {
    int64_t id;
    int64_t row;
} id_row_t;

typedef struct {
    char    magic[8];
    int64_t frame_size;     // So another build's layout is never trusted
    int64_t size;           // Of the dump
    int64_t mtime_sec;
    int64_t mtime_nsec;
    int64_t n_frames;
    int64_t n_truncated;
} index_header_t;

static const char* errors[] = {
    "ok",
    "cannot open file",
    "cannot map file",
    "out of memory",
    "malformed dump header",
    "frame index out of range",
    "output array too small for this frame",
    "atom row has wrong number of values or an unparsable number",
    "atom id is invalid or repeated",
    "invalid or duplicate column index",
    "a selected atom id is not in this frame",
    "a text value is longer than the space given for it",
    ("general triclinic boxes (BOX BOUNDS abc origin, from dump_modify triclinic/general) "
     "are not supported"),
};

__attribute__((constructor)) static void init_simd(void) {
    const char* value = getenv("TRAJET_SIMD");
    if (value && strcmp(value, "0") == 0) simd_enabled = 0;
}

/* Turns the SIMD scanner on (1) or off (0), -1 to ask; both give the same result */
int tj_simd(int enable) {
    if (enable >= 0) simd_enabled = enable && TJ_HAVE_SIMD;
    return simd_enabled;
}

const char* tj_strerror(int err) {
    if (err < 0 || err >= (int) (sizeof(errors) / sizeof(errors[0]))) return "unknown error";
    return errors[err];
}

static int starts_with(const char* p, const char* eol, const char* s) {
    size_t n = strlen(s);
    return (size_t) (eol - p) >= n && memcmp(p, s, n) == 0;
}

static int line_has(const char* p, const char* eol, const char* s) {
    size_t n = strlen(s);
    for (const char* q = p; q + n <= eol; q++) {
        if (memcmp(q, s, n) == 0) return 1;
    }
    return 0;
}

static int line_i64(const char* p, const char* eol, int64_t* value) {
    const char* token_end;
    const char* token = next_token(p, eol, &token_end);
    return token && parse_i64(token, token_end, value);
}

static int push_frame(tj_file* file, const tj_frame_t* frame) {
    if (file->n_frames == file->capacity) {
        int64_t capacity = file->capacity ? file->capacity * 2 : 64;
        tj_frame_t* frames = realloc(file->frames, (size_t) capacity * sizeof(*frames));
        if (!frames) return TJ_ENOMEM;

        file->frames   = frames;
        file->capacity = capacity;
    }
    file->frames[file->n_frames++] = *frame;
    return TJ_OK;
}

/* Drops the frame's pages from this process; they stay in the page cache */
static void release_range(const tj_file* file, int64_t start, int64_t end) {
    if (!file->mapped) return;
    int64_t page = file->page_size;
    int64_t lo = (start + page - 1) / page * page;
    int64_t hi = (end == file->size) ? end : end / page * page;
    if (hi > lo) drop_pages(file->data + lo, hi - lo);
}

/* Maps a frame's pages in one call instead of one fault at a time */
static void map_range(const tj_file* file, int64_t start, int64_t end) {
    if (!file->mapped) return;
    int64_t page = file->page_size;
    int64_t lo = start / page * page;
    if (end > lo) fetch_pages(file->data + lo, end - lo);
}

typedef struct {
    const tj_file* file;
    int64_t*       counts;
    int64_t        first;      // Blocks [first, last)
    int64_t        last;
} count_job_t;

static void count_blocks(void* arg) {
    const count_job_t* job  = arg;
    const tj_file*     file = job->file;

    for (int64_t strip = job->first; strip < job->last; strip += STRIP_BLOCKS) {
        int64_t stop = strip + STRIP_BLOCKS < job->last ? strip + STRIP_BLOCKS : job->last;
        int64_t lo   = strip * COUNT_BLOCK;
        int64_t hi   = stop * COUNT_BLOCK < file->size ? stop * COUNT_BLOCK : file->size;

        map_range(file, lo, hi);
        for (int64_t b = strip; b < stop; b++) {
            int64_t end = (b + 1) * COUNT_BLOCK < hi ? (b + 1) * COUNT_BLOCK : hi;
            job->counts[b] = count_lines(file->data + b * COUNT_BLOCK, file->data + end);
        }
        if (DROP_INDEXED_PAGES) release_range(file, lo, hi);
    }
}

/*
The newlines in every COUNT_BLOCK bytes, counted on up to threads threads: the pass that
reads the whole file. NULL if one thread would do, or on no memory.
*/
static int64_t* count_newlines(const tj_file* file, int threads) {
    int64_t n_blocks = (file->size + COUNT_BLOCK - 1) / COUNT_BLOCK;
    int64_t n_strips = (n_blocks + STRIP_BLOCKS - 1) / STRIP_BLOCKS;
    if (threads > n_strips) threads = (int) n_strips;
    if (threads < 2) return NULL;

    int64_t*     counts = malloc((size_t) n_blocks * sizeof(*counts));
    count_job_t* jobs   = malloc((size_t) threads * sizeof(*jobs));
    task_t*      tasks  = malloc((size_t) threads * sizeof(*tasks));
    if (!counts || !jobs || !tasks) {
        free(counts);
        free(jobs);
        free(tasks);
        return NULL;
    }

    // Whole strips to each thread; this one takes the first share
    for (int t = 0; t < threads; t++) {
        jobs[t].file   = file;
        jobs[t].counts = counts;
        jobs[t].first  = n_strips * t / threads * STRIP_BLOCKS;
        jobs[t].last   = n_strips * (t + 1) / threads * STRIP_BLOCKS;
        if (jobs[t].last > n_blocks) jobs[t].last = n_blocks;
        tasks[t].run   = count_blocks;
        tasks[t].arg   = &jobs[t];
    }
    for (int t = 1; t < threads; t++) start_task(&tasks[t]);
    count_blocks(&jobs[0]);
    for (int t = 1; t < threads; t++) wait_task(&tasks[t]);

    free(jobs);
    free(tasks);
    return counts;
}

/*
One pass that records where every frame starts, its header values and where its rows end.
Atom rows are stepped over, not parsed: by counts when there are any, block by block, else
line by line. A frame cut off by the end of the file is dropped.
*/
static int index_frames(tj_file* file, const int64_t* counts) {
    const char* p   = file->data;
    const char* end = file->data + file->size;
    int64_t line     = 0;
    int64_t released = 0;

    while (p < end) {
        const char* eol = line_end(p, end);
        const char* unused;
        if (!next_token(p, eol, &unused)) {
            p = eol + 1;
            line++;
            continue;
        }

        tj_frame_t frame;
        memset(&frame, 0, sizeof(frame));
        frame.offset = p - file->data;
        int got_timestep = 0, got_n_atoms = 0, got_box = 0, truncated = 0;

        while (1) {
            if (p >= end) {
                truncated = 1;
                break;
            }
            eol = line_end(p, end);
            line++;
            if (!starts_with(p, eol, "ITEM:")) {
                file->error_line = line;
                return TJ_EFORMAT;
            }

            const char* key = p + 5;
            while (key < eol && is_ws(*key)) key++;

            const char* value = eol + 1;
            if (value > end) {
                truncated = 1;
                break;
            }

            if (starts_with(key, eol, "ATOMS")) {
                frame.cols_offset  = (key + 5) - file->data;
                frame.cols_len     = eol - (key + 5);
                frame.atoms_offset = value - file->data;
                frame.atoms_line   = line + 1;
                p = value;
                break;
            }

            if (starts_with(key, eol, "BOX BOUNDS")) {
                frame.triclinic = line_has(key, eol, "xy");
                if (line_has(key, eol, "abc")) {
                    file->error_line = line;
                    return TJ_EBOX;
                }
                const char* q = value;

                for (int k = 0; k < 3; k++) {
                    if (q >= end) {
                        truncated = 1;
                        break;
                    }
                    const char* q_eol = line_end(q, end);
                    line++;

                    const char* token = q;
                    const char* token_end;
                    int n_values = frame.triclinic ? 3 : 2;
                    for (int m = 0; m < n_values; m++) {
                        token = next_token(token, q_eol, &token_end);
                        if (!token || !parse_f64(token, token_end, &frame.box[k * 3 + m])) {
                            file->error_line = line;
                            return TJ_EFORMAT;
                        }
                        token = token_end;
                    }
                    // More numbers than the header says is a box we don't know
                    if (next_token(token, q_eol, &token_end)) {
                        file->error_line = line;
                        return TJ_EFORMAT;
                    }
                    q = q_eol + 1;
                }
                if (truncated) break;

                got_box = 1;
                p = q;
                continue;
            }

            if (value >= end) {
                truncated = 1;
                break;
            }
            const char* value_eol = line_end(value, end);
            line++;

            if (starts_with(key, eol, "TIMESTEP")) {
                if (!line_i64(value, value_eol, &frame.timestep)) {
                    file->error_line = line;
                    return TJ_EFORMAT;
                }
                got_timestep = 1;
            } else if (starts_with(key, eol, "NUMBER OF ATOMS")) {
                if (!line_i64(value, value_eol, &frame.n_atoms) || frame.n_atoms < 0) {
                    file->error_line = line;
                    return TJ_EFORMAT;
                }
                got_n_atoms = 1;
            }
            p = value_eol + 1;
        }

        if (truncated) {
            file->n_truncated++;
            break;
        }
        if (!got_timestep || !got_n_atoms || !got_box) {
            file->error_line = line;
            return TJ_EFORMAT;
        }

        // The last row of the file may have no newline
        int64_t found;
        const char* rows_end = counts
            ? skip_lines_counted(file->data, counts, COUNT_BLOCK, p, end, frame.n_atoms, &found)
            : skip_lines(p, end, frame.n_atoms, &found);
        if (found == frame.n_atoms) {
            p = rows_end;
        } else if (found == frame.n_atoms - 1 && rows_end < end) {
            p = end;
        } else {
            truncated = 1;
        }
        line += frame.n_atoms;

        if (truncated) {
            file->n_truncated++;
            break;
        }

        frame.end = p - file->data;
        int err = push_frame(file, &frame);
        if (err) return err;

        if (DROP_INDEXED_PAGES) release_range(file, released, frame.end);
        released = frame.end / file->page_size * file->page_size;
    }

    if (DROP_INDEXED_PAGES) release_range(file, released, file->size);
    return TJ_OK;
}

static int build_index(tj_file* file, int threads) {
    int64_t* counts = count_newlines(file, threads);
    int err = index_frames(file, counts);
    free(counts);
    return err;
}

static int frames_fit(const tj_file* file, const tj_frame_t* frames, int64_t n) {
    int64_t previous_end = 0;
    for (int64_t k = 0; k < n; k++) {
        const tj_frame_t* f = &frames[k];
        if (f->offset < previous_end || f->atoms_offset <= f->offset) return 0;
        if (f->end < f->atoms_offset || f->end > file->size || f->n_atoms < 0) return 0;
        if (f->cols_offset < f->offset || f->cols_len < 0) return 0;
        if (f->cols_offset + f->cols_len >= f->atoms_offset) return 0;
        previous_end = f->end;
    }

    const char* data = file->data;
    const char* end  = data + file->size;
    if (n > 0 && !starts_with(data + frames[0].offset, end, "ITEM: TIMESTEP")) return 0;
    if (n > 0 && !starts_with(data + frames[n - 1].offset, end, "ITEM: TIMESTEP")) return 0;
    return 1;
}

/* Loads a saved index if its dump has the same size and modification time */
static int load_index(tj_file* file, const char* index_path, const file_stamp_t* stamp) {
    FILE* f = open_stream(index_path, "rb");
    if (!f) return 0;

    index_header_t header;
    int ok = fread(&header, sizeof(header), 1, f) == 1
          && memcmp(header.magic, INDEX_MAGIC, sizeof(header.magic)) == 0
          && header.frame_size == (int64_t) sizeof(tj_frame_t)
          && header.size == file->size
          && header.mtime_sec == stamp->mtime_sec
          && header.mtime_nsec == stamp->mtime_nsec
          && header.n_frames > 0 && header.n_frames <= file->size
          && header.n_truncated >= 0;

    tj_frame_t* frames = NULL;
    if (ok) {
        size_t n = (size_t) header.n_frames;
        frames = malloc(n * sizeof(*frames));
        ok = frames && fread(frames, sizeof(*frames), n, f) == n && fgetc(f) == EOF;
    }
    fclose(f);

    if (!ok || !frames_fit(file, frames, header.n_frames)) {
        free(frames);
        return 0;
    }

    file->frames      = frames;
    file->n_frames    = header.n_frames;
    file->capacity    = header.n_frames;
    file->n_truncated = header.n_truncated;
    return 1;
}

/*
Saves the index, best effort. Not for a dump changed in the last INDEX_MIN_AGE seconds,
whose next change could keep the same modification time. Renamed into place.
*/
static void save_index(const tj_file* file, const char* index_path, const file_stamp_t* stamp) {
    if (file->n_frames == 0 || (int64_t) time(NULL) - stamp->mtime_sec < INDEX_MIN_AGE) return;

    size_t n = strlen(index_path) + 32;
    char* tmp_path = malloc(n);
    if (!tmp_path) return;
    snprintf(tmp_path, n, "%s.%ld.tmp", index_path, process_id());

    index_header_t header;
    memset(&header, 0, sizeof(header));
    memcpy(header.magic, INDEX_MAGIC, sizeof(header.magic));
    header.frame_size  = sizeof(tj_frame_t);
    header.size        = file->size;
    header.mtime_sec   = stamp->mtime_sec;
    header.mtime_nsec  = stamp->mtime_nsec;
    header.n_frames    = file->n_frames;
    header.n_truncated = file->n_truncated;

    FILE* f = open_stream(tmp_path, "wb");
    if (f) {
        size_t frames = (size_t) file->n_frames;
        int ok = fwrite(&header, sizeof(header), 1, f) == 1
              && fwrite(file->frames, sizeof(tj_frame_t), frames, f) == frames;
        ok = (fclose(f) == 0) && ok;
        if (ok) replace_file(tmp_path, index_path);
        else remove_file(tmp_path);
    }
    free(tmp_path);
}

tj_file* tj_open(const char* path, int* err) {
    return tj_open_cached(path, NULL, err);
}

/* tj_open, reusing or saving the index at index_path (NULL for none) */
tj_file* tj_open_cached(const char* path, const char* index_path, int* err) {
    return tj_open_threads(path, index_path, 1, err);
}

/* tj_open_cached, the index built on up to threads threads; the same index either way */
tj_file* tj_open_threads(const char* path, const char* index_path, int threads, int* err) {
    *err = TJ_OK;

    tj_file* file = calloc(1, sizeof(*file));
    if (!file) {
        *err = TJ_ENOMEM;
        return NULL;
    }

    file_stamp_t stamp = {0, 0, 0};
    int e = TJ_OK;
    file->data      = map_file(path, &stamp, &e);
    file->size      = stamp.size;
    file->page_size = page_size();
    file->mapped    = 1;
    if (e) {
        *err = e;
        free(file);
        return NULL;
    }

    if (file->size > 0) {
        if (index_path && load_index(file, index_path, &stamp)) return file;

        e = build_index(file, threads);
        if (e) {
            *err = e;
            tj_close(file);
            return NULL;
        }
        if (index_path) save_index(file, index_path, &stamp);
    }
    return file;
}

/*
Indexes size bytes at data, which stay the caller's and must outlive the handle. With more,
the data goes on past the end (a stream read in pieces): only whole lines are indexed, and
a frame cut off at the end is counted as truncated; tj_indexed_end says where it starts.
*/
tj_file* tj_open_memory(const char* data, int64_t size, int more, int* err) {
    *err = TJ_OK;

    tj_file* file = calloc(1, sizeof(*file));
    if (!file) {
        *err = TJ_ENOMEM;
        return NULL;
    }

    if (more) {
        while (size > 0 && data[size - 1] != '\n') size--;
    }
    file->data      = data;
    file->size      = size;
    file->page_size = page_size();

    if (size > 0) {
        int e = build_index(file, 1);
        if (e) {
            *err = e;
            tj_close(file);
            return NULL;
        }
    }
    return file;
}

/* Bytes and lines up to the end of the last whole frame: where the next piece starts */
int64_t tj_indexed_end(const tj_file* file, int64_t* lines) {
    if (file->n_frames == 0) {
        *lines = 0;
        return 0;
    }
    const tj_frame_t* last = &file->frames[file->n_frames - 1];
    *lines = last->atoms_line - 1 + last->n_atoms;
    return last->end;
}

void tj_close(tj_file* file) {
    if (!file) return;
    if (file->mapped && file->data) unmap_file(file->data, file->size);
    free(file->frames);
    free(file);
}

int64_t tj_nframes(const tj_file* file) {
    return file->n_frames;
}

int64_t tj_ntruncated(const tj_file* file) {
    return file->n_truncated;
}

int64_t tj_error_line(const tj_file* file) {
    return file ? file->error_line : 0;
}

int tj_frame_info(const tj_file* file, int64_t i, int64_t* timestep, int64_t* n_atoms,
                  double* box, int* triclinic) {
    if (i < 0 || i >= file->n_frames) return TJ_ERANGE;

    const tj_frame_t* frame = &file->frames[i];
    *timestep  = frame->timestep;
    *n_atoms   = frame->n_atoms;
    *triclinic = frame->triclinic;
    memcpy(box, frame->box, sizeof(frame->box));
    return TJ_OK;
}

/* Returns the length, or the size buf needs */
int64_t tj_frame_columns(const tj_file* file, int64_t i, char* buf, int64_t cap) {
    if (i < 0 || i >= file->n_frames) return -TJ_ERANGE;

    const tj_frame_t* frame = &file->frames[i];
    const char* p = file->data + frame->cols_offset;
    const char* e = p + frame->cols_len;
    while (p < e && is_ws(*p)) p++;
    while (e > p && is_ws(e[-1])) e--;

    int64_t n = e - p;
    if (cap < n + 1) return n + 1;

    memcpy(buf, p, (size_t) n);
    buf[n] = 0;
    return n;
}

static int count_columns(const tj_frame_t* frame, const char* data, int* id_col) {
    const char* p = data + frame->cols_offset;
    const char* e = p + frame->cols_len;
    const char* token_end;
    int n = 0;

    *id_col = -1;
    while ((p = next_token(p, e, &token_end))) {
        if (token_end - p == 2 && p[0] == 'i' && p[1] == 'd') *id_col = n;
        n++;
        p = token_end;
    }
    return n;
}

/* File column -> output column, -1 when not wanted */
static int32_t* map_columns(const int32_t* cols, int32_t n_cols, int total, int* err) {
    if (n_cols < 0) {
        *err = TJ_ECOLUMN;
        return NULL;
    }

    int32_t* wanted = malloc((size_t) (total > 0 ? total : 1) * sizeof(*wanted));
    if (!wanted) {
        *err = TJ_ENOMEM;
        return NULL;
    }

    for (int j = 0; j < total; j++) wanted[j] = -1;
    for (int32_t k = 0; k < n_cols; k++) {
        if (cols[k] < 0 || cols[k] >= total || wanted[cols[k]] != -1) {
            free(wanted);
            *err = TJ_ECOLUMN;
            return NULL;
        }
        wanted[cols[k]] = k;
    }
    return wanted;
}

static int cmp_id_row(const void* a, const void* b) {
    const id_row_t* x = a;
    const id_row_t* y = b;
    if (x->id != y->id) return x->id < y->id ? -1 : 1;
    return x->row < y->row ? -1 : (x->row > y->row);
}

/* Sorts rows by id: placed directly when ids are dense and unique, else stable qsort */
static int sort_rows(void* out, int64_t n, int32_t n_cols, const int64_t* ids) {
    if (n <= 1 || n_cols == 0) return TJ_OK;

    int64_t lo = ids[0], hi = ids[0];
    for (int64_t r = 1; r < n; r++) {
        if (ids[r] < lo) lo = ids[r];
        if (ids[r] > hi) hi = ids[r];
    }

    size_t row_bytes = (size_t) n_cols * sizeof(int64_t);
    int64_t* order = malloc((size_t) n * sizeof(*order));
    char*    tmp   = malloc((size_t) n * row_bytes);
    if (!order || !tmp) {
        free(order);
        free(tmp);
        return TJ_ENOMEM;
    }

    int dense = (hi - lo + 1 == n);
    if (dense) {
        for (int64_t s = 0; s < n; s++) order[s] = -1;
        for (int64_t r = 0; r < n; r++) {
            int64_t s = ids[r] - lo;
            if (order[s] != -1) {
                dense = 0;
                break;
            }
            order[s] = r;
        }
    }
    if (!dense) {
        id_row_t* pairs = malloc((size_t) n * sizeof(*pairs));
        if (!pairs) {
            free(order);
            free(tmp);
            return TJ_ENOMEM;
        }
        for (int64_t r = 0; r < n; r++) {
            pairs[r].id  = ids[r];
            pairs[r].row = r;
        }
        qsort(pairs, (size_t) n, sizeof(*pairs), cmp_id_row);
        for (int64_t s = 0; s < n; s++) order[s] = pairs[s].row;
        free(pairs);
    }

    char* rows = out;
    for (int64_t s = 0; s < n; s++) memcpy(tmp + s * row_bytes, rows + order[s] * row_bytes, row_bytes);
    memcpy(out, tmp, (size_t) n * row_bytes);

    free(order);
    free(tmp);
    return TJ_OK;
}

typedef struct {
    double lo[3];
    double lx, ly, lz;
    double xy, xz, yz;
    int    scaled;
    int    images;
    int    shift;
} convert_t;

static void frame_box(const tj_frame_t* frame, convert_t* c) {
    const double* box = frame->box;
    double xy = box[2], xz = box[5], yz = box[8];

    // Clang may turn these into min/max instructions that give -0.0, which the origin shift
    // would carry into positions; Python's min and max give +0.0
    double low = 0.0, high = 0.0;
    double tilts[3] = {xy, xz, xy + xz};
    for (int k = 0; k < 3; k++) {
        if (tilts[k] < low)  low  = tilts[k];
        if (tilts[k] > high) high = tilts[k];
    }
    if (low == 0.0)  low = 0.0;
    if (high == 0.0) high = 0.0;
    double xlo = box[0] - low;
    double xhi = box[1] - high;

    low = yz < 0.0 ? yz : 0.0;
    high = yz > 0.0 ? yz : 0.0;
    if (low == 0.0)  low = 0.0;
    if (high == 0.0) high = 0.0;
    double ylo = box[3] - low;
    double yhi = box[4] - high;

    c->lo[0] = xlo;
    c->lo[1] = ylo;
    c->lo[2] = box[6];
    c->lx = xhi - xlo;
    c->ly = yhi - ylo;
    c->lz = box[7] - box[6];
    c->xy = xy;
    c->xz = xz;
    c->yz = yz;
}

/*
The same terms in the same order as LAMMPS (Domain::lamda2x, Domain::unmap), each product
its own statement so nothing is fused into a differently rounded step.
*/
static inline void real_position(const double* v, const convert_t* c, double* out) {
    double x = v[0], y = v[1], z = v[2];

    if (c->scaled) {
        double t0 = c->lx * v[0];
        double t1 = c->xy * v[1];
        double t2 = c->xz * v[2];
        x = t0 + t1;
        x = x + t2;
        x = x + c->lo[0];

        t0 = c->ly * v[1];
        t1 = c->yz * v[2];
        y = t0 + t1;
        y = y + c->lo[1];

        t0 = c->lz * v[2];
        z = t0 + c->lo[2];
    }

    if (c->images) {
        double t0 = c->lx * v[3];
        double t1 = c->xy * v[4];
        double t2 = c->xz * v[5];
        x = x + t0;
        x = x + t1;
        x = x + t2;

        t0 = c->ly * v[4];
        t1 = c->yz * v[5];
        y = y + t0;
        y = y + t1;

        t0 = c->lz * v[5];
        z = z + t0;
    }

    if (c->shift) {
        x = x - c->lo[0];
        y = y - c->lo[1];
        z = z - c->lo[2];
    }

    out[0] = x;
    out[1] = y;
    out[2] = z;
}

typedef struct {
    int32_t col;
    int32_t slot;
} action_t;

#define ID_SLOT     (-1)
#define GIVE_UP     (-1)

/* The columns a read touches, in file order, plus the id column with with_id */
static int plan_columns(const int32_t* wanted, int total, int id_col, int with_id,
                        action_t* actions) {
    int n = 0;
    for (int j = 0; j < total; j++) {
        if (wanted[j] >= 0) actions[n++] = (action_t) {j, wanted[j]};
        if (with_id && j == id_col) actions[n++] = (action_t) {j, ID_SLOT};
    }
    return n;
}

#define BATCH       64      // Rows read together
#define MAX_MISSES  (BATCH / 4)     // Pairs that may miss before a column changes parser

// How a column's numbers are parsed: two at once, one of up to 16 characters, or any one
enum {PAIRS, WIDE, SINGLE};

/* A number that did not pair, or of a column that pairs too rarely */
static __attribute__((noinline)) int parse_f64_wide(const char* token, const char* limit,
                                                    double* value) {
#if TJ_HAVE_SWAR
    if (likely(wide_f64(token, value))) return 1;
#endif
    return parse_f64_open(token, limit, value);
}

/* The rest of read_column, for the columns whose numbers do not pair */
static __attribute__((noinline)) int read_singles(const char** token, int need, int rows, int k,
                                                  const char* limit, uint8_t* parser,
                                                  double* const* row) {
    int r = 0;
#if TJ_HAVE_SWAR
    if (*parser == WIDE) {
        int misses = 0;
        for (; r < rows; r++, token += need) {
            if (likely(wide_f64(token[0], &row[r][k]))) continue;
            misses++;
            if (unlikely(!parse_f64_open(token[0], limit, &row[r][k]))) return 0;
        }
        if (misses > MAX_MISSES) *parser = SINGLE;
    }
#endif
    for (; r < rows; r++, token += need) {
        if (unlikely(!parse_f64_open(token[0], limit, &row[r][k]))) return 0;
    }
    return 1;
}

/*
Column col of a batch's rows into slot k of each row; 0 if a value does not parse. starts
has need per row. *parser starts as PAIRS, and moves on when too many numbers miss. Pairs
that miss are parsed after the others, so the loop has no branch to guess wrong.
*/
static ALWAYS_INLINE int read_column(const char** starts, int need, int rows, int col, int k,
                                     const char* limit, uint8_t* parser, double* const* row) {
    const char** token = starts + col;
#if TJ_HAVE_SWAR
    if (*parser == PAIRS) {
        uint8_t missed[BATCH / 2];
        int misses = 0;
        int r = 0;
        for (; r + 1 < rows; r += 2) {
            const char** pair = token + r * need;
            missed[misses] = (uint8_t) r;
            misses += !pair_f64(pair[0], pair[need], &row[r][k], &row[r + 1][k]);
        }
        if (misses > MAX_MISSES) *parser = WIDE;

        for (int m = 0; m < misses; m++) {
            int a = missed[m];
            const char** pair = token + a * need;
            if (unlikely(!parse_f64_wide(pair[0], limit, &row[a][k]))) return 0;
            if (unlikely(!parse_f64_wide(pair[need], limit, &row[a + 1][k]))) return 0;
        }
        return r == rows || parse_f64_wide(token[r * need], limit, &row[r][k]);
    }
#endif
    return read_singles(token, need, rows, k, limit, parser, row);
}

/* The ids of a batch's rows; 0 if one does not parse. room: SHORT_ROOM bytes follow each */
static ALWAYS_INLINE int batch_ids(const char** starts, int need, int rows, int id_col, int room,
                                   const char* limit, int64_t* id) {
    for (int r = 0; r < rows; r++) {
        const char* token = starts[r * need + id_col];
#if TJ_HAVE_SWAR
        id[r] = room ? short_id(token) : 0;
        if (likely(id[r])) continue;
#endif
        if (unlikely(!parse_i64_open(token, limit, &id[r]))) return 0;
    }
    return 1;
}

/*
A frame's rows, BATCH at a time: where their values start, then their ids, then a column at
a time. Anything wrong gives GIVE_UP, and the caller reads the frame again with read_rows,
which finds the error. actions are without the id; id_col is -1 when ids are not needed.

With ids, they go there. Without, a row goes to id - 1, guessing ids 1..N, and other ids
give GIVE_UP too.
*/
static int read_batches(const tj_file* file, const tj_frame_t* frame, const action_t* actions,
                        int n_actions, int total, int id_col, int32_t n_cols, int as_int,
                        const convert_t* convert, void* out, int64_t* ids) {
    int64_t n = frame->n_atoms;
    int direct = id_col >= 0 && !ids;
    int need = actions[n_actions - 1].col + 1;
    if (id_col >= need) need = id_col + 1;

    size_t most = n < BATCH ? (size_t) n : BATCH;
    const char** starts = malloc((most * (size_t) need + SCAN_SLACK) * sizeof(*starts));
    uint64_t* placed = direct ? calloc((size_t) (n / 64 + 1), sizeof(uint64_t)) : NULL;
    uint8_t* parsers = malloc((size_t) n_actions);
    int err = GIVE_UP;
    if (!starts || !parsers || (direct && !placed)) goto done;
    memset(parsers, PAIRS, (size_t) n_actions);

    scanner_t sc;
    scanner_init(&sc, file->data + frame->atoms_offset, file->data + frame->end);
    const char* limit = file->data + frame->end;   // Numbers may read ahead up to here

    for (int64_t first = 0; first < n; first += BATCH) {
        int rows = n - first < BATCH ? (int) (n - first) : BATCH;

        int wrong = 0;
        for (int r = 0; r < rows; r++) wrong |= scan_row(&sc, starts + r * need, need) ^ total;
        if (unlikely(wrong)) goto done;

        // Whether SHORT_ROOM bytes can be read from every start; if not, only parse_*_long may
        int room = limit - starts[rows * need - 1] >= SHORT_ROOM;

        int64_t at[BATCH];
        if (id_col < 0) {
            for (int r = 0; r < rows; r++) at[r] = first + r;
        } else {
            int64_t* id = ids ? ids + first : at;
            if (unlikely(!batch_ids(starts, need, rows, id_col, room, limit, id))) goto done;
            uint64_t repeated = 0;
            for (int r = 0; r < rows; r++) {
                if (ids) {
                    at[r] = first + r;
                    continue;
                }
                uint64_t to = (uint64_t) id[r] - 1;     // Ids under 1 wrap to over n
                if (unlikely(to >= (uint64_t) n)) goto done;
                repeated |= placed[to >> 6] >> (to & 63);
                placed[to >> 6] |= 1ULL << (to & 63);
                at[r] = (int64_t) to;
            }
            if (unlikely(repeated & 1)) goto done;
        }

        if (as_int) {
            for (int a = 0; a < n_actions; a++) {
                for (int r = 0; r < rows; r++) {
                    int64_t* value = (int64_t*) out + at[r] * n_cols + actions[a].slot;
                    const char* token = starts[r * need + actions[a].col];
                    if (unlikely(!parse_i64_open(token, limit, value))) goto done;
                }
            }
            continue;
        }

        double  parsed[BATCH][6];
        double* row[BATCH];
        for (int r = 0; r < rows; r++) {
            row[r] = convert ? parsed[r] : (double*) out + at[r] * n_cols;
        }
        uint8_t any = SINGLE;
        for (int a = 0; a < n_actions; a++) {
            if (!read_column(starts, need, rows, actions[a].col, actions[a].slot, limit,
                             room ? &parsers[a] : &any, row)) goto done;
        }
        if (convert) {
            for (int r = 0; r < rows; r++) {
                real_position(parsed[r], convert, (double*) out + at[r] * 3);
            }
        }
    }
    err = TJ_OK;

done:
    free(parsers);
    free(placed);
    free(starts);
    return err;
}

/*
A row at a time: the reference for read_batches, and what finds the error in a bad frame.
Every action of a row runs in file order and each failure overwrites err, so a row with
several faults gives the same error however it is read.
*/
static int read_rows(const tj_file* file, const tj_frame_t* frame, const action_t* actions,
                     int n_actions, int total, int32_t n_cols, int as_int,
                     const convert_t* convert, void* out, int64_t* ids, int64_t* error_line) {
    const char** starts = malloc((size_t) (total + SCAN_SLACK) * sizeof(*starts));
    if (!starts) return TJ_ENOMEM;

    scanner_t sc;
    scanner_init(&sc, file->data + frame->atoms_offset, file->data + frame->end);
    const char* limit = file->data + frame->end;

    // Tokens past the last one read are only counted
    int need = n_actions > 0 ? actions[n_actions - 1].col + 1 : 0;

    int err = TJ_OK;
    for (int64_t r = 0; r < frame->n_atoms && !err; r++) {
        int count = scan_row(&sc, starts, need);

        double parsed[6];
        double*  row     = convert ? parsed : (double*) out + r * n_cols;
        int64_t* int_row = (int64_t*) out + r * n_cols;
        int seen = count < total ? count : total;

        for (int a = 0; a < n_actions && actions[a].col < seen; a++) {
            const char* token = starts[actions[a].col];
            int k = actions[a].slot;

            if (k == ID_SLOT) {
                if (!parse_i64_open(token, limit, &ids[r])) err = TJ_EID;
            } else {
                int ok = as_int ? parse_i64_open(token, limit, &int_row[k])
                                : parse_f64_open(token, limit, &row[k]);
                if (unlikely(!ok)) err = TJ_EROW;
            }
        }
        if (count != total) err = TJ_EROW;
        if (!err && convert) real_position(parsed, convert, (double*) out + r * 3);
        if (err) *error_line = frame->atoms_line + r;
    }

    free(starts);
    return err;
}

/*
Columns cols of frame i, sorted by id when asked and possible. error_line is a parameter,
not a field, so threads can share a file. Sorted reads first try placing rows by id, and
read_rows runs only when the batches give up.
*/
static int read_frame(const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols,
                      int sort, void* out, int64_t capacity_rows, int64_t* error_line,
                      int as_int, convert_t* convert) {
    *error_line = 0;
    if (i < 0 || i >= file->n_frames) return TJ_ERANGE;

    const tj_frame_t* frame = &file->frames[i];
    int64_t n = frame->n_atoms;
    if (capacity_rows < n) return TJ_ECAPACITY;
    if (n_cols < 0) return TJ_ECOLUMN;

    int id_col;
    int total = count_columns(frame, file->data, &id_col);

    int err = TJ_OK;
    int32_t* wanted = map_columns(cols, n_cols, total, &err);
    if (!wanted) return err;

    if (convert) frame_box(frame, convert);
    int32_t out_cols = convert ? 3 : n_cols;

    int by_id = sort && id_col >= 0;
    action_t* actions = malloc((size_t) (n_cols + 1) * sizeof(*actions));
    if (!actions) {
        free(wanted);
        return TJ_ENOMEM;
    }

    map_range(file, frame->atoms_offset, frame->end);

    int n_actions = plan_columns(wanted, total, id_col, 0, actions);
    err = GIVE_UP;
    if (by_id && n_actions > 0 && n > 1) {
        err = read_batches(file, frame, actions, n_actions, total, id_col, n_cols, as_int,
                           convert, out, NULL);
    }

    if (err == GIVE_UP) {
        int64_t* ids = NULL;
        if (by_id) ids = malloc((size_t) (n > 0 ? n : 1) * sizeof(*ids));

        if (by_id && !ids) {
            err = TJ_ENOMEM;
        } else {
            if (n_actions > 0) {
                err = read_batches(file, frame, actions, n_actions, total, by_id ? id_col : -1,
                                   n_cols, as_int, convert, out, ids);
            }
            if (err == GIVE_UP) {
                n_actions = plan_columns(wanted, total, id_col, by_id, actions);
                err = read_rows(file, frame, actions, n_actions, total, n_cols, as_int, convert,
                                out, ids, error_line);
            }
            if (!err && ids) err = sort_rows(out, n, out_cols, ids);
        }
        free(ids);
    }
    release_range(file, frame->offset, frame->end);

    free(actions);
    free(wanted);
    return err;
}

int tj_read(const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols, int sort,
            double* out, int64_t capacity_rows, int64_t* error_line) {
    return read_frame(file, i, cols, n_cols, sort, out, capacity_rows, error_line, 0, NULL);
}

int tj_read_int(const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols, int sort,
                int64_t* out, int64_t capacity_rows, int64_t* error_line) {
    return read_frame(file, i, cols, n_cols, sort, out, capacity_rows, error_line, 1, NULL);
}

/* Text column col, width bytes per value; TJ_EWIDTH with longest set when width is short */
int tj_read_text(const tj_file* file, int64_t i, int32_t col, int sort, char* out, int32_t width,
                 int64_t capacity_rows, int64_t* longest, int64_t* error_line) {
    *error_line = 0;
    *longest = 0;
    if (i < 0 || i >= file->n_frames) return TJ_ERANGE;
    if (width <= 0 || width % 8 != 0) return TJ_EWIDTH;

    const tj_frame_t* frame = &file->frames[i];
    int64_t n = frame->n_atoms;
    if (capacity_rows < n) return TJ_ECAPACITY;

    int id_col;
    int total = count_columns(frame, file->data, &id_col);
    if (col < 0 || col >= total) return TJ_ECOLUMN;

    int by_id = sort && id_col >= 0;
    int64_t* ids = by_id ? malloc((size_t) (n > 0 ? n : 1) * sizeof(*ids)) : NULL;
    const char** starts = malloc((size_t) (total + SCAN_SLACK) * sizeof(*starts));
    if (!starts || (by_id && !ids)) {
        free(ids);
        free(starts);
        return TJ_ENOMEM;
    }

    map_range(file, frame->atoms_offset, frame->end);
    scanner_t sc;
    scanner_init(&sc, file->data + frame->atoms_offset, file->data + frame->end);
    const char* limit = file->data + frame->end;

    int need = (by_id && id_col > col ? id_col : col) + 1;

    int err = TJ_OK;
    for (int64_t r = 0; r < n && !err; r++) {
        int count = scan_row(&sc, starts, need);
        if (count != total) {
            err = TJ_EROW;
        } else if (by_id && !parse_i64_open(starts[id_col], limit, &ids[r])) {
            err = TJ_EID;
        } else {
            int64_t length = find_end(starts[col], limit) - starts[col];
            if (length > *longest) *longest = length;

            char* slot = out + r * width;
            if (length <= width) {
                memcpy(slot, starts[col], (size_t) length);
                memset(slot + length, 0, (size_t) (width - length));
            }
        }
        if (err) *error_line = frame->atoms_line + r;
    }
    if (!err && *longest > width) err = TJ_EWIDTH;
    if (!err && by_id) err = sort_rows(out, n, width / 8, ids);
    release_range(file, frame->offset, frame->end);

    free(starts);
    free(ids);
    return err;
}

/* 1 if the n bytes at text parse as a number, exactly as atom values do */
int tj_parse_f64(const char* text, int64_t n, double* value) {
    return parse_f64(text, text + n, value);
}

static inline int64_t find_id(const int64_t* ids, int64_t n, int64_t id) {
    int64_t lo = 0, hi = n;
    while (lo < hi) {
        int64_t mid = lo + (hi - lo) / 2;
        if (ids[mid] < id) lo = mid + 1;
        else               hi = mid;
    }
    return (lo < n && ids[lo] == id) ? lo : -1;
}

/* 0 if a value does not parse or the row has the wrong number of tokens */
static int parse_row(const char** starts, int count, const int32_t* wanted, int total,
                     const char* limit, double* row) {
    int seen = count < total ? count : total;
    for (int j = 0; j < seen; j++) {
        int k = wanted[j];
        if (k >= 0 && unlikely(!parse_f64_open(starts[j], limit, &row[k]))) return 0;
    }
    return count == total;
}

/* 64 ids in a row: which are asked for, which were found, and how many are asked for before */
typedef struct {
    uint64_t asked;
    uint64_t found;
    int64_t  before;
} id_block_t;

/* The rows picked so far, up to BATCH, into out; 0 if a value does not parse */
static ALWAYS_INLINE int read_picked(const char** starts, const int64_t* at, int rows,
                                     const action_t* actions, int n_actions, int32_t n_cols,
                                     const char* limit, uint8_t* parsers,
                                     const convert_t* convert, double* out) {
    double  parsed[BATCH][6];
    double* row[BATCH];
    for (int r = 0; r < rows; r++) row[r] = convert ? parsed[r] : out + at[r] * n_cols;

    int room = limit - starts[rows * n_actions - 1] >= SHORT_ROOM;
    uint8_t any = SINGLE;
    for (int a = 0; a < n_actions; a++) {
        if (!read_column(starts, n_actions, rows, a, actions[a].slot, limit,
                         room ? &parsers[a] : &any, row)) return 0;
    }
    if (convert) {
        for (int r = 0; r < rows; r++) real_position(parsed[r], convert, out + at[r] * 3);
    }
    return 1;
}

/*
read_ids, BATCH rows at a time. An id's bit says whether it is asked for, with no search and no
branch to guess wrong; the rows picked wait until there are BATCH to parse. GIVE_UP for
anything wrong, and for ids too far apart to have a bit each.
*/
static int pick_batches(const tj_file* file, const tj_frame_t* frame, const action_t* actions,
                        int n_actions, int total, int id_col, int32_t n_cols, const int64_t* ids,
                        int64_t n_ids, const convert_t* convert, double* out) {
    int64_t n = frame->n_atoms;
    if (n_ids < 1 || n_ids > n || n_actions < 1) return GIVE_UP;
    uint64_t low  = (uint64_t) ids[0];
    uint64_t span = (uint64_t) ids[n_ids - 1] - low;    // Of the last id
    if (span / 16 > (uint64_t) n) return GIVE_UP;

    int need = actions[n_actions - 1].col + 1;
    if (id_col >= need) need = id_col + 1;

    size_t most = n < BATCH ? (size_t) n : BATCH;
    const char** starts = malloc((most * (size_t) need + SCAN_SLACK) * sizeof(*starts));
    const char** picked = malloc(2 * BATCH * (size_t) n_actions * sizeof(*picked));
    id_block_t*  blocks = calloc((size_t) (span / 64 + 1), sizeof(*blocks));
    uint8_t*     parsers = malloc((size_t) n_actions);
    int err = GIVE_UP;
    if (!starts || !picked || !blocks || !parsers) goto done;
    memset(parsers, PAIRS, (size_t) n_actions);

    for (int64_t s = 0; s < n_ids; s++) {
        uint64_t bit = (uint64_t) ids[s] - low;
        id_block_t* block = &blocks[bit / 64];
        if (!block->asked) block->before = s;
        block->asked |= 1ULL << (bit % 64);
    }

    scanner_t sc;
    scanner_init(&sc, file->data + frame->atoms_offset, file->data + frame->end);
    const char* limit = file->data + frame->end;
    int64_t at[2 * BATCH];      // Where in out each picked row goes
    int64_t n_found = 0;
    int waiting = 0;

    for (int64_t first = 0; first < n; first += BATCH) {
        int rows = n - first < BATCH ? (int) (n - first) : BATCH;

        int wrong = 0;
        for (int r = 0; r < rows; r++) wrong |= scan_row(&sc, starts + r * need, need) ^ total;
        if (unlikely(wrong)) goto done;

        int64_t id[BATCH];
        int room = limit - starts[rows * need - 1] >= SHORT_ROOM;
        if (unlikely(!batch_ids(starts, need, rows, id_col, room, limit, id))) goto done;

        uint8_t hits[BATCH];
        int n_hits = 0;
        for (int r = 0; r < rows; r++) {
            uint64_t bit = (uint64_t) id[r] - low;
            int inside = bit <= span;
            hits[n_hits] = (uint8_t) r;
            n_hits += inside & (int) (blocks[inside ? bit / 64 : 0].asked >> (bit % 64));
        }

        uint64_t repeated = 0;
        for (int h = 0; h < n_hits; h++) {
            uint64_t bit = (uint64_t) id[hits[h]] - low;
            uint64_t one = 1ULL << (bit % 64);
            id_block_t* block = &blocks[bit / 64];
            repeated |= block->found & one;
            block->found |= one;

            at[waiting + h] = block->before + __builtin_popcountll(block->asked & (one - 1));
            const char** from = starts + hits[h] * need;
            const char** to   = picked + (waiting + h) * n_actions;
            for (int a = 0; a < n_actions; a++) to[a] = from[actions[a].col];
        }
        if (unlikely(repeated)) goto done;
        n_found += n_hits;
        waiting += n_hits;

        if (waiting >= BATCH) {
            if (!read_picked(picked, at, BATCH, actions, n_actions, n_cols, limit, parsers,
                             convert, out)) goto done;
            waiting -= BATCH;
            memcpy(at, at + BATCH, (size_t) waiting * sizeof(*at));
            memcpy(picked, picked + BATCH * n_actions,
                   (size_t) (waiting * n_actions) * sizeof(*picked));
        }
    }
    if (waiting && !read_picked(picked, at, waiting, actions, n_actions, n_cols, limit, parsers,
                                convert, out)) goto done;
    if (n_found == n_ids) err = TJ_OK;

done:
    free(parsers);
    free(blocks);
    free(picked);
    free(starts);
    return err;
}

/*
tj_read for only the atoms with these ascending ids; other rows are checked only for their id.
The loop here is the reference for pick_batches, and what finds the error in a bad frame.
*/
static int read_ids(const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols,
                    const int64_t* ids, int64_t n_ids, double* out, int64_t* error_line,
                    convert_t* convert) {
    *error_line = 0;
    if (i < 0 || i >= file->n_frames) return TJ_ERANGE;
    if (n_ids < 0) return TJ_ECAPACITY;
    for (int64_t s = 1; s < n_ids; s++) {
        if (ids[s] <= ids[s - 1]) return TJ_EID;
    }

    const tj_frame_t* frame = &file->frames[i];
    int id_col;
    int total = count_columns(frame, file->data, &id_col);
    if (id_col < 0) return n_ids ? TJ_EMISSING : TJ_OK;
    if (convert) frame_box(frame, convert);

    int err = TJ_OK;
    int32_t* wanted = map_columns(cols, n_cols, total, &err);
    if (!wanted) return err;

    char* found = calloc((size_t) (n_ids > 0 ? n_ids : 1), 1);
    const char** starts = malloc((size_t) (total + SCAN_SLACK) * sizeof(*starts));
    action_t* actions = calloc((size_t) (n_cols + 1), sizeof(*actions));
    if (!found || !starts || !actions) {
        free(actions);
        free(found);
        free(starts);
        free(wanted);
        return TJ_ENOMEM;
    }

    map_range(file, frame->atoms_offset, frame->end);
    int n_actions = plan_columns(wanted, total, id_col, 0, actions);
    err = pick_batches(file, frame, actions, n_actions, total, id_col, n_cols, ids, n_ids,
                       convert, out);
    free(actions);
    if (err != GIVE_UP) goto done;
    err = TJ_OK;

    scanner_t sc;
    scanner_init(&sc, file->data + frame->atoms_offset, file->data + frame->end);
    const char* limit = file->data + frame->end;
    int64_t n_found = 0;

    int need = id_col + 1;
    for (int j = need; j < total; j++) {
        if (wanted[j] >= 0) need = j + 1;
    }

    for (int64_t r = 0; r < frame->n_atoms && !err; r++) {
        int count = scan_row(&sc, starts, need);
        int64_t id;

        if (count <= id_col || !parse_i64_open(starts[id_col], limit, &id)) {
            err = TJ_EID;
        } else {
            int64_t s = find_id(ids, n_ids, id);
            if (s >= 0) {
                double parsed[6];
                double* row = convert ? parsed : out + s * n_cols;

                if (found[s]) err = TJ_EID;
                else if (!parse_row(starts, count, wanted, total, limit, row)) err = TJ_EROW;
                else if (convert) real_position(parsed, convert, out + s * 3);

                found[s] = 1;
                n_found++;
            }
        }
        if (err) *error_line = frame->atoms_line + r;
    }
    if (!err && n_found != n_ids) err = TJ_EMISSING;

done:
    release_range(file, frame->offset, frame->end);

    free(starts);
    free(found);
    free(wanted);
    return err;
}

int tj_read_ids(const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols,
                const int64_t* ids, int64_t n_ids, double* out, int64_t* error_line) {
    return read_ids(file, i, cols, n_cols, ids, n_ids, out, error_line, NULL);
}

/*
Real positions while parsing: cols are x y z (or xs ys zs with TJ_SCALED), then ix iy iz
if any. TJ_SHIFT subtracts the box origin. ids NULL reads every atom, sorted by id.
*/
int tj_read_positions(const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols,
                      int flags, const int64_t* ids, int64_t n_ids, double* out,
                      int64_t capacity_rows, int64_t* error_line) {
    *error_line = 0;
    if (n_cols != 3 && n_cols != 6) return TJ_ECOLUMN;

    convert_t convert = {
        .scaled = (flags & TJ_SCALED) != 0,
        .images = n_cols == 6,
        .shift  = (flags & TJ_SHIFT) != 0,
    };
    if (ids) {
        if (capacity_rows < n_ids) return TJ_ECAPACITY;
        return read_ids(file, i, cols, n_cols, ids, n_ids, out, error_line, &convert);
    }
    return read_frame(file, i, cols, n_cols, 1, out, capacity_rows, error_line, 0, &convert);
}
