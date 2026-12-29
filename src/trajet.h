// Copyright (c) 2026 Faris Muhammad
// SPDX-License-Identifier: MIT

#ifndef TRAJET_H
#define TRAJET_H

#include <stdint.h>

#ifdef _WIN32
    #define TJ_API __declspec(dllexport)
#else
    #define TJ_API __attribute__((visibility("default")))
#endif

#define TJ_OK           0
#define TJ_EOPEN        1
#define TJ_EMAP         2
#define TJ_ENOMEM       3
#define TJ_EFORMAT      4
#define TJ_ERANGE       5
#define TJ_ECAPACITY    6
#define TJ_EROW         7
#define TJ_EID          8
#define TJ_ECOLUMN      9
#define TJ_EMISSING     10
#define TJ_EWIDTH       11
#define TJ_EBOX         12

// tj_read_positions flags
#define TJ_SCALED       1
#define TJ_SHIFT        2

typedef struct tj_file tj_file;

TJ_API tj_file*    tj_open           (const char* path, int* err);
TJ_API tj_file*    tj_open_cached    (const char* path, const char* index_path, int* err);
TJ_API tj_file*    tj_open_threads   (const char* path, const char* index_path, int threads,
                                      int* err);
TJ_API tj_file*    tj_open_memory    (const char* data, int64_t size, int more, int* err);
TJ_API int64_t     tj_indexed_end    (const tj_file* file, int64_t* lines);
TJ_API void        tj_close          (tj_file* file);
TJ_API int64_t     tj_nframes        (const tj_file* file);
TJ_API int64_t     tj_ntruncated     (const tj_file* file);
TJ_API int         tj_frame_info     (const tj_file* file, int64_t i, int64_t* timestep, int64_t* n_atoms,
                                      double* box, int* triclinic);
TJ_API int64_t     tj_frame_columns  (const tj_file* file, int64_t i, char* buf, int64_t cap);
TJ_API int         tj_read           (const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols,
                                      int sort, double* out, int64_t capacity_rows,
                                      int64_t* error_line);
TJ_API int         tj_read_int       (const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols,
                                      int sort, int64_t* out, int64_t capacity_rows,
                                      int64_t* error_line);
TJ_API int         tj_read_ids       (const tj_file* file, int64_t i, const int32_t* cols, int32_t n_cols,
                                      const int64_t* ids, int64_t n_ids, double* out,
                                      int64_t* error_line);
TJ_API int         tj_read_positions (const tj_file* file, int64_t i, const int32_t* cols,
                                      int32_t n_cols, int flags, const int64_t* ids,
                                      int64_t n_ids, double* out, int64_t capacity_rows,
                                      int64_t* error_line);
TJ_API int64_t     tj_read_run       (const tj_file* file, int64_t first, int64_t step, int64_t count,
                                      const int32_t* cols, int32_t n_cols, int flags,
                                      const int64_t* ids, int64_t rows, double* out);
TJ_API int         tj_read_text      (const tj_file* file, int64_t i, int32_t col, int sort, char* out,
                                      int32_t width, int64_t capacity_rows, int64_t* longest,
                                      int64_t* error_line);
TJ_API int         tj_parse_f64      (const char* text, int64_t n, double* value);
TJ_API int         tj_simd           (int enable);
TJ_API const char* tj_strerror       (int err);
TJ_API int64_t     tj_error_line     (const tj_file* file);

#endif
