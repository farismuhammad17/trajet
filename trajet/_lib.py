# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

from __future__ import annotations

import ctypes
import sys
from pathlib import Path

import numpy as np

LIBRARY_NAMES = {'darwin': "_trajet.dylib", 'win32': "_trajet.dll", 'cygwin': "_trajet.dll"}

class TrajetError(Exception):
    "Errors the C core reports"

def load_library() -> ctypes.CDLL:
    "Loads the core next to this file and declares its functions"
    path = Path(__file__).with_name(LIBRARY_NAMES.get(sys.platform, "_trajet.so"))
    if not path.exists():
        raise ImportError(f"trajet's C core is not built ({path} is missing): run make in the "
                          "source folder, or install with pip")
    lib = ctypes.CDLL(str(path))

    c_i64p = ctypes.POINTER(ctypes.c_int64)

    lib.tj_open.restype = ctypes.c_void_p
    lib.tj_open.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_int)]

    lib.tj_open_cached.restype = ctypes.c_void_p
    lib.tj_open_cached.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.POINTER(ctypes.c_int)]

    lib.tj_open_memory.restype = ctypes.c_void_p
    lib.tj_open_memory.argtypes = [ctypes.c_void_p, ctypes.c_int64, ctypes.c_int,
                                   ctypes.POINTER(ctypes.c_int)]

    lib.tj_indexed_end.restype = ctypes.c_int64
    lib.tj_indexed_end.argtypes = [ctypes.c_void_p, c_i64p]

    lib.tj_open_threads.restype = ctypes.c_void_p
    lib.tj_open_threads.argtypes = [ctypes.c_char_p, ctypes.c_char_p, ctypes.c_int,
                                    ctypes.POINTER(ctypes.c_int)]

    lib.tj_close.argtypes = [ctypes.c_void_p]

    lib.tj_nframes.restype = ctypes.c_int64
    lib.tj_nframes.argtypes = [ctypes.c_void_p]

    lib.tj_ntruncated.restype = ctypes.c_int64
    lib.tj_ntruncated.argtypes = [ctypes.c_void_p]

    lib.tj_frame_info.restype = ctypes.c_int
    lib.tj_frame_info.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int64,
        c_i64p,
        c_i64p,
        np.ctypeslib.ndpointer(np.float64, flags="C_CONTIGUOUS"),
        ctypes.POINTER(ctypes.c_int),
    ]

    lib.tj_frame_columns.restype = ctypes.c_int64
    lib.tj_frame_columns.argtypes = [ctypes.c_void_p, ctypes.c_int64, ctypes.c_char_p,
                                     ctypes.c_int64]

    lib.tj_read.restype = ctypes.c_int
    lib.tj_read.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int64,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        ctypes.c_int32,
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_int64,
        c_i64p,
    ]

    lib.tj_read_int.restype = ctypes.c_int
    lib.tj_read_int.argtypes = lib.tj_read.argtypes

    lib.tj_read_ids.restype = ctypes.c_int
    lib.tj_read_ids.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int64,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        ctypes.c_int32,
        np.ctypeslib.ndpointer(np.int64, flags="C_CONTIGUOUS"),
        ctypes.c_int64,
        ctypes.c_void_p,
        c_i64p,
    ]

    lib.tj_read_positions.restype = ctypes.c_int
    lib.tj_read_positions.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int64,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        ctypes.c_int32,
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_int64,
        ctypes.c_void_p,
        ctypes.c_int64,
        c_i64p,
    ]

    lib.tj_read_run.restype = ctypes.c_int64
    lib.tj_read_run.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int64,
        ctypes.c_int64,
        ctypes.c_int64,
        np.ctypeslib.ndpointer(np.int32, flags="C_CONTIGUOUS"),
        ctypes.c_int32,
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_int64,
        ctypes.c_void_p,
    ]

    lib.tj_read_text.restype = ctypes.c_int
    lib.tj_read_text.argtypes = [
        ctypes.c_void_p,
        ctypes.c_int64,
        ctypes.c_int32,
        ctypes.c_int,
        ctypes.c_void_p,
        ctypes.c_int32,
        ctypes.c_int64,
        c_i64p,
        c_i64p,
    ]

    lib.tj_parse_f64.restype = ctypes.c_int
    lib.tj_parse_f64.argtypes = [ctypes.c_char_p, ctypes.c_int64, ctypes.POINTER(ctypes.c_double)]

    lib.tj_simd.restype = ctypes.c_int
    lib.tj_simd.argtypes = [ctypes.c_int]

    lib.tj_strerror.restype = ctypes.c_char_p
    lib.tj_strerror.argtypes = [ctypes.c_int]

    return lib

lib = load_library()

def check(code: int, where: str = "") -> None:
    if code != 0:
        message = lib.tj_strerror(code).decode()
        raise TrajetError(f"{message}{where}")
