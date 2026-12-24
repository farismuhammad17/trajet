# Copyright (c) 2026 Faris Muhammad
# SPDX-License-Identifier: MIT

"""
Compressed dumps (gzip, zstd). Python only decompresses: into one buffer at a time, which the
C core indexes and parses in place, as it does a mapped file. A frame cut off at the end of a
buffer starts the next one.
"""

from __future__ import annotations

import collections
import ctypes
import gzip
import os
import sys
import threading
import weakref

import numpy as np

from trajet._lib import TrajetError, check, lib

GZIP_MAGIC = b"\x1f\x8b"
ZSTD_MAGIC = b"\x28\xb5\x2f\xfd"
CHUNK_SIZE = 64 * 1024      # Bytes decompressed at a time, unless the Universe is told otherwise
AHEAD = 4 * 1024 * 1024     # Bytes of buffers made before they are asked for; at least one buffer
KEEP = 4                    # Recent buffers kept, for reading a frame again or its neighbours

def compression(path: str) -> str | None:
    "gzip, zstd, or None, from the first bytes"
    try:
        with open(path, "rb") as f:
            start = f.read(4)
    except OSError:
        return None
    if start.startswith(GZIP_MAGIC):
        return "gzip"
    if start == ZSTD_MAGIC:
        return "zstd"
    return None

def open_zstd(path: str):
    try:
        from compression import zstd       # Python 3.14 and later
        return zstd.ZstdFile(path)
    except ImportError:
        pass
    try:
        import zstandard
    except ImportError:
        raise TrajetError(f"{path} is zstd-compressed: reading it needs Python 3.14 or later, "
                          "or pip install zstandard") from None
    return zstandard.ZstdDecompressor().stream_reader(open(path, "rb"), read_across_frames=True,
                                                      closefd=True)

def frame_info(handle: int, local: int) -> tuple:
    "(timestep, atoms, box, triclinic) of one frame of a C handle"
    timestep = ctypes.c_int64()
    n_atoms = ctypes.c_int64()
    box = np.zeros(9, dtype=np.float64)
    triclinic = ctypes.c_int()
    code = lib.tj_frame_info(handle, local, timestep, n_atoms, box, triclinic)
    return code, (timestep.value, n_atoms.value, box, bool(triclinic.value))

def frame_columns(handle: int, local: int) -> list[str]:
    need = lib.tj_frame_columns(handle, local, None, 0)
    if need < 0:
        check(-need)
    buf = ctypes.create_string_buffer(int(need))
    lib.tj_frame_columns(handle, local, buf, need)
    return buf.value.decode().split()

class Window:
    "One decompressed buffer and the C core's index of its whole frames"
    def __init__(self, buffer: np.ndarray, handle: int, first: int, n_frames: int,
                 first_line: int, last: bool, source: object):
        self.buffer = buffer
        self.handle = handle
        self.first = first              # Frame number of its first frame
        self.n_frames = n_frames
        self.first_line = first_line    # Lines of the dump before it
        self.last = last                # The stream ends in it
        self.source = source            # Tells the windows of one dump from another's
        weakref.finalize(self, lib.tj_close, handle).atexit = False

    def holds(self, frame: int) -> bool:
        return self.first <= frame < self.first + self.n_frames

class Ahead:
    "Takes windows from a generator on a thread of its own, a few before they are asked for"
    def __init__(self, windows):
        self._ready = collections.deque()       # Windows, then the exception that ended them
        self._bytes = 0
        self._stop = False
        self._change = threading.Condition()
        self._thread = threading.Thread(target=self._run, args=(windows,), daemon=True)
        self._thread.start()

    def _run(self, windows) -> None:
        end = StopIteration()
        try:
            for window in windows:
                with self._change:
                    while self._ready and self._bytes >= AHEAD and not self._stop:
                        self._change.wait()
                    if self._stop:
                        break
                    self._ready.append(window)
                    self._bytes += window.buffer.nbytes
                    self._change.notify_all()
                del window
            windows.close()
        except BaseException as e:      # Raised where the window is asked for
            end = e
        with self._change:
            self._ready.append(end)
            self._change.notify_all()

    def __next__(self) -> Window:
        with self._change:
            while not self._ready:
                self._change.wait()
            item = self._ready.popleft()
            if isinstance(item, Window):
                self._bytes -= item.buffer.nbytes
                self._change.notify_all()
                return item
        raise item

    def close(self) -> None:
        with self._change:
            self._stop = True
            self._ready.clear()
            self._change.notify_all()
        # Python stops daemon threads itself as it exits, and joining one then is an error
        if self._thread is not threading.current_thread() and not sys.is_finalizing():
            self._thread.join()

class CompressedDump:
    """
    A gzip or zstd dump read front to back. Frames are found as the stream reaches them, so
    reading all of it decompresses it once; count() goes to the end. Going forward is cheap,
    going back starts over.

    Arguments:
        path: the dump
        kind: "gzip" or "zstd"
        chunk_size: bytes decompressed at a time; a buffer grows past it to hold a whole frame
        recent: the last buffers read, a deque that dumps read together share
        ahead: decompress on another thread, before the buffers are asked for
    """

    def __init__(self, path: str, kind: str, chunk_size: int = CHUNK_SIZE,
                 recent: collections.deque | None = None, ahead: bool = True):
        if chunk_size < 1:
            raise ValueError(f"chunk_size must be >= 1, not {chunk_size}")
        self.path = path
        self.kind = kind
        self.chunk_size = chunk_size
        self.infos = []         # Headers of the frames reached so far
        self.columns = []
        self.complete = False   # Whether that is all of them
        self.truncated = 0      # Known once complete

        self._ahead = ahead
        self._lock = threading.Lock()
        self._recent = collections.deque(maxlen=KEEP) if recent is None else recent
        self._alive = weakref.WeakValueDictionary()     # Windows a reader still holds
        self._source = object()
        self._stream = None
        self._next = 0          # First frame the stream has not reached
        self._pid = os.getpid()
        self._closed = False

    def close(self) -> None:
        with self._lock:
            self._closed = True
            self._end_stream()
            self._recent.clear()

    def has(self, frame: int) -> bool:
        "Whether there is such a frame, reading on as far as it takes to know"
        if frame < 0:
            return False
        if frame >= len(self.infos) and not self.complete:
            with self._lock:
                while frame >= len(self.infos) and not self.complete:
                    self._advance()
        return frame < len(self.infos)

    def count(self) -> int:
        "Frames in the dump, reading on to its end if it was not reached yet"
        with self._lock:
            while not self.complete:
                self._advance()
        return len(self.infos)

    def window(self, frame: int) -> Window:
        "The buffer holding this frame; hold on to it while its handle is used"
        with self._lock:
            for window in list(self._recent) + list(self._alive.values()):
                if window.source is self._source and window.holds(frame):
                    return window

            if frame < self._next:
                self._end_stream()
            while not self.complete or frame < len(self.infos):
                window = self._advance()
                if window.holds(frame):
                    return window
                if window.last:
                    break
        raise TrajetError(f"frame {frame} is past the end of {self.path}")

    def _advance(self) -> Window:
        "The stream's next window, its new frames noted; starts the stream if there is none"
        if self._closed:
            raise TrajetError(f"{self.path} is closed")
        if self._pid != os.getpid():    # Forked: the thread stayed in the parent
            self._pid = os.getpid()
            self._stream = None
        if self._stream is None:
            windows = self._read_windows()
            self._stream = Ahead(windows) if self._ahead else windows
            self._next = 0

        try:
            window = next(self._stream)
            for local in range(len(self.infos) - window.first, window.n_frames):
                code, info = frame_info(window.handle, local)
                check(code, f" ({self.path})")
                self.columns.append(frame_columns(window.handle, local))
                self.infos.append(info)
        except BaseException:
            self._end_stream()
            raise

        self._next = window.first + window.n_frames
        if window.n_frames:
            self._recent.append(window)
            self._alive[window.first] = window
        if window.last and not self.complete:
            self.truncated = lib.tj_ntruncated(window.handle)
            self.complete = True
        if self.complete and self._next >= len(self.infos):
            self._end_stream()      # Nothing left in it: lets go of the file
        return window

    def _end_stream(self) -> None:
        if self._stream is not None and self._pid == os.getpid():
            self._stream.close()
        self._stream = None
        self._next = 0

    def _open(self):
        if self.kind == "gzip":
            return gzip.open(self.path, "rb")
        return open_zstd(self.path)

    def _read_windows(self):
        "Buffers in order; each starts where the last whole frame of the one before ended"
        reader = self._open()
        try:
            tail = np.empty(0, dtype=np.uint8)
            size = self.chunk_size
            first = first_line = 0
            while True:
                buffer = np.empty(len(tail) + size, dtype=np.uint8)
                buffer[:len(tail)] = tail
                filled, done = self._fill(reader, buffer, len(tail))

                while True:
                    err = ctypes.c_int()
                    handle = lib.tj_open_memory(buffer.ctypes.data, filled, int(not done),
                                                ctypes.byref(err))
                    if not handle:
                        check(err.value or 1, f" ({self.path})")
                    n_frames = lib.tj_nframes(handle)
                    if n_frames or done:
                        break

                    # Not one whole frame yet: twice the room, and the next buffers start so
                    lib.tj_close(handle)
                    size = 2 * len(buffer)
                    bigger = np.empty(size, dtype=np.uint8)
                    bigger[:filled] = buffer[:filled]
                    buffer = bigger
                    filled, done = self._fill(reader, buffer, filled)

                lines = ctypes.c_int64()
                end = lib.tj_indexed_end(handle, ctypes.byref(lines))
                yield Window(buffer, handle, first, n_frames, first_line, done, self._source)
                if done:
                    return

                tail = buffer[end:filled]
                first += n_frames
                first_line += lines.value
        finally:
            reader.close()

    def _fill(self, reader, buffer: np.ndarray, filled: int) -> tuple[int, bool]:
        """
        Decompresses into the rest of the buffer; True once the stream has ended. read1 is one
        step of the decompressor: its bytes, or the end, never both, so a stream cut off (as
        a dump still being written is) loses nothing before the cut, which readinto can.
        """
        while filled < len(buffer):
            try:
                data = reader.read1(len(buffer) - filled)
            except EOFError:
                return filled, True
            except Exception as e:      # Corrupt data: zlib's and zstd's errors are their own
                raise TrajetError(f"{self.path} could not be decompressed: {e}") from None
            if not data:
                return filled, True
            buffer[filled:filled + len(data)] = np.frombuffer(data, dtype=np.uint8)
            filled += len(data)
        return filled, False
