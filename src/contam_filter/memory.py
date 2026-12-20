"""Memory allocator settings for large sequence data.

Every large object (a 64 MiB read block, a 250 Mb chromosome, a batch of
proteins) is by default a fresh memory map from the kernel, returned when freed,
so the kernel prepares new pages again and again. On Dandy's large nodes that
cost dominated reading a human genome (63 of 70 s in the kernel; 9 of 22 s with
these settings, Dec 2026). With glibc's malloc told to serve large blocks from
its heap and to keep freed memory, the same pages are reused. Peak memory is
unchanged; the process just does not hand memory back before it exits.
"""

from __future__ import annotations

import ctypes
import ctypes.util

M_TRIM_THRESHOLD = -1
M_TOP_PAD = -2
M_MMAP_MAX = -4


def tune_malloc() -> bool:
    """Apply the settings through glibc's mallopt. Returns False (and changes
    nothing) where that is not available, e.g. on macOS."""
    try:
        libc = ctypes.CDLL(ctypes.util.find_library("c") or "libc.so.6")
        mallopt = libc.mallopt
    except (OSError, AttributeError):
        return False
    mallopt.argtypes = [ctypes.c_int, ctypes.c_int]
    mallopt.restype = ctypes.c_int
    ok = mallopt(M_MMAP_MAX, 0)                       # no fresh memory maps for large blocks
    ok &= mallopt(M_TRIM_THRESHOLD, 2**31 - 1)        # keep freed memory for reuse
    ok &= mallopt(M_TOP_PAD, 256 << 20)               # grow the heap in 256 MiB steps
    return bool(ok)
