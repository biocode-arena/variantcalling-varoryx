#!/usr/bin/env python3
"""Stream a BGZF (BAM) file to stdout as the raw uncompressed BAM byte stream.

Only zlib (built into CPython) is used.  Blocks are inflated by a thread pool
(the zlib module releases the GIL during inflate), and the results are written
in file order.

usage: bgzf.py <file.bam> [threads]
"""

import sys
import zlib
from concurrent.futures import ThreadPoolExecutor

SLAB = 1 << 24          # bytes of compressed data read per slab
BLOCKS_PER_TASK = 48


def scan_blocks(buf, pos, end):
    """Return (list of (cdata_begin, cdata_end), new_pos) for complete blocks."""
    offs = []
    while pos + 18 <= end:
        if buf[pos] != 0x1F or buf[pos + 1] != 0x8B:
            raise SystemExit("bgzf.py: not a BGZF/gzip block")
        xlen = buf[pos + 10] | (buf[pos + 11] << 8)
        q = pos + 12
        lim = q + xlen
        if lim > end:
            break
        bsize = -1
        while q + 4 <= lim:
            slen = buf[q + 2] | (buf[q + 3] << 8)
            if buf[q] == 66 and buf[q + 1] == 67:
                bsize = (buf[q + 4] | (buf[q + 5] << 8)) + 1
            q += 4 + slen
        if bsize <= 0:
            raise SystemExit("bgzf.py: missing BSIZE field")
        if pos + bsize > end:
            break
        offs.append((pos + 12 + xlen, pos + bsize - 8))
        pos += bsize
    return offs, pos


def main():
    path = sys.argv[1]
    nthreads = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    nthreads = max(1, min(8, nthreads))
    out = sys.stdout.buffer

    def work(args):
        mv, group = args
        return b"".join(zlib.decompress(mv[a:b], -15) for a, b in group)

    with open(path, "rb", buffering=0) as fh, ThreadPoolExecutor(nthreads) as pool:
        leftover = b""
        pending = []
        while True:
            slab = fh.read(SLAB)
            if not slab:
                break
            buf = leftover + slab if leftover else slab
            offs, pos = scan_blocks(buf, 0, len(buf))
            leftover = buf[pos:]
            mv = memoryview(buf)
            for i in range(0, len(offs), BLOCKS_PER_TASK):
                pending.append(pool.submit(work, (mv, offs[i:i + BLOCKS_PER_TASK])))
                while len(pending) > 3 * nthreads:
                    out.write(pending.pop(0).result())
        for fut in pending:
            out.write(fut.result())
        out.flush()


if __name__ == "__main__":
    main()
