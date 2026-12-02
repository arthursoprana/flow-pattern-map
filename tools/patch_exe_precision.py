"""Make a copy of Flowpat.exe that prints its results as F25.15 instead of F15.5.

The two output FORMAT statements, ``(12(10X,F15.5))`` and
``(10(10X,F15.5),2(10X,I1))``, are stored as compiled CVF format descriptors
in ``.data`` at VA 0x410010 and 0x410058. Byte +0x17 holds the number of
decimals and +0x1c the field width. The original executable is never
modified; DFORRT.DLL is copied next to the patched copy.

usage: python tools/patch_exe_precision.py external/Flowpat.exe OUT_DIR
"""

import shutil
import sys
from pathlib import Path

# file offset: (original byte, patched byte)
PATCHES = {0x10027: (5, 15), 0x1002C: (15, 25), 0x1006F: (5, 15), 0x10074: (15, 25)}


def main(exe: str, out_dir: str) -> Path:
    exe, out = Path(exe), Path(out_dir)
    data = bytearray(exe.read_bytes())
    for off, (old, new) in PATCHES.items():
        if data[off] != old:
            raise SystemExit(f"unexpected byte {data[off]} at {off:#x}: not FLOWPATN 2.7?")
        data[off] = new
    out.mkdir(parents=True, exist_ok=True)
    target = out / "FlowpatHP.exe"
    target.write_bytes(bytes(data))
    shutil.copy(exe.with_name("DFORRT.DLL"), out / "DFORRT.DLL")
    return target


if __name__ == "__main__":
    print(main(*sys.argv[1:3]))
