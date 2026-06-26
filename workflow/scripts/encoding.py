#!/usr/bin/env python3
"""Shared sequence-encoding lookup table.

The character->code map comes from ``config/config.yaml`` (the ``encoding:`` block),
passed to the build scripts on the command line. Both build scripts import this, so
they share one identical table.
"""

from __future__ import annotations

import numpy as np


def parse_codes(spec: str) -> dict[str, int]:
    """Parse a ``"CHAR=CODE,..."`` CLI spec (e.g. ``"A=1,C=2,-=7"``) into ``{char: code}``.

    Tokens are comma-separated ``CHAR=CODE`` pairs; only the first ``=`` splits a
    token, so the character itself must be a single non-comma byte.
    """
    out: dict[str, int] = {}
    for tok in filter(None, spec.split(",")):
        ch, val = tok.split("=", 1)
        out[ch] = int(val)
    return out


def build_lookup(
    codes: dict[str, int], unknown: int, softmask_insensitive: bool = True
) -> np.ndarray:
    """Build the 256-byte ASCII->uint8 lookup table.

    Every byte maps to ``unknown`` unless its character appears in ``codes``. When
    ``softmask_insensitive`` is true, each letter's other case shares its code, so
    soft-masked (lowercase) bases encode the same as their uppercase form.
    """
    if not 0 <= unknown <= 255:
        raise ValueError(f"unknown code {unknown} out of uint8 range")
    lut = np.full(256, unknown, dtype=np.uint8)
    for ch, code in codes.items():
        if len(ch) != 1:
            raise ValueError(f"encoding key {ch!r} must be a single character")
        if not 0 <= code <= 255:
            raise ValueError(f"code {code} for {ch!r} out of uint8 range")
        lut[ord(ch)] = code
        if softmask_insensitive:
            lut[ord(ch.lower())] = code
            lut[ord(ch.upper())] = code
    return lut
