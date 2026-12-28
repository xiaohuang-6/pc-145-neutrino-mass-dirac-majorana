#!/usr/bin/env python3
"""Shared 80-dps outward-rounded python-flint Arb/ACB helpers for PC-145."""
from __future__ import annotations

import math
from typing import Any

import flint

DPS = 80
flint.ctx.dps = DPS


def set_dps(dps: int = DPS) -> None:
    flint.ctx.dps = dps


def arb_log10(x: flint.arb) -> flint.arb:
    """Compute log10(x) rigorously using Arb natural logarithms (no arb.log10 in flint 0.9)."""
    return x.log() / flint.arb(10).log()


def arb_box(val: flint.arb) -> dict[str, Any]:
    """Return an outward-rounded IEEE-754 float64 enclosure for an Arb ball.

    Guarantees: mid - rad <= lo <= hi <= mid + rad in float64 arithmetic,
    and lo <= true_val <= hi (up to Arb's own certified enclosure).
    """
    if not isinstance(val, flint.arb):
        val = flint.arb(val)
    if not val.is_finite():
        raise ValueError(f"Non-finite Arb ball encountered: {val}")
    lo_arb = val.lower()
    hi_arb = val.upper()
    lo_f = float(lo_arb)
    hi_f = float(hi_arb)
    if not (math.isfinite(lo_f) and math.isfinite(hi_f)):
        raise ValueError(f"Float64 overflow converting Arb ball: [{lo_arb}, {hi_arb}]")
    # Step outward if float() rounded inward relative to exact arf endpoints.
    while flint.arb(lo_f) > lo_arb:
        lo_f = math.nextafter(lo_f, -math.inf)
    while flint.arb(hi_f) < hi_arb:
        hi_f = math.nextafter(hi_f, math.inf)
    if lo_f > hi_f:
        raise AssertionError(f"Inverted enclosure: lo={lo_f} > hi={hi_f}")
    # Compute midpoint safely without overflow.
    mid_f = lo_f + 0.5 * (hi_f - lo_f)
    if not math.isfinite(mid_f):
        mid_f = 0.5 * lo_f + 0.5 * hi_f
    rad_f = max(abs(mid_f - lo_f), abs(hi_f - mid_f))
    # Guarantee IEEE-754 float64 containment: mid - rad <= lo <= hi <= mid + rad.
    for _ in range(16):
        if (mid_f - rad_f) <= lo_f and hi_f <= (mid_f + rad_f):
            break
        rad_f = math.nextafter(max(rad_f, abs(mid_f) * 1e-16, 1e-323), math.inf)
    assert (mid_f - rad_f) <= lo_f <= hi_f <= (mid_f + rad_f), (
        f"Enclosure check failed: mid={mid_f}, rad={rad_f}, lo={lo_f}, hi={hi_f}"
    )
    return {
        "mid": mid_f,
        "rad": rad_f,
        "lo": lo_f,
        "hi": hi_f,
        "arb_str": val.str(30),
        "dps": flint.ctx.dps,
    }


def arb_interval(lo_str: str, hi_str: str) -> flint.arb:
    """Construct a certified Arb ball enclosing [lo_str, hi_str]."""
    lo = flint.arb(lo_str)
    hi = flint.arb(hi_str)
    return lo.union(hi)


def acb_real_integral(func, a: flint.arb, b: flint.arb, rel_tol: str = "1e-45", abs_tol: str = "1e-60", depth_limit: int = 2000, eval_limit: int = 50000) -> dict[str, Any]:
    """Compute a rigorous integral with flint.acb.integral forwarding the analytic flag."""
    res = flint.acb.integral(
        func,
        flint.acb(a),
        flint.acb(b),
        rel_tol=flint.arb(rel_tol),
        abs_tol=flint.arb(abs_tol),
        depth_limit=depth_limit,
        eval_limit=eval_limit,
    )
    if not res.is_finite():
        raise RuntimeError(f"Non-finite acb.integral result: {res}")
    # Ensure imaginary part encloses zero.
    assert res.imag.contains(0), f"Nonzero imaginary part in real integral: {res.imag}"
    box = arb_box(res.real)
    box["analytic"] = True
    box["imag_encloses_zero"] = True
    box["imag_abs_upper"] = float(res.imag.abs_upper())
    return box
