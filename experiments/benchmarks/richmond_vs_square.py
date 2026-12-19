from __future__ import annotations

import json
from pathlib import Path
import numpy as np
from scipy.integrate import dblquad
from scipy.special import hankel1

from wave_imaging.forward.tissue import _richmond_diagonal


def square_cell_self_integral(k: float, h: float) -> complex:
    """Reference integral of (i/4) H_0^(1)(k r) over [-h/2, h/2]^2 via 8-fold symmetry."""
    half = 0.5 * h

    def real_integrand(y: float, x: float) -> float:
        r = max(float(np.hypot(x, y)), 1e-12)
        return float((0.25j * hankel1(0, k * r)).real)

    def imag_integrand(y: float, x: float) -> float:
        r = max(float(np.hypot(x, y)), 1e-12)
        return float((0.25j * hankel1(0, k * r)).imag)

    re, _ = dblquad(real_integrand, 0.0, half, 0.0, lambda x: x, epsabs=1e-9, epsrel=1e-8)
    im, _ = dblquad(imag_integrand, 0.0, half, 0.0, lambda x: x, epsabs=1e-9, epsrel=1e-8)
    return 8.0 * (re + 1j * im)


def main() -> None:
    k = 6.0
    rows = []
    for h in [0.4, 0.2, 0.1, 0.05]:
        disk = _richmond_diagonal(k, h)
        sq = square_cell_self_integral(k, h)
        abs_err = float(abs(disk - sq))
        rows.append({
            "k": k,
            "h": h,
            "kh": k * h,
            "richmond_real": float(disk.real),
            "richmond_imag": float(disk.imag),
            "square_real": float(sq.real),
            "square_imag": float(sq.imag),
            "abs_err": abs_err,
            "rel_err": float(abs_err / max(abs(sq), 1e-15)),
        })

    out = Path("reports/ugp/richmond_vs_square.json")
    out.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    print(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
