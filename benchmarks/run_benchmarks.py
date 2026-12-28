"""Benchmark tables for dicke-lab. Exact tables use Fraction; float
tables are labelled (float). Run: python3 benchmarks/run_benchmarks.py
"""

import sys
import time
from fractions import Fraction
from math import log, sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from dicke_lab.core import (
    harmonic,
    integrate,
    intensity_moments,
    mean_wait_full_inversion,
    onset_time,
    pair_matrix,
    pair_state_t0,
    peak_negativity,
    rate,
    scan,
    slowest_sector_rates,
    var_wait_full_inversion,
)


def table_rates():
    print("== 1. Collective rates lambda_k = k(N-k+1) (exact) ==")
    for n in (2, 4, 8, 16):
        rates = [rate(n, k) for k in range(n + 1)]
        print(f"N={n:3d} rates={rates} max={max(rates)} "
              f"floor((N+1)^2/4)={(n + 1) ** 2 // 4}")


def table_waiting():
    print("\n== 2. Full-inversion decay time (exact) ==")
    for n in (1, 2, 3, 4, 6, 8, 16, 64):
        mean = mean_wait_full_inversion(n)
        var = var_wait_full_inversion(n)
        print(f"N={n:3d} mean={mean} = {float(mean):.4f} "
              f"(2H_N/(N+1)={float(2 * harmonic(n) / (n + 1)):.4f}) "
              f"sd={sqrt(float(var)):.4f}")


def table_populations():
    print("\n== 3. Binomial Dicke populations / intensity at t=0 (exact) ==")
    for n in (4, 8):
        for p in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
            mk, mk2, lam = intensity_moments(n, p)
            print(f"N={n} p={p}: <k>={mk} Var(k)={mk2 - mk * mk} "
                  f"<lambda>={lam} (per emitter {lam / n})")


def table_sectors():
    print("\n== 4. Slowest decay rate per coherence sector (exact) ==")
    print("d=0 excited population, d=1 one-quantum, d=2 two-quantum")
    for n in (2, 3, 4, 8, 16, 128):
        s = slowest_sector_rates(n)
        print(f"N={n:3d} d0={s[0]} d1={s[1]} d2={s[2]} "
              f"(d2 is {s[0] - s[2]} below d0)")


def table_pair_t0():
    print("\n== 5. Pair state at t=0, coherent vs phase-randomised (exact) ==")
    for p in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
        coh = pair_state_t0(p, True)
        rnd = pair_state_t0(p, False)
        print(f"p={p}: P_ee={coh['P_ee']} P_eg={coh['P_eg']} "
              f"P_gg={coh['P_gg']} w={coh['w']} u_coh={coh['u']} "
              f"u_rand={rnd['u']} w^2={rnd['w'] ** 2} "
              f"P_ee*P_gg={rnd['P_ee'] * rnd['P_gg']}")


def table_onset():
    print("\n== 6. Entanglement onset (float) ==")
    for n in (2, 4, 8):
        row = []
        for p in (0.25, 0.5, 0.6, 0.75, 0.9):
            onset = onset_time(n, p, t_max=8.0, dt=0.002)
            row.append(f"p={p}: {'immediate' if onset and onset < 0.01 else round(onset, 3) if onset else None}")
        print(f"N={n}: " + "; ".join(row))


def table_short_time():
    print("\n== 7. Short-time negativity growth (float) ==")
    for n in (4, 6, 8):
        for p in (0.25, 0.5):
            series = scan(n, p, 0.02, 0.0002)
            pts = [(t, neg) for t, neg, _ in series if t > 0 and neg > 1e-13]
            (t1, n1), (t2, n2) = pts[2], pts[20]
            slope = log(n2 / n1) / log(t2 / t1)
            coeff = n2 / t2 if p < 0.5 else n2 / t2 ** 2
            print(f"N={n} p={p}: slope={slope:.3f} coeff={coeff:.4f}")


def table_peak():
    print("\n== 8. Peak pair negativity vs N (float) ==")
    for p in (0.25, 0.5):
        for n in (2, 4, 8, 16, 32, 64, 128):
            t, peak = peak_negativity(n, p)
            print(f"p={p} N={n:3d} peak={peak:.6f} N*peak={n * peak:.4f} "
                  f"t_peak={t:.4f} N*t_peak={n * t:.3f}")


def table_phase_randomised():
    print("\n== 9. Phase-randomised twin: max negativity (float) ==")
    for n in (4, 8):
        for p in (0.25, 0.5, 0.75):
            series = scan(n, p, 3.0, 0.002, eta=0.0)
            print(f"N={n} p={p}: max neg={max(x[1] for x in series):.3e}")


def table_eta():
    print("\n== 10. Partial coherence eta: peak negativity, N=8 p=1/2 (float) ==")
    for eta in (0.0, 0.25, 0.5, 0.75, 1.0):
        t, peak = peak_negativity(8, 0.5, eta=eta)
        print(f"eta={eta}: peak={peak:.6f} at t={t:.3f}")


def table_squeezing():
    print("\n== 11. Transverse spin squeezing proxy, p=1/2 (float) ==")
    for n in (4, 8, 16, 32, 64, 128):
        series = scan(n, 0.5, 12.0 / n + 2.0, min(0.002, 0.05 / n))
        best = max((x for x in series if x[2] is not None),
                   key=lambda x: x[2])
        print(f"N={n:3d} max squeezing={best[2]:.3f} dB at t={best[0]:.4f}")


def table_witness():
    print("\n== 12. Witness W=|u|-sqrt(P_ee P_gg) vs negativity sign (float) ==")
    for n, p in ((4, 0.25), (4, 0.75), (8, 0.5)):
        agree = total = 0
        for t, sectors in integrate(n, p, 3.0, 0.005):
            rho = pair_matrix(n, sectors)
            w_val = abs(rho[0][3]) - sqrt(max(rho[0][0] * rho[3][3], 0.0))
            from dicke_lab.core import negativity
            neg, _ = negativity(n, sectors)
            if abs(neg) > 1e-7 or abs(w_val) > 1e-7:
                total += 1
                if (neg > 1e-7) == (w_val > 1e-7):
                    agree += 1
        print(f"N={n} p={p}: sign agreement {agree}/{total}")


def main():
    start = time.time()
    table_rates()
    table_waiting()
    table_populations()
    table_sectors()
    table_pair_t0()
    table_onset()
    table_short_time()
    table_peak()
    table_phase_randomised()
    table_eta()
    table_squeezing()
    table_witness()
    print(f"\nTotal: {time.time() - start:.1f}s")


if __name__ == "__main__":
    main()
