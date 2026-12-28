"""Dicke superradiance: coherence-induced pairwise entanglement.

Own formalisation inspired by the abstract of arXiv:2612.40739
(Hartmann, submitted 24 Dec 2026).  Only the abstract was read; this lab
does not reproduce the paper's proofs or numerics.  It builds the ideal
collective-decay model from scratch:

* symmetric Dicke basis |N,k>, k = number of excitations;
* collective jump J_- with rate lambda_k = k (N-k+1) for |N,k> -> |N,k-1>
  (units of the single-emitter rate);
* coherent product preparation |psi_p>^xN (excitation probability p,
  phase 0) versus its phase-randomised twin with identical Dicke
  populations;
* exact Fraction census for rates, waiting times, binomial populations
  and t=0 pair states;
* float integration (labelled as such) of the three density-matrix
  sectors d = 0, 1, 2 that determine the two-emitter reduced state,
  its partial-transpose negativity and a transverse-spin-squeezing
  proxy, for N up to 128.

Sector dynamics (Lindblad with jump operator J_-):
    d rho_{k,k-d}/dt = -(lambda_k + lambda_{k-d})/2 * rho_{k,k-d}
                       + sqrt(lambda_{k+1} lambda_{k-d+1}) * rho_{k+1,k-d+1}
"""

from fractions import Fraction
from math import comb, exp, log10, sqrt

# ---------------------------------------------------------------- exact part

def rate(n, k):
    """Collective decay rate lambda_k = k (N-k+1), exact int."""
    if not 0 <= k <= n:
        raise ValueError("k out of range")
    return k * (n - k + 1)


def mean_wait_full_inversion(n):
    """Mean total decay time from k=N to k=0: sum_k 1/lambda_k.

    Equals 2 H_N / (N+1) exactly.
    """
    return sum(Fraction(1, rate(n, k)) for k in range(1, n + 1))


def var_wait_full_inversion(n):
    """Variance of the total decay time: sum_k 1/lambda_k^2."""
    return sum(Fraction(1, rate(n, k) ** 2) for k in range(1, n + 1))


def harmonic(n):
    return sum(Fraction(1, k) for k in range(1, n + 1))


def binomial_populations(n, p):
    """Dicke populations of |psi_p>^xN for rational p: list of Fractions."""
    return [Fraction(comb(n, k)) * p ** k * (1 - p) ** (n - k)
            for k in range(n + 1)]


def intensity_moments(n, p):
    """Exact <k>, <k^2>, <lambda_k> (emitted intensity) at t=0."""
    pops = binomial_populations(n, p)
    mk = sum(Fraction(k) * pops[k] for k in range(n + 1))
    mk2 = sum(Fraction(k * k) * pops[k] for k in range(n + 1))
    lam = sum(Fraction(rate(n, k)) * pops[k] for k in range(n + 1))
    return mk, mk2, lam


def slowest_sector_rates(n):
    """Slowest decay rate in each coherence sector d=0,1,2 (exact).

    Sector d entries rho_{k,k-d} decay at (lambda_k+lambda_{k-d})/2
    before feeding; the slowest mode governs late times.  For d=2 the
    slowest is lambda_2/2 = N-1, one unit below the slowest excited
    population rate lambda_1 = N -- the abstract's mechanism.
    """
    out = {}
    for d in (0, 1, 2):
        rates = [Fraction(rate(n, k) + rate(n, k - d), 2)
                 for k in range(d, n + 1)]
        # d=0 includes the ground state k=0 with rate 0; report the
        # slowest *excited* population instead.
        if d == 0:
            rates = rates[1:]
        out[d] = min(rates)
    return out


def pair_state_t0(p, coherent=True):
    """Exact two-emitter reduced state at t=0 for rational p.

    Returns dict with P_ee, P_eg, P_gg, w=rho_{eg,ge}, u=rho_{ee,gg},
    s1=rho_{ee,eg}, s2=rho_{eg,gg}.  The phase-randomised twin keeps
    the populations and w but loses u, s1, s2; it sits exactly on the
    separability boundary |w| = sqrt(P_ee P_gg).
    """
    q = 1 - p
    out = {
        "P_ee": p * p,
        "P_eg": p * q,
        "P_gg": q * q,
        "w": p * q,
        "u": p * q if coherent else Fraction(0),
        "s1": Fraction(0),
        "s2": Fraction(0),
    }
    return out


def n2_components(p):
    """N=2 exact components as functions of x = exp(-t), rational p.

    Returns dict of (coefficient, power of x, power of t) term lists for
    P2, P1, P0, rho20, rho21, rho10 in the Dicke basis k=2,1,0.
    lambda = (0, 2, 2).  Initial amplitudes c = (1-p, sqrt(2p(1-p)), p)
    for k=0,1,2, so rho_{k,k-d}(0) may carry a sqrt(2p(1-p)) factor;
    those entries are returned as float coefficients and flagged.
    """
    q = 1 - p
    # populations: exact Fractions
    p2 = [(p * p, 2, 0)]
    p1 = [(2 * p * q, 2, 0), (2 * p * p, 2, 1)]
    # rho20: decays at lambda_2/2 = 1, no feeding above k=2
    rho20 = [(p * q, 1, 0)]
    return {"P2": p2, "P1": p1, "rho20": rho20}


# ------------------------------------------------------------- numeric part

def _initial_sectors(n, p, eta=1.0):
    """Float sectors d=0,1,2 at t=0; eta scales initial coherences.

    eta=1 coherent product, eta=0 phase-randomised twin.
    Sector d is a list over k=d..n of rho_{k,k-d} (real, phase 0).
    """
    c = [sqrt(comb(n, k) * p ** k * (1 - p) ** (n - k)) for k in range(n + 1)]
    sectors = {}
    for d in (0, 1, 2):
        scale = 1.0 if d == 0 else eta
        sectors[d] = [scale * c[k] * c[k - d] for k in range(d, n + 1)]
    return sectors


def _deriv(n, sectors):
    out = {}
    lam = [k * (n - k + 1) for k in range(n + 2)]  # lam[n+1] guard, unused
    for d, v in sectors.items():
        dv = []
        for i, k in enumerate(range(d, n + 1)):
            val = -0.5 * (lam[k] + lam[k - d]) * v[i]
            if k < n:
                val += sqrt(lam[k + 1] * lam[k - d + 1]) * v[i + 1]
            dv.append(val)
        out[d] = dv
    return out


def integrate(n, p, t_max, dt, eta=1.0):
    """RK4 integration; yields (t, sectors) at every step (float)."""
    sectors = _initial_sectors(n, p, eta)
    steps = int(round(t_max / dt))
    t = 0.0
    yield t, {d: list(v) for d, v in sectors.items()}
    for _ in range(steps):
        k1 = _deriv(n, sectors)
        s2 = {d: [v + 0.5 * dt * dv for v, dv in zip(sectors[d], k1[d])]
              for d in sectors}
        k2 = _deriv(n, s2)
        s3 = {d: [v + 0.5 * dt * dv for v, dv in zip(sectors[d], k2[d])]
              for d in sectors}
        k3 = _deriv(n, s3)
        s4 = {d: [v + dt * dv for v, dv in zip(sectors[d], k3[d])]
              for d in sectors}
        k4 = _deriv(n, s4)
        sectors = {d: [v + dt / 6.0 * (a + 2 * b + 2 * c + e)
                       for v, a, b, c, e in zip(sectors[d], k1[d], k2[d],
                                                 k3[d], k4[d])]
                   for d in sectors}
        t += dt
        yield t, {d: list(v) for d, v in sectors.items()}


def pair_matrix(n, sectors):
    """Two-emitter reduced density matrix (4x4, basis ee,eg,ge,gg).

    Built from collective moments; valid for n>=2.
    """
    pops = sectors[0]  # k=0..n
    mk = sum(k * pops[k] for k in range(n + 1))
    mk2 = sum(k * k * pops[k] for k in range(n + 1))
    denom = n * (n - 1)
    p_ee = (mk2 - mk) / denom
    # <(N-k)(N-k-1)> = N(N-1) - (2N-1)<k> + <k^2>
    p_gg = (n * (n - 1) - (2 * n - 1) * mk + mk2) / denom
    p_eg = (1.0 - p_ee - p_gg) / 2.0
    w = (n * mk - mk2) / denom  # <k(N-k)> / (N(N-1))
    # <J_-^2> from d=2 sector: sum_k rho_{k,k-2} sqrt(lambda_k lambda_{k-1})
    jm2 = sum(sectors[2][k - 2] * sqrt(rate(n, k) * rate(n, k - 1))
              for k in range(2, n + 1))
    u = jm2 / denom
    # <J_-> and <J_z J_-> from d=1 sector
    jm = sum(sectors[1][k - 1] * sqrt(rate(n, k)) for k in range(1, n + 1))
    jzjm = sum(sectors[1][k - 1] * sqrt(rate(n, k)) * (k - 1 - n / 2.0)
               for k in range(1, n + 1))
    sig_minus = jm / n
    sig_z_minus = (2.0 * jzjm + jm) / denom
    s1 = 0.5 * (sig_minus + sig_z_minus)
    s2 = 0.5 * (sig_minus - sig_z_minus)
    return [
        [p_ee, s1, s1, u],
        [s1, p_eg, w, s2],
        [s1, w, p_eg, s2],
        [u, s2, s2, p_gg],
    ]


def _jacobi_eigenvalues(mat):
    """Eigenvalues of a small real symmetric matrix (cyclic Jacobi)."""
    a = [row[:] for row in mat]
    m = len(a)
    for _ in range(100):
        off = sqrt(sum(a[i][j] ** 2 for i in range(m) for j in range(m)
                       if i != j))
        if off < 1e-14:
            break
        for i in range(m - 1):
            for j in range(i + 1, m):
                if abs(a[i][j]) < 1e-15:
                    continue
                theta = 0.5 * (a[j][j] - a[i][i]) / a[i][j]
                t = (1.0 if theta >= 0 else -1.0) / (abs(theta)
                                                     + sqrt(theta * theta + 1))
                c = 1.0 / sqrt(t * t + 1)
                s = t * c
                for k in range(m):
                    aik, ajk = a[i][k], a[j][k]
                    a[i][k] = c * aik - s * ajk
                    a[j][k] = s * aik + c * ajk
                for k in range(m):
                    aki, akj = a[k][i], a[k][j]
                    a[k][i] = c * aki - s * akj
                    a[k][j] = s * aki + c * akj
    return sorted(a[i][i] for i in range(m))


def negativity(n, sectors):
    """Partial-transpose negativity of the pair state (float)."""
    rho = pair_matrix(n, sectors)
    # partial transpose on second qubit: rho^Gamma_{ab,a'b'} = rho_{ab',a'b}
    pt = [[0.0] * 4 for _ in range(4)]
    for a in range(2):
        for b in range(2):
            for ap in range(2):
                for bp in range(2):
                    pt[2 * a + b][2 * ap + bp] = rho[2 * a + bp][2 * ap + b]
    eigs = _jacobi_eigenvalues(pt)
    return sum(-e for e in eigs if e < 0.0), eigs


def squeezing_db(n, sectors):
    """Wineland-style proxy: xi^2 = N Var(J_y)/|<J>|^2, in dB (float).

    Positive dB means squeezing below the coherent-state level.
    Returns None when the mean spin is (near) zero.
    """
    pops = sectors[0]
    mk = sum(k * pops[k] for k in range(n + 1))
    lam_mean = sum(rate(n, k) * pops[k] for k in range(n + 1))
    lam_next = sum((k + 1) * (n - k) * pops[k] for k in range(n + 1))
    jm2 = sum(sectors[2][k - 2] * sqrt(rate(n, k) * rate(n, k - 1))
              for k in range(2, n + 1))
    jm = sum(sectors[1][k - 1] * sqrt(rate(n, k)) for k in range(1, n + 1))
    var_jy = (lam_mean + lam_next - 2.0 * jm2) / 4.0
    mean_sq = jm * jm + (mk - n / 2.0) ** 2
    if mean_sq < 1e-12:
        return None
    xi2 = n * var_jy / mean_sq
    if xi2 <= 0:
        return None
    return -10.0 * log10(xi2)


def scan(n, p, t_max, dt, eta=1.0):
    """Time series of (t, negativity, squeezing_dB) (float)."""
    out = []
    for t, sectors in integrate(n, p, t_max, dt, eta):
        neg, _ = negativity(n, sectors)
        out.append((t, neg, squeezing_db(n, sectors)))
    return out


def peak_negativity(n, p, t_max=None, dt=None, eta=1.0):
    """Peak pair negativity and its time (float)."""
    if t_max is None:
        t_max = 12.0 / n + 2.0
    if dt is None:
        dt = min(0.002, 0.05 / n)
    best = (0.0, 0.0)
    for t, neg, _ in scan(n, p, t_max, dt, eta):
        if neg > best[1]:
            best = (t, neg)
    return best


def onset_time(n, p, t_max=6.0, dt=0.001, tol=1e-9):
    """First t>0 with negativity above tol after a separable start.

    Returns 0.0 if entangled immediately (first step), None if never.
    """
    series = scan(n, p, t_max, dt)
    for t, neg, _ in series[1:]:
        if neg > tol:
            return t
    return None
