"""dicke-lab: coherence-induced entanglement in ideal Dicke superradiance."""

from .core import (
    binomial_populations,
    harmonic,
    integrate,
    intensity_moments,
    mean_wait_full_inversion,
    n2_components,
    negativity,
    onset_time,
    pair_matrix,
    pair_state_t0,
    peak_negativity,
    rate,
    scan,
    slowest_sector_rates,
    squeezing_db,
    var_wait_full_inversion,
)

__all__ = [
    "binomial_populations",
    "harmonic",
    "integrate",
    "intensity_moments",
    "mean_wait_full_inversion",
    "n2_components",
    "negativity",
    "onset_time",
    "pair_matrix",
    "pair_state_t0",
    "peak_negativity",
    "rate",
    "scan",
    "slowest_sector_rates",
    "squeezing_db",
    "var_wait_full_inversion",
]

__version__ = "0.1.0"
