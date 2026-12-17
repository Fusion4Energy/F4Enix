from math import hypot, isfinite, prod, sqrt

import pandas as pd
from scipy.special import erfinv
from scipy.stats import norm


def compute_uf(
    rand_errs: dict[str, list[float]] | None = None,
    sys_errs: dict[str, list[float]] | None = None,
    confidence_target: float = 0.95,
):
    """Compute Uncertainty Factors (UF) for Monte Carlo results.

    For each component, the systematic and random relative errors are
    combined into one multiplicative Uncertainty Factor. Multiplying the
    calculated result by UF gives a conservative upper bound on the true
    value at the requested confidence level.

    The method works as follows:

    1. Total random error: the independent random relative errors are
       combined in quadrature::

           sigma_ran = sqrt(sum(e_i ** 2))

    2. Total systematic error: the systematic relative errors are treated
       as multiplicative bias factors and fully included::

           sigma_sys = prod(1 + e_j) - 1

    3. Required probability: the confidence is defined as

           C = (sigma_sys + P * sigma_ran) / (sigma_sys + sigma_ran)

       Solving for the probability ``P`` needed to reach ``C``::

           P = (C * (sigma_sys + sigma_ran) - sigma_sys) / sigma_ran

    4. Number of random standard deviations ``n`` that gives ``P``.
       Two conventions are reported:

       - two-sided: ``P = erf(n / sqrt(2))``, the probability that the
         random error lies within +/- n*sigma. This matches the reference
         formulation and is more conservative.
       - one-sided: ``P = Phi(n)``, the probability that the true value lies
         below +n*sigma. This is the statistically appropriate choice for an
         upper bound.

    5. Uncertainty Factor::

           UF = 1 + sigma_sys + n * sigma_ran

    Parameters
    ----------
    rand_errs : dict[str, list[float] | np.ndarray] | None, optional
        Random relative errors (as fractions, e.g. 0.1 for 10 %) for each
        component name. Include the Monte Carlo statistical error here. Each
        component in this dict produces one row of output. By default None,
        which is treated as an empty dict.
    sys_errs : dict[str, list[float] | np.ndarray] | None, optional
        Systematic relative errors (as fractions) for each component name.
        A component missing from this dict is given ``sigma_sys = 0``.
        Components that appear only here and not in ``rand_errs`` are
        ignored. By default None.
    confidence_target : float, optional
        Target confidence ``C`` as a fraction (0 < C < 1), by default 0.95.

    Returns
    -------
    pd.DataFrame
        Table containing the uncertainty factors for each component.
        With no random uncertainty, both factors are 1 + sigma_sys,
        both multipliers n are zero and the probability is undefined (NaN).

    Raises
    ------
    ValueError
        If the confidence is outside (0, 1), an error total is non-finite,
        or the required probability cannot yield finite normal quantiles.

    Notes
    -----
    - All errors are relative, so UF is a multiplier on the calculated value.
    - Random error sources are assumed to be independent and normally
      distributed.

    Examples
    --------
    >>> rand_errs = {"VV": [0.04, 0.2, 0.07, 0.1, 0.1],
    ...              "BLKT": [0.04, 0.1, 0.1, 0.1]}
    >>> sys_errs = {"VV": [0.1]}
    >>> df = compute_uf(rand_errs, sys_errs, confidence_target=0.95)
    """
    if not 0 < confidence_target < 1:
        raise ValueError("confidence_target must be strictly between 0 and 1.")
    if rand_errs is None:
        rand_errs = {}
    if sys_errs is None:
        sys_errs = {}

    columns = [
        "Component",
        "tot sys err",
        "tot rand err",
        "P-val",
        "n (two-sided)",
        "n (one-sided)",
        "UF (two-sided)",
        "UF (one-sided)",
    ]
    rows = []
    for key, errors in rand_errs.items():
        s_rand = hypot(*errors)
        s_sys = prod(1 + e for e in sys_errs.get(key, [])) - 1
        if not isfinite(s_rand) or not isfinite(s_sys):
            raise ValueError(f"Non-finite uncertainty for component {key!r}.")
        if s_rand == 0:
            probability = float("nan")
            n_two = n_one = 0.0
        else:
            probability = confidence_target - (1 - confidence_target) * s_sys / s_rand
            if not 0 < probability < 1:
                raise ValueError(
                    f"Required probability for component {key!r} is {probability}; "
                    "expected a value strictly between 0 and 1."
                )
            n_two = sqrt(2) * erfinv(probability)
            n_one = norm.ppf(probability)
        rows.append(
            (
                key,
                s_sys,
                s_rand,
                probability,
                n_two,
                n_one,
                1 + s_sys + n_two * s_rand,
                1 + s_sys + n_one * s_rand,
            )
        )

    return pd.DataFrame(rows, columns=columns).set_index("Component").round(4)
