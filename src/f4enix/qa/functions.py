from math import sqrt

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
    # just empty dicts if None so we deal only with actual dictionaries
    if rand_errs is None:
        rand_errs = {}
    if sys_errs is None:
        sys_errs = {}

    # compute total random error
    s_rand_dict = {}
    for key, vals in rand_errs.items():
        err = 0
        for val in vals:
            err += (val) ** 2
        s_rand = sqrt(err)
        s_rand_dict[key] = s_rand

    # compute total systematic error
    s_sys_dict = {}
    for key, vals in sys_errs.items():
        s_sys = 1
        for val in vals:
            s_sys *= val + 1
        s_sys_dict[key] = s_sys - 1

    # Solve for each key in the error dictionaries
    rows = []
    for key in s_rand_dict.keys():
        s_sys = s_sys_dict.get(key, 0)
        s_rand = s_rand_dict[key]
        P = (confidence_target * (s_sys + s_rand) - s_sys) / s_rand
        n_two = sqrt(2) * erfinv(P)  # P = erf(n/sqrt(2)), two-sided
        # this is equivalent to \Phi(n)=1/2 * (1 + erf(n/sqrt(2)))
        # since scipy uses a normal pdf with mean 0 and std=1
        n_one = norm.ppf(P)  # P = Phi(n), one-sided
        rows.append(
            {
                "Component": key,
                "tot sys err": s_sys,
                "tot rand err": s_rand,
                "P-val": P,
                "n (two-sided)": n_two,
                "n (one-sided)": n_one,
                "UF (two-sided)": 1 + s_sys + n_two * s_rand,
                "UF (one-sided)": 1 + s_sys + n_one * s_rand,
            }
        )

    df = pd.DataFrame(rows).set_index("Component")
    return df.round(4)
