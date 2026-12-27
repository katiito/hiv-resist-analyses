"""Mutant selection window model for which drug in a regimen loses activity first.

Fitness function follows Feder et al., eLife 2021, Equations 1, 2 and 4, which
in turn follow Rosenbloom et al., Nat Med 2012:

    r_sensitive,D(x) = 1 / (1 + (x / IC50_D) ** m_D)
    r_resistant,D(x) = (1 - s_D) / (1 + (x / (rho_D * IC50_D)) ** (m_D * (1 + sigma_D)))
    R(i, t)          = R00 * prod_D r_i,D(C_D(t))        with R00 = 10

Drug concentration decays from Cmax after a single last dose (Feder Eq 3):

    C_D(t) = Cmax_D * 2 ** (-t / halflife_D)

The predicted first failure is the drug whose resistant genotype holds the
widest mutant selection window: the interval over which that genotype's
reproductive ratio is both above one and above the resident genotype's.

This differs from Feder et al. in readout. They ran a 10-year stochastic
simulation with a latent reservoir and adherence, and recorded which genotype
reached viral rebound. This model is deterministic, uses a single last dose,
and scores window width. It contains no mutation rates, so it is conditioned
on the mutant being present, equally for every drug.
"""

R00 = 10.0


def reproductive_ratio(drugs, genotype, t, cost, pk, mut):
    """R of the genotype resistant to `genotype`, at time t hours after the last dose."""
    p = 1.0
    for d in drugs:
        ic50, slope, cmax, halflife = pk[d]
        C = cmax * 2 ** (-t / halflife)
        if d in genotype:
            rho, sigma = mut[d]["rho"], mut[d]["sigma"]
            p *= (1.0 - cost[d]) / (1.0 + (C / (rho * ic50)) ** (slope * (1 + sigma)))
        else:
            p *= 1.0 / (1.0 + (C / ic50) ** slope)
    return R00 * p


def _bisect(predicate, lo, hi, iterations=40):
    for _ in range(iterations):
        mid = (lo + hi) / 2
        if predicate(mid):
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def window(drugs, resident, candidate, cost, pk, mut, tmax=6000.0):
    """Width in days of the candidate genotype's mutant selection window."""
    g = resident | {candidate}
    fc = lambda t: reproductive_ratio(drugs, g, t, cost, pk, mut)
    fr = lambda t: reproductive_ratio(drugs, resident, t, cost, pk, mut)
    if fc(tmax) <= 1.0:
        return 0.0
    t_open = 0.0 if fc(0.0) > 1.0 else _bisect(lambda t: fc(t) > 1.0, 0.0, tmax)
    if fc(t_open) <= fr(t_open):
        return 0.0
    t_close = tmax if fc(tmax) > fr(tmax) else _bisect(lambda t: fc(t) <= fr(t), t_open, tmax)
    return max(0.0, (t_close - t_open) / 24)


def first_failure(drugs, cost, pk, mut):
    """The drug predicted to lose activity first, or None if no window opens."""
    w = {d: window(drugs, frozenset(), d, cost, pk, mut) for d in drugs}
    if max(w.values()) <= 0:
        return None
    return max(w, key=w.get)
