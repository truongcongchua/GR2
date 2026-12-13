"""Normal likelihood for exact and censored log2 MIC observations.

All tensors must be finite where used. Observation types are 0 exact,
1 left-censored, 2 right-censored and 3 interval-censored.
"""
import math
import torch


def normal_mic_nll(mu, sigma, kind, lower, upper):
    tensors = (mu, sigma, kind, lower, upper)
    if any(t.shape != mu.shape for t in tensors):
        raise ValueError('all inputs must have the same shape')
    if not torch.isfinite(mu).all() or not torch.isfinite(sigma).all() or (sigma <= 0).any():
        raise ValueError('mu must be finite and sigma must be finite and positive')
    if not ((kind >= 0) & (kind <= 3) & (kind == kind.floor())).all():
        raise ValueError('invalid observation type')
    result = torch.empty_like(mu)
    exact = kind == 0
    left = kind == 1
    right = kind == 2
    interval = kind == 3
    if not torch.isfinite(lower[exact | right | interval]).all() or not torch.isfinite(upper[left | interval]).all():
        raise ValueError('required bounds must be finite')
    if (lower[interval] >= upper[interval]).any():
        raise ValueError('interval lower bound must be less than upper bound')
    z = (lower[exact] - mu[exact]) / sigma[exact]
    result[exact] = sigma[exact].log() + 0.5 * z.square() + 0.5 * math.log(2 * math.pi)
    result[left] = -torch.special.log_ndtr((upper[left] - mu[left]) / sigma[left])
    result[right] = -torch.special.log_ndtr((mu[right] - lower[right]) / sigma[right])
    a = (lower[interval] - mu[interval]) / sigma[interval]
    b = (upper[interval] - mu[interval]) / sigma[interval]
    # Work in the nearer tail, so both probabilities do not round to one.
    hi = torch.special.log_ndtr(torch.where(a > 0, -a, b))
    lo = torch.special.log_ndtr(torch.where(a > 0, -b, a))
    result[interval] = -(hi + torch.log(-torch.expm1(lo - hi)))
    return result


def macro_drug_nll(nll, drug_id):
    """Mean per drug then mean across represented drugs, for a complete set."""
    if nll.ndim != 1 or drug_id.shape != nll.shape or not nll.numel():
        raise ValueError('expected nonempty 1-D loss and matching drug IDs')
    return torch.stack([nll[drug_id == drug].mean() for drug in torch.unique(drug_id)]).mean()
