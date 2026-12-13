"""Drug-drug graph for the ML-GCN drug branch (see train.py configs mlgcn_*)."""
import torch

BETA_LACTAM_CLASSES = ('carbapenem', 'cephalosporin', 'penicillin_inhibitor', 'monobactam')
SHUFFLE_SEED = 0


def drug_adjacency(spec, drugs):
    """Pre-specified expert graph (not tuned): weight 1 within a drug class, 0.5 between beta-lactam classes,
    self-loops; the heterogeneous 'other' class gets no within-class edges. 'class_shuffled' relabels the drugs of
    the same graph with a fixed permutation (same structure, wrong drugs)."""
    from build_drug_features import GROUPS
    group_of = {d: g for g, ds in GROUPS.items() for d in ds}
    D = len(drugs); A = torch.eye(D)
    for i, di in enumerate(drugs):
        for j, dj in enumerate(drugs):
            gi, gj = group_of[di], group_of[dj]
            if i != j and gi == gj and gi != 'other':
                A[i, j] = 1.
            elif i != j and gi in BETA_LACTAM_CLASSES and gj in BETA_LACTAM_CLASSES:
                A[i, j] = .5
    if spec == 'class_shuffled':
        p = torch.randperm(D, generator=torch.Generator().manual_seed(SHUFFLE_SEED))
        A = A[p][:, p]
    elif spec != 'class':
        raise ValueError(spec)
    return A
