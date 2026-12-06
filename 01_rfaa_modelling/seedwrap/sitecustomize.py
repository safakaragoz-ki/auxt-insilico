"""Seed every RNG at interpreter start-up, from $RFAA_SEED.

Put this directory on PYTHONPATH and CPython imports it automatically before
running the main module. That makes the seed independent of whether the local
rf2aa build exposes a `seed` config key, which varies between checkouts, so the
replicate runs are reproducible either way.

It only ever seeds; it imports no RFAA code and changes no RFAA behaviour. If
RFAA_SEED is unset it does nothing at all.
"""
import os

_seed = os.environ.get("RFAA_SEED")
if _seed:
    try:
        _seed = int(_seed)
    except ValueError:
        _seed = None

if _seed is not None:
    import random

    random.seed(_seed)
    try:
        import numpy as np

        np.random.seed(_seed)
    except Exception:
        pass
    try:
        import torch

        torch.manual_seed(_seed)
        if torch.cuda.is_available():
            torch.cuda.manual_seed_all(_seed)
        # Deterministic kernels where cuDNN offers them. RFAA's SE3 layers are
        # not fully deterministic even so, which is exactly why we run
        # replicates rather than trusting one run.
        try:
            torch.backends.cudnn.deterministic = True
            torch.backends.cudnn.benchmark = False
        except Exception:
            pass
    except Exception:
        pass

    import sys

    print(f"[sitecustomize] RNGs seeded with {_seed}", file=sys.stderr)
