"""Small numeric helpers that several experiments need and that used to be copied into each of them.

    zscore(p)   (p - mean) / (sd + 1e-12): the scale on which predictions of different models are averaged into an ensemble

Library: no command line; imported by sgrna.compare.lit_followups, sgrna.compare.vs_crisprhal, sgrna.controls.sealed, sgrna.tuning.mix_ecoli and
  sgrna.tuning.tune_ecoli.

Provides:
    zscore(p)   the vector `p` standardised to mean 0 and standard deviation 1 (with 1e-12 added to the deviation), the scale on which predictions of
      different models are averaged
"""
from __future__ import annotations


def zscore(p):
    """Standardise a vector of predictions (the 1e-12 keeps a constant vector from dividing by zero)."""
    return (p - p.mean()) / (p.std() + 1e-12)
