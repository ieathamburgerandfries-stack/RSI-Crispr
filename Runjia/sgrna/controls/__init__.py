"""controls — see sgrna/README.md for what lives here.

Library: no command line; the package holds the modules below and no code.

Modules:
    diagnose              why the models stop improving: label ceiling, redundancy of each feature family with the 20-mer, residual headroom, permutation
      floors, the d_mechanics decomposition
    equiv_check           the array-based featurisers give the same matrices and predictions as the original ones
    family_a_controls     four controls on family A's gain: row count, window choice, circular shift of the flanks, Chi sites
    fold_distance         minimum Hamming distance from each validation guide to the training guides, under each fold scheme
    mappability_stratum   family A's gain inside strata of genome uniqueness and of read depth
    rederive              re-derives result files whose producer was lost and compares them with the stored files
    sealed                the sealed-genes test of adaptive overfitting (holdout, gene, crossscreen, organism)
    selector_audit        composition and cost of selecting columns by split gain against SHAP, and a redundancy-penalised selection rule
"""
