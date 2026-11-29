"""harness — see sgrna/README.md for what lives here.

Library: no command line; the package holds the modules below and no code.

Modules:
    cohort_groups   within-group share of the label's variance for each cohort and grouping (command)
    curated         loaders of the curated cohort: base columns, one feature family, group labels
    evaluate        model comparison and interpretability metrics (command)
    folds           whole-group fold assignment and the fit-and-score step shared by the held-out-gene experiments
    metrics         `zscore`
    notebook        notebook front end: one call per pipeline step
    run_ablation    the leakage-safe ablation of feature families, and the cross-validation every experiment reuses (command)
    seqnet          a convolutional network on raw DNA, against boosting (command)
"""
