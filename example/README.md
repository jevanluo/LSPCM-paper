# C++ PCM--PK example

This example uses a small, fully generated data set. 

From the repository root, run the four stages in order:

```sh
Rscript --vanilla example/01_generate_data.R
Rscript --vanilla example/02_fit_cpp.R
Rscript --vanilla example/03_postprocess.R
Rscript --vanilla example/04_plot_interaction_map.R
```

The fitting script requires `Rcpp` and a working C++ compiler. Post-processing
requires `posterior`. Plotting requires `ggplot2`; `ggrepel` is optional but
recommended. The fit uses the sole C++ source, `pcm_pk_mcmc.cpp`, and verifies
that every chain uses the full C++ PCM--PK MCMC sweep.
Default settings are four chains, 30,000 iterations, 15,000 warm-up iterations, and thinning by 15. The longer default is deliberate: short runs of a latent-position model are useful as interface checks but often do not mix adequately.

For a quick execution check, use:

```sh
Rscript --vanilla example/01_generate_data.R
Rscript --vanilla example/02_fit_cpp.R --smoke
Rscript --vanilla example/03_postprocess.R --smoke
Rscript --vanilla example/04_plot_interaction_map.R --smoke --allow-unconverged
```

Smoke mode uses two very short chains. It verifies compilation, interfaces,
and output structure; it is not evidence of convergence.

## What the post-processing script does

1. **Posterior summaries.** It summarizes sampled `theta`, nonreference
   `beta`, and `gamma` parameters using posterior means, standard deviations, central intervals, rank-normalized split R-hat, and bulk/tail effective sample sizes. It also writes manuscript-scale step summaries using `delta = -beta`, with interval endpoints reversed correctly. Fixed
   `beta[i,1] = 0` entries are excluded.
2. **Invariant convergence checks.** It evaluates log loss, Brier score, the
   mean absolute adjacent interaction adjustment, and every `Delta[j,i,k]` at each retained draw. These quantities do not change under rotation or reflection of the latent positions. Sampler acceptance rates are also saved as health metadata; they are not substitutes for R-hat and ESS.
3. **Procrustes alignment.** It first multiplies each draw's positions by the
   corresponding draw of `gamma`, placing distances on the latent interaction contribution scale. It then rigidly translates, rotates, and reflects every configuration toward the retained draw with the largest `gamma`, without dilation. Gamma absorption is a reporting reparameterization, not Procrustes scaling. The reference orientation is arbitrary and should not be interpreted substantively.
4. **Posterior summaries.** It reports scalar parameters, adjacent interaction
   adjustments, gamma-absorbed person and item-category positions, and
   secondary R-hat and ESS diagnostics for aligned coordinates.

## What the plot-only script does

`04_plot_interaction_map.R` reads the aligned person and item-category CSV
files created by step 03. It plots posterior mean person positions in gray,
connects adjacent categories belonging to the same item, and labels the
zero-based item-category positions as `I1:0`, `I1:1`, and so forth. Equal axis
scaling preserves the distance display.

The script stops when the convergence gate has not passed. The
`--allow-unconverged` option exists only to test plotting with smoke output.
It writes `interaction_map.pdf` under `results/example/{full|smoke}/plots/`.

All generated data, fits, and post-processed tables are written under `data/`
or `results/`.
