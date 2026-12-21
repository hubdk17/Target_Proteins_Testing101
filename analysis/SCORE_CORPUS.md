# What all the score tables say together

`results/score_tables/` holds 39 AF2 initial-guess score tables from every gate-3 run of
the programme — IL-6, MDM2, p53, MyBP-C, seq1, and all the OncoFlow targets. Until they
were collected in one place no one had read them together. `analysis/90_score_corpus.py`
does that (stdlib, CPU, seconds); its full output is `analysis/score_corpus_report.txt`.

```
python3 analysis/90_score_corpus.py results/score_tables
```

## The corpus

997 scored complexes across 39 tables. Six of the tables (`scN150.sc`, `sc40.sc`,
`design_1124_1722.sc`, `sc_mdm2_*`, `af2_mono.sc`) score the binder **alone**, so every
complex column in them is `nan`; the script drops those rather than comparing them with a
real complex score. 68 of the 997 are below the gate of 10.

## 1. The gate's own reproducibility, measured on 110 re-predictions

176 design names appear in more than one table. They split into two kinds, and the
difference matters:

- **66 are bit-identical.** The second job re-scored a cached prediction — `predict.py`
  skips an input that is already in `cplx_out` — so it measures nothing. This includes all
  60 CEACAM5 A3 designs, which is how the duplicate-submit artefact was caught.
- **110 differ**, i.e. the prediction was actually run again. These are the only replicate
  measurement the programme has.

Over those 110 repeats:

| quantity | value |
| --- | --- |
| mean abs. delta | 0.574 |
| median abs. delta | 0.178 |
| max delta | 5.494 |
| move more than 3 units | 4 of 110 |
| cross the gate | 3 of 110 |
| **cross the gate, counting only repeats whose mean is within 3 units of it** | **3 of 22 = 14%** |

The last line is the one to quote. A design scoring 26 cannot flip, so the all-repeats flip
rate of 2.7% understates the risk exactly where decisions are made. **Near the gate, about
one design in seven changes verdict between runs.** That confirms the standing "roughly one
in ten flips" claim with a stated denominator instead of an impression.

The distribution is heavy-tailed, as before: the median move is under 0.2 units while the
worst is 5.5.

**What this band does not cover.** 106 of the 110 repeats are IL-6 designs, 3 are the
CEACAM paralog arms and 1 is a short construct. It is a well-measured band for IL-6 and
nothing more; no OncoFlow target has a replicate of its own, because the one apparent
repeat there was a cache re-score. Any OncoFlow margin still has to be read against the
IL-6 band, with that said out loud.

## 2. Nothing cheaper predicts the gate

Correlation of every other column with `pae_interaction`:

| column | all rows (n=997) | passers only (n=68) |
| --- | --- | --- |
| target_aligned_rmsd | r 0.55, rho 0.68 | r 0.13, rho 0.32 |
| pae_binder | 0.30 / 0.34 | 0.35 / 0.29 |
| binder_aligned_rmsd | 0.26 / 0.36 | -0.09 / -0.02 |
| plddt_binder | -0.25 / -0.19 | -0.54 / -0.34 |
| plddt_total | -0.26 / -0.25 | -0.34 / -0.21 |
| plddt_target | -0.14 / -0.04 | -0.18 / -0.16 |

`target_aligned_rmsd` looks like a predictor over the whole corpus (rho 0.68) and is not
one: it is high precisely when AF2 moved the binder off the designed site, which is the
same event as the saturated score. Restricted to designs that pass, it carries almost
nothing (rho 0.32). Every other column is weak in both views.

So there is **no cheap pre-GPU filter hiding in these columns.** A pipeline cannot rank or
screen designs on confidence numbers it already has; the GPU gate has to be run, and the
decoy control remains the discriminator. This is the project's core claim measured on the
whole corpus rather than on one run.

`plddt_binder` at -0.54 among passers is the one entry worth a second look, and it is not a
filter either: it says a passer whose binder folds well tends to score better, on 68 points,
with a rank correlation of only -0.34.
