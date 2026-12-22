# Poster figures

Three figures, built by `make_figures.py` from data already in this repository.
Plain SVG, no plotting library, so they scale to A0 without blurring. PNGs at
twice scale sit beside them for slide software that will not place an SVG.

| figure | what it shows |
| --- | --- |
| `fig1_confident_is_not_unique` | adenylate kinase and calmodulin: the single prediction against each solved state, with the separation between the states |
| `fig2_coverage_not_identification` | the 3,166 accepted arrangements against both solved states, the single prediction marked, and the fabricated-state control beside it |
| `fig3_controls` | what the impossible-junction control does to acceptance, and what it fails to do to closeness |

Reproduce the data behind figure 2 and 3:

```
python3 reassemble/benchmark/89_enumerate.py \
  results/af_bm_calmodulin/calmodulin_1cll_chainA_unrelaxed_rank_001_*.pdb \
  --units 9-71,85-145 --bonds 14 --n 20000 --keep 50 --seed 7 \
  --scores scores.tsv \
  --refs reassemble/benchmark/calmodulin_extended_1cll.pdb:extended_1CLL,\
reassemble/benchmark/calmodulin_collapsed_1prw.pdb:collapsed_1PRW
```

The fabricated-state control, which is the one a reviewer will ask about:

```
python3 reassemble/benchmark/90_fabricate_states.py 101 10     # writes /tmp/decoys
# then rerun 89_enumerate.py with --refs pointing at those files
```

The headline claim the figures support is figure 1's: a confident prediction
names one state and says nothing about how many exist. Figure 2 is deliberately
weaker than it first looks, and the caption says so.
