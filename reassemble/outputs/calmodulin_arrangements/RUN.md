# Calmodulin arrangement set

50 arrangements of calmodulin's two lobes, produced by
`../../benchmark/89_enumerate.py` from the predicted model in
`results/af_bm_calmodulin/`, kept rigid and placed against each other.

```
python3 reassemble/benchmark/89_enumerate.py \
  results/af_bm_calmodulin/calmodulin_1cll_chainA_unrelaxed_rank_001_*.pdb \
  --units 9-71,85-145 --bonds 14 --n 20000 --keep 50 --seed 7 \
  --refs reassemble/benchmark/calmodulin_extended_1cll.pdb:extended_1CLL,\
reassemble/benchmark/calmodulin_collapsed_1prw.pdb:collapsed_1PRW
```

20,000 draws, 16% accepted, 108 s on one core. Each file keeps residues 9-71
exactly as predicted and places 85-145 as a rigid body; residues 1-8, 72-84 and
146-148 are deliberately absent, because the linker is not built and no atom
here is invented. Each file's REMARK line gives its junction span and where that
span falls in the distribution for a 14-bond linker.

Against the two solved states, whole-chain CA RMSD:

| reference | the single prediction | best of all 3,300 accepted | best of these 50 |
| --- | --- | --- | --- |
| extended 1CLL | 9.83 A | 3.55 A | 4.79 A |
| collapsed 1PRW | 10.83 A | 3.21 A | 6.26 A |

The gap between the third and fourth columns is a selection effect, not a search
failure: greedy maximum-spread selection keeps extremes rather than cluster
centres. Re-run with a larger `--keep` to close it.

Control: `--bonds 2` drops acceptance to 0.3% and the gain over the single
prediction to +0.28 A.
