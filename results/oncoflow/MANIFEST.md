# OncoFlow binder workstream - archived results

Archived 2026-12-21 06:07 UTC from dgxhnode6:/home/dakshcsed/rfd by 82_archive_results.sbatch.

## Contents
- `scores/` - gate-3 score files, plain text. `pae_interaction` is the gate (< ~10 passes).
- `<set>/designed_poses.tar.gz` - the complexes as DESIGNED (BoltzGen pose), input to the gate.
- `<set>/af2_predictions.tar.gz` - the AF2 initial-guess predicted complexes (`*_af2pred.pdb`).
- `boltzgen/` - the generator's own inverse-folded designs (.cif).

## Sets
| set | target | designs in | designs out |
|---|---|---|---|
| cea5n | see oncoflow/*_receptor.pdb | 20 | 20 |
| cea5n_ctrl | see oncoflow/*_receptor.pdb | 3 | 3 |
| cea5n_para | see oncoflow/*_receptor.pdb | 3 | 3 |
| cea5a3b3 | see oncoflow/*_receptor.pdb | 60 | 60 |
| cea5a3 | see oncoflow/*_receptor.pdb | 60 | 60 |
| egfrd3 | see oncoflow/*_receptor.pdb | 60 | 60 |
| cea6n | see oncoflow/*_receptor.pdb | 60 | - |

## Files
./boltzgen/bg_ceacam5_a3b3_bindany_1215_1902.tar.gz	14064744 bytes
./boltzgen/bg_ceacam5_a3_bindany_1217_2041.tar.gz	9545905 bytes
./boltzgen/bg_ceacam5_n_bindany_1212_1810.tar.gz	3591086 bytes
./boltzgen/bg_ceacam6_n_bindany_1220_1500.tar.gz	10409860 bytes
./boltzgen/bg_egfr_d3_bindany_1220_1500.tar.gz	14139714 bytes
./cea5a3/af2_predictions.tar.gz	2910089 bytes
./cea5a3b3/af2_predictions.tar.gz	4262197 bytes
./cea5a3b3/designed_poses.tar.gz	1841118 bytes
./cea5a3/designed_poses.tar.gz	1196826 bytes
./cea5n/af2_predictions.tar.gz	1095216 bytes
./cea5n_ctrl/af2_predictions.tar.gz	160477 bytes
./cea5n_ctrl/designed_poses.tar.gz	59784 bytes
./cea5n/designed_poses.tar.gz	454987 bytes
./cea5n_para/af2_predictions.tar.gz	157342 bytes
./cea5n_para/designed_poses.tar.gz	72357 bytes
./cea6n/designed_poses.tar.gz	1319012 bytes
./egfrd3/af2_predictions.tar.gz	4324294 bytes
./egfrd3/designed_poses.tar.gz	1821310 bytes
./MANIFEST.md	949 bytes
./scores/cp_cea5a3b3_cea5a3b3_1217_1020.sc	7284 bytes
./scores/cp_cea5a3_cea5a3_1218_1944.sc	7164 bytes
./scores/cp_cea5a3_cea5a3_1220_1500.sc	7164 bytes
./scores/cp_cea5n_cea5n_1212_2015.sc	2464 bytes
./scores/cp_cea5n_ctrl_cea5nctrl_1214_1925.sc	520 bytes
./scores/cp_cea5n_para_cea5npara_1214_1933.sc	510 bytes
./scores/cp_cea5n_para_cea5npara2_1215_1839.sc	510 bytes
./scores/cp_cea5n_para_cea5npara2_1215_1845.sc	510 bytes
./scores/cp_egfrd3_egfrd3_1220_1547.sc	7164 bytes
