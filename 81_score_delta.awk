# Pair two gate-3 .sc files by design name and report the per-design change in
# pae_interaction. Run with awk -f 81_score_delta.awk FILE_A FILE_B
# Columns are read by POSITION here, so check the header line is the usual one:
#   SCORE: binder_aligned_rmsd pae_binder pae_interaction pae_target ...   => $4
FNR == NR {
  if ($1 == "SCORE:" && $NF != "description") a[$NF] = $4
  next
}
$1 == "SCORE:" && $NF != "description" {
  if (!($NF in a)) { printf "%-28s only in B: %8.3f\n", $NF, $4; nb++; next }
  d = $4 - a[$NF]; ad = (d < 0 ? -d : d)
  printf "%-28s %8.3f %8.3f %+8.3f\n", $NF, a[$NF], $4, d
  n++; s += ad; if (ad > mx) { mx = ad; mxn = $NF }
  if (ad > 3.0) big++
  if ((a[$NF] < 10) != ($4 < 10)) flip++
}
END {
  printf "\npaired %d designs; mean |delta| = %.3f; max |delta| = %.3f (%s)\n", n, s/n, mx, mxn
  printf "designs moving more than 3 units: %d; designs crossing the gate of 10: %d\n", big+0, flip+0
  if (nb) printf "unpaired in B: %d\n", nb
}
