#!/usr/bin/env python3
"""
PARALOG COUNTER-SCREEN input builder. Takes one designed binder+CEACAM5 complex and
rebuilds it against the CEACAM1 and CEACAM6 N-domains, which are pre-superposed onto
the CEACAM5 N-domain frame (so the binder keeps its exact pose and the only thing that
changes is the target's chemistry).

Receptors (committed in oncoflow/, all numbered in UniProt numbering):
  ceacam5_n_receptor.pdb  2QSQ chain A, 34-144  (the design target; internal positive arm)
  ceacam1_n_receptor.pdb  2GK2 chain A, 34-141, superposed on CEACAM5, CA-RMSD 0.62 A
  ceacam6_n_receptor.pdb  4Y8A chain A, 34-141, superposed on CEACAM5, CA-RMSD 0.61 A
Both paralogs are 88% identical to CEACAM5 over this domain, so a binder that scores as
well on them is cross-reactive and useless as a tumour-targeting agent.

NOTE CEACAM6's N-domain begins with the SAME 12 residues as CEACAM5 (AKLTIESTPFNV), so a
sequence-prefix check cannot tell those two apart - never identify a chain that way here.

Writes cplx_in/<SET>/<SET>_{cc5,cc1,cc6}.pdb (binder first, per the gate's input rule)
plus inputs/<SET>.tsv, then gate-3 scores all three in ONE job on ONE node, so the
comparison is internal to the batch.

  SRC=$HOME/rfd/cplx_in/cea5n/cea5n_00.pdb SET=cea5n_para python3 scripts/77_paralog_swap.py
"""
import os
import gemmi

ROOT = os.path.expanduser("~/rfd")
SRC = os.environ.get("SRC", os.path.join(ROOT, "cplx_in/cea5n/cea5n_00.pdb"))
SET = os.environ.get("SET", "cea5n_para")
RECDIR = os.environ.get("RECDIR", os.path.join(ROOT, "scripts_onco/oncoflow"))
OUT = os.path.join(ROOT, "cplx_in", SET)
os.makedirs(OUT, exist_ok=True)

st = gemmi.read_structure(SRC)
st.setup_entities()
binder = st[0][0]                      # converter writes the binder FIRST
src_target = st[0][1]                  # the target AS POSED in this complex
print("source %s: binder chain %s, %d res (%d..%d); source target chain %s, %d res"
      % (SRC, binder.name, len(binder), binder[0].seqid.num, binder[len(binder) - 1].seqid.num,
         src_target.name, len(src_target)))

made = []
for tag, fn in (("cc5", "ceacam5_n_receptor.pdb"),
                ("cc1", "ceacam1_n_receptor.pdb"),
                ("cc6", "ceacam6_n_receptor.pdb")):
    rec = gemmi.read_structure(os.path.join(RECDIR, fn))
    rec.setup_entities()
    tgt = rec[0][0]
    # CRITICAL: superpose onto the target AS POSED IN THE SOURCE COMPLEX, not onto the
    # receptor file. BoltzGen writes its own coordinate frame, so a receptor-frame target
    # would sit tens of A away from the binder and AF2 would silently re-dock instead of
    # scoring the designed pose (seen as target_aligned_rmsd ~56 in the first attempt).
    sup = gemmi.calculate_superposition(src_target.get_polymer(), tgt.get_polymer(),
                                        gemmi.PolymerType.PeptideL, gemmi.SupSelect.CaP)
    tgt.get_polymer().transform_pos_and_adp(sup.transform)
    print("    superposed on source target: CA-RMSD %.2f A over %d pairs" % (sup.rmsd, sup.count))
    out = gemmi.Structure()
    out.add_model(gemmi.Model("1"))
    out[0].add_chain(binder)           # binder first, chain name kept
    tgt.name = "A"
    out[0].add_chain(tgt)
    out.setup_entities()
    name = "%s_%s" % (SET, tag)
    path = os.path.join(OUT, name + ".pdb")
    out.write_pdb(path)
    seq = gemmi.one_letter_code([r.name for r in tgt])
    print("  %-14s target %s %d res (%d..%d) %s..." % (name, fn, len(tgt),
          tgt[0].seqid.num, tgt[len(tgt) - 1].seqid.num, seq[:10]))
    made.append(name)

tsv = os.path.join(ROOT, "inputs", "%s.tsv" % SET)
os.makedirs(os.path.dirname(tsv), exist_ok=True)
with open(tsv, "w") as fh:
    fh.write("%s\tparalog\t-\t-\t-\t-\n" % SET)
print("wrote %d complexes to %s; table %s" % (len(made), OUT, tsv))
print("next: cd ~/rfd && TABLE=%s TAG=%s sbatch --exclude=dgxanode03 --array=1 scripts/45_gate3_complex.sbatch"
      % (tsv, SET))
