"""Control for the arrangement generator. Fabricate 'states' of calmodulin: keep lobe 1 of 1CLL exactly, rotate lobe 2
about the junction by a uniform random rotation. Each decoy is an arrangement
nobody measured. If the generated set reaches a fabricated state as closely as
it reaches a solved one, its closeness to the solved states is coverage, not
information."""
import importlib.util, math, os, random, sys

def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

st = load("st", os.path.join(os.path.dirname(os.path.abspath(__file__)), "../85_steer.py"))
REF = os.environ.get("REF", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                         "calmodulin_extended_1cll.pdb"))
A1, Z1, A2, Z2 = 9, 71, 85, 145
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 101)

def rand_rot():
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    a, b = math.sqrt(1 - u1), math.sqrt(u1)
    q = (a*math.sin(2*math.pi*u2), a*math.cos(2*math.pi*u2),
         b*math.sin(2*math.pi*u3), b*math.cos(2*math.pi*u3))
    return st.quat_mat(q)

lines = [l for l in open(REF) if l.startswith("ATOM")]
def resnum(l): return int(l[22:26])
def xyz(l): return (float(l[30:38]), float(l[38:46]), float(l[46:54]))
def setxyz(l, p): return l[:30] + "%8.3f%8.3f%8.3f" % p + l[54:]

# pivot = CA of the last residue of lobe 1, so lobe 2 stays attachable
piv = [xyz(l) for l in lines if resnum(l) == Z1 and l[12:16].strip() == "CA"][0]

n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
OUTD = os.environ.get("OUTDIR", "/tmp/decoys")
os.makedirs(OUTD, exist_ok=True)
for k in range(n):
    R = rand_rot()
    out = []
    for l in lines:
        r = resnum(l)
        if A1 <= r <= Z1:
            out.append(l)
        elif A2 <= r <= Z2:
            p = xyz(l)
            v = [p[i] - piv[i] for i in range(3)]
            w = [sum(R[i][j] * v[j] for j in range(3)) + piv[i] for i in range(3)]
            out.append(setxyz(l, tuple(w)))
    with open(os.path.join(OUTD, "decoy_%02d.pdb" % k), "w") as fh:
        fh.writelines(out); fh.write("END\n")
print("wrote %d decoys" % n)
