"""Find Prop-valued definitions in literature folders and theorems whose statement is exactly one of them.

Heuristic text scan (no elaboration):
  - a 'literature statement' is `def NAME ... : Prop :=` in a file whose path contains
    Published / Literature / Inputs / Hypotheses / Axioms;
  - it counts as 'proved by name' if some file has `theorem|lemma|def|instance X ... : [Ns.]NAME :=`
    or `... : [Ns.]NAME := by`, with NAME the whole statement (nothing after it but :=).
Writes published.json.
"""
import sys, re, tarfile, glob, json, collections

sys.path.insert(0, sys.argv[2])
from graph_scan_cat import Cat

parts = sorted(glob.glob(sys.argv[1] + "/lean.tar.gz.part*"))
LIT = re.compile(r"Publish|Literature|Inputs|Hypothes|Axioms")
DEFPROP = re.compile(r"^\s*(?:@\[[^\]]*\]\s*)?(?:(?:private|protected|noncomputable)\s+)*(?:def|abbrev)\s+([^\s(\[{:]+)[^:=]*?:\s*Prop\s*:=", re.M)
PROVE = re.compile(r"^\s*(?:@\[[^\]]*\]\s*)?(?:(?:private|protected|noncomputable)\s+)*(?:theorem|lemma|def|instance)\s+[^\s:]+\s*:\s*(?:@)?([A-Za-z_][\w.'₀-₉]*)\s*:=", re.M)

lit = collections.defaultdict(list)
proved = collections.defaultdict(list)
with tarfile.open(fileobj=Cat(parts), mode="r|gz") as tf:
    for m in tf:
        if not m.isfile() or not m.name.endswith(".lean"):
            continue
        txt = tf.extractfile(m).read().decode("utf-8", "replace")
        code = re.sub(r"/-.*?-/", "", txt, flags=re.S)
        code = re.sub(r"--[^\n]*", "", code)
        if LIT.search(m.name):
            for mm in DEFPROP.finditer(code):
                lit[mm.group(1).split(".")[-1]].append(m.name)
        for mm in PROVE.finditer(code):
            proved[mm.group(1).split(".")[-1]].append(m.name)

names = sorted(lit)
hit = [n for n in names if n in proved]
print("literature Prop definitions (distinct short names):", len(names), "definitions:", sum(len(v) for v in lit.values()))
print("of which a theorem states exactly that name:", len(hit))
miss = [n for n in names if n not in proved]
print("examples proved:", [(n, proved[n][0]) for n in hit[:5]])
print("examples without a by-name theorem:", miss[:15])
json.dump({"lit": {n: lit[n] for n in names}, "proved": {n: proved[n][:3] for n in hit}, "miss": miss},
          open("published.json", "w"))
