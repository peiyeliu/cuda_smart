"""Pre-screen for RDKit-pathological patterns (exponential substructure search; e.g. 7 disconnected identical fragments): child process runs each pattern against a stress molecule
set (150 largest + 150 random edge molecules) under SIGALRM (default action kills the child even inside C++); the parent restarts after each kill and records the pattern as gt_timeout.
usage (child): fuzz_prescreen.py lo hi smarts_file ; library: prescreen(smarts_list, edge_pkl) -> set of indices that time out"""
import sys, os, pickle, signal, subprocess, tempfile
CAP_S = 4
def child(lo, hi, sm_file, prog, edge):
    import numpy as np
    from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
    BL = pickle.load(open(edge, "rb"))["blobs"]; mols = [Chem.Mol(b) for b in BL[:20000]]
    big = sorted(range(len(mols)), key=lambda i: -mols[i].GetNumAtoms())[:150]; rnd = np.random.default_rng(0).permutation(len(mols))[:150]; stress = [mols[i] for i in list(big) + list(rnd)]
    sm = open(sm_file).read().split("\n")
    for i in range(lo, hi):
        open(prog, "w").write(str(i)); q = Chem.MolFromSmarts(sm[i]); signal.setitimer(signal.ITIMER_REAL, CAP_S)
        for m in stress: m.HasSubstructMatch(q)
        signal.setitimer(signal.ITIMER_REAL, 0)
    open(prog, "w").write("done")
def prescreen(smarts, edge):
    d = tempfile.mkdtemp(); f = os.path.join(d, "sm.txt"); prog = os.path.join(d, "prog"); open(f, "w").write("\n".join(smarts)); lo = 0; slow = set()
    while lo < len(smarts):
        subprocess.run([sys.executable, __file__, str(lo), str(len(smarts)), f, prog, edge], check=False, stderr=subprocess.DEVNULL)
        p = open(prog).read()
        if p == "done": break
        slow.add(int(p)); lo = int(p) + 1
    return slow
if __name__ == "__main__": child(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5])
