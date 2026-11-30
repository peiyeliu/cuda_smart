"""H0: per-molecule blob store (mmap) so fallback workers fetch a molecule without unpickling a whole chunk. usage: build_blobstore.py CHUNK_DIR OUT_PREFIX
Writes OUT_PREFIX.bin (concatenated RDKit mol blobs) and OUT_PREFIX.off.npy (int64 offsets, length N+1; molecule index = global id in chunk order)."""
import sys, glob, pickle, numpy as np
chdir, out = sys.argv[1], sys.argv[2]; offs = [0]; pos = 0
with open(out + ".bin", "wb") as f:
    for c in sorted(glob.glob(chdir + "/chunk_*.pkl")):
        ids, blobs = pickle.load(open(c, "rb")); del ids
        for b in blobs: f.write(b); pos += len(b); offs.append(pos)
np.save(out + ".off.npy", np.array(offs, np.int64)); print("molecules", len(offs) - 1, "bytes", pos)
