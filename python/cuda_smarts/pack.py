"""Packer: RDKit mols -> .cspk (INTERFACE.md section 1). Pure python + numpy; multi-process helpers in pack_all()."""
import struct, numpy as np
from rdkit import Chem

MAGIC = b"CSPK"; VERSION = 1; HDR = 128
ATOM_DTYPE = np.dtype([("Z", "u1"), ("degree", "u1"), ("total_degree", "u1"), ("total_H", "u1"), ("implicit_H", "u1"), ("h_atom", "u1"),
                       ("charge", "i1"), ("total_valence", "u1"), ("flags", "u1"), ("ring_count", "u1"), ("min_ring", "u1"), ("ring_bonds", "u1"),
                       ("hybrid", "u1"), ("hetero_nbrs", "u1"), ("aliph_hetero_nbrs", "u1"), ("isotope", "u1")], align=False)
# isotope is u8; molecules with an isotope >255 are not packable (go to the CPU fallback).
BT = Chem.BondType
BOND_ROW = {BT.SINGLE: 0, BT.DOUBLE: 1, BT.TRIPLE: 2, BT.AROMATIC: 3}
ROW_RING = 5

def size_class(m, oversized=False):
    """words per molecule bit set: 1 (<=64 atoms), 2 (<=128), 4 (<=256), and with oversized=True also 8 (257-512) and 16 (513-1024; mode 13);
    0 = not packable (RDKit)"""
    return size_class_n(m.GetNumAtoms(), any(a.GetIsotope() > 255 for a in m.GetAtoms()), oversized)

def size_class_n(n, big_isotope=False, oversized=False):
    if big_isotope: return 0
    if n <= 64: return 1
    if n <= 128: return 2
    if n <= 256: return 4      # W=4: 129-256 atoms (exp-003)
    return (8 if n <= 512 else 16 if n <= 1024 else 0) if oversized else 0

def atom_fields(m):
    """returns list of tuples (fields...) per atom using RDKit's own accessors (the same ones the SMARTS query functions use)."""
    ri = m.GetRingInfo()
    out = []
    for a in m.GetAtoms():
        nb = a.GetNeighbors()
        het = sum(1 for n in nb if n.GetAtomicNum() not in (1, 6))
        ahet = sum(1 for n in nb if n.GetAtomicNum() not in (1, 6) and not n.GetIsAromatic())
        rb = sum(1 for b in a.GetBonds() if ri.NumBondRings(b.GetIdx()) > 0)
        iso = a.GetIsotope()
        out.append((a.GetAtomicNum(), a.GetDegree(), a.GetTotalDegree(), a.GetTotalNumHs(True), a.GetNumImplicitHs(), a.GetTotalNumHs(False),
                    a.GetFormalCharge(), a.GetTotalValence(), int(a.GetIsAromatic()) | (int(ri.NumAtomRings(a.GetIdx()) > 0) << 1),
                    ri.NumAtomRings(a.GetIdx()), ri.MinAtomRingSize(a.GetIdx()), rb, int(a.GetHybridization()), het, ahet, iso))
    return out

def pack_mols(mols, W):
    """mols: list of Chem.Mol with <=64*W atoms. returns dict of arrays."""
    na = np.array([m.GetNumAtoms() for m in mols], np.uint32)
    off = np.zeros(len(mols) + 1, np.uint32); off[1:] = np.cumsum(na)
    N = int(off[-1])
    atoms = np.zeros(N, ATOM_DTYPE)
    adj = np.zeros((N, 6, W), np.uint64)
    for k, m in enumerate(mols):
        o = int(off[k])
        f = atom_fields(m)
        for i, t in enumerate(f):
            atoms[o + i] = t
        ri = m.GetRingInfo()
        for b in m.GetBonds():
            i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
            r = BOND_ROW.get(b.GetBondType(), 4); ring = ri.NumBondRings(b.GetIdx()) > 0
            for x, y in ((i, j), (j, i)):
                adj[o + x, r, y >> 6] |= np.uint64(1) << np.uint64(y & 63)
                if ring: adj[o + x, ROW_RING, y >> 6] |= np.uint64(1) << np.uint64(y & 63)
    return dict(atom_off=off, atoms=atoms, adj=adj)

SECTIONS = ["mol_gid", "atom_off", "atoms", "adj"]

def write_cspk(path, W, mol_gid, p):
    secs = [np.asarray(mol_gid, np.uint32), p["atom_off"], p["atoms"], p["adj"]]
    offs, pos = [], HDR
    for s in secs:
        offs.append(pos); pos += (s.nbytes + 15) // 16 * 16
    with open(path, "wb") as f:
        hdr = MAGIC + struct.pack("<IIIQ", VERSION, W, len(mol_gid), len(p["atoms"])) + struct.pack("<8Q", *(offs + [0] * (8 - len(offs))))
        f.write(hdr.ljust(HDR, b"\0"))
        for s, o in zip(secs, offs):
            f.seek(o); f.write(np.ascontiguousarray(s).tobytes())
        f.truncate(pos)

def read_cspk(path):
    raw = np.memmap(path, np.uint8, "r")
    assert bytes(raw[:4]) == MAGIC
    ver, W, n, na = struct.unpack("<IIIQ", bytes(raw[4:24])); offs = struct.unpack("<8Q", bytes(raw[24:88]))
    def sec(i, dt, cnt): return np.frombuffer(raw, dt, cnt, offs[i])
    mol_gid = sec(0, np.uint32, n); atom_off = sec(1, np.uint32, n + 1)
    return dict(W=W, n_mols=n, n_atoms=na, mol_gid=mol_gid, atom_off=atom_off, atoms=sec(2, ATOM_DTYPE, na),
                adj=sec(3, np.uint64, na * 6 * W).reshape(na, 6, W))
