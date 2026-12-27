"""CPU-engine decoding (cpu.decode, cpu.decode_dense): equal to unpackbits + nonzero, ordered by (row, column), independent of the thread count,
bits beyond the last column ignored (exp-018 step D)."""
import numpy as np, pytest
from cuda_smarts import cpu


@pytest.mark.parametrize("n_cols", [1, 63, 64, 65, 130, 1155, 7605])
@pytest.mark.parametrize("n_rows", [0, 1, 255, 256, 257, 1000])
def test_decode_matches_unpackbits(n_rows, n_cols):
    rng = np.random.default_rng(n_rows * 31 + n_cols); hw = (n_cols + 63) // 64
    hits = rng.integers(0, 2 ** 64, (n_rows, hw), dtype=np.uint64); hits &= rng.integers(0, 2 ** 64, (n_rows, hw), dtype=np.uint64)   # sparse-ish
    if n_rows and n_cols % 64: hits[:, -1] |= np.uint64(2 ** 63)   # junk above the last column must be ignored
    dense = np.unpackbits(hits.view(np.uint8), axis=1, count=n_cols, bitorder="little").view(bool) if n_rows else np.zeros((0, n_cols), bool)
    wr, wc = np.nonzero(dense)
    for th in (1, 3, 8):
        r, c = cpu.decode(hits, n_cols, row_offset=10, threads=th)
        assert np.array_equal(r, wr + 10) and np.array_equal(c, wc) and r.dtype == np.int64 and c.dtype == np.int32
        out = np.zeros((n_rows + 5, n_cols), bool); rm = np.arange(n_rows)[::-1] + 5 if n_rows else None
        cpu.decode_dense(hits, n_cols, out, row_map=rm, threads=th)
        want = np.zeros_like(out)
        if n_rows: want[rm] = dense
        assert np.array_equal(out, want)
