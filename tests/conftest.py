import os, pytest
# tests/gpu/* are marked `gpu` automatically; they also need the CUDA library and data under data/ (see README).
def pytest_collection_modifyitems(config, items):
    for it in items:
        if os.sep + "gpu" + os.sep in str(it.fspath): it.add_marker(pytest.mark.gpu)
