"""Regression cases from the S3IT runs. No model weights or accelerators needed."""
import numpy as np
import pandas as pd
import pytest


def test_line_axis():
    from pipe_scripts.pipe_plot import _line_axis
    assert _line_axis(pd.Series(["10", "2"])).sort_values().tolist() == [2, 10]
    labels = pd.Series(["10", "category"])
    pd.testing.assert_series_equal(_line_axis(labels), labels)


@pytest.mark.parametrize("chains", ["A", "AB", "BC", "1"])
def test_stable_plot_names(chains):
    from pipe_scripts.pipe_cabsflex import _plot_name
    assert _plot_name(f"E_RMSD_{chains}_total.svg") == "E_RMSD_total.svg"
    assert _plot_name(f"RMSD_frame_{chains}_replica_0.svg") == "RMSD_frame_replica_0.svg"
    assert _plot_name("RMSF_seq.svg") == "RMSF_seq.svg"
    assert _plot_name("RMSD_frame_A_replica_1.svg") == "RMSD_frame_A_replica_1.svg"


@pytest.mark.parametrize("ids, expected", [
    ([0, 1, 2], [1, 2, 3]), ([0, 2], [0, 2]), ([1, 2], [1, 2]),
    ([-1, 0, 1], [-1, 0, 1]), ([0, 1, 0], [0, 1, 0]), ([], []),
])
def test_sequence_numbering(ids, expected):
    from pipe_scripts.pipe_bioemu import _normalize_resids

    class Residues:
        resids = resnums = np.array(ids)

        def __len__(self):
            return len(self.resids)

    r = Residues()
    assert _normalize_resids(r) == (ids != expected)
    assert r.resids.tolist() == r.resnums.tolist() == expected
    assert not _normalize_resids(r)


def test_cache_guard(tmp_path):
    from pipe_scripts.pipe_bioemu import _reuse_params
    home, shared = tmp_path / "home", tmp_path / "shared"
    cache = home / ".cache/colabfold/params"
    shared.mkdir()
    _reuse_params(shared, home)
    assert not cache.exists()
    (shared / "download_finished.txt").touch()
    with pytest.raises(RuntimeError, match="Incomplete"):
        _reuse_params(shared, home)
    (shared / "params_model_3.npz").write_bytes(b"test")
    cache.mkdir(parents=True)
    (cache / "keep").touch()
    _reuse_params(shared, home)
    assert not cache.is_symlink() and (cache / "keep").exists()


def test_shared_cache_link(tmp_path):
    from pipe_scripts.pipe_bioemu import _reuse_params
    shared = tmp_path / "shared"
    shared.mkdir()
    (shared / "download_finished.txt").touch()
    (shared / "params_model_3.npz").write_bytes(b"test")
    try:
        (tmp_path / "probe").symlink_to(shared, target_is_directory=True)
    except OSError:
        pytest.skip("Directory symlinks unavailable")
    for _ in range(2):
        _reuse_params(shared, tmp_path)
    assert (tmp_path / ".cache/colabfold/params").samefile(shared)
