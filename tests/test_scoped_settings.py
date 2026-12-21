import pytest

from biopipelines.pipeline import Resources, Suffix
from biopipelines.mock import Mock


def test_scopes(local_config, isolated_cwd, new_pipeline):
    with new_pipeline("scopes") as pipeline:
        Suffix("outer")
        Resources(memory="16GB", cpus=2)
        Mock(ids=["a"])
        with Resources(gpu="A100", memory="32GB", partition="gpu"), Suffix("inner"):
            Mock(ids=["b"])
            with pytest.raises(ValueError), Resources(memory="64GB"), Suffix("deep"):
                Mock(ids=["c"])
                raise ValueError("test")
            assert pipeline.current_suffix == "inner"
            Mock(ids=["d"])
        assert pipeline.current_suffix == "outer"
        Mock(ids=["e"])
        assert [b["memory"] for b in pipeline.batch_resources] == ["16GB", "32GB", "64GB", "32GB", "16GB"]
        assert pipeline.batch_resources[0] == pipeline.batch_resources[-1]
        assert pipeline.batch_parents == [[], [0], [1], [2], [3]]
        pipeline.save()


def test_scoped_first_and_last(local_config, isolated_cwd, new_pipeline):
    with new_pipeline("first_last") as pipeline:
        with Resources(gpu="A100"):
            Mock(ids=["a"])
        with Resources(memory="12GB"):
            Mock(ids=["b"])
        assert [b["gpu"] for b in pipeline.batch_resources] == ["A100", None]
        pipeline.save()
        assert len(pipeline.batch_resources) == 2
