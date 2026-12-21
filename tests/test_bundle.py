import hashlib
import io
import tarfile

import pytest

from biopipelines.bundle import verify


def sample(tmp_path, extra=None, changed=False):
    files = {"run": b"exit 1", "base.sif": b"image", "requirements.txt": b"demo==1",
             "pipeline.py": b"raise AssertionError", "pipeline": b"exit 1"}
    files["SHA256SUMS"] = "".join(hashlib.sha256(v).hexdigest() + "  " + k + "\n"
                                  for k, v in files.items()).encode()
    if changed:
        files["run"] += b"\n"
    path = tmp_path / "demo.tar"
    with tarfile.open(path, "w") as tar:
        for name, raw in files.items():
            info = tarfile.TarInfo("environment/" + name)
            info.size = len(raw)
            info.mode = 0o755
            tar.addfile(info, io.BytesIO(raw))
        if extra:
            tar.addfile(extra)
    return path, hashlib.sha256(path.read_bytes()).hexdigest()


def test_verify_restore_and_lookup(tmp_path):
    path, digest = sample(tmp_path)
    expected = verify(path, digest)
    assert expected["verified"] and expected["files"] == 5
    assert expected["pipeline_sha256"] == hashlib.sha256(b"raise AssertionError").hexdigest()
    path.rename(tmp_path / (digest + ".tar"))
    dest = tmp_path / "restored"
    assert verify(tmp_path, "sha256:" + digest, dest) == expected
    assert (dest / "run").read_bytes() == b"exit 1"
    with pytest.raises(ValueError, match="exists"):
        verify(tmp_path, digest, dest)


@pytest.mark.parametrize("name", ["../x", "/absolute", "environment/../escape",
                                  "environment/C:/escape", "environment/run", "environment/a\\b"])
def test_refuse_invalid_paths(tmp_path, name):
    path, digest = sample(tmp_path, tarfile.TarInfo(name))
    with pytest.raises(ValueError):
        verify(path, digest, tmp_path / "result")
    assert not (tmp_path / "result").exists()


def test_no_links(tmp_path):
    info = tarfile.TarInfo("environment/unsafe")
    info.type = tarfile.SYMTYPE
    info.linkname = "/tmp"
    path, digest = sample(tmp_path, info)
    with pytest.raises(ValueError, match="regular"):
        verify(path, digest)


def test_tampering_and_rollback(tmp_path):
    path, digest = sample(tmp_path, changed=True)
    with pytest.raises(ValueError, match="mismatch"):
        verify(path, "a" * 64)
    with pytest.raises(ValueError, match="changed"):
        verify(path, digest, tmp_path / "bad")
    assert list(tmp_path.iterdir()) == [path]
