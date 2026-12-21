"""Include the local runtime in wheels built from a checkout or source archive."""
from pathlib import Path

from setuptools import setup
from setuptools.command.build_py import build_py


class RuntimeBuild(build_py):
    def run(self):
        super().run()
        if self.editable_mode:
            return
        root = Path(self.build_lib) / "biopipelines" / "_runtime"
        for pattern in ("run", "submit", "config.local.yaml", "README.md", "docs/tool/*.md", "docs/tool_index.md",
                        "versions/extract_output_schemas.py", "pipe_scripts/*.py", "pipe_scripts/*.sh"):
            for path in Path(".").glob(pattern):
                destination = root / path
                destination.parent.mkdir(parents=True, exist_ok=True)
                data = path.read_bytes().replace(b"\r\n", b"\n")
                if path.name == "config.local.yaml":
                    # Wheels and Apptainer mounts may be read-only. Only the
                    # default writable input folders belong in the user's cwd.
                    for key in ("pdbs", "ligands", "sequences", "tables"):
                        data = data.replace(f'"<biopipelines>/{key}"'.encode(), f'"./{key}"'.encode())
                destination.write_bytes(data)


setup(cmdclass={"build_py": RuntimeBuild})
