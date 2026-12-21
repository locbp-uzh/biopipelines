# Use a different build of a tool

See also [virtual environments and portable images](#virtual-environments-and-portable-images).

A profile connects an existing installation to one pipeline step. It can select a virtual environment, a compatible fork, an alternative weights directory or another build of the same program. The wrapper still owns input formats, command arguments and output validation.

## Register a build once

For a build that provides the same `boltz` command, substitute your own paths and revision in this example.

```bash
bp-config link Boltz2 fast --variant local --revision fork-3 \
  --bin-dir /opt/fast/bin --command boltz \
  --folder BoltzCache=/models/fast --file /models/fast/model.ckpt
bp-config installations Boltz2 --variant local
```

The command writes a new entry to the selected machine's overlay. It refuses to replace an existing name. It does not install packages or download weights. Use `bp-config path --variant local` to locate the overlay for later edits. Keep credentials out of profiles. The resolved paths and revision are written to the run manifest.

For a managed environment use `--env` instead of `--bin-dir`. Repeat it in activation order for a tool with multiple environments. In pip mode use a bin directory. The associated Python must support any helper scripts the tool launches. A bare command name is resolved through PATH. Absolute executable names and commands inside containers do not follow host PATH changes.

## Compare in one pipeline

```python
from biopipelines import Boltz2, Suffix

# Inside a pipeline with an existing sequence output
with Suffix("reference"):
    reference = Boltz2(proteins=sequences)
with Suffix("candidate"):
    candidate = Boltz2(proteins=sequences, installation="fast")
```

A profile applies only to the selected step. Leaving out `installation` preserves the original configuration. A second site can use the same name with different paths. Record an immutable revision for the code and the weights. The revision is a declaration supplied by the operator. It is not a measurement of which weights a program actually loads.

The same entry can be written directly in `.config.local.yaml`.

```yaml
installations:
  Boltz2:
    fast:
      revision: "fork-3"
      bin_dir: /opt/fast/bin
      commands: [boltz]
      folders:
        BoltzCache: /models/fast
      files: ["<BoltzCache>/model.ckpt"]
```

Use existing folder keys consumed by the wrapper. Paths may refer to other configured folders. Use absolute paths without spaces or shell expansions. Checks run on the execution host when the wrapper activates its environment. A file check requires a nonempty file. For a build with a different command syntax or output schema, supply an adapter that preserves the wrapper contract before using a profile. Never assume scientific equivalence from the command name.

## Compare cost and results

Keep input IDs, sampling settings, hardware and seeds fixed where supported. Check missing IDs and agreement of relevant output metrics before comparing wall time and peak memory. Report initialization and repeated runs separately. Use `bp_installations(variant="local", tool="Boltz2")` to discover declared profiles on the MCP host, `bp_provenance` to inspect the run and `bp_diagnose` to check ID accounting. None of these calls submits work.

## Identify the implementation

`bp-config link` accepts optional labels `--implementation`, `--checkpoint`, `--precision`, `--backend`, `--mode` and `--image-digest sha256:…`. These declarations appear in the catalog, manifest and reproduction comparison. They do not switch weights, verify a digest or prove numerical equivalence. Use short identifiers without paths. Use the OCI manifest digest for image_digest, keeping the archive checksum separate.

For a native switch, a profile can reuse the existing installation. The first supported switch is the [ColabFold 1.6.3](https://github.com/sokrypton/ColabFold/releases/tag/v1.6.3) fast kernel option. Verify the installed version before registering this profile. The label alone cannot detect an older executable.

```bash
bp-config link AlphaFold fast --variant local --revision 1.6.3 \
  --implementation ColabFold --backend auto --flag use-fast-kernels
```

Selecting `installation="fast"` appends the flag to this step. Incompatible arguments raise an error. Other steps keep their own settings. Only explicitly supported flags are accepted.

## Virtual environments and portable images

For the generic virtual environment installer, put the following under `machine` in the site overlay. Supply the actual absolute path and keep the normal initialization lines for your cluster.

```yaml
env_manager:
  name: venv
  installer: uv
  venv_root: /absolute/project/path/venvs
  init: []
```

Install [uv](https://docs.astral.sh/uv/pip/environments/) on the execution host first. Choose a fresh root. Existing environments are reused. The shared installer creates a seeded venv with the active Python and runs the ordered requirements phases through uv pip. Conda-only dependencies still require the configured Conda layer. Only that layer inherits system site packages in uv mode. Tool-specific installation scripts may have their own package commands. Omitting installer preserves pip behavior.

### Prepare and review

```bash
bp-config image review --python /path/to/venv/bin/python --base docker.io/library/python:3.12-slim
```

This writes a new directory with a Dockerfile, a filtered requirements file and a build context allowlist. It runs uv pip freeze. Alternatively use `--requirements FILE` for a complete set of `name==version` lines. Paths, editable packages, URLs and index directives are rejected. Review package names before any build. The builder fetches the base image and requests packages from its configured index. Do not resolve private dependencies against public indexes. Use a trusted, digest-pinned Python base including pip. Match the Python ABI, architecture and system libraries of the intended host.

The export covers Python wheels. It omits models, credentials, project files and system packages from the source environment. Inspect the base image and package licenses separately. Version pins alone do not guarantee identical wheels. Keep the built artifact with its checksum.

### S3IT and Apptainer

Use a compute allocation with [Apptainer](https://docs.s3it.uzh.ch/cluster/containers/) and uv available. Select your own [Flux project directory](https://docs.s3it.uzh.ch/cluster/data/). Flux has usage charges and no backup. Avoid changing the site default for other users.

```bash
umask 077
cd "/flux/$PROJECT/$USER"
module load apptainer
export APPTAINER_CACHEDIR="$PWD/apptainer-cache"
bp-config image portable --requirements review/requirements.txt \
  --base docker.io/library/python:3.12-slim --build apptainer --archive
sha256sum -c portable.tar.sha256
```

This converts the base into a SIF and installs dependencies into a separate directory using Python inside the container. The launcher binds it read-only. Keep the whole bundle together. Copying only base.sif loses the dependencies. There is no registry upload or permission change.

Recipients should verify the archive checksum against a trusted value and extract into a new directory. With Apptainer loaded, run the following inside that directory.

```bash
tar -xf /path/to/portable.tar
cd environment
sha256sum --quiet -c SHA256SUMS
./run python -m pip check
```

### Hand off a pipeline with its Python environment

On a build node, choose a reviewed, self-contained entry point and the trusted framework wheel used by the source environment. Keep credentials and site paths out of the script. The script and wheel are copied verbatim. Build from an environment whose other packages are available as compatible wheels.

```bash
bp-config image study --python /path/to/venv/bin/python \
  --base docker.io/library/python:3.12-slim --build apptainer --archive \
  --wheel biopipelines-1.7.0rc1-py3-none-any.whl --pipeline study.py
```

The explicit wheel replaces the BioPipelines entry in the freeze and is installed offline. The build does not run the pipeline. Only the named script is copied from the study. Input data, imported local modules, external programs, separate tool environments, weights, drivers and scheduler settings still need to be provided when required. The target host needs Apptainer and a compatible architecture.

Keep `study.tar` private until reviewed. Provide its SHA-256 through a trusted channel independent of the download. A checksum supplied by an untrusted sender cannot establish authorship. The receiver can use the following commands with a trusted installation of BioPipelines.

```bash
bp-config bundle study.tar --sha256 "$EXPECTED"
bp-config bundle study.tar --sha256 "$EXPECTED" --restore received
```

Verification reports the archive, script, wheel, base SIF and requirements digests. It checks the file inventory without executing the package. For an institution with an approved shared archive directory, store each version as `<64 lowercase hex digits>.tar` and pass the directory in place of the tar path. The digest selects the exact artifact. An agent can use `bp_verify_bundle(archive=..., sha256=...)` against storage mounted on the MCP host. It has no restore or launch capability.

If the receiver has Python 3.10+ but no BioPipelines yet, a trusted copy of `biopipelines/bundle.py` also works as a standalone verifier. Substitute `python /trusted/path/bundle.py` for `bp-config bundle`. Obtain the verifier independently of the archive.

Review the restored script and launcher. From a fresh working directory, run `/path/to/received/pipeline` with any arguments required by the script. This executes code with the user's access. Only launch a trusted bundle. A matching digest establishes file identity, without guaranteeing numerical agreement across machines.

### Separate Python environments inside an Apptainer bundle

For steps that run Python or a CLI from PATH, add one or more profiles to the Apptainer build. Use the framework wheel from this release. For example, add the following options to the handoff command above.

```bash
--tool-env Mock.alpha=alpha.txt --tool-python Mock.beta=/path/to/beta/bin/python --gpu
```

The first option reads complete Python package pins. The second runs uv pip freeze on the specified interpreter. The build creates two independent virtual environments using the base image Python at fixed paths under `/bp/tools`, checks their dependencies and registers them in the bundled local configuration. Select a profile with `Mock(ids=["example"], installation="alpha")`. A step without a profile keeps the framework environment. The revision is the SHA-256 of the normalized pins. The archive digest covers the installed files. The verification report lists the pins digests by tool and profile.

Choose a Python base with venv and pip. Each tool must have compatible wheels for that Python version and architecture, including any imports used by its helpers. Environments are rebuilt from the package list. External binaries, other interpreter versions, system dependencies and private indexes require separate preparation. A command using an absolute interpreter path or launching another container bypasses PATH selection.

### NVIDIA access on a compute node

The optional `--gpu` includes a CUDA driver check and permits NVIDIA passthrough. The default launcher stays in CPU mode. Inside an allocation with a GPU and Apptainer available, check visibility before starting any workload.

```bash
BP_GPU=1 ./received/run python /bp/gpu-check.py
```

The launcher passes `--nv` and forwards CUDA_VISIBLE_DEVICES. Under Slurm it refuses GPU mode if the allocation has no visibility mask. The check initializes the CUDA driver, counts visible devices and reports the driver API version. A successful check establishes driver access only. Framework kernels and model-specific dependencies need independent tests. Set `BP_GPU=1` for each invocation that needs the GPU, including any later run of a generated script through the launcher. This feature does not submit jobs or install host drivers.

### Shared images and registries

For occasional use on one cluster keep one versioned copy in approved group storage, with read access for consumers and a designated maintainer. For a single self-contained image, build the reviewed Dockerfile on a suitable builder. For example, add `--build podman --tag localhost/example:1` to a fresh image command. Docker also accepts this syntax with `--build docker`. On [CSCS Alps](https://docs.cscs.ch/build-install/containers/) add `--sqsh` with Podman to export SquashFS, a checksum and an EDF during the same allocation. Update the absolute image path if moved.

For frequent releases or multiple clusters, use an approved private OCI registry. A [GitLab project registry](https://docs.gitlab.com/user/packages/container_registry/) is an option where enabled. Restrict publishing to maintainers or CI, use [read_registry](https://docs.gitlab.com/user/project/deploy_tokens/) for consumers, and keep credentials outside profiles. Publish only after review and explicit authorization. Record the immutable digest alongside the release tag, retain the previous digest for rollback, and cache one local conversion per architecture and digest. Store the portable tar separately if distributing the two-part Apptainer bundle.
