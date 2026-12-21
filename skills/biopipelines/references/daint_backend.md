# The CSCS Alps / Daint backend (`daint` variant)

Daint is a SLURM cluster like the `cluster` variant, but three of its properties break the assumptions that variant makes:

- **aarch64 (GH200).** x86-64 conda builds and `.sif` images do not apply.
- **No lmod modules, no apptainer.** `module avail` is empty; the container runtime is the CSCS Container Engine, not apptainer.
- **Per-project billing.** A job without an account is rejected.

`config.daint.yaml` answers each. Select it with `Pipeline(config="daint")` or `BIOPIPELINES_CONFIG_VARIANT=daint`.

> **Rule, no exceptions: every GPU job on Daint is packed four to a node** with `Parallel(pack=4)` and `Run(cpus=72, memory=...)`. A single-GPU job, or N single-GPU jobs, bills N whole nodes and uses a quarter of each. Eight single-GPU folds are 8 nodes; the same eight packed are 2. This has been broken three times by writing the pipeline before reading the section below (`PRODL1_001`, `PRODL1_002`, and a first draft of the production fold leg that asked for eight nodes). Read "Nodes are billed whole" before writing any `Resources(gpu=...)`, and take the memory per task from the standard (`Run(memory="50GB")` for a GPU task, as in `example_pipelines/daint_packed_design.py`). The slices must sum inside the allocation, and the node holds 870 GB, so a larger allocation is harmless (nodes are not shared) while a sum above it stalls the steps; 4 x 50 GB fits in 200 GB.

## venv instead of conda

`machine.env_manager.name: "venv"`. Each tool gets a venv under `machine.env_manager.venv_root`, activated by path (`source <root>/<env>/bin/activate`) rather than by name — venv has no registry, so the root is what turns an `environments:` entry like `Boltz2: "Boltz2Env"` into a path.

This is the CSCS-recommended way to install Python on Alps, and it sidesteps the aarch64 conda problem for any tool whose dependencies are pip-installable.

An env yaml pinning anything beyond `python`/`pip` **raises** at install unless `machine.env_manager.conda_binary` is set: a venv cannot install conda packages, and silently dropping them would produce an env that looks built and fails at runtime. This config sets it, so such a yaml (PyMOL, `mkdssp`) is built with conda and wrapped in a venv (see *Environments: venv, conda shim, or image* below); without it, the tool's EDF image has to supply those binaries.

## GPU tools: EDF + the Container Engine

The `edf:` map points a tool at an Environment Definition File; the tool's whole script then runs via `srun --environment=<edf>`:

```yaml
edf:
  Boltz2: "<group>/edf/ngc-pytorch.toml"
```

The EDF itself is TOML, and the image can come straight from NVIDIA NGC — which publishes GH200-native PyTorch, so torch and CUDA arrive prebuilt rather than being ported:

```toml
image = "nvcr.io#nvidia/pytorch:25.06-py3"
mounts = ["/capstor", "/iopsstor"]
workdir = "/capstor/scratch/cscs/<user>"
[env]
CUDA_CACHE_DISABLE = "1"
```

A tool with no `edf:` entry runs directly on the batch node — CPU-only tools should be left out so they never pay the image pull.

Two things follow from the Container Engine defining a *job step* rather than wrapping a command:

- The wrap goes around the **whole tool script**, not the inner python call. Wrapping only the command would leave the venv activation outside the container it applies to. This is why `edf:` is separate from `containers:`, which is apptainer's command-prefix mechanism and stays empty on Daint.
- A tool's venv binds to its image's python, so it **must be built inside the same container**. Install steps are wrapped through their parent tool automatically.

Reference EDFs on shared storage, never a bare name: `--environment=ngc-pytorch` resolves against each user's `~/.edf`, so a bare name only works for whoever wrote it.

## Partitions

`Resources(partition=...)` selects one. `normal` is the production default and has a deep queue; `debug` (24 nodes, max 2 per job, 30 minutes) starts immediately, so bring-up tests belong there. `xfer` is for internal store↔scratch transfers — 2 shared nodes, no GPUs, 250 GB RAM. `low` lets some projects run past their quarterly allocation, but must be enabled for the project.

Nodes are not shared in `normal`, `debug` or `low`, so a job of any size is billed for whole nodes; `xfer` nodes are shared.

Priorities are dynamic and job shape does not change them, so expect to queue in `normal`. A usage-based project shows `RawShares=1` in `sshare`, which looks like an exhausted allocation but is not — there is simply no quarterly grant to divide. Check the real budget at https://account.cscs.ch, not on the cluster.

## Billing account

`machine.billing_account: "uzh67"` → `#SBATCH --account=uzh67`. This is the *project* charged for compute, not the user (`machine.username`). It is emitted in the batch header only — `srun` job steps inherit the allocation's account. Empty on every other variant, so their scripts are unchanged.

## Storage

The project's `$STORE` quota is 1.0 TB but only **150,000 inodes**, and the inode limit is what binds. Python environments are inode-heavy and nearly weightless: 13 tools' venvs came to 101,223 files for 15 GB, and adding PyMOL failed with `Disk quota exceeded` while the filesystem was 98.6% empty by size.

| Config | Path | Why |
|---|---|---|
| `venv_root` | `<scratch>` | 1M inodes; `$STORE` cannot hold Python envs |
| `edf:`, `cache`, `python_headers` | `<group>` = `/capstor/store/cscs/uzh/uzh67` | few files, backed up daily, setgid `uzh67` |
| `biopipelines_output` | `<scratch>` | fast, large, and run outputs are transient |

The cost of envs on scratch is the 30-day access-time purge — a tool unused for a month needs reinstalling. Installs are idempotent, so this is cheaper than running out of inodes mid-install.

`$STORE` is setgid, so EDFs and data created there are group-readable: one project member installs, the rest run.

---

## Working on Daint day to day

Daint is a SLURM cluster, so `cluster_backend.md` applies for the ssh/scp workflow. This file covers what differs: aarch64, whole-node billing, and a container runtime that is neither apptainer nor plain podman.

Select the variant with `BIOPIPELINES_CONFIG_VARIANT=daint` or `Pipeline(config="daint")`. `config.daint.yaml` carries the paths and the environment mapping. Its `environments:` block is a **routing table, not a verification record**: each of its 57 keys says which venv (or, when empty, which EDF image's interpreter) a tool activates here. A tool absent from it falls back to the `biopipelines` venv, which is correct for any BP-native tool but unverified for one needing its own env. Presence in the block does *not* mean the tool has been run — the verified list is the much shorter one under *What runs here* below (17 tools at last probe), and *Blocked, with the reason* lists what cannot work here at all.

## One-time setup

1. **Sign a certificate.** CSCS issues short-lived certificates, not permanent keys. They expire after **1 day**, so this is a daily step — when anything fails with `Permission denied (publickey)`, re-sign before debugging further.

   ```bash
   cscs-key sign                                            # opens a browser for OIDC + MFA
   ssh-keygen -L -f ~/.ssh/cscs-key-cert.pub | grep Valid   # check the window
   ```

   `cscs-key` from https://github.com/eth-cscs/cscs-key/releases; keypair at `~/.ssh/cscs-key`.

2. **Add the ssh aliases** (per https://docs.cscs.ch/access/ssh/). Daint is reached through the `ela` jump host:

   ```
   Host ela
       HostName ela.cscs.ch
       User <your-cscs-username>
       IdentityFile ~/.ssh/cscs-key
       IdentitiesOnly yes

   Host daint
       HostName daint.alps.cscs.ch
       User <your-cscs-username>
       ProxyJump ela
       IdentityFile ~/.ssh/cscs-key
       IdentitiesOnly yes
   ```

   Always use the alias. `ssh user@daint.alps.cscs.ch` skips the config block, offers no key, and fails with `Permission denied (publickey)`.

3. **Set your username in the overlay**, not the committed config — `config.cluster.yaml` and `config.daint.yaml` would otherwise both claim the same Unix name and auto-detection refuses to guess:

   ```bash
   bp-config set machine.username <you> --variant daint
   bp-config set machine.billing_account <project> --variant daint
   ```

   The account is mandatory: CSCS rejects jobs without `--account`.

4. **Build the base container image**, once per project. It supplies the compilers and the micromamba binary that the tools whose envs cannot be resolved by pip need, and it is what `warm.sh` runs inside:

   ```bash
   sbatch -A <project> -p debug -t 00:30:00 environments/daint/build_base.sh 0.1.0
   ```

   It writes `<group>/images/biopipelines-base-0.1.0.sqsh` and `<group>/edf/bp-base.toml`. Both go to the lab store rather than `$SCRATCH`, which purges after 30 days — a rebuild is another half hour. Address the EDF by absolute path; a bare `--environment=bp-base` resolves only against the caller's private `~/.edf` and fails with `failed to find a readable environment file`.

5. **Provision the envs** with `environments/daint/provision_venv.sh`, in stages. Do not hand-roll the base venv.

   ```bash
   sbatch -p normal -t 02:00:00 environments/daint/provision_venv.sh base
   sbatch -p debug  -t 00:30:00 environments/daint/warm.sh Boltz2
   sbatch -p normal -t 08:00:00 environments/daint/provision_venv.sh tools
   sbatch -p normal -t 01:00:00 environments/daint/provision_venv.sh boltz2env
   sbatch -p debug  -t 00:20:00 environments/daint/provision_venv.sh verify
   ```

   **The interpreter trap, which is why `base` is a script and not four commands.** A venv records the absolute path of the interpreter that created it, and it propagates that interpreter to every tool env built on top. The login node's `/usr/bin/python3.11` is the obvious candidate and it is wrong twice over: nothing pins it to the version the tools need — RFdiffusion3's `rc-foundry` requires `>=3.12,<3.13`, and a 3.11 base makes its install fail with `Could not find a version that satisfies the requirement rc-foundry[all] (from versions: none)` — and a venv made from it cannot inherit the conda layer that supplies the packages with no aarch64 wheel. The compute node's `python3` is 3.6.15 with no pip, so it cannot create one either. `base` therefore creates a conda env pinned to python 3.12 under `conda_env_root` and makes the venv with *that* python; it checks `pyvenv.cfg`'s `home` on every run and rebuilds a venv any other interpreter produced.

   `tools` takes the tool list from `CR_TOOLS`; `boltz2env` wraps the container-built `Boltz2Env` rather than rebuilding it (pip cannot close boltz's graph on aarch64 — see Environments below), so `warm.sh Boltz2` must have succeeded first.

## Partitions

Per https://docs.cscs.ch/clusters/daint/:

| Partition | Nodes | Max nodes/job | Walltime | Use for |
|---|---|---|---|---|
| `debug` | 24 | 2 | 30 min | every bring-up test — it never queued in any probe |
| `normal` | unlimited | — | 24 h | production; deep queue (774→893 pending within one evening) |
| `low` | unlimited | — | 24 h | needs QoS `slowdown`/`stop`, which a plain association does not grant |
| `xfer` | 2 | 1 | 24 h | store↔scratch transfers; shared nodes, no GPUs, 250 GB |

Nodes are **not** shared in `normal`/`debug`/`low`; `xfer` nodes are. `normal` is the only general compute partition and every node in it has 4 GH200s, so a pure-CPU job still occupies and is billed for four idle GPUs.

Expect to queue. Priority is dominated by Fairshare, and a usage-based project shows `RawShares=1` in `sshare` — that looks like an exhausted allocation and is not. Check the real budget at https://account.cscs.ch, and note `sreport` defaults to **CPU-hours**: pass `--tres=node` for the billed unit, or a 288-core node overstates usage ~100×.

## Storage

| Path | Quota | Retention | Use for |
|---|---|---|---|
| `$HOME` | 50 GB, 500k inodes | backed up | repo, scripts, configs |
| `$SCRATCH` | 150 TB, 1M inodes | **purged at 30 days** | venvs, databases, job output |
| `$STORE` | 1 TB, **150k inodes** | backed up daily, setgid | EDFs, images, weights, shared data |

**The `$STORE` inode limit is what binds, not the terabyte.** Python environments are inode-heavy and nearly weightless: seven venvs cost 101,223 files for 15 GB, and adding PyMOL failed with `Disk quota exceeded` while the filesystem was 98.6% empty by size. So `venv_root` points at scratch, and the cost is the purge — a tool unused for a month needs reinstalling, which is cheaper than running out of inodes mid-install.

Scratch purges on **access** time, so a regularly queried file survives — but only the files actually opened. Anything untouched ages out independently, which can leave a half-purged set that looks present.

## Nodes are billed whole — pack them

`OverSubscribe=EXCLUSIVE` everywhere: a job asking for one GPU is allocated and billed for the entire node (`AllocTRES = billing=288,cpu=288,gres/gpu=4`). Every node is 4× GH200, 288 CPUs, 870 GB. There are **no A100s**, so `Resources(gpu="A100")` has no meaning here.

Splitting a sweep into N single-GPU jobs therefore burns N whole nodes, and this is never the right shape here: **always `pack=4`**. A round that folds in 8 batches is one `Parallel(pack=4)` of 8 `Run()` blocks, which lands on 2 nodes. Fill one instead with `Parallel(pack=N)` + `Run()`, which emits concurrent `srun` job steps:

```python
with Parallel(pack=4):
    Resources(gpu="gh", time="06:00:00")      # the allocation, node-shaped
    for chunk in designs.chunks(4):
        with Run(cpus=72, gpus=1, memory="50GB"):   # one task inside it
            Boltz2(proteins=chunk, ...)
```

`Boltz2` has no `structures=` parameter — its typed inputs are `proteins`, `ssDNA`/`dsDNA`, `ssRNA`/`dsRNA`, `ligands` and `msas`, and an unknown keyword is swallowed by `**kwargs` rather than rejected. See `example_pipelines/daint_packed_design.py` for the full working shape.

Seven things about packing are not guessable, all verified on hardware:

- **The configuration batch needs its own `Resources`.** A pipeline whose first tools are cheap (`PDB`, `Ligand`, `Load`) still submits them as a separate SLURM job, and with no `Resources` in scope before them it takes the framework default of `time="24:00:00"`, `memory="15GB"`. On an exclusive site that queues a whole node against a full day for a few seconds of work. Set `Resources(time="00:30:00", memory="20GB")` at the top of the pipeline, before the `Parallel` block.
- **`--cpus-per-task` is mandatory.** A step without it gets ONE core out of 288 — correct results, crippled throughput, nothing in the log says so. `Run(cpus=)` sets it; the default divides `machine.cores_per_node` by `pack`.
- **CPU-only steps must explicitly decline GPUs, and every step needs a memory slice.** On Daint, `--gpus-per-task=0` inherits all four allocation GPUs; packed CPU steps use `--gres=none`. A step without explicit memory similarly inherits the allocation's full RAM and serializes otherwise independent siblings. The default memory share is proportional to CPUs, while `Run(memory=)` supports asymmetric layouts such as a 300 GB MMseqs2 server beside four 50 GB GPU workers. **Concurrent slices must sum inside the allocation** — 780 + 4x200 against an 849 GB ask stalls with `step creation still disabled, retrying (Requested nodes are busy)` rather than failing.
- **Measured per-task figures, to size an allocation against.** `RFdiffusion3` inference on a 222-residue contig: 8.3 GB RSS and 17 GB of GPU memory per task, 47.6 s per design at 200 steps. Four concurrent tasks therefore need ~33 GB of the allocation, and the framework's 15 GB default dies once all four have loaded weights. Those two numbers are measured on a single-GPU run (`sacct` MaxRSS and the design log of job 5107657); scaling them puts a 2000-design round at ~26.5 h on one GPU against a projected ~6.6 h packed 4-way, for the same billed node, which is arithmetic from the per-design rate and not yet a measured 4-way throughput.
- **`--cpus-per-task` bounds the step, not the tools inside it.** `boltz predict` sizes its input-processing pool from the visible machine, `min(n_inputs, node_cores)`, ignoring `--cpus-per-task`: 158 inputs logs "158 threads" and fits in 16 GB, while 858 inputs logs "288 threads" and the OOM killer takes it at the same 16 GB — `Killed`, then a `BrokenPipeError` cascade from the collapsing pool. So the memory a packed Boltz2 task needs scales with its **input count**, not with a fixed figure. Budget ~0.5 GB per concurrent thread and keep the sum over concurrent steps under the node's 870 GB: five steps at 200 GB plus a 780 GB server asks for 1580 GB on an 849 GB allocation, and SLURM silently stalls with `step creation still disabled, retrying (Requested nodes are busy)` rather than failing. Chunk the inputs instead when the sum does not fit. Any tool reading `os.cpu_count()` rather than `SLURM_CPUS_PER_TASK` has the same shape.
- **Nested steps fail.** Wrapping a `Run()` in an outer step with per-tool `--environment=` steps inside gives `Unable to satisfy cpu bind request` (rc=192) for every task whose mask is offset into the node — 3 of 4 died, the survivor holding core 0, so a single-task probe reports success. Each tool is its own sibling step instead, which also preserves per-tool container selection.
- **`pack=N` is capacity, not placement** when tasks exceed one node: 6 tasks at pack=4 over 2 nodes landed 3/3, not 4/2. Within one node's worth, `--ntasks-per-node` and `--distribution=block` do hold them together.
- **GPUs are requested once per node, not per task** on an exclusive site. `--gpus-per-task` multiplies by task count, so a CPU-only task alongside four GPU ones asks for 5 GPUs and SLURM rejects the allocation outright.

`DataStream.chunks(count)` / `chunks(size=)` splits a stream for fan-out. Tasks cannot consume each other's output — each is a separate subshell — so gather results in a later pipeline with `Load` + `Pool`.

## Environments: venv, conda shim, or image

There are three routes, and the choice is not stylistic.

**A plain venv** covers anything pip-installable. `pip install torch` resolves a CUDA-enabled aarch64 wheel (`torch 2.13.0+cu130`, `cuda True` on a GH200), so most GPU tools need no container at all. `machine.env_manager.name: "venv"` activates by path — venv has no registry, so `venv_root` is what turns an `environments:` entry into one.

**A conda env wrapped in a venv shim** covers packages with no aarch64 wheel — PyMOL, `mkdssp`, `openbabel` all exist on conda-forge, and micromamba has an aarch64 build. Set `machine.env_manager.conda_binary` and an env yaml naming conda packages is built with conda, then wrapped in a venv created by *its* python: that inherits the packages via `--system-site-packages` and supplies the `bin/activate` the framework sources. Binaries are not inherited and need symlinking, which `_link_conda_binaries` emits: `Vina` links `vina`, `vina_split` and `obabel` with it, and `USalign` and `TMalign` link `USalign` and `TMalign`. `DSSP` does not call it, so its `mkdssp` is not on the shim's PATH until it is linked.

**A prebuilt `.sqsh` image** covers what neither can — BioEmu is the example. Five images cost 5 inodes and 28 GB against ~101k inodes for equivalent venvs, they survive the purge, and they are genuinely shareable where a venv on personal scratch is not. Recipes live in `environments/scripts/`; the images themselves belong on `$STORE`, never in git.

BioPipelines has one of its own, `bp-base` (`environments/daint/Containerfile`, built by `build_base.sh`, EDF at `<group>/edf/bp-base.toml`). It bakes only the generic runtime — CUDA 12.4 libs, a C/C++ toolchain, and the aarch64 micromamba binary — and deliberately no biopipelines package and no tool env, so adding a tool never rebuilds it. `warm.sh` runs inside it, and it is what makes `Boltz2Env` buildable at all: boltz pins `gemmi==0.6.5`, which conda-forge does not carry for linux-aarch64 and pip must therefore compile, so the env resolves only where a compiler is on `PATH`. `provision_venv.sh boltz2env` then wraps that container-built env in a host venv rather than trying to rebuild it (three rebuild attempts all ended in `ResolutionImpossible`).

Two traps common to all three:

- **The login nodes have no `python3.11-dev`**, so anything without an aarch64 wheel fails to compile with `fatal: Python.h: No such file`. Copy the headers out of a `python:3.11` image once and point `folders.infrastructure.python_headers` at them; `_env_install_block` exports `CPATH` for every venv install.
- **The host python's stdlib is incomplete.** SUSE splits `dbm`, `curses` and `ctypes`-adjacent modules into separate distro packages, and what is left behind is an `_import_failed` stub that raises `ImportError` telling you to run `zypper` — which no user here can. `import dbm` fails on `/usr/bin/python3.11`, and every `--system-site-packages` venv inherits that. This is not a wheel problem and pip cannot fix it: check the *stdlib*, not just PyPI, when a pure-python dependency fails to import. `dbm` in particular is recoverable, since `dbm/__init__.py` guards each backend separately and `dbm.dumb` is pure python — ADMETAI vendors those two files when the probe fails.
- **venvs are not relocatable.** A venv bakes its absolute path into `bin/activate`, `pyvenv.cfg`, and every console-script shebang. Moving one leaves `<newpath>/bin/python` working while `source <newpath>/bin/activate` silently puts the *old* path on `PATH`. Rebuild rather than move — it is also far faster than a cross-filesystem `mv` of 100k small files.
- **Build a venv where its interpreter will run.** One built inside a container bakes the container's python into `bin/python3` and `pyvenv.cfg`, and on the host that symlink dangles — `PATH` skips the broken entry and `python` falls through to whatever env was already active, so an installed package surfaces as `ModuleNotFoundError` instead of anything naming the environment. The tell is the step log's own header, where `Environment:` (`VIRTUAL_ENV`, intent) and `Python:` (`which python`, fact) name different venvs; check that before the traceback. A venv whose python is absent from the host is correct only for a tool with an `edf:` entry, which runs inside the image — so audit `bin/python` against the `edf:` block, not on its own.

## GPU tools: the Container Engine

Not podman. It is a Slurm plugin (pyxis + enroot) invoked as `srun --environment=<file.toml>`, reading TOML Environment Definition Files. The `edf:` block maps a tool to one:

```yaml
edf:
  Boltz2: "<group>/edf/ngc-pytorch.toml"
```

```toml
image = "nvcr.io#nvidia/pytorch:25.06-py3"   # registry ref, or a local .sqsh path
mounts = ["/capstor", "/iopsstor"]
workdir = "/capstor/scratch/cscs/<user>"
[env]
PATH = "/opt/<env>/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin"
NVIDIA_VISIBLE_DEVICES = "all"
NVIDIA_DRIVER_CAPABILITIES = "compute,utility"
```

NGC publishes aarch64/GH200 PyTorch, so torch+CUDA arrive prebuilt rather than being ported.

- The wrap goes around the **whole tool script**, not the inner python call: the Container Engine defines a job *step*, so an inner prefix would leave the env activation outside the container. This is why `edf:` is separate from `containers:` (apptainer's command prefix), which stays empty here.
- A venv layered on an image **must be built inside that image** — its `bin/python` symlinks into the image and will not run on the host. An `environments:` entry left empty means the image supplies the interpreter and nothing is activated.
- **Reference EDFs by absolute path.** A bare name resolves against each user's private `~/.edf`, so it only works for whoever wrote it.
- `PATH` and the `NVIDIA_*` pair are load-bearing for a self-built image: the Engine *replaces* the environment rather than extending it, and enroot injects the host driver only when those are set — without them there is no `libcuda.so` and a GPU job silently runs on the CPU. NGC images set them internally, which is why `ngc-pytorch.toml` gets away without.
- `workdir` **overrides the cwd of whatever called `srun`**, so a `cd` before the call does nothing.

## MMseqs2 databases

**The 2026 migration wiped them, and they are not being rebuilt.** Everything below was measured before the move and still describes what a rebuild would cost; what remains at the old path is 8 KB. The split now is MSAs on the shared x86-64 cluster, folding here — `MMseqs2` runs there, its a3m output is staged across, and `AlphaFold(msas=...)` consumes it on a GH200. That avoids paying ~9 h to rebuild 1.9 TB onto a filesystem that purges at 30 days, twice over, for a search step that does not need a GPU.

The numbers, measured rather than estimated:

| | |
|---|---|
| Download (`step="databases"`, `xfer`) | 234 GB, **2h33m** |
| Index build (`step="build"`, whole node) | **6h19m** |
| Footprint once built | 1.9 TB, of which 719 GB is the three `.idx` files (uniref30 220 GB, envdb 498 GB, pdb100 1.4 GB) |

`$STORE`'s 1 TB cannot hold them, so they stay on scratch and a purge costs ~9 h to rebuild. The index files are `stripe_count: 1`; `lfs setstripe -c 4` measured 737 MB/s against 491, but the rewrite costs 719 GB and 16 stripes measured *worse* (200 MB/s), so this was left alone.

**Size the server for the database it actually maps, not for the 719 GB total.** `MMseqs2Server(database=)` defaults to `uniref30_2302_db` — a 220 GB index. Measured on a live packed node: server plus four GPU tasks used **351 GB of 856**, with 271 GB of that the mmap'd index. `Run(memory="300GB")` is enough for the default server; reserving 780 GB starves the sibling steps for nothing.

**envdb does not run here.** Its 498 GB index cannot be served on this node, and several strategies have been tried without success — treat it as a closed path rather than a sizing question. UniRef30 is what the local server maps.

Server startup is not instant, which is why the server belongs in a packed block rather than a job of its own — see `example_pipelines/daint_packed_design.py`, where it warms while RFdiffusion3 and ProteinMPNN work. Clients block until it advertises readiness, so no coordination is needed.

`MMseqs2(server_url=...)` is the alternative: any ColabFold-protocol endpoint over HTTP, no local databases and no startup cost. Credentials come from `MMSEQS2_SERVER_USER`/`MMSEQS2_SERVER_PASSWORD` and are refused over plain http.

## What runs here

These 17 are verified by running, not just importing (the `environments:` block routes many more tools than this — see the note at the top): PDB, Sequence, Ligand, RDKit, Distance, Panda, SASA, PyMOL (SASA 6536.9 Å² on lysozyme, 1LYZ→1AKI at 0.532 Å), DSSP (`mkdssp 4.6.1`), Boltz2, BoltzGen, RFdiffusion3, ProteinMPNN, LigandMPNN, PoseBusters, Vina, AlphaFold.

BioEmu2 is not counted: its one reported run was under 1.0 through a route the config no longer selects, and neither current route has run (see its section below). ESMFold2 is not counted either: it ran here under esm 3.3.0 and cannot be rebuilt for the wrapper's esm >= 3.4 (see *Blocked*).

**AlphaFold folds here; it does not search here.** The venv carries `alphafold-colabfold 2.3.20` and `colabfold 1.6.3`, `colabfold_batch --help` exits 0, and `jax 0.11.2` reports `[CudaDevice(id=0)]` on a GH200. `colabfold_search` is installed but shells out to an `mmseqs` binary the wheel does not ship, and the databases are gone — so alignments come from the other cluster and arrive through `msas=`.

Docking is Vina, not GNINA. `Vina` (a `Gnina` subclass with `backend="vina"`) runs on CPU from a conda-forge env; verified on 9RTM + tetramethylrhodamine, crystal-ligand autobox best −10.4 kcal/mol with the pose centroid 0.6 Å from the crystal ligand. Two bring-up bugs, both outside the tool: a venv shim inherits conda *packages* but not *executables*, so `vina`/`obabel` needed symlinking (`_link_conda_binaries`); and a 5-character CCD code (`A1EI4`) overflows the 3-column residue field, shifting every later column so `parse_pdb_file` silently dropped every ligand atom — that fix is in `pdb_parser.py` and applies repo-wide, not just here.

Blocked, with the reason:

- **GNINA** — every release asset is a prebuilt x86-64 binary (currently `gnina.cuda12.8.static`); there is no aarch64 build, and a source port would mean rebuilding its bundled Caffe fork and CUDA kernels for sm_90. `Vina` covers docking instead, without the CNN rescoring.
- **NeuralPLexer / DiffDock / DynamicBind** — all pin PyG wheels from `data.pyg.org`, which serves `linux_x86_64` only; NeuralPLexer additionally pins `gcc_linux-64`/`gxx_linux-64` and an x86-64 pytorch3d wheel.
- **RFdiffusion** — the RosettaCommons image is x86-64 only (`no image found in image index for architecture "arm64"`), and the pip route dies on DGL, which ships an aarch64 wheel that loads a prebuilt C++ library named for an exact torch version (`libgraphbolt_pytorch_2.12.1.so`) with no matching build. RFdiffusion3 covers the same ground.
- **BioEmu** — imports and sees the GPU, but at sample time `get_colabfold_embeds` builds its own ColabFold venv pinning `colabfold==1.5.4` and x86-64 `nvidia-*-cu12` wheels, and the resolve dies on `tensorflow-cpu`. The lab's `md-bioemu` image runs on a GH200, so `edf:` points there instead.
- **ESMFold2** — the wrapper needs esm >= 3.4, which requires `torch>=2.11.0,<2.12.0`, and the NGC image of the EDF ships torch 2.8. The last esm commit that accepts that torch is a 3.3.0 one, whose `transformers` fork (`Biohub/transformers`) now returns 404 and could not read the current `biohub/ESMFold2` checkpoint anyway. It ran here under esm 3.3.0 and cannot be rebuilt; the way out is an NGC image with torch 2.11. `config.daint.yaml` leaves it out, so `ESMFold2.install()` is refused by name, and `environments/esmfold2.pip.daint.txt` records the dead end.
- **PLM_Sol** — pins `python=3.8` with hard-pinned deps that cannot coexist with a 3.11+ env.

An import check is not a run. BioEmu passed `import bioemu.sample` and still failed on a real sampling job — twice, on different causes.

## BioEmu2

BioEmu2 (microsoft/bioemu2) is the ligand-capable successor of BioEmu. Its install pulls `cuequivariance_torch` and `cuequivariance_ops_torch` wheels that exist only for one CUDA, torch and aarch64 combination, beside `mdtraj`, which is why it runs on top of an image here. A run on a GH200 was reported to work on 2026-10-24 under BioEmu2 1.0, with the image supplying the interpreter. It has not been repeated since the wrapper was rewritten (a new system YAML, ids, tables and install), and the recipe of the image is not in the repo.

**One config entry picks the route.** In both, `edf: BioEmu2: "<group>/edf/bioemu2.toml"` puts the whole step in the image.

- **The default: a named env on top of the image.** `environments: BioEmu2: "bioemu2"` activates the venv `bioemu2` inside the image, as `Boltz2Env` is activated for Boltz2. `BioEmu2.install()` builds it (the `tools` stage with `CR_TOOLS=BioEmu2`, which runs the install inside the image), `provision_venv.sh bioemu2` builds the same venv on a bare node over a conda layer that supplies `mdtraj`, and `install()` then fetches the checkpoint. Both install `environments/bioemu2.pip.txt`, so the spec lives in the repo.
- **An image that already carries bioemu2.** Setting the entry to `""` says the image supplies the interpreter, as for BioEmu. Nothing is activated, the helper runs on the image's Python, which needs `pandas` (bioemu2 does not require it; it does bring `mdtraj`, `pyyaml` and `huggingface_hub`), and `BioEmu2.install()` is refused by name. The EDF has to mount the biopipelines checkout like any image that runs a whole step (see `ngc-pytorch-bp.toml` above).

**A helper outside the image wraps only the sampler.** This is a third setting, for a pipeline whose own Python stays outside. With `BIOEMU2_SRUN_ENVIRONMENT=<EDF>` exported where the helper runs, it calls `srun --environment=<EDF> bioemu2 sample-equilibrium ...` for each run. The shape it was reported to work in, with the EDFs by absolute path:

```bash
export BIOEMU2_SRUN_ENVIRONMENT=<group>/edf/bioemu2.toml
srun --environment=<group>/edf/bp-base.toml micromamba run -n biopipelines python my_pipeline.py
```

The helper still splits the trajectory into conformers, so its Python needs `mdtraj`. Leave the variable unset under the `daint` variant, whose `edf:` entry already puts the step in the image on either route. Nothing about it is written into the generated script.

**The host environment is cut before enroot.** When `BIOEMU2_SRUN_ENVIRONMENT` is set, the helper passes on only HOME, USER, PATH, TERM, SHELL, LANG, LC_ALL, SCRATCH, the SLURM job variables, the four cache directories bioemu2 reads (`BIOEMU2_MSA_CACHE`, `BIOEMU2_EMBEDS_CACHE`, `BIOEMU2_CCD_CACHE`, `BIOEMU2_TEMPLATE_CACHE`), HF_HOME, HF_TOKEN and TRITON_CACHE_DIR. Without that, the host env's `CUDA_HOME`, `LD_LIBRARY_PATH`, `PYTHONPATH` and Triton cache paths reach the image and poison bioemu2's own torch and triton init: the first bring-up jobs failed with `No module named 'triton.ops'` and `undefined symbol: __cudaRegisterLinkedBinary`, errors that point at the wrong env.

**The input system YAML is kept out of `--out`'s own `system.yaml`.** bioemu2 writes the resolved system to `<out>/system.yaml` with a `mode` key appended. 0.1.0rc0 drops that key when it reads a system back (checked in its source), but the image of the first bring-up rejected it with a `ConfigDict(extra="forbid")` error, so the wrapper writes its input to `<run>/cfg/system.yaml` and leaves that path to bioemu2.

**The alignment cache.** `BIOEMU2_MSA_CACHE` moves the ColabFold cache of the searched sequences, and bioemu2 reads it itself. On Daint, scratch purges at 30 days and a new search takes minutes against the MMseqs2 server, so a cache on the group store survives the purge. A run with a supplied `msas` alignment uses the step's own cache directory instead.

**Untested here:** the venv over the image (that the install resolves `bioemu2[cuda]` on aarch64 and that the conda layer's python runs inside the image), the image-only route under the rewritten wrapper, and the nested `srun`.

## ESMFold2

ESMFold2 folded on a GH200 under the wrappers before 2.7, with esm pinned to the 3.3.0 commit of `environments/esmfold2.pip.daint.txt`. The current wrapper needs esm >= 3.4: the model class moved into the package, and the 3.3.0 loader cannot read the current `biohub/ESMFold2` checkpoint. From v3.4.0 upstream requires torch 2.11, which the NGC image of `edf: ESMFold2` does not carry, so `ESMFold2.install()` cannot build the environment on Daint today; the requirements file says so. It works again once the EDF moves to an NGC image with torch 2.11 and the commit pin is dropped. Until then fold on the other cluster, or use Boltz2, which is verified here.
