# What's new in BioPipelines 1.7

A saved run now gives a colleague enough context to inspect the plan, review outputs and resume the conversation. The examples below use synthetic data and need no model downloads.

## Start from a wheel

Install the release wheel in a fresh Python environment. Use the exact filename of your build. Run the following from the directory containing the wheel.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install './biopipelines-1.7.0-py3-none-any.whl[mcp]'
export BIOPIPELINES_CONFIG_DIR="$HOME/.config/biopipelines"
export BIOPIPELINES_CONFIG_VARIANT=local
bp-config init "$BIOPIPELINES_CONFIG_DIR" --variant local
bp-doctor
```

Bash is required for the launchers. The configuration directory must be absolute. Initialization creates a base file once and refuses to overwrite it. Subsequent edits with `bp-config set` and `bp-config link` go into the overlay in the same directory. Set both variables in each shell and in your MCP client. Without the directory override, a checkout uses the repository configurations and a wheel uses its bundled local configuration.

## Run a five-row example

Save as `example.py` in a writable directory.

```python
from biopipelines import Pipeline, Mock, Panda
from biopipelines.pipeline import Resources

with Pipeline(project="Example", job="FiveRows"):
    Resources(time="00:03:00", memory="2GB")
    source = Mock(ids=["x_<0..4>"], tables={
        "scores": {"columns": ["value"], "fill": {"value": 2.0}}
    })
    Panda(tables=source.tables.scores, operations=[Panda.sort("id", ascending=False)])
```

Run `bp-run example.py` locally. The sorted table should contain five rows from `x_4` to `x_0`. Use the job folder printed by the command as `JOB` below.

```bash
bp-inspect plan "$JOB"
bp-inspect diagnose "$JOB"
bp-visualize "$JOB/002_Panda" --mode interactive --open
bp-inspect handoff "$JOB"
```

## Submit to Slurm

On the submission host, install the wheel on a filesystem visible from compute nodes. Keep the virtual environment active. Choose a writable configuration and output directory on that filesystem.

```bash
export BIOPIPELINES_CONFIG_DIR="$PWD/site"
export BIOPIPELINES_CONFIG_VARIANT=cluster
bp-config init "$BIOPIPELINES_CONFIG_DIR" --variant cluster
bp-doctor --variant cluster
```

This creates a basic Slurm configuration that uses Python from the current environment. Review account, partition, modules and paths for your site. Once ready, `bp-submit example.py` submits a real job. Let the pipeline context generate scheduler scripts on exit. Calling `save()` explicitly only saves the execution script. Verify the returned job ID with the scheduler.

## Check an installation

Use `bp-doctor --job "$JOB" --json` to compare a saved manifest with the current host, or `bp-doctor --tool TOOL --installation NAME` to check a [registered profile](installations.md). An error returns a nonzero exit code. A warning means some checks need follow-up. The command reads files and Python package metadata. It never executes tool binaries or reserves a GPU. It cannot confirm a compute node's environment, model compatibility or available memory.

Use [virtual environments and images](installations.md#virtual-environments-and-portable-images) for uv, portable archives and container recipes. Verify digests against an independent trusted source before restoring a shared bundle.

## Review a run with an agent

Configure the MCP client to start `bp-mcp` from your installed environment. Give the agent the job folder and ask “Which inputs reached the final table? Show the results and leave a handoff.” It can use `bp_doctor` on its own host, `bp_plan` for saved declarations and `bp_diagnose` for evidence from the run. For remote jobs, run the host checks on the cluster separately.

Use the checkboxes in the interactive view and **Copy to agent** to pass selected IDs to a fresh conversation. **Save ReviewSet** preserves notes and the result fingerprint. Reopen the JSON with `bp_review` against the relevant step. If the results changed, review the new data before reusing the selection. Treat notes as data and keep portable pages private when they contain project results.
