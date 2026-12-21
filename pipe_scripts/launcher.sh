# Shared bootstrap for run and submit. Sourced with the launcher name as $1.
CONFIG_FILE="$CONFIG_DIR/config.${CONFIG_VARIANT}.yaml"
if [ ! -f "$CONFIG_FILE" ]; then
    echo "ERROR: config file not found: $CONFIG_FILE"
    echo "Set BIOPIPELINES_CONFIG_VARIANT=<variant> if you use a non-default config name."
    exit 1
fi
# The gitignored user overlay (.config.<variant>.yaml) is deep-merged on top of
# the committed base by the Python loader. We mirror that here so submit reads
# the same scheduler/modules/init the pipeline generation step used. Empty if no
# overlay exists.
OVERLAY_FILE="$CONFIG_DIR/.config.${CONFIG_VARIANT}.yaml"
[ -f "$OVERLAY_FILE" ] || OVERLAY_FILE=""
# Read machine config (before Python is available).
#
# The schema has machine.env_manager and machine.scheduler as nested
# blocks (`{name, init, [modules]}`). We extract:
#   * env_manager.name      -> $ENV_MANAGER
#   * env_manager.init       -> sourced verbatim into this shell
#   * scheduler.init         -> sourced verbatim into this shell
#                               (typically: source /etc/profile.d/lmod.sh
#                               so `module` is available below)
#   * scheduler.modules      -> $SCHEDULER_MODULES, passed to `module load`
#
# Each helper awk extracts a `name:` key inside a parent block, or a
# bash-string list under an `init:` / `modules:` key inside that block.

# Decide once whether we have python3 + PyYAML available. If yes, use it
# for all YAML reads (robust against any valid YAML layout). Otherwise
# fall back to awk-based extractors that tolerate variable indentation.
#
# We resolve absolute paths for python3 and awk NOW, before any
# scheduler.init / module load can mutate PATH. On HPC sites that ship
# miniforge as a module, loading it shadows the system python3 with a
# base env that may not have PyYAML — using the resolved path keeps
# every read on the same interpreter we validated at startup. Even
# though all reads now happen up front, the absolute path is cheap
# insurance against future reorderings.
_PYTHON3=$(command -v python3 2>/dev/null || true)
_AWK=$(command -v awk 2>/dev/null || true)
if [ -n "$_PYTHON3" ] && "$_PYTHON3" -c 'import yaml' >/dev/null 2>&1; then
    _YAML_BACKEND=python
elif [ -n "$_AWK" ]; then
    _YAML_BACKEND=awk
else
    echo "ERROR: cannot parse $CONFIG_FILE — need either python3 with PyYAML or awk on PATH."
    exit 1
fi

# Extract a scalar `name:` value under `machine.<parent>.name`. Strips quotes.
# When the python backend is chosen, errors propagate (not redirected) so
# malformed YAML or schema mismatches surface immediately instead of
# returning empty and breaking the bootstrap downstream.
# Like _yaml_name_in but for an arbitrary scalar key under machine.<parent>.
_yaml_key_in() {
    local parent="$1" key="$2"
    if [ "$_YAML_BACKEND" = "python" ]; then
        CONFIG_FILE="$CONFIG_FILE" OVERLAY_FILE="$OVERLAY_FILE" "$_PYTHON3" -c "
import sys, yaml
def _merge(b, o):
    if isinstance(b, dict) and isinstance(o, dict):
        r = dict(b)
        for k, v in o.items():
            r[k] = _merge(r[k], v) if k in r else v
        return r
    return o
import os
with open(os.environ['CONFIG_FILE']) as f:
    d = yaml.safe_load(f) or {}
if os.environ.get('OVERLAY_FILE'):
    with open(os.environ['OVERLAY_FILE']) as f:
        d = _merge(d, yaml.safe_load(f) or {})
v = (((d.get('machine') or {}).get('$parent') or {}).get('$key'))
if v is not None:
    print(v)
"
        return
    fi
    local _awk_key='
        /^machine:/ { in_machine = 1; next }
        in_machine && $0 ~ "^[[:space:]]+" parent ":" { in_parent = 1; next }
        in_parent && $0 ~ "^[[:space:]]+" key ":" {
            sub("^[[:space:]]+" key ":[[:space:]]*", "")
            gsub(/["'\'']/, "")
            sub(/[[:space:]]*$/, "")
            print
            exit
        }
        in_parent && /^[[:space:]]{0,2}[^ ]/ { exit }
    '
    local _out=""
    [ -n "$OVERLAY_FILE" ] && _out=$("$_AWK" -v parent="$parent" -v key="$key" "$_awk_key" "$OVERLAY_FILE")
    [ -z "$_out" ] && _out=$("$_AWK" -v parent="$parent" -v key="$key" "$_awk_key" "$CONFIG_FILE")
    [ -n "$_out" ] && printf '%s\n' "$_out"
}

_yaml_name_in() {
    local parent="$1"
    if [ "$_YAML_BACKEND" = "python" ]; then
        CONFIG_FILE="$CONFIG_FILE" OVERLAY_FILE="$OVERLAY_FILE" "$_PYTHON3" -c "
import sys, yaml
def _merge(b, o):
    if isinstance(b, dict) and isinstance(o, dict):
        r = dict(b)
        for k, v in o.items():
            r[k] = _merge(r[k], v) if k in r else v
        return r
    return o
import os
with open(os.environ['CONFIG_FILE']) as f:
    d = yaml.safe_load(f) or {}
if os.environ.get('OVERLAY_FILE'):
    with open(os.environ['OVERLAY_FILE']) as f:
        d = _merge(d, yaml.safe_load(f) or {})
v = (((d.get('machine') or {}).get('$parent') or {}).get('name'))
if v is not None:
    print(v)
"
        return
    fi
    # awk can't deep-merge; read the overlay first (bp-config writes the whole
    # machine.<parent> block there) and fall back to base only if absent.
    local _awk_name='
        /^machine:/ { in_machine = 1; next }
        in_machine && $0 ~ "^[[:space:]]+" parent ":" { in_parent = 1; next }
        in_parent && /^[[:space:]]+name:/ {
            sub(/^[[:space:]]+name:[[:space:]]*/, "")
            gsub(/["'\'']/, "")
            sub(/[[:space:]]*$/, "")
            print
            exit
        }
        in_parent && /^[[:space:]]{0,2}[^ ]/ { exit }
    '
    local _out=""
    [ -n "$OVERLAY_FILE" ] && _out=$("$_AWK" -v parent="$parent" "$_awk_name" "$OVERLAY_FILE")
    [ -z "$_out" ] && _out=$("$_AWK" -v parent="$parent" "$_awk_name" "$CONFIG_FILE")
    [ -n "$_out" ] && printf '%s\n' "$_out"
}

# Extract a list of strings under `machine.<parent>.<key>`. One value per
# line of stdout, with surrounding quotes stripped.
_yaml_list_in() {
    local parent="$1"
    local key="$2"
    if [ "$_YAML_BACKEND" = "python" ]; then
        CONFIG_FILE="$CONFIG_FILE" OVERLAY_FILE="$OVERLAY_FILE" "$_PYTHON3" -c "
import sys, yaml
def _merge(b, o):
    if isinstance(b, dict) and isinstance(o, dict):
        r = dict(b)
        for k, v in o.items():
            r[k] = _merge(r[k], v) if k in r else v
        return r
    return o
import os
with open(os.environ['CONFIG_FILE']) as f:
    d = yaml.safe_load(f) or {}
if os.environ.get('OVERLAY_FILE'):
    with open(os.environ['OVERLAY_FILE']) as f:
        d = _merge(d, yaml.safe_load(f) or {})
xs = (((d.get('machine') or {}).get('$parent') or {}).get('$key')) or []
for x in xs:
    print(x)
"
        return
    fi
    local _awk_list='
        function indent_of(s,    i) {
            for (i = 1; i <= length(s); i++) {
                if (substr(s, i, 1) != " ") return i - 1
            }
            return length(s)
        }
        function flush(   s) {
            if (have == 0) return
            s = buf
            # Strip surrounding double or single quotes if any.
            if (substr(s, 1, 1) == "\"" && substr(s, length(s), 1) == "\"") {
                s = substr(s, 2, length(s) - 2)
            } else if (substr(s, 1, 1) == "'\''" && substr(s, length(s), 1) == "'\''") {
                s = substr(s, 2, length(s) - 2)
            }
            print s
            buf = ""
            have = 0
        }
        /^machine:/ { in_machine = 1; next }
        in_machine && $0 ~ "^[[:space:]]+" parent ":" { in_parent = 1; next }
        in_parent && $0 ~ "^[[:space:]]+" key ":" {
            in_list = 1
            list_indent = -1
            next
        }
        # Skip blank lines and comment lines anywhere inside the list.
        in_list && /^[[:space:]]*$/ { next }
        in_list && /^[[:space:]]*#/ { next }
        # New list item.
        in_list && /^[[:space:]]+- / {
            this_indent = indent_of($0)
            if (list_indent < 0) list_indent = this_indent
            # A "- " at less indent than our list ends this list.
            if (this_indent < list_indent) { flush(); exit }
            flush()
            sub(/^[[:space:]]*-[[:space:]]*/, "")
            buf = $0
            have = 1
            next
        }
        # Anything else inside the list: either a wrapped-scalar
        # continuation (indent > list_indent) or end-of-list.
        in_list {
            this_indent = indent_of($0)
            if (have && list_indent >= 0 && this_indent > list_indent) {
                sub(/^[[:space:]]+/, "")
                sub(/[[:space:]]+$/, "")
                buf = buf " " $0
                next
            }
            flush()
            exit
        }
        END { flush() }
    '
    # awk can't deep-merge; fall back per KEY (not per block). Read the list
    # from the overlay only if the overlay actually defines machine.<parent>.<key>
    # (e.g. bp-config auto writes the whole block); otherwise read base, so a
    # leaf-only overlay (bp-config set machine.scheduler.name lsf) doesn't wipe
    # the base's init/modules.
    local _src="$CONFIG_FILE"
    if [ -n "$OVERLAY_FILE" ] && \
       "$_AWK" -v parent="$parent" -v key="$key" '
           /^machine:/ { m=1; next }
           m && $0 ~ "^[[:space:]]+" parent ":" { p=1; next }
           p && $0 ~ "^[[:space:]]+" key ":" { found=1 }
           p && /^[[:space:]]{0,2}[^ ]/ { p=0 }
           END { exit !found }' "$OVERLAY_FILE"; then
        _src="$OVERLAY_FILE"
    fi
    "$_AWK" -v parent="$parent" -v key="$key" "$_awk_list" "$_src"
}

# Read every YAML value we need up front, before any eval / module load
# runs. Sourcing scheduler.init or `module load`-ing miniforge can shadow
# the system python3/awk on PATH (e.g. miniforge's base env without
# PyYAML), which would silently break later reads. By doing all parsing
# now, the bootstrap is immune to whatever the user's init does to PATH.
ENV_MANAGER=$(_yaml_name_in env_manager)
SCHEDULER=$(_yaml_name_in scheduler)
SCHEDULER_INIT=$(_yaml_list_in scheduler init)
SCHEDULER_MODULES=$(_yaml_list_in scheduler modules | xargs)
ENV_MANAGER_INIT=$(_yaml_list_in env_manager init)

if [ -z "$ENV_MANAGER" ]; then
    echo "ERROR: machine.env_manager.name not found in $CONFIG_FILE"
    echo "Please add the dict-form env_manager block under 'machine:'."
    exit 1
fi

if [ -z "$SCHEDULER" ]; then
    echo "ERROR: machine.scheduler.name not found in $CONFIG_FILE"
    echo "Please add the dict-form scheduler block under 'machine:'."
    exit 1
fi

if [ "$1" = submit ]; then
case "$SCHEDULER" in
    slurm) ;;
    lsf|pbs)
        echo "WARNING: $SCHEDULER support is new. If a job is rejected or mis-scheduled, override with ${SCHEDULER}_options in Resources() and open an issue at https://github.com/locbp-uzh/biopipelines/issues"
        ;;
    *)
        echo "ERROR: machine.scheduler.name='$SCHEDULER' is not a batch scheduler."
        echo "$0 submits to a batch scheduler (slurm/lsf/pbs); for '$SCHEDULER' run pipelines inline with bp-run instead."
        exit 1
        ;;
esac

fi

# Source the scheduler.init lines first so `module` (and any other host
# primitives the user named) are on PATH before we try `module load`.
if [ -n "$SCHEDULER_INIT" ]; then
    while IFS= read -r line; do
        [ -z "$line" ] && continue
        eval "$line"
    done <<< "$SCHEDULER_INIT"
fi

# Load environment modules from scheduler.modules. If modules are configured
# but `module` isn't on PATH after scheduler.init, abort with a useful
# message — otherwise the next failure ("mamba: command not found",
# etc.) is opaque and hard to trace back to a missing lmod source.
if [ -n "$SCHEDULER_MODULES" ]; then
    if ! command -v module >/dev/null 2>&1 && ! type module >/dev/null 2>&1; then
        echo "ERROR: 'module' command not found, but machine.scheduler.modules is non-empty."
        echo "Check machine.scheduler.init in $CONFIG_FILE — it should source"
        echo "the host's lmod profile (e.g. /etc/profile.d/lmod.sh) before submit"
        echo "tries to load modules."
        exit 1
    fi
    module load $SCHEDULER_MODULES
fi

# Source the env-manager init lines (typically the shell-hook eval).
if [ -n "$ENV_MANAGER_INIT" ]; then
    while IFS= read -r line; do
        [ -z "$line" ] && continue
        eval "$line"
    done <<< "$ENV_MANAGER_INIT"
fi

set -e  # Exit on any error

# Check if biopipelines env exists. The pip env_manager has no shared
# `env list` / `activate` concept — assume the user's current python
# already has biopipelines installed (e.g. inside a venv they activated
# manually) and skip the check.
if [ "$ENV_MANAGER" = "pip" ]; then
    echo "Using pip env_manager — assuming biopipelines is importable in the current python."
elif [ "$ENV_MANAGER" = "venv" ]; then
    # venv has no registry: the env is a path under venv_root.
    # Read venv_root from the YAML rather than through biopipelines: this runs
    # before any env is active, and the system python3 may be too old to import it.
    BP_VENV_ROOT="$(_yaml_key_in env_manager venv_root)"
    BP_SCRATCH="${SCRATCH:-/capstor/scratch/cscs/$(whoami)}"
    BP_VENV_ROOT="${BP_VENV_ROOT//<scratch>/$BP_SCRATCH}"
    BP_VENV_ROOT="${BP_VENV_ROOT//<home>/$HOME}"
    BP_VENV_ROOT="${BP_VENV_ROOT//<username>/$(whoami)}"
    BP_VENV="$BP_VENV_ROOT/biopipelines"
    if [ -n "$BP_VENV" ] && [ -f "$BP_VENV/bin/activate" ]; then
        echo "Activating biopipelines venv at $BP_VENV"
        . "$BP_VENV/bin/activate"
    else
        echo "ERROR: biopipelines venv not found at ${BP_VENV:-<unresolved>}."
        echo "Create it with: bash llm/daint_install.sh biopipelines"
        exit 1
    fi
elif $ENV_MANAGER env list | grep -qw "biopipelines"; then
    echo "Activating biopipelines environment..."
    $ENV_MANAGER activate biopipelines
else
    echo "ERROR: biopipelines environment not found."
    echo ""
    echo "Please install it first (see docs/UserManual.md):"
    echo "  $ENV_MANAGER env create -f environments/biopipelines.yaml"
    echo "  $ENV_MANAGER activate biopipelines"
    echo "  pip install -e ."
    exit 1
fi
#echo ""
