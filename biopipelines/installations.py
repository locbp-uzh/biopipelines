"""Per-step bindings to compatible, independently installed implementations."""

import re
import shlex

DECLARATIONS = ("implementation", "checkpoint", "precision", "backend", "mode", "image_digest")
PROFILE_FLAGS = {"AlphaFold": {"use-fast-kernels"}}


def profiles(manager, tool):
    values = (manager._config.get("installations") or {}).get(tool, {})
    if not isinstance(values, dict):
        raise ValueError(f"installations.{tool} must map names to profiles")
    return values


def select(manager, tool, name, environments):
    options = profiles(manager, tool)
    if not isinstance(name, str) or name not in options or not re.fullmatch(r"[\w.-]+", name):
        raise ValueError(f"Unknown installation {name!r} for {tool}. Available: {', '.join(sorted(options)) or 'none'}")
    return validate(manager, tool, name, options[name], environments)


def validate(manager, tool, name, spec, environments):
    if not re.fullmatch(r"[\w.-]+", name):
        raise ValueError("Invalid profile name")
    allowed = {"revision", "environments", "folders", "bin_dir", "commands", "files", "flags", "portable_venv", *DECLARATIONS}
    if not isinstance(spec, dict) or set(spec) - allowed:
        raise ValueError(f"Invalid installation {tool}.{name}. Allowed fields: {sorted(allowed)}")
    if not isinstance(spec.get("revision"), str) or not spec["revision"].strip() or not spec["revision"].isprintable():
        raise ValueError(f"Specify a revision string for {tool}.{name}")
    for key in DECLARATIONS:
        if key in spec and (not isinstance(spec[key], str) or
                            not re.fullmatch(r"[\w.+:@-]{1,160}", spec[key])):
            raise ValueError(f"Invalid {key}. Use a label without paths or whitespace")
    if "image_digest" in spec and not re.fullmatch("sha256:[a-f0-9]{64}", spec["image_digest"]):
        raise ValueError("Expected sha256 image digest")
    flags = spec.get("flags", [])
    if "portable_venv" in spec and (spec["portable_venv"] is not True or
                                    spec.get("bin_dir") != f"/bp/tools/{tool}.{name}/venv/bin"):
        raise ValueError("Invalid portable virtual environment")
    if not isinstance(flags, list) or not all(isinstance(f, str) and f in PROFILE_FLAGS.get(tool, ())
                                             for f in flags):
        raise ValueError(f"Unsupported installation flags for {tool}")
    if not flags and not any(spec.get(k) for k in ("environments", "folders", "bin_dir")):
        raise ValueError("An installation must bind environments, folders or bin_dir")
    if not isinstance(spec.get("folders", {}), dict):
        raise ValueError("folders must be a mapping")
    env = spec.get("environments")
    if env:
        if manager.get_env_manager() == "pip":
            raise ValueError("pip mode has no activation. Use bin_dir for a separate virtual environment")
        env = [env] if isinstance(env, str) else env
        if not isinstance(env, list) or len(env) != len(environments):
            raise ValueError(f"{tool} needs {len(environments)} environment(s)")
    for field in ("commands", "files"):
        values = spec.get(field, [])
        if not isinstance(values, list) or not all(isinstance(v, str) and v for v in values):
            raise ValueError(f"{field} must be a list of names")
    if any(not re.fullmatch(r"[a-zA-Z0-9_][\w.+-]*", c) for c in spec.get("commands", [])):
        raise ValueError("commands must be executable names without arguments")
    return dict(spec, name=name, environments=env or list(environments))


def resolve(spec, folders):
    bound = dict(folders)
    overrides = spec.get("folders", {})
    reserved = {"output", "logs", "runtime", "cwd", "username", "biopipelines", "pipe_scripts", "biopipelines_output"}
    for key in overrides:
        if key not in folders or key in reserved or not re.fullmatch(r"\w+", key):
            raise ValueError(f"Unknown or protected installation folder {key!r}")

    def expand(value):
        if not isinstance(value, str) or not value:
            raise ValueError("Expected a nonempty installation path")
        for _ in range(len(overrides) + 2):
            if "<" not in value:
                break
            value = re.sub(r"<(\w+)>", lambda m: str(bound.get(m[1], m[0])), value)
        if not re.fullmatch(r"[\w./+@=-]+|[A-Za-z]:[\\/][\w.\\/+@=-]+", value):
            raise ValueError(f"Unresolved or unsafe installation path {value!r}")
        return value

    bound.update(overrides)
    changes = {k: expand(v) for k, v in overrides.items()}
    bound.update(changes)
    resolved = dict(spec, folders=changes, environments=[expand(v) for v in spec["environments"]],
                    files=[expand(v) for v in spec.get("files", [])])
    if "bin_dir" in spec:
        resolved["bin_dir"] = expand(spec["bin_dir"])
    return bound, resolved


def activation(spec):
    if not spec:
        return ""
    lines = ["echo " + shlex.quote("Installation " + spec["name"] + " @ " + spec["revision"])]
    if spec.get("bin_dir"):
        folder = shlex.quote(spec["bin_dir"])
        lines.append('export BP_INITIAL_PATH="${BP_INITIAL_PATH:-$PATH}"')
        if spec.get("portable_venv"):
            lines.extend(['if [ -z "${BP_ACTIVE_VENV:-}" ]; then',
                          '  export BP_SAVED_PYTHONPATH="${PYTHONPATH-}" BP_ACTIVE_VENV=1',
                          'fi', 'unset PYTHONPATH', f'export VIRTUAL_ENV={folder[:-4]}'])
        lines.extend([f'test -d {folder} || {{ echo "Missing bin_dir {folder}" >&2; exit 1; }}',
                      f'export PATH={folder}:"$PATH"'])
    for path in spec["folders"].values():
        lines.append(f'test -e {shlex.quote(path)} || {{ echo "Missing installation path {path}" >&2; exit 1; }}')
    for path in spec["files"]:
        lines.append(f'test -s {shlex.quote(path)} || {{ echo "Missing installation file {path}" >&2; exit 1; }}')
    for cmd in spec.get("commands", []):
        check = f'test -x {folder}/{cmd}' if spec.get("bin_dir") else f'command -v {cmd} >/dev/null'
        lines.append(f'{check} || {{ echo "Missing executable {cmd}" >&2; exit 1; }}')
        lines.append(f'command -v {cmd}')
    return "\n".join(lines) + "\n"


def catalog(variant, tool=None):
    """List names and declared revisions without exposing local paths."""
    from .config_manager import ConfigManager, _deep_merge
    import yaml

    if not re.fullmatch(r"[A-Za-z0-9_-]+", variant):
        raise ValueError("Invalid config variant")
    base = ConfigManager._get_config_path(variant=variant)
    overlay = ConfigManager._get_overlay_path(variant=variant)
    with open(base, encoding="utf8") as handle:
        config = yaml.safe_load(handle) or {}
    try:
        with open(overlay, encoding="utf8") as handle:
            config = _deep_merge(config, yaml.safe_load(handle) or {})
    except FileNotFoundError:
        pass
    result = []
    for name, variants in sorted((config.get("installations") or {}).items()):
        if tool and name != tool:
            continue
        for alias, spec in sorted(variants.items()):
            result.append(dict(tool=name, installation=alias, revision=spec.get("revision"),
                               **{key: spec[key] for key in (*DECLARATIONS, "flags") if key in spec}))
    return result


def check_script(tool, script):
    spec = getattr(tool, "installation", None)
    if not spec:
        return
    marker = "Installation " + spec["name"] + " @ "
    if marker not in script:
        raise ValueError(f"{tool.TOOL_NAME} does not activate the selected installation")
    if spec.get("bin_dir") and tool.uses_container():
        raise ValueError("Host bin_dir cannot override a command inside a container")
