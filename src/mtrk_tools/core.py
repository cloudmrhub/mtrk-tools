"""Edit the `settings` of an .mtrk file (TE, TR, readout_os, ...) and optionally validate it.

Units: .mtrk files store TE/TR as integer microseconds. Values given as strings may carry an
explicit unit ("30ms", "0.5s", "30000us"). A bare number is taken as microseconds, so pass
"30ms" for milliseconds. `readout_os` is a unitless integer.
"""
import contextlib
import io
import json
import os
import re
import shutil

from .sdl import PulseSequence

_UNITS_TO_US = {"us": 1, "ms": 1_000, "s": 1_000_000}
_UNITLESS = {"readout_os"}


def parse_value(raw, key=None):
    """'30000' -> 30000 (us); '30ms' -> 30000; '0.5s' -> 500000. Unitless keys must be integers."""
    match = re.fullmatch(r"\s*([-+]?\d+(?:\.\d+)?)\s*(us|ms|s)?\s*", str(raw))
    if not match:
        raise ValueError(f"Invalid value {raw!r} (use e.g. 30000, 30ms, 0.5s)")
    unit = match.group(2)
    if key in _UNITLESS:
        if unit:
            raise ValueError(f"{key} is unitless; got {raw!r}")
        value = float(match.group(1))
    else:
        value = float(match.group(1)) * _UNITS_TO_US[unit or "us"]
    if value != int(value):
        raise ValueError(f"{raw!r} is not an integer ({'value' if key in _UNITLESS else 'microseconds'})")
    return int(value)


def get_settings(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh).get("settings", {})


def check_sequence(mtrk_path, seq_out=None):
    """Rebuild the sequence with PyPulseq as a timing safeguard. Needs the `check` extra."""
    from . import pulseq

    with open(mtrk_path, encoding="utf-8") as fh:
        sequence = PulseSequence(**json.load(fh))
    log = io.StringIO()
    try:
        with contextlib.redirect_stdout(log):
            pulseq.fillSequence(sequence, plot=False, write_seq=bool(seq_out),
                                seq_filename=seq_out or "unused.seq")
    except Exception as exc:  # pypulseq raises e.g. "Delay -13.28 ms is invalid"
        return {"ok": False, "error": f"{type(exc).__name__}: {exc}", "seq": None}
    text = log.getvalue()
    ok = "Timing check passed successfully" in text
    errors = [] if ok else text.split("Timing check failed. Error listing follows:")[-1].strip().splitlines()
    return {"ok": ok, "error": "\n".join(errors) or None, "seq": seq_out if ok else None}


def set_params(src, dst, params, check=True, seq_out=None):
    """Copy `src` to `dst` with `settings` updated; optionally validate with PyPulseq.

    params: {"TE": "30ms", "TR": "500ms", "readout_os": 2}. Keys must already exist in the
    file's settings; TE/TR only change timing where equations reference set(TE)/set(TR).
    """
    settings = get_settings(src)
    values = {key: parse_value(value, key) for key, value in params.items()}
    missing = [key for key in values if key not in settings]
    if missing:
        raise KeyError(f"{missing} not in settings of {src}; available: {sorted(settings)}")
    merged = {**settings, **values}
    if "TE" in merged and "TR" in merged and merged["TR"] <= merged["TE"]:
        raise ValueError(f"TR ({merged['TR']} us) must be larger than TE ({merged['TE']} us)")

    if os.path.abspath(src) != os.path.abspath(dst):
        shutil.copyfile(src, dst)
    with open(dst, encoding="utf-8") as fh:
        data = json.load(fh)
    data["settings"].update(values)
    with open(dst, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=4)

    report = {"output": dst, "settings": merged}
    if check:
        report["check"] = check_sequence(dst, seq_out)
    return report
