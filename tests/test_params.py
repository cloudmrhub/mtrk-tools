import json
import shutil
from pathlib import Path

import pytest

from mtrk_tools import parse_value, set_params

SAMPLE = Path(__file__).resolve().parents[2] / "test.mtrk"


def test_parse_value_units():
    assert parse_value("30ms", "TE") == 30000
    assert parse_value("0.5s", "TR") == 500000
    assert parse_value("30", "TE") == 30
    assert parse_value(2, "readout_os") == 2
    with pytest.raises(ValueError):
        parse_value("2ms", "readout_os")
    with pytest.raises(ValueError):
        parse_value("1.5us", "TE")


@pytest.mark.skipif(not SAMPLE.exists(), reason="sample .mtrk not available")
def test_set_params(tmp_path):
    src = tmp_path / "in.mtrk"
    shutil.copy(SAMPLE, src)
    dst = tmp_path / "out.mtrk"
    set_params(src, dst, {"TE": "30ms", "TR": "500ms", "readout_os": 2}, check=False)
    s = json.loads(dst.read_text())["settings"]
    assert (s["TE"], s["TR"], s["readout_os"]) == (30000, 500000, 2)
    with pytest.raises(KeyError):
        set_params(src, dst, {"FA": 10}, check=False)
    with pytest.raises(ValueError):
        set_params(src, dst, {"TE": "600ms", "TR": "500ms"}, check=False)
