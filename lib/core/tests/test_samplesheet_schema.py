"""Sample names become staged filenames and command arguments across modules."""

import json
import re
from pathlib import Path

import pytest

SCHEMA = json.loads((Path(__file__).resolve().parents[3] / "assets" / "schema_input.json").read_text())


@pytest.mark.parametrize("sample", ["SAMPLE_01", "CONTROL_REP1", "lane-2.sample", "2026_sample"])
def test_sample_names_fit_output_filename_contract(sample: str) -> None:
    assert re.search(SCHEMA["items"]["properties"]["sample"]["pattern"], sample)


@pytest.mark.parametrize(
    "sample",
    [
        "",
        "../escape",
        "/absolute",
        "-option",
        ".hidden",
        "a b",
        "a;id",
        "a`pwd`",
        "a$(pwd)",
        'a"b',
        "a*b",
        "a\nb",
        "a\n",
    ],
)
def test_sample_names_cannot_be_shell_syntax_or_paths(sample: str) -> None:
    assert not re.search(SCHEMA["items"]["properties"]["sample"]["pattern"], sample)
