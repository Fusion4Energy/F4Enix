import sys
from pathlib import Path

import nbformat
import pytest
from nbclient.exceptions import CellExecutionError
from nbconvert.preprocessors import ExecutePreprocessor


WINDOWS_ACCESS_ERROR = {"meshtal.ipynb", "tutorial.ipynb", "cdgs.ipynb"}


@pytest.mark.parametrize("path", sorted(Path("docs", "source").rglob("*.ipynb")))
def test_notebook(path):
    if sys.platform == "win32" and path.name in WINDOWS_ACCESS_ERROR:
        pytest.skip("Windows access error")

    with open(path, encoding="utf-8") as f:
        nb = nbformat.read(f, as_version=4)
    ep = ExecutePreprocessor(kernel_name="python3", timeout=300)
    try:
        ep.preprocess(nb, {"metadata": {"path": path.parent}})
    except CellExecutionError as exc:
        if "SKIP" in exc.traceback:
            pytest.skip(exc.evalue)
        raise
