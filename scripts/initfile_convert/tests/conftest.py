import shutil

import pytest

REQUIRED_TOOLS = ("ncgen", "ncdump", "diff")


@pytest.fixture(scope="session", autouse=True)
def _check_external_tools() -> None:
    """Fail early with a clear message if a required external tool is missing."""
    missing = [t for t in REQUIRED_TOOLS if shutil.which(t) is None]
    if missing:
        pytest.fail(
            f"Required external tool(s) not found on PATH: {', '.join(missing)}. "
        )
