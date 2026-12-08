"""Shared helpers for initfile_convert tests."""

import subprocess
from pathlib import Path


def cdl_to_nc(cdl_path: Path, nc_path: Path) -> None:
    """Compile a CDL file into a NetCDF file with ncgen."""
    # ruff: noqa: S603 -- command args are hardcoded and trusted (paths come from tests)
    subprocess.run(
        ["ncgen", "-o", str(nc_path), str(cdl_path)],
        check=True,
        capture_output=True,
        text=True,
    )


def nc_to_cdl(nc_path: Path, cdl_path: Path) -> None:
    """Dump a NetCDF file to CDL with ncdump."""
    # ruff: noqa: S603 -- command args are hardcoded and trusted (paths come from tests)
    result = subprocess.run(
        ["ncdump", str(nc_path)],
        check=True,
        capture_output=True,
        text=True,
    )
    cdl_path.write_text(result.stdout)


def diff_cdl(actual: Path, expected: Path) -> str:
    """Return the unified diff between two CDL files ('' if identical)."""
    # ruff: noqa: S603 -- command args are hardcoded and trusted (paths come from tests)
    result = subprocess.run(
        ["diff", "-u", str(expected), str(actual)],
        check=False,
        capture_output=True,
        text=True,
    )
    return result.stdout
