"""End-to-end conversion tests for initfile_convert.

Each test case lives in its own subdirectory of ``tests/`` containing
``input.cdl`` and ``expected.cdl``. All test functions are grouped here.
"""

from pathlib import Path

import helpers
from click.testing import CliRunner
from initfile_convert import main

TESTS_DIR = Path(__file__).parent


def test_paragrid2xios(tmp_path: Path) -> None:
    """Convert a small ParaGridIO grid to XIOS.

    Uses dg_comp=6, dgstress_comp=8 and compares the ncdump output
    against expected.cdl in tests/paragrid2xios/.
    """
    case_dir = TESTS_DIR / "paragrid2xios"
    input_nc = tmp_path / "input.nc"
    output_nc = tmp_path / "output.nc"
    output_cdl = tmp_path / "output.cdl"

    helpers.cdl_to_nc(case_dir / "input.cdl", input_nc)

    result = CliRunner().invoke(
        main,
        [
            "paragrid2xios",
            str(input_nc),
            str(output_nc),
            "--dg-comp",
            "6",
            "--dgstress-comp",
            "8",
        ],
    )
    assert result.exit_code == 0, f"CLI failed:\n{result.output}"

    helpers.nc_to_cdl(output_nc, output_cdl)

    diff = helpers.diff_cdl(output_cdl, case_dir / "expected.cdl")
    assert diff == "", f"CDL output differs from expected.cdl:\n{diff}"


def test_xios2paragrid(tmp_path: Path) -> None:
    """Convert a small XIOS grid back to ParaGridIO (default cartesian grid).

    Compares the ncdump output against expected.cdl in tests/xios2paragrid/.
    """
    case_dir = TESTS_DIR / "xios2paragrid"
    input_nc = tmp_path / "input.nc"
    output_nc = tmp_path / "output.nc"
    output_cdl = tmp_path / "output.cdl"

    helpers.cdl_to_nc(case_dir / "input.cdl", input_nc)

    result = CliRunner().invoke(
        main, ["xios2paragrid", str(input_nc), str(output_nc)]
    )
    assert result.exit_code == 0, f"CLI failed:\n{result.output}"

    helpers.nc_to_cdl(output_nc, output_cdl)

    diff = helpers.diff_cdl(output_cdl, case_dir / "expected.cdl")
    assert diff == "", f"CDL output differs from expected.cdl:\n{diff}"


def test_xios2paragrid_spherical(tmp_path: Path) -> None:
    """Convert a minimal XIOS grid to ParaGridIO with a spherical grid.

    With --grid spherical the longitude/latitude names are kept.
    Compares the ncdump output against expected.cdl in
    tests/xios2paragrid_spherical/.
    """
    case_dir = TESTS_DIR / "xios2paragrid_spherical"
    input_nc = tmp_path / "input.nc"
    output_nc = tmp_path / "output.nc"
    output_cdl = tmp_path / "output.cdl"

    helpers.cdl_to_nc(case_dir / "input.cdl", input_nc)

    result = CliRunner().invoke(
        main,
        ["xios2paragrid", str(input_nc), str(output_nc), "--grid", "spherical"],
    )
    assert result.exit_code == 0, f"CLI failed:\n{result.output}"

    helpers.nc_to_cdl(output_nc, output_cdl)

    diff = helpers.diff_cdl(output_cdl, case_dir / "expected.cdl")
    assert diff == "", f"CDL output differs from expected.cdl:\n{diff}"
