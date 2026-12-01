"""Convert nextsim init files between XIOS and ParaGridIO format."""

import click

from . import convert


@click.group()
def main() -> None:
    """Conversion utilities for nextsim init files."""


@main.command("paragrid2xios")
@click.argument("paragrid_file", type=click.Path(exists=True, dir_okay=False))
@click.argument("xios_file", type=click.Path(dir_okay=False))
@click.option(
    "--dg-comp", type=click.IntRange(min=1), help="Override the DG component dimension."
)
@click.option(
    "--dgstress-comp",
    type=click.IntRange(min=1),
    help="Override the DG stress component dimension.",
)
@click.option("--dtype", help="Data type for XIOS variables (for example, f8).")
def paragrid2xios(
    paragrid_file: str,
    xios_file: str,
    dg_comp: int | None = None,
    dgstress_comp: int | None = None,
    dtype: str | None = None,
) -> None:
    """Convert a ParaGridIO init file to XIOS format."""
    # Build Inputs
    dimension_override = {}
    if dg_comp is not None:
        dimension_override["dg_comp"] = dg_comp
    if dgstress_comp is not None:
        dimension_override["dgstress_comp"] = dgstress_comp

    xios_kwargs = {}
    if dtype is not None:
        xios_kwargs["dtype"] = dtype

    # Perform conversion
    paragrid = convert.ParaGridIOInitDataset(paragrid_file)

    xios_dims = paragrid.dimensions.clone_and_mutate(**dimension_override)

    xios_builder = convert.XIOSInitBuilder(xios_dims, xios_file, **xios_kwargs)

    rename_fields = {
        "x_dim": "longitude",
        "y_dim": "latitude",
    }
    for field in paragrid.fields.values():
        field_name = rename_fields.get(field.name, field.name)
        xios_builder.add_field(field, name=field_name)


@main.command("xios2paragrid")
@click.argument("xios_file", type=click.Path(exists=True, dir_okay=False))
@click.argument("paragrid_file", type=click.Path(dir_okay=False))
@click.option(
    "--grid",
    type=click.Choice(["cartesian", "spherical"]),
    default="cartesian",
    help="Grid type of the ParaGridIO output: cartesian names the 2D grid "
    "fields x_dim/y_dim, spherical keeps longitude/latitude.",
)
@click.option(
    "--dg-comp", type=click.IntRange(min=1), help="Override the DG component dimension."
)
@click.option(
    "--dgstress-comp",
    type=click.IntRange(min=1),
    help="Override the DG stress component dimension.",
)
@click.option("--dtype", help="Data type for ParaGridIO variables (for example, f8).")
def xios2paragrid(
    xios_file: str,
    paragrid_file: str,
    *,
    grid: str,
    dg_comp: int | None = None,
    dgstress_comp: int | None = None,
    dtype: str | None = None,
) -> None:
    """Convert an XIOS init file to ParaGridIO format."""
    # Build Inputs
    dimension_override = {}
    if dg_comp is not None:
        dimension_override["dg_comp"] = dg_comp
    if dgstress_comp is not None:
        dimension_override["dgstress_comp"] = dgstress_comp

    paragrid_kwargs = {}
    if dtype is not None:
        paragrid_kwargs["dtype"] = dtype

    # Perform conversion
    xios = convert.XIOSInitDataset(xios_file)

    paragrid_dims = xios.dimensions.clone_and_mutate(**dimension_override)

    paragrid_builder = convert.ParaGridIOInitBuilder(
        paragrid_dims, paragrid_file, **paragrid_kwargs
    )

    if grid == "cartesian":
        rename_fields = {
            "longitude": "x_dim",
            "latitude": "y_dim",
        }
    elif grid == "spherical":
        rename_fields = {}
    else:
        # This should not be reachable due to click.Choice in CLI
        # May be triggered due to errors in refactoring.
        msg = f"Unknown grid type: {grid}"
        raise ValueError(msg)

    for field in xios.fields.values():
        field_name = rename_fields.get(field.name, field.name)
        paragrid_builder.add_field(field, name=field_name)


if __name__ == "__main__":
    main()
