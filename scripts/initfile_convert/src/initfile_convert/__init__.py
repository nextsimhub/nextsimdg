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

    for field in paragrid.fields.values():
        RENAME_FIELDS = {
            "x_dim": "longitude",
            "y_dim": "latitude",
        }
        field_name = RENAME_FIELDS.get(field.name, field.name)
        xios_builder.add_field(field, name=field_name)


if __name__ == "__main__":
    main()
