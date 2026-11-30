"""Nextsim field wrappers.

Types that wrap around the netCDF4 variables representing different fields
present in the nextsim init files.
"""

from dataclasses import dataclass

import netCDF4


class Field:
    """Base class for all field types."""

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        self.nc4_var = nc4_var


class HField(Field):
    """Element constant (DG=0) field."""

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


class DGField(Field):
    """Discontinuous Galerkin field."""

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


class DGStress(Field):
    """Discontinuous Galerkin field representing stress."""

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


class CoordinateField(Field):
    """Field representing grid coordinates."""

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


@dataclass(frozen=True)
class ConversionError:
    """Error type for failed conversions."""

    msg: str


def try_convert_to_field(var: netCDF4.Variable) -> Field | ConversionError:
    """Try to convert a netCDF4 variable to a Field type.

    Parameters
    ----------
    var : netCDF4.Variable
        The variable to convert.

    Returns
    -------
    Field | ConversionError
        Returns a converted field wrapper if successful. Otherwise returns
        a ConversionError with a message describing the failure.
    """
    # Dimensions of variable are stored as tuple. However, we don't care
    # about the order to identify field type, so we need to make them position
    # independent. We can do this by converting the tuple to a set.
    dim_name_set = set(var.dimensions)

    if dim_name_set == {"x_dim", "y_dim"}:
        return HField(var)
    elif dim_name_set == {"x_dim", "y_dim", "dg_comp"}:
        return DGField(var)
    elif dim_name_set == {"x_dim", "y_dim", "dgstress_comp"}:
        return DGStress(var)
    elif dim_name_set == {"x_vertex", "y_vertex", "ncoords"}:
        return CoordinateField(var)
    else:
        msg = (
            f"Variable '{var.name}' has unrecognized dimensions: {dim_name_set}."
            "Type of the field count not be determined."
        )
        return ConversionError(msg)
