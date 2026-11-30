"""Contains conversion functions for specific variable types."""

import warnings
from dataclasses import dataclass, fields

import netCDF4

from . import variables


@dataclass(frozen=True, kw_only=True)
class NextsimDimensions:
    """
    All dimensions in the ParaGridIO format.

    The field names are intended to match the name of the dimensions in the
    NetCDF file.
    """

    x_dim: int
    y_dim: int
    y_vertex: int
    x_vertex: int
    y_cg: int
    x_cg: int
    dg_comp: int
    dgstress_comp: int
    ncoords: int

    def __post_init__(self) -> None:
        """Check the validity of the data."""
        for field in fields(self):
            match getattr(self, field.name):
                case int(v) if v >= 1:
                    # Positive integers are valid
                    continue
                case v:
                    msg = f"Dimension {field.name} must be a positive integer. Got {v}."
                    raise ValueError(msg)

        if self.ncoords != 2:
            msg = f"Dimension ncoords must be 2. Got {self.ncoords}."
            raise ValueError(msg)

        def check_field_differ_by_c(ref: str, larger: str, *, c: int) -> None:
            ref_val = getattr(self, ref)
            larger_val = getattr(self, larger)
            if ref_val != larger_val - c:
                msg = f"Dimension {larger} must be {ref} + 1. Got {larger_val} and {ref_val}."
                warnings.warn(msg, stacklevel=2)

        check_field_differ_by_c("x_dim", "x_vertex", c=1)
        check_field_differ_by_c("y_dim", "y_vertex", c=1)

        # I would have expected the cg dimensions to match the number of nodes
        # but in the init files I have seen they match vertex dimensions
        # I am not sure what is intended convention
        # TODO: Check and discuss this
        check_field_differ_by_c("x_dim", "x_cg", c=1)
        check_field_differ_by_c("y_dim", "y_cg", c=1)

    @classmethod
    def from_nc4_dataset(cls, nc4_dataset: netCDF4.Dataset) -> "NextsimDimensions":
        """Create a NextsimDimensions instance from a NetCDF4 dataset."""

        def extract_dim_value(dim_name: str) -> int:
            if dim_name not in nc4_dataset.dimensions:
                msg = f"Dimension {dim_name} not found in the NetCDF4 dataset."
                raise ValueError(msg)
            dim = nc4_dataset.dimensions[dim_name]
            if dim.isunlimited():
                msg = f"Dimension {dim_name} is unlimited. Expected a fixed size."
                raise ValueError(msg)
            return len(dim)

        dim_values = {
            field.name: extract_dim_value(field.name) for field in fields(cls)
        }
        return cls(**dim_values)


class ParaGridIOInitDataset:
    """Wrapper around a NetCDF4 datasaet for ParaGridIO init files.

    One can access variables but their lifetime is tied to the lifetime of this
    class. Be careful to avoid dangling references.
    """

    def __init__(self, path: str) -> None:
        self._dataset = netCDF4.Dataset(path, "r")

        self._dimensions = NextsimDimensions.from_nc4_dataset(self.dataset)

        self.fields = {}
        for var_name, var in self.dataset.variables.items():
            field_or_error = variables.try_convert_to_field(var)
            if isinstance(field_or_error, variables.ConversionError):
                warnings.warn(field_or_error.msg, stacklevel=1)
                continue
            self.fields[var_name] = field_or_error

    def __del__(self) -> None:
        """Close the open resources."""
        self.dataset.close()
