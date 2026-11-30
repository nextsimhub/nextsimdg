"""Contains conversion functions for specific variable types."""

import warnings
from dataclasses import dataclass, fields

import netCDF4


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

    def add_to_nc4_dataset(self, nc4_dataset: netCDF4.Dataset) -> None:
        """Add dimensions to a NetCDF4 dataset."""
        for field in fields(self):
            dim_name = field.name
            dim_size = getattr(self, dim_name)
            nc4_dataset.createDimension(dim_name, dim_size)

    def clone_and_mutate(self, **kwargs) -> "NextsimDimensions":
        """Create a new instance with some dimensions changed."""
        current_values = {
            field.name: getattr(self, field.name) for field in fields(self)
        }
        current_values.update(kwargs)
        return NextsimDimensions(**current_values)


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


class CoordinateVariable(Field):
    """NetCDF 'coordinate variable' type.

    In NetCDF User Guide 'coordinate variables' are special rank-1 variables
    that represent the coordinates of a dimension.

    They are identified by their name matching their dimension name.
    """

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
    elif len(dim_name_set) == 1 and var.name in dim_name_set:
        return CoordinateVariable(var)
    else:
        msg = (
            f"Variable '{var.name}' has unrecognized dimensions: {dim_name_set}."
            "Type of the field count not be determined."
        )
        return ConversionError(msg)


class ParaGridIOInitDataset:
    """Wrapper around a NetCDF4 datasaet for ParaGridIO init files.

    One can access variables but their lifetime is tied to the lifetime of this
    class. Be careful to avoid dangling references.
    """

    def __init__(self, path: str) -> None:
        self._dataset = netCDF4.Dataset(path, "r")

        self._dimensions = NextsimDimensions.from_nc4_dataset(self._dataset)

        self._fields = {}
        for var_name, var in self._dataset.variables.items():
            field_or_error = try_convert_to_field(var)
            if isinstance(field_or_error, ConversionError):
                warnings.warn(field_or_error.msg, stacklevel=1)
                continue
            self._fields[var_name] = field_or_error

    def __del__(self) -> None:
        """Close the open resources."""
        self._dataset.close()


class XIOSInitBuilder:
    """Builder for XIOS init files."""

    def __init__(self, dims: NextsimDimensions, path: str, *, dtype="f8") -> None:
        self._dataset = netCDF4.Dataset(path, "w")
        self._dtype = dtype
        self._dimensions = dims
        self._fields = {}

        self._dimensions.add_to_nc4_dataset(self._dataset)
        self._make_coordinate_variables()

    def _make_coordinate_variables(self) -> None:
        """Add necessary coordinate variables to the dataset.

        Does not fill them with values.
        """
        for dim_name in ["x_dim", "y_dim", "x_vertex", "y_vertex", "x_cg", "y_cg"]:
            var = self._dataset.createVariable(dim_name, self._dtype, (dim_name,))
            self._fields[dim_name] = CoordinateVariable(var)

    def __del__(self) -> None:
        """Close the open resources."""
        self._dataset.close()
