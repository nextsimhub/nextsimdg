"""Contains conversion functions for specific variable types."""

import warnings
from abc import ABC, abstractmethod
from dataclasses import dataclass, fields
from typing import ClassVar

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
        if invalid_keys := set(kwargs.keys()) - set(current_values.keys()):
            msg = f"Following override keys are not valid dimension names: {invalid_keys}."
            raise ValueError(msg)

        current_values.update(kwargs)
        return NextsimDimensions(**current_values)


class Field:
    """Base class for all field types."""

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        self.nc4_var = nc4_var

    @property
    def name(self) -> str:
        """Return the name of the field."""
        return self.nc4_var.name


class HField(Field):
    """Element constant (DG=0) field."""

    dims = ("y_dim", "x_dim")

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


class DGField(Field):
    """Discontinuous Galerkin field."""

    dims = ("y_dim", "x_dim", "dg_comp")

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


class DGStress(Field):
    """Discontinuous Galerkin field representing stress."""

    dims = ("y_dim", "x_dim", "dgstress_comp")

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


class CoordinateField(Field):
    """Field representing grid coordinates."""

    dims = ("y_vertex", "x_vertex", "ncoords")

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        super().__init__(nc4_var)


class CoordinateVariable:
    """NetCDF 'coordinate variable' type.

    In NetCDF User Guide 'coordinate variables' are special rank-1 variables
    that represent the coordinates of a dimension.

    They are identified by their name matching their dimension name.
    """

    def __init__(self, nc4_var: netCDF4.Variable) -> None:
        self.nc4_var = nc4_var

    @property
    def name(self) -> str:
        """Return the name of the coordinate variable."""
        return self.nc4_var.name


def _warn_about_dtype_conversion(dest: Field, src: Field) -> None:
    """Warn about a type conversion between fields."""
    if dest.nc4_var.dtype != src.nc4_var.dtype:
        msg = (
            f"Conversion on copy {src.name}({src.nc4_var.dtype}) -> "
            f"{dest.name}({dest.nc4_var.dtype})."
        )
        warnings.warn(msg, stacklevel=2)


def _copy_attr_without_fillvalue(
    dest: netCDF4.Variable,
    src: netCDF4.Variable,
    blacklist: set[str],
) -> None:
    """Copy attributes from one variable to another.

    Ignores 'missing_value' and '_FillValue' attributes since they need to be
    set on creation of the variable.

    Parameters
    ----------
    dest : netCDF4.Variable
        The destination variable to copy the attributes to.
    src : netCDF4.Variable
        The source variable to copy the attributes from.
    blacklist : set[str]
        Names of additional attributes to skip.
    """
    skipped_attrs = blacklist | {"missing_value", "_FillValue"}
    for attr_name in src.ncattrs():
        if attr_name not in skipped_attrs:
            setattr(dest, attr_name, getattr(src, attr_name))


def _homogeneous_field_copy(dest: Field, src: Field, blacklist: set[str]) -> None:
    """Copy a field without changing its type.

    Parameters
    ----------
    dest : Field
        The destination field to copy to.
    src : Field
        The source field to copy from.
    blacklist : set[str]
        Names of additional attributes to skip when copying.
    """
    if dest.nc4_var.shape != src.nc4_var.shape:
        msg = (
            f"Cannot copy fields with different shapes: "
            f"{dest.nc4_var.shape} and {src.nc4_var.shape}."
        )
        raise ValueError(msg)
    if dest.nc4_var.dimensions != src.nc4_var.dimensions:
        msg = (
            f"Cannot copy fields with different dimensions: "
            f"{dest.nc4_var.dimensions} and {src.nc4_var.dimensions}."
        )
        raise ValueError(msg)

    _warn_about_dtype_conversion(dest, src)
    _copy_attr_without_fillvalue(dest.nc4_var, src.nc4_var, blacklist)

    # Copy data
    dest.nc4_var[:] = src.nc4_var[:]


def _field_copy_dgfield_from_hfield(
    dest: DGField | DGStress, src: HField, blacklist: set[str]
) -> None:
    """Copy an HField to a DGField or DGStress.

    The XIOS expects the some fields to be given as DGFields on input even
    though nextsim with ParaGridIO takes them as HFields (element constants).

    To read input correctly we need to pad the higher components with zeros to
    project the fields correctly.

    Parameters
    ----------
    dest : DGField | DGStress
        The destination DG field to copy to.
    src : HField
        The source HField to copy from.
    blacklist : set[str]
        Names of additional attributes to skip when copying.
    """
    if dest.nc4_var.shape[:2] != src.nc4_var.shape:
        msg = (
            f"Cannot copy HField to DGField with different spatial shapes: "
            f"{dest.nc4_var.shape[:2]} and {src.nc4_var.shape}."
        )
        raise ValueError(msg)
    if dest.nc4_var.dimensions[:2] != src.nc4_var.dimensions:
        msg = (
            f"Cannot copy HField to DGField with different spatial dimensions: "
            f"{dest.nc4_var.dimensions[:2]} and {src.nc4_var.dimensions}."
        )
        raise ValueError(msg)

    _warn_about_dtype_conversion(dest, src)
    _copy_attr_without_fillvalue(dest.nc4_var, src.nc4_var, blacklist)

    # Copy data with 0 padding
    dest.nc4_var[:, :, 0] = src.nc4_var[:]
    dest.nc4_var[:, :, 1:] = 0.0  # Fill remaining components with zeros


def _field_copy_hfield_from_dgfield(
    dest: HField, src: DGField | DGStress, blacklist: set[str]
) -> None:
    """Copy a DGField or DGStress to an HField.

    Takes only the element-constant (first) component; higher components
    are dropped.

    Parameters
    ----------
    dest : HField
        The destination HField to copy to.
    src : DGField | DGStress
        The source DG field to copy from.
    blacklist : set[str]
        Names of additional attributes to skip when copying.
    """
    if dest.nc4_var.shape != src.nc4_var.shape[:2]:
        msg = (
            f"Cannot copy DG field to HField with different spatial shapes: "
            f"{dest.nc4_var.shape} and {src.nc4_var.shape[:2]}."
        )
        raise ValueError(msg)
    if dest.nc4_var.dimensions != src.nc4_var.dimensions[:2]:
        msg = (
            f"Cannot copy DG field to HField with different spatial dimensions: "
            f"{dest.nc4_var.dimensions} and {src.nc4_var.dimensions[:2]}."
        )
        raise ValueError(msg)

    _warn_about_dtype_conversion(dest, src)
    _copy_attr_without_fillvalue(dest.nc4_var, src.nc4_var, blacklist)

    # Copy the element-constant component
    dest.nc4_var[:] = src.nc4_var[:, :, 0]


def _heterogeneous_field_copy(dest: Field, src: Field, blacklist: set[str]) -> None:
    """Copy a field to another field of a different type.

    Parameters
    ----------
    dest : Field
        The destination field to copy to.
    src : Field
        The source field to copy from.
    blacklist : set[str]
        Names of additional attributes to skip when copying.
    """
    match (dest, src):
        case (DGField() | DGStress(), HField()):
            _field_copy_dgfield_from_hfield(dest, src, blacklist)
        case (HField(), DGField() | DGStress()):
            _field_copy_hfield_from_dgfield(dest, src, blacklist)
        case _:
            msg = f"Copying from {type(src).__name__} to {type(dest).__name__} is not supported."
            raise NotImplementedError(msg)


def copy_field(dest: Field, src: Field, *, blacklist: set[str] | None = None) -> None:
    """Copy one field to another.

    Parameters
    ----------
    dest : Field
        The destination field to copy to.
    src : Field
        The source field to copy from.
    blacklist : set[str] | None, optional
        Names of additional attributes to skip when copying, on top of the
        always-ignored 'missing_value' and '_FillValue' attributes.
        If None, only the fill-value attributes are skipped.
    """
    if blacklist is None:
        blacklist = set()
    if type(dest) is type(src):
        _homogeneous_field_copy(dest, src, blacklist)
    else:
        _heterogeneous_field_copy(dest, src, blacklist)


@dataclass(frozen=True)
class ConversionError:
    """Error type for failed conversions."""

    msg: str


def try_convert_to_field(
    var: netCDF4.Variable,
) -> Field | CoordinateVariable | ConversionError:
    """Try to convert a netCDF4 variable to a Field or CoordinateVariable type.

    Parameters
    ----------
    var : netCDF4.Variable
        The variable to convert.

    Returns
    -------
    Field | CoordinateVariable | ConversionError
        Returns a converted field wrapper if successful. Otherwise returns
        a ConversionError with a message describing the failure.
    """
    # Dimensions of variable are stored as tuple. However, we don't care
    # about the order to identify field type, so we need to make them position
    # independent. We can do this by converting the tuple to a set.
    dim_name_set = set(var.dimensions)

    if dim_name_set == set(HField.dims):
        return HField(var)
    elif dim_name_set == set(DGField.dims):
        return DGField(var)
    elif dim_name_set == set(DGStress.dims):
        return DGStress(var)
    elif dim_name_set == set(CoordinateField.dims):
        return CoordinateField(var)
    elif len(dim_name_set) == 1 and var.name in dim_name_set:
        return CoordinateVariable(var)
    else:
        msg = (
            f"Variable '{var.name}' has unrecognized dimensions: {dim_name_set}."
            "Type of the field count not be determined."
        )
        return ConversionError(msg)


class InitDataset:
    """Wrapper around a NetCDF4 dataset for nextsim init files.

    One can access variables but their lifetime is tied to the lifetime of this
    class. Be careful to avoid dangling references.
    """

    def __init__(self, path: str) -> None:
        self._dataset = netCDF4.Dataset(path, "r")

        self._dimensions = NextsimDimensions.from_nc4_dataset(self._dataset)

        self._fields: dict[str, Field] = {}
        self._coordinate_variables: dict[str, CoordinateVariable] = {}
        for var_name, var in self._dataset.variables.items():
            field_or_error = try_convert_to_field(var)
            match field_or_error:
                case ConversionError():
                    warnings.warn(field_or_error.msg, stacklevel=1)
                    continue
                case CoordinateVariable():
                    self._coordinate_variables[var_name] = field_or_error
                case Field():
                    self._fields[var_name] = field_or_error

    @property
    def dimensions(self) -> NextsimDimensions:
        """Return the dimensions of the dataset."""
        return self._dimensions

    @property
    def fields(self) -> dict[str, Field]:
        """Return the fields in the dataset."""
        return self._fields

    @property
    def coordinate_variables(self) -> dict[str, CoordinateVariable]:
        """Return the coordinate variables in the dataset."""
        return self._coordinate_variables

    def __del__(self) -> None:
        """Close the open resources."""
        self._dataset.close()


class ParaGridIOInitDataset(InitDataset):
    """Wrapper around a NetCDF4 dataset for ParaGridIO init files."""


class XIOSInitDataset(InitDataset):
    """Wrapper around a NetCDF4 dataset for XIOS init files."""


class InitBuilder(ABC):
    """Base builder for nextsim init files."""

    def __init__(self, dims: NextsimDimensions, path: str, *, dtype="f8") -> None:
        self._dataset = netCDF4.Dataset(path, "w")
        self._dtype = dtype
        self._dimensions = dims
        self._fields: dict[str, Field] = {}
        self._coordinate_variables: dict[str, CoordinateVariable] = {}

        self._dimensions.add_to_nc4_dataset(self._dataset)
        self._post_init_hook()

    @abstractmethod
    def _select_type_of_field(self, old_field: Field) -> type[Field]:
        """
        Select the type of field to create from the source field.

        Parameters
        ----------
        old_field : Field
            The field from the source dataset.

        Returns
        -------
        type[Field]
            The type of the field in the new dataset.
        """

    @abstractmethod
    def _post_init_hook(self) -> None:
        """Perform additional initialisation steps."""

    @property
    def fields(self) -> dict[str, Field]:
        """Return the fields in the dataset."""
        return self._fields

    @property
    def coordinate_variables(self) -> dict[str, CoordinateVariable]:
        """Return the coordinate variables in the dataset."""
        return self._coordinate_variables

    def _define_new_variable(self, name: str, field_type: type) -> Field:
        dim_names = field_type.dims
        var = self._dataset.createVariable(name, self._dtype, dim_names)
        self._fields[name] = field_type(var)
        return self._fields[name]

    def add_field(self, old_field: Field, name: str | None = None) -> None:
        """
        Add a field to the dataset.

        Parameters
        ----------
        old_field : Field
            The field to copy from.
        name : str | None, optional
            The name of the new field. If None, the name of the old field is used.
        """
        new_field_type = self._select_type_of_field(old_field)
        new_field_name = name if name is not None else old_field.name

        new_field = self._define_new_variable(new_field_name, new_field_type)

        # Do not copy XIOS specific attributes
        skip_attrs = {"online_operation", "coordinates"}

        copy_field(new_field, old_field, blacklist=skip_attrs)

    def __del__(self) -> None:
        """Close the open resources."""
        self._dataset.close()


class XIOSInitBuilder(InitBuilder):
    """Builder for XIOS init files."""

    # Specific names require specific type
    DEFINED_FIELD_TYPES: ClassVar[dict[str, type[Field]]] = {
        "hice": DGField,
        "cice": DGField,
        "hsnow": DGField,
        "u": HField,
        "v": HField,
        "mask": HField,
        "coords": CoordinateField,
    }

    def _select_type_of_field(self, old_field: Field) -> type[Field]:
        return self.DEFINED_FIELD_TYPES.get(old_field.name, type(old_field))

    def _post_init_hook(self) -> None:
        self._make_coordinate_variables()

    def _make_coordinate_variables(self) -> None:
        """Add necessary coordinate variables to the dataset.

        Does not fill them with values.
        """
        for dim_name in ["x_dim", "y_dim", "x_vertex", "y_vertex", "x_cg", "y_cg"]:
            var = self._dataset.createVariable(dim_name, self._dtype, (dim_name,))
            self._coordinate_variables[dim_name] = CoordinateVariable(var)


class ParaGridIOInitBuilder(InitBuilder):
    """Builder for ParaGridIO init files.

    ParaGridIO format stores all DG fields as HFields.
    """

    def _select_type_of_field(self, old_field: Field) -> type[Field]:
        if isinstance(old_field, (DGField, DGStress)):
            return HField
        return type(old_field)

    def _post_init_hook(self) -> None:
        pass
