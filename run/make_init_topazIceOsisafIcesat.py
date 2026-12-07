#! /usr/bin/env python3

import time
from pathlib import Path

import netCDF4
import numpy as np
from interpolators import topaz4_interpolate
from make_init_base import initMaker
from scipy import interpolate, ndimage
import os, pyproj
from datetime import date
import datetime as dt



# Returns the file name that holds the TOPAZ data for a given field at a given time
def topaz4_source_file_name(time_struct):
    return f"{topaz_path}/{time_struct.tm_year}/topaz_rean_{time_struct.tm_year}{time_struct.tm_mon:02}.nc"

def OpenerOsisafConc(start_date,region='nh'):

    name = f'OSISAF_Conc_{region}'
    name_mask = os.path.join(
            'OSISAF_ice_conc',
            'polstere',
            f'%Y_{region}_polstere',
            f'ice_conc_{region}_polstere-100_multi_%Y%m%d1200.nc')

    date = dt.datetime.strptime(start_date, "%Y-%m-%d")
    basename = date.strftime(name_mask)
    return basename
    
def OpenerOsisafType(start_date):
    """ opener for OSISAF ice type product """
    name = 'OSISAF_Type'
    name_mask = ('OSISAF_ice_type/%Y/%m/'
            'ice_type_nh_polstere-100_multi_%Y%m%d1200.nc')
    varname = 'IceType'

    date = dt.datetime.strptime(start_date, "%Y-%m-%d")
    basename = date.strftime(name_mask)

    return basename

def OpenerIcesatThick(start_date):
    """ opener for ICESat ice thickness product """

    name_mask = ('SIT_data/icesat_filled_10prods/icesat_icethk_%m%Y_filled.nc')

    # Find period based on month
    month_to_period = {2: 'FM', 3: 'MA', 4: 'MA', 10: 'ON', 11: 'ON'}

    data_time = time.strptime(start_date, "%Y-%m-%d")
    month = data_time.tm_mon
    year = data_time.tm_year
    period = month_to_period.get(month)

    if period is None:
        raise ValueError(f'No ICESat period defined for month {month}')

    basename = name_mask.replace('%m', period).replace('%Y', f'{year % 100:02d}')
    return basename

def find_file(obs_data_dir, basename):
    """Function to find the observational data file in the obs_data_dir directory."""
    f = os.path.join(obs_data_dir, basename)
    if os.path.exists(f):
        return f
    raise FileNotFoundError('File not found:\n%s' %basename)

def flood_land(source_data):
    
    ocean_mask = np.isfinite(source_data)
    if not ocean_mask.any():
        raise ValueError("source grid has no valid values")

    nearest_indices = ndimage.distance_transform_edt(
        ~ocean_mask,
        return_distances=False,
        return_indices=True,
    )
    data_flooded = source_data[tuple(nearest_indices)]

    # Preserve original valid ocean values exactly
    data_flooded[ocean_mask] = source_data[ocean_mask]

    return data_flooded


# Creates a 128 x 128 ParaGrid restart file filled with data from TOPAZ on 2010-01-01
if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(
        description="Generate an initial state file from TOPAZ4 data and a grid file"
    )
    parser.add_argument(
        "--start-date",
        dest="start_date",
        default="2010-01-01",
        help="Date of the start of the simulation (YYYY-MM-DD)",
    )
    parser.add_argument(
        "--grid-type",
        dest="grid_type",
        default="regular",
        help="The type of input grid to use ('regular' or 'NEMO').",
    )
    parser.add_argument(
        "--grid-file",
        dest="grid_file",
        default="25km_NH.nc",
        help="Path of the input grid file.",
    )
    parser.add_argument(
        "--mask-file",
        dest="mask_file",
        default="25km_NH.nc",
        help="Path of the input mask file.",
    )
    parser.add_argument(
        "--topaz-path",
        dest="topaz_path",
        default=".",
        help="Path containing the TOPAZ4 files.",
    )

    parser.add_argument(
        "--iceobs-path",
        dest="iceobs_path",
        default=".",
        help="Path containing ice observations ",
    )
    parser.add_argument(
        "--boundary",
        dest="boundary",
        default="open",
        help='One of "open" (default), "closed", or "double".',
    )
    parser.add_argument(
        "--out-suffix",
        dest="out_suffix",
        default="",
        help='Added to the name of the output file before the ending"',
    )

    args = parser.parse_args()
    grid_file = args.grid_file
    topaz_path = args.topaz_path
    obs_data_dir = args.iceobs_path
    boundary = args.boundary
    out_suffix = args.out_suffix

    grid_name = Path(grid_file).stem
    out_name = f"init_{grid_name}{out_suffix}.nc"

    init_base = initMaker(out_name)

    if args.grid_type == "regular":
        init_base.make_geographic_grid(
            grid_file, "p", plon_name="plon", plat_name="plat"
        )
        mask = netCDF4.Dataset(grid_file, "r")
        init_base.mask[:, :] = mask["mask"][:, :]
    elif args.grid_type == "ibcao":
        init_base.make_geographic_grid(
            grid_file,
            "p",
            plon_name="lon",
            plat_name="lat",
            qlon_name="lon_corner",
            qlat_name="lat_corner",
        )
        mask = netCDF4.Dataset(grid_file, "r")
        init_base.mask[:, :] = mask["ocean_mask"][:, :]
    elif args.grid_type == "NEMO":
        init_base.make_geographic_grid(
            grid_file,
            "ur",
            plon_name="glamt",
            plat_name="gphit",
            qlon_name="glamf",
            qlat_name="gphif",
        )

        bathy_meter = netCDF4.Dataset(f"{args.mask_file}", "r")
        init_base.mask[:, :] = bathy_meter["Bathymetry"][:, :] > 0.0
    else:
        msg = f"Grid type {args.grid_type} not supported."
        raise ValueError(msg)

    if args.boundary in ["closed"]:
        init_base.mask[:, 0] = 0.0
        init_base.mask[:, -1] = 0.0
        init_base.mask[0, :] = 0.0
        init_base.mask[-1, :] = 0.0
    elif args.boundary in ["double"]:
        init_base.mask[:, 0] = 0.0
        init_base.mask[:, -1] = 0.0
        init_base.mask[0, :] = 0.0
        init_base.mask[-1, :] = 0.0
        init_base.mask[:, 1] = 0.0
        init_base.mask[:, -2] = 0.0
        init_base.mask[1, :] = 0.0
        init_base.mask[-2, :] = 0.0

    land_ratio = np.count_nonzero(init_base.mask[:, :]) / init_base.mask[:, :].size
    print(f"ratio of sea (active) cells to total: {land_ratio}")

    # Access the TOPAZ data for initial conditions
    data_time = time.strptime(args.start_date, "%Y-%m-%d")
    source_file_name = topaz4_source_file_name(data_time)
    source_file = netCDF4.Dataset(source_file_name, "r")
    proj_string = source_file["stereographic"].proj4
    source_x = source_file["x"][:]
    source_y = source_file["y"][:]

    element_lon = init_base.get_element_longitude()
    element_lat = init_base.get_element_latitude()

    target_mask = init_base.mask[:,:]

    # SSS
    init_base.sss[:, :] = topaz4_interpolate(
        element_lon,
        element_lat,
        source_file["so"][data_time.tm_mday, :, :].squeeze(),
        source_x,
        source_y,
        proj_string,
    )

    # SST
    init_base.sst[:, :] = topaz4_interpolate(
        element_lon,
        element_lat,
        source_file["thetao"][data_time.tm_mday, :, :].squeeze(),
        source_x,
        source_y,
        proj_string,
    )

    # load topaz sea ice data
    topaz_conc = source_file['siconc'][data_time.tm_mday, :, :].squeeze() 
    topaz_thick = source_file['sithick'][data_time.tm_mday, :, :].squeeze()  
    topaz_snthick = source_file['sisnthick'][data_time.tm_mday, :, :].squeeze() 

    interpolated_topaz_conc = topaz4_interpolate(
        element_lon,
        element_lat,
        topaz_conc,
        source_x,
        source_y,
        proj_string,
    )

    interpolated_topaz_thick = topaz4_interpolate(
        element_lon,
        element_lat,
        topaz_thick,
        source_x,
        source_y,
        proj_string,
    )

    interpolated_topaz_snthick = topaz4_interpolate(
        element_lon,
        element_lat,
        topaz_snthick,
        source_x,
        source_y,
        proj_string,
    )

    ################ // TOPAZ

################
    ## Load OSISAF Ice Concentration data
    basename = OpenerOsisafConc(args.start_date)
    f = find_file(obs_data_dir, basename)

    source_file = netCDF4.Dataset(f)
    source_data = source_file['ice_conc'][0, :, :].squeeze()  * 0.01 # convert to fraction
    source_xdim = source_file["xc"][:]*1000
    source_ydim = source_file["yc"][:]*1000
    source_proj = source_file.variables['Polar_Stereographic_Grid'].proj4_string

    tmp_data = source_data.filled(np.nan)

    # fill polehole with ones
    tmp_data[550:630, 330:430] = np.where(
        np.isnan(tmp_data[550:630, 330:430]),
        1,
        tmp_data[550:630, 330:430]
    )
    # Flood land 
    tmp_data_flood = flood_land(tmp_data)

    # Interpolate the OSISAF data to the model grid
    interpolated_osisaf_conc = topaz4_interpolate(
                        element_lon,
                        element_lat,
                        tmp_data_flood,
                        source_xdim,
                        source_ydim,
                        source_proj,
                    )
    ################ // OSISAF_conc

################
    ## OSISAF ice type
    basename = OpenerOsisafType(args.start_date)
    f = find_file(obs_data_dir, basename)
    source_file = netCDF4.Dataset(f)
    source_data = source_file['ice_type'][0, :, :].squeeze()
    source_xdim = source_file["xc"][:]*1000 # convert to meters
    source_ydim = source_file["yc"][:]*1000
    source_proj = source_file.variables['Polar_Stereographic_Grid'].proj4_string

    source_data = source_data.astype(float) # convert from int to float to allow NaN values
    tmp_data = source_data.filled(np.nan)

    # fill polehole with MYI
    tmp_data[550:630, 330:430] = np.where(
        np.isnan(tmp_data[550:630, 330:430]),
        3,
        tmp_data[550:630, 330:430]
    )

    # Flood land 
    tmp_data_flood = flood_land(tmp_data)

    # interpolate 
    P = pyproj.Proj(source_proj)
    target_x, target_y = P(element_lon, element_lat)
    interp = interpolate.RegularGridInterpolator((source_xdim, source_ydim), tmp_data_flood.T, 
                                                    method='nearest', 
                                                    bounds_error=False, 
                                                    fill_value=np.nan,
                                                    )

    interpolated_osisaf_type = interp((target_x, target_y))
    ################ // OSISAF_type

################
    ## Load ICESat thickness data
    basename = OpenerIcesatThick(args.start_date)
    f = os.path.join(obs_data_dir, basename)
    source_file = netCDF4.Dataset(f, 'r')
    source_data = source_file['Th'][:, :] *0.01 # convert to meters
    source_x = source_file["x"][:,:]*1000 # convert to meters
    source_y = source_file["y"][:,:]*1000
    source_proj = "+proj=stere +lat_0=90 +lat_ts=70 +lon_0=-45 +x_0=0 +y_0=0 +a=6378273 +b=6356889.449 +units=m +no_defs"
    source_x1d = source_x[0,:]
    source_y1d = source_y[:,0]
    _FillValue = -9999999999.99

    source_data[source_data == _FillValue] = np.nan

    # interpolate to sim grid
    P = pyproj.Proj(source_proj)
    target_x, target_y = P(element_lon, element_lat)
    interp = interpolate.RegularGridInterpolator((source_x1d, source_y1d), source_data.T, 
                                                    method='nearest', 
                                                    bounds_error=False, 
                                                    fill_value=np.nan,
                                                    )

    interpolated_icesat_thick = interp((target_x, target_y))

    # fill the valid ocean points with FillValue instead of nans
    valid = (target_mask==1)
    interpolated_icesat_thick = np.where(
        np.isnan(interpolated_icesat_thick),
        _FillValue,
        interpolated_icesat_thick
    )
    ################ // Icesat_thick

################
    ## Build TopazIceOsisafIcesat initila conditions
    # now combine TOPAZ, OSISAF and ICESat data to produce a consistent ice concentration and thickness field

    # initialize output variables
    ny, nx = target_mask.shape
    M_conc = np.empty((ny, nx))
    M_thick = np.empty((ny, nx))
    M_snow_thick = np.empty((ny, nx))

    # TOPAZ may contain tiny values instead of zero.
    M_conc = np.minimum(interpolated_topaz_conc, 1.0) # cap concentration at 1.0
    M_conc = np.where(M_conc > 1e-14, M_conc, 0.0) 

    hi = np.where(interpolated_topaz_thick > 1e-14, interpolated_topaz_thick, 0.0) # topaz ice thickness
    hs = np.where(interpolated_topaz_snthick > 1e-14, interpolated_topaz_snthick, 0.0) # topaz snow thickness

    # use OSISAF only where TOPAZ says there is ice
    M_conc = np.where(M_conc>0,interpolated_osisaf_conc, M_conc)

    ### TODO - add ridge ratio ###
    # ratio_fyi = 0.3
    # ratio_myi = 0.9
    # ratio_mixed = 0.5 * (ratio_fyi + ratio_myi)

    thick_FYI = hi
    thick_MYI = np.maximum(interpolated_icesat_thick, hi)  # NB icesat outputs absolute thickness. Use the ICESat thickness where it is larger
    thick_Mixed = 0.5*(thick_FYI + thick_MYI)

    ice_mask = (hi > 0.0) & (M_conc > 0.2)
    mask1 = ice_mask & (interpolated_osisaf_type < 1.5)                      # no ice in OSISAF
    mask2 = ice_mask & (interpolated_osisaf_type >= 1.5) & (interpolated_osisaf_type < 2.5)  # FYI
    mask3 = ice_mask & (interpolated_osisaf_type >= 2.5) & (interpolated_osisaf_type < 3.5)  # MYI
    mask4 = ice_mask & (interpolated_osisaf_type >= 3.5) & (interpolated_osisaf_type < 4.5)  # mixed
    #mask5 = ice_mask & (interpolated_osisaf_type >= 4.5)  # unexpected type

    #M_ridge_ratio[mask1] = 0.0
    hi = np.where(mask1, thick_FYI, hi)
    #M_ridge_ratio[mask2] = ratio_FYI
    hi = np.where(mask2, thick_FYI, hi)
    #M_ridge_ratio[mask3] = ratio_MYI
    hi = np.where(mask3, thick_MYI, hi)
    #M_ridge_ratio[mask4] = ratio_Mixed
    hi = np.where(mask4, thick_Mixed, hi)
    #M_ridge_ratio[mask5] = ratio_Mixed
    #hi[mask5] = thick_Mixed

    # Cells with no meaningful ice
    hmin=0.01
    mask_zero = (M_conc < 0.01) | (hi < hmin)

    #if either conc or hi equal ~zero, we set the others to zero as well
    M_thick = np.where(mask_zero, 0.0, hi * M_conc)
    M_snow_thick = np.where(mask_zero, 0.0, hs * M_conc)
    M_conc = np.where(mask_zero, 0.0, M_conc)
    #M_ridge_ratio = np.where(mask_zero, 0.0, M_ridge_ratio * M_conc)

    # convert from absolute to effective thickness
    M_thick = hi * M_conc
    M_snow_thick = hs * M_conc
    #M_ridge_ratio = M_ridge_ratio * M_conc
    
    ################ // 

    ## Build init_base
    # Ice concentration and thickness
    init_base.cice[:, :] = M_conc
    init_base.hice[:, :] = M_thick

    # Snow thickness
    init_base.hsnow[:, :] = M_snow_thick

    init_base.mask[:, :] *= ~np.isnan(init_base.sst[:, :])
