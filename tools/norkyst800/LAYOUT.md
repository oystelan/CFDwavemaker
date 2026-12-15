# NorKyst-800m on thredds.met.no, layout as found on 2026-10-24

This file records what the live server actually serves, so the C++ reader in
CFDwavemaker (`[current data]`, work package A) can be written against facts
rather than against the assumptions in `docs/current_forcing_plan.md`
section 3. Section 7 at the end lists every difference from those
assumptions. Everything below was obtained with `curl` on the catalogue XML,
`ncdump -h` over OPeNDAP and small netCDF4 reads of one file.

## 1. Catalogue findings

### 1.1 The v2 hourly archive (the product the plan refers to)

| item | value |
|---|---|
| catalogue (html) | `https://thredds.met.no/thredds/catalog/fou-hi/norkyst800m-1h/catalog.html` |
| catalogue (xml, 1 MB, 3003 entries) | `https://thredds.met.no/thredds/catalog/fou-hi/norkyst800m-1h/catalog.xml` |
| dataset scan name | `met.no ROMS Norkyst800m ZDepths hourly files` (ID `norkyst800m_1h_files`) |
| file naming | `NorKyst-800m_ZDEPTHS_his.an.YYYYMMDD00.nc` (one file per day, 24 hourly slices 00..23 UTC) |
| forecast file | `NorKyst-800m_ZDEPTHS_his.fc.YYYYMMDD00.nc`, only for the last day (2025-10-05) |
| OPeNDAP base | `https://thredds.met.no/thredds/dodsC/fou-hi/norkyst800m-1h/<file>` |
| HTTP download base | `https://thredds.met.no/thredds/fileServer/fou-hi/norkyst800m-1h/<file>` |
| services | OpenDAP, HTTPServer, WMS, WCS. **No NcML aggregation, no FMRC, no "best estimate" dataset.** |
| file size | 5.3 GB per daily file (whole files are not practical, subset via OPeNDAP) |
| first file | `NorKyst-800m_ZDEPTHS_his.an.2017022000.nc` (2017-02-20) |
| last file | `NorKyst-800m_ZDEPTHS_his.an.2025100500.nc` (2025-10-05). The v2 archive stops there. |
| files | 3001 daily analysis files over 3150 days, 149 days missing in 37 gaps |
| largest gaps | 2017-06-04 to 2017-08-14 (70 days), 2017-08-26 to 2017-09-13 (17), 2018-06-25 to 2018-07-17 (21). All other gaps are 1 or 2 days. |
| files per year | 2017 217, 2018 334, 2019 364, 2020 365, 2021 365, 2022 362, 2023 363, 2024 361, 2025 271 |

The global attribute `time_coverage_start` in every file says
`2017-02-28T00:00:00Z`. That is stale metadata. The catalogue starts on
2017-02-20.

A sibling catalogue `fou-hi/norkyst800m/catalog.html` holds daily means
(`NorKyst-800m_ZDEPTHS_avg.an.YYYYMMDD00.nc`, about 160 MB each, from
2017-02-28). Not useful for tidal forcing.

### 1.2 ZDEPTHS versus native s-level products

Only ZDEPTHS (fixed depth level) products are published for NorKyst in
`fou-hi`. No native s-level history files were found for either v2 or v3.
The ZDEPTHS files still carry the dimensions `s_rho` (35) and `s_w` (36)
and the variables `Cs_r`, `Cs_w`, `hc` as leftovers of the ROMS
post-processing, but **no data variable uses them**. All 4D fields are on
`(time, depth, Y, X)`.

### 1.3 NorKyst v3 (2024 onwards)

The "Ocean and Ice" folder (`fou-hi/fou-hi.xml`) contains
`met.no ROMS NorKyst v3 coastal ocean forecasting system (2024-)` at
`https://thredds.met.no/thredds/catalog/fou-hi/norkystv3.xml` with

| item | value |
|---|---|
| per-file scan | `fou-hi/norkystv3_his_files/YYYY/MM/DD/catalog.xml` |
| file naming (800 m) | `norkyst800_his_zdepth_YYYYMMDDT00Z_m00_AN.nc` (4.2 to 4.7 GB) |
| other members | `norkyst800_..._m60_AN.nc`, `_m70_`, `_m71_` and 160 m nests `norkyst160_his_zdepth_..._m70_AN.nc` (Sulafjord), `_m71_` (Oslofjord) |
| first file | 2024-01-01 (`2023/` exists as a folder but has no months) |
| last file | today (2026-10-24), the forecast extends 5 days further |
| **aggregation (exists)** | `https://thredds.met.no/thredds/dodsC/fou-hi/norkystv3_800m_m00_be` ("ROMS Norkyst800m ZDepths Hourly Aggregation Best Estimates, reference member 00") |
| 160 m aggregations | `fou-hi/norkystv3_160m_m70_be` (Sulafjord), `fou-hi/norkystv3_160m_m71_be` (Oslofjord) |
| aggregate time axis | 24647 hourly steps, 2024-01-01T00 to 2026-10-29T00 on 2026-10-24 |

The v3 800 m product differs from v2 in the following points. Variable
names, dimension order and time units are the same.

* grid 2747 x 1148 cells (v2 2602 x 902), still 800 m polar stereographic
  but with `false_easting 3369600`, `false_northing 1844800` (v2 3192800 /
  1784000). The same `proj4` form is given.
* 15 depth levels `0 1 2 3 5 7 10 15 25 50 65 75 100 200 300` m (v2 has 16
  levels down to 3000 m).
* `u_eastward`, `v_northward` are **packed shorts** (`scale_factor 0.001`,
  `add_offset 0`, `_FillValue -32767s`, attribute `minmax = "-2 2"`), not
  floats. `zeta` is packed the same way in both products.
* `X`, `Y` are `int` (v2 `double`).
* land `h` is 10 m (v2 5 m).
* winds are `Uwind_eastward` / `Vwind_northward`, the grid-aligned `u`, `v`,
  `ubar`, `vbar`, `angle`, `Cs_*`, `hc` are gone.
* `forecast_reference_time` is in seconds (v2 in days).
* `Conventions = "CF-1.8, ACDD-1.3"`, `cell_methods = "ocean_time: point"`
  on the time dependent fields.

`fetch_norkyst800.py --product zdepths-v3` reads the aggregate in one
request and writes the same output layout (with the shorts kept as shorts).
For dates between 2024-01-01 and 2025-10-05 both products exist. After
2025-10-05 only v3 exists, before 2024-01-01 only v2.

## 2. Full header of one v2 file

`ncdump -h https://thredds.met.no/thredds/dodsC/fou-hi/norkyst800m-1h/NorKyst-800m_ZDEPTHS_his.an.2025100400.nc`

```
netcdf NorKyst-800m_ZDEPTHS_his.an.2025100400 {
dimensions:
	time = UNLIMITED ; // (24 currently)
	X = 2602 ;
	Y = 902 ;
	depth = 16 ;
	s_rho = 35 ;
	s_w = 36 ;
variables:
	double Cs_r(s_rho) ;
		Cs_r:long_name = "S-coordinate stretching curves at RHO-points" ;
		Cs_r:valid_min = -1. ;
		Cs_r:valid_max = 0. ;
		Cs_r:field = "Cs_r, scalar" ;
		Cs_r:_ChunkSizes = 35 ;
	double Cs_w(s_w) ;
		Cs_w:long_name = "S-coordinate stretching curves at W-points" ;
		Cs_w:valid_min = -1. ;
		Cs_w:valid_max = 0. ;
		Cs_w:field = "Cs_w, scalar" ;
		Cs_w:_ChunkSizes = 36 ;
	double X(X) ;
		X:units = "m" ;
		X:axis = "X" ;
		X:standard_name = "projection_x_coordinate" ;
		X:_ChunkSizes = 2602 ;
	double Y(Y) ;
		Y:units = "m" ;
		Y:axis = "Y" ;
		Y:standard_name = "projection_y_coordinate" ;
		Y:_ChunkSizes = 902 ;
	double depth(depth) ;
		depth:units = "m" ;
		depth:positive = "down" ;
		depth:axis = "Z" ;
		depth:standard_name = "depth" ;
		depth:_ChunkSizes = 16 ;
	double forecast_reference_time ;
		forecast_reference_time:standard_name = "forecast_reference_time" ;
		forecast_reference_time:units = "days since 1970-01-01 00:00:00 +00:00" ;
	double hc ;
		hc:long_name = "S-coordinate parameter, critical depth" ;
		hc:units = "meter" ;
	int projection_stere ;
		projection_stere:grid_mapping_name = "polar_stereographic" ;
		projection_stere:straight_vertical_longitude_from_pole = 70. ;
		projection_stere:latitude_of_projection_origin = 90. ;
		projection_stere:standard_parallel = 60. ;
		projection_stere:false_easting = 3192800. ;
		projection_stere:false_northing = 1784000. ;
		projection_stere:semi_major_axis = 6378137. ;
		projection_stere:semi_minor_axis = 6356752.3142 ;
		projection_stere:proj4 = "+proj=stere +lat_0=90 +lat_ts=60 +lon_0=70 +x_0=3192800 +y_0=1784000 +a=6378137 +b=6356752.3142 +units=m +no_defs +type=crs" ;
	double time(time) ;
		time:long_name = "time since initialization" ;
		time:units = "seconds since 1970-01-01 00:00:00" ;
		time:calendar = "gregorian" ;
		time:field = "time, scalar, series" ;
		time:axis = "T" ;
		time:standard_name = "time" ;
		time:_ChunkSizes = 1 ;
	short AKs(time, depth, Y, X) ;
		AKs:units = "meter2 second-1" ;
		AKs:time = "ocean_time" ;
		AKs:grid = "grid" ;
		AKs:location = "face" ;
		AKs:field = "AKs, scalar, series" ;
		AKs:grid_mapping = "projection_stere" ;
		AKs:_FillValue = -32767s ;
		AKs:add_offset = 0.f ;
		AKs:scale_factor = 0.0001f ;
		AKs:long_name = "Salinity vertical diffusion coefficient" ;
		AKs:standard_name = "ocean_vertical_salt_diffusivity" ;
		AKs:coordinates = "lon lat" ;
		AKs:_ChunkSizes = 1, 1, 17, 2602 ;
	float Uwind(time, Y, X) ;
		Uwind:long_name = "surface u-wind component" ;
		Uwind:units = "meter second-1" ;
		Uwind:time = "ocean_time" ;
		Uwind:grid = "grid" ;
		Uwind:location = "face" ;
		Uwind:field = "u-wind, scalar, series" ;
		Uwind:_FillValue = 1.e+37f ;
		Uwind:standard_name = "x_wind" ;
		Uwind:coordinates = "lon lat" ;
		Uwind:grid_mapping = "projection_stere" ;
		Uwind:_ChunkSizes = 1, 17, 2602 ;
	float Vwind(time, Y, X) ;
		Vwind:long_name = "surface v-wind component" ;
		Vwind:units = "meter second-1" ;
		Vwind:time = "ocean_time" ;
		Vwind:grid = "grid" ;
		Vwind:location = "face" ;
		Vwind:field = "v-wind, scalar, series" ;
		Vwind:_FillValue = 1.e+37f ;
		Vwind:standard_name = "y_wind" ;
		Vwind:coordinates = "lon lat" ;
		Vwind:grid_mapping = "projection_stere" ;
		Vwind:_ChunkSizes = 1, 17, 2602 ;
	double angle(Y, X) ;
		angle:long_name = "angle between XI-axis and EAST" ;
		angle:units = "radians" ;
		angle:grid = "grid" ;
		angle:location = "face" ;
		angle:field = "angle, scalar" ;
		angle:coordinates = "lon lat" ;
		angle:grid_mapping = "projection_stere" ;
		angle:_ChunkSizes = 17, 2602 ;
	double h(Y, X) ;
		h:units = "meter" ;
		h:grid = "grid" ;
		h:location = "face" ;
		h:field = "bath, scalar" ;
		h:coordinates = "lon lat" ;
		h:grid_mapping = "projection_stere" ;
		h:long_name = "sea_floor_depth_below_sea_level" ;
		h:standard_name = "sea_floor_depth_below_sea_level" ;
		h:_ChunkSizes = 17, 2602 ;
	double lat(Y, X) ;
		lat:units = "degree_north" ;
		lat:long_name = "latitude" ;
		lat:standard_name = "latitude" ;
		lat:_ChunkSizes = 17, 2602 ;
	double lon(Y, X) ;
		lon:units = "degree_east" ;
		lon:long_name = "longitude" ;
		lon:standard_name = "longitude" ;
		lon:_ChunkSizes = 17, 2602 ;
	short salinity(time, depth, Y, X) ;
		salinity:long_name = "salinity" ;
		salinity:time = "ocean_time" ;
		salinity:grid = "grid" ;
		salinity:location = "face" ;
		salinity:field = "salinity, scalar, series" ;
		salinity:grid_mapping = "projection_stere" ;
		salinity:_FillValue = -32767s ;
		salinity:add_offset = 30.f ;
		salinity:scale_factor = 0.001f ;
		salinity:standard_name = "sea_water_salinity" ;
		salinity:coordinates = "lon lat" ;
		salinity:units = "1e-3" ;
		salinity:_ChunkSizes = 1, 1, 17, 2602 ;
	short temperature(time, depth, Y, X) ;
		temperature:units = "Celsius" ;
		temperature:time = "ocean_time" ;
		temperature:grid = "grid" ;
		temperature:location = "face" ;
		temperature:field = "temperature, scalar, series" ;
		temperature:grid_mapping = "projection_stere" ;
		temperature:_FillValue = -32767s ;
		temperature:add_offset = 0.f ;
		temperature:scale_factor = 0.01f ;
		temperature:long_name = "Sea water potential temperature" ;
		temperature:standard_name = "sea_water_potential_temperature" ;
		temperature:coordinates = "lon lat" ;
		temperature:_ChunkSizes = 1, 1, 17, 2602 ;
	float tke(time, depth, Y, X) ;
		tke:long_name = "turbulent kinetic energy" ;
		tke:units = "meter2 second-2" ;
		tke:time = "ocean_time" ;
		tke:grid = "grid" ;
		tke:location = "face" ;
		tke:field = "tke, scalar, series" ;
		tke:grid_mapping = "projection_stere" ;
		tke:coordinates = "lon lat" ;
		tke:_ChunkSizes = 1, 1, 17, 2602 ;
	short u(time, depth, Y, X) ;
		u:units = "meter second-1" ;
		u:time = "ocean_time" ;
		u:grid = "grid" ;
		u:location = "edge1" ;
		u:field = "u-velocity, scalar, series" ;
		u:grid_mapping = "projection_stere" ;
		u:_FillValue = -32767s ;
		u:add_offset = 0.f ;
		u:scale_factor = 0.001f ;
		u:long_name = "Sea water x velocity" ;
		u:standard_name = "x_sea_water_velocity" ;
		u:coordinates = "lon lat" ;
		u:_ChunkSizes = 1, 1, 17, 2602 ;
	float u_eastward(time, depth, Y, X) ;
		u_eastward:long_name = "eastward momentum component at RHO-points" ;
		u_eastward:units = "meter second-1" ;
		u_eastward:time = "ocean_time" ;
		u_eastward:standard_name = "eastward_sea_water_velocity" ;
		u_eastward:grid = "grid" ;
		u_eastward:location = "face" ;
		u_eastward:field = "u_eastward, scalar, series" ;
		u_eastward:_FillValue = 1.e+37f ;
		u_eastward:grid_mapping = "projection_stere" ;
		u_eastward:coordinates = "lon lat" ;
		u_eastward:_ChunkSizes = 1, 1, 17, 2602 ;
	float ubar(time, Y, X) ;
		ubar:long_name = "vertically integrated u-momentum component" ;
		ubar:units = "meter second-1" ;
		ubar:time = "ocean_time" ;
		ubar:grid = "grid" ;
		ubar:location = "edge1" ;
		ubar:field = "ubar-velocity, scalar, series" ;
		ubar:_FillValue = 1.e+37f ;
		ubar:coordinates = "lon lat" ;
		ubar:grid_mapping = "projection_stere" ;
		ubar:_ChunkSizes = 1, 17, 2602 ;
	short v(time, depth, Y, X) ;
		v:units = "meter second-1" ;
		v:time = "ocean_time" ;
		v:grid = "grid" ;
		v:location = "edge2" ;
		v:field = "v-velocity, scalar, series" ;
		v:grid_mapping = "projection_stere" ;
		v:_FillValue = -32767s ;
		v:add_offset = 0.f ;
		v:scale_factor = 0.001f ;
		v:long_name = "Sea water y velocity" ;
		v:standard_name = "y_sea_water_velocity" ;
		v:coordinates = "lon lat" ;
		v:_ChunkSizes = 1, 1, 17, 2602 ;
	float v_northward(time, depth, Y, X) ;
		v_northward:long_name = "northward momentum component at RHO-points" ;
		v_northward:units = "meter second-1" ;
		v_northward:time = "ocean_time" ;
		v_northward:standard_name = "northward_sea_water_velocity" ;
		v_northward:grid = "grid" ;
		v_northward:location = "face" ;
		v_northward:field = "v_northward, scalar, series" ;
		v_northward:_FillValue = 1.e+37f ;
		v_northward:grid_mapping = "projection_stere" ;
		v_northward:coordinates = "lon lat" ;
		v_northward:_ChunkSizes = 1, 1, 17, 2602 ;
	float vbar(time, Y, X) ;
		vbar:long_name = "vertically integrated v-momentum component" ;
		vbar:units = "meter second-1" ;
		vbar:time = "ocean_time" ;
		vbar:grid = "grid" ;
		vbar:location = "edge2" ;
		vbar:field = "vbar-velocity, scalar, series" ;
		vbar:_FillValue = 1.e+37f ;
		vbar:coordinates = "lon lat" ;
		vbar:grid_mapping = "projection_stere" ;
		vbar:_ChunkSizes = 1, 17, 2602 ;
	float w(time, depth, Y, X) ;
		w:long_name = "vertical momentum component" ;
		w:units = "meter second-1" ;
		w:time = "ocean_time" ;
		w:standard_name = "upward_sea_water_velocity" ;
		w:grid = "grid" ;
		w:location = "face" ;
		w:field = "w-velocity, scalar, series" ;
		w:_FillValue = 1.e+37f ;
		w:grid_mapping = "projection_stere" ;
		w:coordinates = "lon lat" ;
		w:_ChunkSizes = 1, 1, 17, 2602 ;
	short zeta(time, Y, X) ;
		zeta:units = "meter" ;
		zeta:time = "ocean_time" ;
		zeta:grid = "grid" ;
		zeta:location = "face" ;
		zeta:field = "free-surface, scalar, series" ;
		zeta:coordinates = "lon lat" ;
		zeta:grid_mapping = "projection_stere" ;
		zeta:_FillValue = -32767s ;
		zeta:add_offset = 0.f ;
		zeta:scale_factor = 0.001f ;
		zeta:long_name = "Sea surface height above geoid" ;
		zeta:standard_name = "sea_surface_elevation" ;
		zeta:_ChunkSizes = 1, 17, 2602 ;

// global attributes:
		:file = "/home/metno_op/run/norkyst-800m_2017/ocean_his.nc" ;
		:type = "ROMS/TOMS history file" ;
		:var_info = "/home/metno_op/sea/ROMS/metroms_apps/norkyst-800m_2017/include/varinfo.dat" ;
		:rst_file = "/home/metno_op/run/norkyst-800m_2017/ocean_rst.nc" ;
		:his_file = "/home/metno_op/run/norkyst-800m_2017/ocean_his.nc" ;
		:avg_file = "/home/metno_op/run/norkyst-800m_2017/ocean_avg.nc" ;
		:grd_file = "/home/metno_op/sea/ROMS/metroms_apps/norkyst-800m_2017/grid/NK800_grd.nc" ;
		:ini_file = "/home/metno_op/run/norkyst-800m_2017/ocean_ini.nc" ;
		:frc_file_01 = "/home/metno_op/run/norkyst-800m_2017/tide.nc" ;
		:frc_file_02 = "/home/metno_op/run/norkyst-800m_2017/ocean_force.nc" ;
		:bry_file = "/home/metno_op/run/norkyst-800m_2017/norkyst_bry.nc" ;
		:clm_file = "/home/metno_op/run/norkyst-800m_2017/norkyst_clm.nc" ;
		:nud_file = "/home/metno_op/sea/ROMS/metroms_apps/norkyst-800m_2017/grid/n800_nud.nc" ;
		:NLM_LBC = "\n",
			"EDGE:  WEST   SOUTH  EAST   NORTH  \n",
			"zeta:  Che    Che    Che    Che    \n",
			"ubar:  Shc    Shc    Shc    Shc    \n",
			"vbar:  Shc    Shc    Shc    Shc    \n",
			"u:     RadNud RadNud RadNud RadNud \n",
			"v:     RadNud RadNud RadNud RadNud \n",
			"temp:  RadNud RadNud RadNud RadNud \n",
			"salt:  RadNud RadNud RadNud RadNud \n",
			"tke:   Gra    Gra    Gra    Gra" ;
		:svn_url = "https://www.myroms.org/svn/src/trunk" ;
		:svn_rev = "Unversioned directory" ;
		:code_dir = "/nobackup/prod1/metno_op/work/sea/ROMS/metroms/roms_src" ;
		:header_dir = "/home/metno_op/sea/ROMS/metroms_apps/norkyst-800m_2017//include" ;
		:header_file = "norkyst-800m_2017.h" ;
		:os = "Linux" ;
		:cpu = "x86_64" ;
		:compiler_system = "ifort" ;
		:compiler_command = "/software/sse2/tetralith_el9/easybuild/pure/software/impi/2021.9.0-intel-compile" ;
		:compiler_flags = "-mcmodel=large -ip -O3  -free -free -free" ;
		:tiling = "032x016" ;
		:ana_file = "ROMS/Functionals/ana_btflux.h, ROMS/Functionals/ana_srflux.h" ;
		:CPP_options = "NORKYST800M, ADD_FSOBC, ADD_M2OBC, ALBEDO, ANA_BSFLUX, ANA_BTFLUX, ANA_SRFLUX, ASSUMED_SHAPE, ATM_PRESS, AVERAGES, BULK_FLUXES, CANUTO_A CHARNOK, CRAIG_BANNER, COOL_SKIN, CURVGRID, DEFLATE, DJ_GRADPS, DOUBLE_PRECISION, EMINUSP, GLS_MIXING, HDF5, LIMIT_BSTRESS, LIMIT_STFLX_COOLING, LONGWAVE, MASKING, MIX_GEO_TS, MIX_S_UV, MPI, NONLINEAR, NONLIN_EOS, NO_LBC_ATT, N2S2_HORAVG, POWER_LAW, PROFILE, K_C4ADVECTION, RADIATION_2D, RI_SPLINES, !RST_SINGLE, SALINITY, SOLAR_SOURCE, SOLVE3D, SPLINES_VDIFF, SPLINES_VVISC, SSH_TIDES, TS_U3HADVECTION, TS_C4VADVECTION, TS_DIF2, UV_ADV, UV_COR, UV_U3HADVECTION, UV_C4VADVECTION, UV_QDRAG, UV_TIDES, UV_VIS2, VAR_RHO_2D" ;
		:history = "Sat Oct  4 17:51:18 2025: ncks -O --4 -d time,1759536000.0,1759618800.0 /lustre/storeB/project/metproduction/products/roms/norkyst/NorKyst-800m_ZDEPTHS_his_00.nc /lustre/storeB/project/metproduction/products/roms/norkyst/NorKyst-800m_ZDEPTHS_his.an.2025100400.nc.tmp\n",
			"Sat Oct  4 17:51:08 2025: ncatted -O -a proj4,projection_stere,a,c,+proj=stere +lat_0=90 +lat_ts=60 +lon_0=70 +x_0=3192800 +y_0=1784000 +a=6378137 +b=6356752.3142 +units=m +no_defs +type=crs /lustre/storeB/project/metproduction/products/roms/norkyst/NorKyst-800m_ZDEPTHS_his_00.nc\n",
			"ROMS/TOMS, Version 3.7, Saturday - October 4, 2025 -  2:57:49 PM" ;
		:NCO = "netCDF Operators version 4.8.1 (Homepage = http://nco.sf.net, Code = http://github.com/nco/nco)" ;
		:title = "NorKyst-800m - ROMS, hourly analysis up to +24 hrs" ;
		:Conventions = "CF-1.4, SGRID-0.3, CF-1.10, ACDD 1.3" ;
		:id = "b69d7c2a-b8e2-41f5-9204-df2e02b27867" ;
		:naming_authority = "no.met" ;
		:title_no = "timesvise analyser fram til +24 timer" ;
		:summary = "The NorKyst-800m ocean model is a numerical, high-resolution (800m in the horizontal), ocean modelling system based on the ROMS model. It provides environmental information for all coastal areas in Norway, and is used within oil spill management, monitoring and prediction of the drift of floating objects (man-over-board), spread of harmful algae and salmon lice et cetera. See also http://myroms.org" ;
		:summary_no = "NorKyst-800m (Norske kystområder med 800m horisontal oppløsning) er et numerisk høyoppløselig, havmodelleringssystem basert på ROMS-modellen. Den produserer miljø-relatert informasjon som dekker alle kystområder i Norge for bruk som driverdata i applikasjoner for overvåkning av oljeutslipp, drift av flytende objekter (mann overbord), spredning av skadelige alger og lakselus, med mer. Se også http://myroms.org" ;
		:operational_status = "Operational" ;
		:iso_topic_category = "oceans" ;
		:activity_type = "Numerical Simulation" ;
		:dataset_production_status = "In Work" ;
		:keywords_vocabulary = "GCMDSK:GCMD Science Keywords:https://gcmd.earthdata.nasa.gov/kms/concepts/concept_scheme/sciencekeywords, GEMET:INSPIRE Themes:http://inspire.ec.europa.eu/theme, NORTHEMES:GeoNorge Themes:https://register.geonorge.no/metadata-kodelister/nasjonal-temainndeling" ;
		:keywords = "GCMDSK:EARTH SCIENCE SERVICES > MODELS > OCEAN GENERAL CIRCULATION MODELS (OGCM)/REGIONAL OCEAN MODELS, GCMDSK:Earth Science > Oceans > Ocean Temperature  > WATER TEMPERATURE, GCMDSK:Earth Science > Oceans > Salinity/Density > SALINITY, GCMDSK:Earth Science > Oceans > Ocean Circulation > OCEAN CURRENTS, GCMDSK:Earth Science > Oceans > Sea Ice > SEA ICE CONCENTRATION, GEMET:Oceanographic geographical features, NORTHEMES:Vær og klima, NORTHEMES:Kyst og fiskeri" ;
		:spatial_representation = "grid" ;
		:geospatial_lat_min = 55.908369930069 ;
		:geospatial_lat_max = 75.3155028228367 ;
		:geospatial_lon_min = -1.58228039908554 ;
		:geospatial_lon_max = 38.0639541273863 ;
		:time_coverage_start = "2017-02-28T00:00:00Z" ;
		:source = "Numerical Simulation" ;
		:processing_level = "Operational" ;
		:date_created = "2025-10-04T00:00:00Z" ;
		:creator_type = "group" ;
		:creator_institution = "Norwegian Meteorological Institute" ;
		:creator_name = "Division for Ocean and Ice" ;
		:creator_email = "ocean@met.no" ;
		:creator_url = "https://www.met.no" ;
		:contributor_name = "Nils Melsom Kristensen, Harald Engedahl" ;
		:contributor_role = "Technical contact, Metadata author" ;
		:contributor_email = "nilsmk@met.no, haralde@met.no" ;
		:contributor_institution = "Norwegian Meteorological Institute, Norwegian Meteorological Institute" ;
		:institution = "Norwegian Meteorological Institute (MET Norway)" ;
		:publisher_type = "institution" ;
		:publisher_name = "Norwegian Meteorological Institute" ;
		:publisher_institution = "Norwegian Meteorological Institute" ;
		:publisher_email = "data-management-group@met.no" ;
		:publisher_url = "https://www.met.no" ;
		:project = "Ocean and Ice - Research to Operation (HI-R2O)" ;
		:license = "https://spdx.org/licenses/CC-BY-4.0 (CC-BY-4.0)" ;
		:DODS_EXTRA.Unlimited_Dimension = "time" ;
}
```

## 3. Facts measured from the data (v2 file of 2025-10-04)

* `X` runs 0 .. 2080800 m in steps of exactly 800 m (2602 values), `Y` 0 ..
  720800 m (902 values). These are polar stereographic coordinates with the
  false easting/northing already applied, in the `projection_stere` system.
  They are **not** UTM and the axes are **not** east/north. The variable
  `angle` (grid x-axis from east) is about 60 degrees near Svenner. The
  stereographic scale factor is 1 at 60 N and 1.005 at 59 N, so a projected
  800 m is 796 m on the ground there.
* `lon`, `lat` are 2D doubles on every cell. They have no `grid_mapping`
  attribute in v2 (v3 has it) and no `coordinates` attribute.
* `depth` (16 values) `0 3 10 15 25 50 75 100 150 200 250 300 500 1000 2000
  3000` m, `positive = "down"`.
* `time` is `seconds since 1970-01-01 00:00:00`, calendar gregorian, 24
  values per file on the full hour, 00 to 23 UTC of the day in the file
  name. The variable attribute `time = "ocean_time"` on the data variables
  is a ROMS leftover, the dimension is called `time`.
* `forecast_reference_time` uses `days since 1970-01-01 00:00:00 +00:00`
  (note the trailing `+00:00`). The reader should tolerate such suffixes
  when parsing `since` dates, even though it only needs the `time` axis.
* `zeta` is `short` with `scale_factor 0.001f`, `add_offset 0.f`,
  `_FillValue -32767s`. Physical value = raw * 0.001 after the raw value has
  been tested against the fill value.
* `u_eastward`, `v_northward` are `float` with `_FillValue 1.e+37f`, no
  packing. Units m/s, true east and true north components at cell centres
  (RHO points), already rotated out of the model grid. The grid-aligned
  `u`, `v` (short, `location = "edge1"/"edge2"`) must not be used.
* **There is no land mask variable.** Land is where `zeta` (and all levels
  of `u_eastward`) carry the fill value. On land `h` is 5 m (the minimum
  depth of the bathymetry), never 0 and never fill. In a 30 x 30 cell box
  around Svenner 51 of 900 cells are land and the zeta mask equals the
  surface u_eastward mask exactly.
* **Below the seabed the velocity is fill.** At a wet cell with `h = 38.8`
  m the levels 0 .. 25 m hold values and 50 m and deeper are fill. A
  handful of cells are fill at the deepest level that is still shallower
  than `h` (5 of 900 cells at 150 m in the Svenner box, where the lowest
  ROMS layer midpoint lies above the level). So the number of valid levels
  varies per column and must be determined per column from the fill value,
  not from `h`.
* `h` is positive down, meter, `standard_name sea_floor_depth_below_sea_level`.
* Dimension order `(time, depth, Y, X)`, C order, `X` varies fastest.
  Chunking on the server is `(1, 1, 17, 2602)`, so reading a small box
  costs one 17-row chunk per time step and level.

## 4. The 2017 files versus the 2025 files

`ncdump -h` of `NorKyst-800m_ZDEPTHS_his.an.2017022000.nc` differs from the
2025 file in the following points only.

* no `s_w` dimension and no `Cs_w` variable,
* `projection_stere` has an extra `scale_factor_at_projection_origin =
  0.933012701892219` and the proj4 string
  `+proj=stere +ellps=WGS84 +lat_0=90.0 +lat_ts=60.0 +x_0=3192800 +y_0=1784000 +lon_0=70`
  (same projection, different spelling, no `+a/+b`),
* `Conventions = "CF-1.4, SGRID-0.3"`, `title = "NorKyst-800m - ROMS"`, far
  fewer ACDD global attributes, the variables appear in another order.

Everything the reader needs (names, dimensions, dtypes, units, fill values,
packing, grid mapping attributes used by the formula) is identical across
the archive.

## 5. Layout of the subset written by fetch_norkyst800.py

This is the file the CFDwavemaker reader consumes. It keeps the source
variables byte for byte (same dtypes, same packing, same fill values, same
attributes except `_ChunkSizes`) and adds `mask` and global attributes.

`ncdump -h svenner_20250915_06_12.nc`

```
netcdf svenner_20250915_06_12 {
dimensions:
	time = 7 ;
	depth = 16 ;
	Y = 24 ;
	X = 24 ;
variables:
	double time(time) ;
		time:long_name = "time since initialization" ;
		time:units = "seconds since 1970-01-01 00:00:00" ;
		time:calendar = "gregorian" ;
		time:field = "time, scalar, series" ;
		time:axis = "T" ;
		time:standard_name = "time" ;
	double depth(depth) ;
		depth:units = "m" ;
		depth:positive = "down" ;
		depth:axis = "Z" ;
		depth:standard_name = "depth" ;
	double X(X) ;
		X:units = "m" ;
		X:axis = "X" ;
		X:standard_name = "projection_x_coordinate" ;
	double Y(Y) ;
		Y:units = "m" ;
		Y:axis = "Y" ;
		Y:standard_name = "projection_y_coordinate" ;
	double lon(Y, X) ;
		lon:units = "degree_east" ;
		lon:long_name = "longitude" ;
		lon:standard_name = "longitude" ;
	double lat(Y, X) ;
		lat:units = "degree_north" ;
		lat:long_name = "latitude" ;
		lat:standard_name = "latitude" ;
	double h(Y, X) ;
		h:units = "meter" ;
		h:grid = "grid" ;
		h:location = "face" ;
		h:field = "bath, scalar" ;
		h:coordinates = "lon lat" ;
		h:grid_mapping = "projection_stere" ;
		h:long_name = "sea_floor_depth_below_sea_level" ;
		h:standard_name = "sea_floor_depth_below_sea_level" ;
	byte mask(Y, X) ;
		mask:long_name = "land-sea mask derived from the zeta fill value" ;
		mask:flag_values = 0b, 1b ;
		mask:flag_meanings = "land water" ;
		mask:comment = "added by fetch_norkyst800.py, not present in the source files; 0 where zeta is _FillValue at every time step" ;
		mask:coordinates = "lon lat" ;
		mask:grid_mapping = "projection_stere" ;
	short zeta(time, Y, X) ;
		zeta:_FillValue = -32767s ;
		zeta:units = "meter" ;
		zeta:time = "ocean_time" ;
		zeta:grid = "grid" ;
		zeta:location = "face" ;
		zeta:field = "free-surface, scalar, series" ;
		zeta:coordinates = "lon lat" ;
		zeta:grid_mapping = "projection_stere" ;
		zeta:add_offset = 0.f ;
		zeta:scale_factor = 0.001f ;
		zeta:long_name = "Sea surface height above geoid" ;
		zeta:standard_name = "sea_surface_elevation" ;
	float u_eastward(time, depth, Y, X) ;
		u_eastward:_FillValue = 1.e+37f ;
		u_eastward:long_name = "eastward momentum component at RHO-points" ;
		u_eastward:units = "meter second-1" ;
		u_eastward:time = "ocean_time" ;
		u_eastward:standard_name = "eastward_sea_water_velocity" ;
		u_eastward:grid = "grid" ;
		u_eastward:location = "face" ;
		u_eastward:field = "u_eastward, scalar, series" ;
		u_eastward:grid_mapping = "projection_stere" ;
		u_eastward:coordinates = "lon lat" ;
	float v_northward(time, depth, Y, X) ;
		v_northward:_FillValue = 1.e+37f ;
		v_northward:long_name = "northward momentum component at RHO-points" ;
		v_northward:units = "meter second-1" ;
		v_northward:time = "ocean_time" ;
		v_northward:standard_name = "northward_sea_water_velocity" ;
		v_northward:grid = "grid" ;
		v_northward:location = "face" ;
		v_northward:field = "v_northward, scalar, series" ;
		v_northward:grid_mapping = "projection_stere" ;
		v_northward:coordinates = "lon lat" ;
	int projection_stere ;
		projection_stere:grid_mapping_name = "polar_stereographic" ;
		projection_stere:straight_vertical_longitude_from_pole = 70. ;
		projection_stere:latitude_of_projection_origin = 90. ;
		projection_stere:standard_parallel = 60. ;
		projection_stere:false_easting = 3192800. ;
		projection_stere:false_northing = 1784000. ;
		projection_stere:semi_major_axis = 6378137. ;
		projection_stere:semi_minor_axis = 6356752.3142 ;
		projection_stere:proj4 = "+proj=stere +lat_0=90 +lat_ts=60 +lon_0=70 +x_0=3192800 +y_0=1784000 +a=6378137 +b=6356752.3142 +units=m +no_defs +type=crs" ;

// global attributes:
		:title = "NorKyst-800m subset for CFDwavemaker [current data]" ;
		:source_product = "zdepths" ;
		:source_urls = "https://thredds.met.no/thredds/dodsC/fou-hi/norkyst800m-1h/NorKyst-800m_ZDEPTHS_his.an.2025091500.nc" ;
		:source_time_units = "seconds since 1970-01-01 00:00:00" ;
		:request_start = "2025-09-15T06:00:00Z" ;
		:request_end = "2025-09-15T12:00:00Z" ;
		:request_box_kind = "lonlat" ;
		:request_lon_min = 10.013 ;
		:request_lon_max = 10.187 ;
		:request_lat_min = 58.955 ;
		:request_lat_max = 59.045 ;
		:request_utm_zone = 32LL ;
		:request_utm_xmin = 558121.809028232 ;
		:request_utm_xmax = 568282.566836682 ;
		:request_utm_ymin = 6535482.6339091 ;
		:request_utm_ymax = 6545667.82918609 ;
		:request_margin_m = 2000. ;
		:source_index_window = "Y[144:168] X[401:425]" ;
		:date_created = "2026-10-24T15:51:05Z" ;
		:history = "2026-10-24T15:51:05Z fetch_norkyst800.py --bbox 10.013 10.187 58.955 59.045 --start 2025-09-15T06:00 --end 2025-09-15T12:00 --out svenner_20250915_06_12.nc --plot" ;
		:Conventions = "CF-1.8" ;
		:institution_source = "Norwegian Meteorological Institute (MET Norway), NorKyst-800m, CC-BY-4.0" ;
}
```

Notes

* `mask` (byte, 1 water, 0 land) is **derived by the tool** from the zeta
  fill value. The reader should use it when present and fall back to the
  fill test otherwise, so that an unprocessed server file also works.
* Global attributes `request_*` give the box in lon/lat and in the UTM zone
  of the box centre (zone 32 for Svenner, zone 31 for Vestland). They are
  informational, the reader must not depend on them.
* `source_urls` lists every OPeNDAP URL read, `source_index_window` the
  index slices used on the server, `history` the exact command line.
* For `--product zdepths-v3` the same layout is written, with `X`, `Y` as
  int and `u_eastward`, `v_northward` as packed shorts, as in the source.
* `make_synthetic_norkyst.py` writes exactly this layout (the only
  difference is the `mask:comment` text). A structural diff of the two
  headers is empty apart from that line.

## 6. Header excerpt of the v3 aggregate

`ncdump -h https://thredds.met.no/thredds/dodsC/fou-hi/norkystv3_800m_m00_be`
(variables and the attributes that matter, winds and tracers omitted)

```
netcdf norkystv3_800m_m00_be {
dimensions:
	X = 2747 ;
	Y = 1148 ;
	depth = 15 ;
	time = 24647 ;
variables:
	int projection_stere ;
		projection_stere:grid_mapping_name = "polar_stereographic" ;
		projection_stere:straight_vertical_longitude_from_pole = 70. ;
		projection_stere:latitude_of_projection_origin = 90. ;
		projection_stere:false_northing = 1844800. ;
		projection_stere:false_easting = 3369600. ;
		projection_stere:semi_major_axis = 6378137. ;
		projection_stere:semi_minor_axis = 6356752.3142 ;
		projection_stere:standard_parallel = 60. ;
		projection_stere:proj4 = "+proj=stere +lat_0=90 +lat_ts=60 +lon_0=70 +x_0=3369600 +y_0=1844800 +a=6378137 +b=6356752.3142 +units=m +no_defs +type=crs" ;
	int X(X) ;
		X:long_name = "x-coordinate in Cartesian system" ;
		X:axis = "X" ;
		X:standard_name = "projection_x_coordinate" ;
		X:units = "meter" ;
		X:_ChunkSizes = 2747 ;
	int Y(Y) ;
		Y:long_name = "y-coordinate in Cartesian system" ;
		Y:axis = "Y" ;
		Y:standard_name = "projection_y_coordinate" ;
		Y:units = "meter" ;
		Y:_ChunkSizes = 1148 ;
	double depth(depth) ;
		depth:positive = "down" ;
		depth:axis = "Z" ;
		depth:standard_name = "depth" ;
		depth:long_name = "depth" ;
		depth:units = "meter" ;
		depth:_ChunkSizes = 15 ;
	double forecast_reference_time ;
		forecast_reference_time:standard_name = "forecast_reference_time" ;
		forecast_reference_time:coordinates = "time" ;
		forecast_reference_time:units = "seconds since 1970-01-01 00:00:00" ;
		forecast_reference_time:long_name = "forecast_reference_time" ;
	double time(time) ;
		time:long_name = "time since initialization" ;
		time:units = "seconds since 1970-01-01 00:00:00" ;
		time:axis = "T" ;
		time:standard_name = "time" ;
		time:field = "time, scalar, series" ;
		time:calendar = "gregorian" ;
		time:_ChunkSizes = 1 ;
	double h(Y, X) ;
		h:units = "meter" ;
		h:grid = "grid" ;
		h:location = "face" ;
		h:grid_mapping = "projection_stere" ;
		h:long_name = "sea_floor_depth_below_sea_level" ;
		h:standard_name = "sea_floor_depth_below_sea_level" ;
		h:coordinates = "lon lat" ;
		h:field = "bath, scalar" ;
		h:_ChunkSizes = 24, 2747 ;
	double lon(Y, X) ;
		lon:units = "degree_east" ;
		lon:grid_mapping = "projection_stere" ;
		lon:standard_name = "longitude" ;
		lon:field = "lon, scalar" ;
		lon:long_name = "longitude" ;
		lon:_ChunkSizes = 24, 2747 ;
	double lat(Y, X) ;
		lat:units = "degree_north" ;
		lat:grid_mapping = "projection_stere" ;
		lat:standard_name = "latitude" ;
		lat:field = "lat, scalar" ;
		lat:long_name = "latitude" ;
		lat:_ChunkSizes = 24, 2747 ;
	short zeta(time, Y, X) ;
		zeta:units = "meter" ;
		zeta:cell_methods = "ocean_time: point" ;
		zeta:grid = "grid" ;
		zeta:location = "face" ;
		zeta:grid_mapping = "projection_stere" ;
		zeta:_FillValue = -32767s ;
		zeta:add_offset = 0.f ;
		zeta:scale_factor = 0.001f ;
		zeta:long_name = "Sea surface height above geoid" ;
		zeta:standard_name = "sea_surface_elevation" ;
		zeta:coordinates = "lon lat" ;
		zeta:field = "free-surface, scalar, series" ;
		zeta:time = "time" ;
		zeta:_ChunkSizes = 1, 24, 2747 ;
	short u_eastward(time, depth, Y, X) ;
		u_eastward:units = "meter second-1" ;
		u_eastward:cell_methods = "ocean_time: point" ;
		u_eastward:standard_name = "eastward_sea_water_velocity" ;
		u_eastward:grid = "grid" ;
		u_eastward:grid_mapping = "projection_stere" ;
		u_eastward:_FillValue = -32767s ;
		u_eastward:add_offset = 0.f ;
		u_eastward:scale_factor = 0.001f ;
		u_eastward:long_name = "Sea water eastward velocity" ;
		u_eastward:coordinates = "lon lat" ;
		u_eastward:location = "edge1" ;
		u_eastward:field = "u-velocity, scalar, series" ;
		u_eastward:time = "time" ;
		u_eastward:minmax = "-2 2" ;
		u_eastward:_ChunkSizes = 1, 1, 24, 2747 ;
	short v_northward(time, depth, Y, X) ;
		v_northward:units = "meter second-1" ;
		v_northward:cell_methods = "ocean_time: point" ;
		v_northward:standard_name = "northward_sea_water_velocity" ;
		v_northward:grid = "grid" ;
		v_northward:grid_mapping = "projection_stere" ;
		v_northward:_FillValue = -32767s ;
		v_northward:add_offset = 0.f ;
		v_northward:scale_factor = 0.001f ;
		v_northward:long_name = "Sea water northward velocity" ;
		v_northward:coordinates = "lon lat" ;
		v_northward:location = "edge2" ;
		v_northward:field = "v-velocity, scalar, series" ;
		v_northward:time = "time" ;
		v_northward:minmax = "-2 2" ;
		v_northward:_ChunkSizes = 1, 1, 24, 2747 ;

// global attributes (selected):
		:time_coverage_start = "2026-10-28T00:00:00" ;
		:time_coverage_end = "2026-10-28T23:00:00" ;
		:Conventions = "CF-1.8, ACDD-1.3" ;
		:source = "Numerical Simulation" ;
		:date_created = "2026-10-24T06:14:07.846296Z" ;
		:institution = "Norwegian Meteorological Institute (MET Norway)" ;
		:license = "https://spdx.org/licenses/CC-BY-4.0 (CC-BY-4.0)" ;
		:title = "Norkyst_v3-800m - ROMS, Norkyst_v3-800m 120 hours ocean forecast, 2026-10-28T00:00:00 - 2026-10-28T23:00:00" ;
}
```

## 7. Differences from the assumed layout in plan section 3

The reader author should act on this list.

1. **Variable names match** (`u_eastward`, `v_northward`, `zeta`, `depth`,
   `h`, `time`, `lon`, `lat`). No change to the defaults of `var_*`.
2. **No land mask variable exists in the source.** Land must be detected
   from `_FillValue` of `zeta` (and of the velocity at every level). The
   fetched file adds `mask` (byte 0/1). `h` on land is 5 m (v2) or 10 m
   (v3), not 0, so `h` cannot be used to detect land.
3. **CF packing must be implemented.** `zeta` is always a packed short
   (`scale_factor`, `add_offset`, `_FillValue -32767s`). In the v3 product
   the velocities are packed shorts as well. Test the raw integer against
   `_FillValue` first, then apply `raw * scale_factor + add_offset`. For
   float variables compare the raw float with the `_FillValue` attribute
   (1e37f). There is no `missing_value` attribute anywhere.
4. **Below-seabed levels are fill.** Each column has its own number of
   valid levels. `vertical_fill nearest` must hold the deepest *valid*
   level of that column. Bilinear horizontal interpolation at a given level
   must treat fill neighbours like land (use `horizontal_fill`) because a
   level can be valid in one neighbour and fill in the next.
5. **The `s_rho` refusal must look at the dimensions of `var_u`, not at the
   file.** The ZDEPTHS files contain an `s_rho` dimension (and `s_w`,
   `Cs_r`, `Cs_w`, `hc`) that no data variable uses. Refusing on the mere
   presence of `s_rho` would reject every file on the server.
6. **The horizontal grid is polar stereographic, rotated about 60 degrees
   from east, with 1D `X`, `Y` in projected metres** (`projection_stere`,
   `grid_mapping_name = "polar_stereographic"`, `straight_vertical_longitude_from_pole 70`,
   `latitude_of_projection_origin 90`, `standard_parallel 60`,
   `false_easting`, `false_northing`, `semi_major_axis 6378137`,
   `semi_minor_axis 6356752.3142`, plus a `proj4` string). `X`, `Y` are not
   UTM and not east/north. The plan's rule "accept lon/lat arrays and map
   them to UTM with the forward formula" works, the 2D `lon`/`lat` arrays
   are always present. There are two workable ways to locate a domain point on the
   source grid, listed in order of simplicity.
   * compute UTM easting/northing of every cell from `lon`/`lat`, fit the
     affine map `(E, N) -> (i, j)` by least squares over the box, use it to
     get fractional indices, then bilinear on `(i, j)`. Over a 20 km box
     the affine error is below a few metres (0.5 percent of a cell), which
     is negligible for 800 m data,
   * or invert UTM to lon/lat and apply the forward polar stereographic
     formula with the attributes above to get `(x, y)`, then
     `i = (x - X[0]) / 800`, `j = (y - Y[0]) / 800`. Exact, more code.
   Searching the curvilinear lon/lat grid directly is not needed.
7. **Meridian convergence.** `u_eastward`/`v_northward` are true east/true
   north components. The domain frame is UTM grid east/north, which differs
   from true north by the convergence angle `gamma = (lon - lon0) sin(lat)`
   (lon0 the zone's central meridian, positive gamma means grid north is
   east of true north, so the vector must be rotated by -gamma into the grid
   frame). It is 0.9 degrees at Svenner in zone 32 but -4.2 degrees in zone
   33, and -8.8 degrees at Vestland in zone 33 (-3.6 in zone 32, 1.7 in
   zone 31). The plan's `rotation` keyword rotates the domain x-axis from
   (grid) east. The reader should apply the convergence correction itself
   (one line once the zone and the point are known) or the manual must tell
   the user to fold it into `rotation`. The recommendation is to apply it in
   the reader.
8. **Time units are `seconds since 1970-01-01 00:00:00`** (unit seconds,
   plain ISO date without `T`, no time zone suffix). Parsing per the plan
   works. Be tolerant of a trailing `+00:00`, which other variables use.
   Slices are on the full hour, so a 6 h window holds 7 slices. The run
   window must be bracketed by slices on both ends for the linear time
   interpolation.
9. **Depth axis.** `depth` is positive down (attribute `positive = "down"`)
   and the top level is at 0 m (the surface). The plan's `z` convention
   (negative downwards from the still water level) means `z = -depth`.
10. **Data types.** `X`, `Y`, `lon`, `lat`, `h`, `time`, `depth` are
    `double` in v2 but `X`, `Y` are `int` in v3. Read coordinates with a
    type-converting call (`nc_get_var_double`) rather than assuming the
    dtype.
11. **No aggregate for v2, one for v3.** The v2 archive has only daily files
    (handled by the fetch tool). A `[current data]` file is therefore
    always a subset written by the tool (or the synthetic generator), never
    a server URL.
12. **Archive limits.** v2 covers 2017-02-20 to 2025-10-05 with gaps (see
    1.1), v3 covers 2024-01-01 to today plus 5 days. Simulations of events
    before 2017-02-20 cannot be forced from NorKyst-800m hourly data.
13. **Two 800 m grids exist** (v2 and v3 differ in extent and false
    easting/northing). The reader must take the grid parameters from the
    file, never hard-code them.
