![Status](https://github.com/NOAA-EMC/NCEPLIBS-ncio/workflows/developer/badge.svg)

# NCEPLIBS-ncio

This is a library used by [NCEP GSI
system](https://github.com/NOAA-EMC/GSI) to read the GFS forecast
files for use in data assimilation. It is also used by
[enkf_chgres_recenter_nc](https://github.com/NOAA-EMC/global-workflow/tree/develop/sorc/enkf_chgres_recenter_nc.fd),
which will read in a template output file, an input file, and regrid
the input file to the template output file resolution.

For more detailed documentation see
https://noaa-emc.github.io/NCEPLIBS-ncio/.

NCEPLIBS-ncio is part of the
[NCEPLIBS](https://github.com/NOAA-EMC/NCEPLIBS) project.

To submit bug reports, feature requests, or other code-related issues
including installation and usage questions, please create a [GitHub
issue](https://github.com/NOAA-EMC/NCEPLIBS-ncio/issues). For general NCEPLIBS inquiries, contact [Hang Lei](mailto:hang.lei@noaa.gov) or [Alex Richert](mailto:alexander.richert@noaa.gov). For issues and pull requests in other repositories (e.g., ufs-weather-model) requiring NCEPLIBS team attention, please tag '@NOAA-EMC/nceplibs'.

## Authors

Jeff Whitaker, Cory Martin

Code manager: [Hang Lei](mailto:hang.lei@noaa.gov)

## Prerequisites

This package requires:

 - [netcdf-c Library](https://github.com/Unidata/netcdf-c)
 - [netcdf-fortran Library](https://github.com/Unidata/netcdf-fortran)

## Installing

```console
git clone https://github.com/NOAA-EMC/NCEPLIBS-ncio # or download a release from https://github.com/NOAA-EMC/NCEPLIBS-ncio/releases
cmake -DCMAKE_INSTALL_PREFIX=/path/to/install -S NCEPLIBS-ncio -B NCEPLIBS-ncio/build # <add'l CMake options>
cmake --build NCEPLIBS-ncio/build --parallel 2
ctest --test-dir NCEPLIBS-ncio/build --parallel 2 # <add'l CTest options>
cmake --install NCEPLIBS-ncio/build
```

NCEPLIBS-ncio is also available through [Spack](https://spack.io) as '[ncio](https://github.com/spack/spack-packages/blob/develop/repos/spack_repo/builtin/packages/ncio)'.

## Using

This library contains a module for reading/writing netcdf gridded
data.  API docs
[here](https://github.com/NOAA-EMC/NCEPLIBS-ncio/blob/develop/docs/user_guide.md).

### Examples

* open a Dataset.
```fortran
use module_ncio
type(Dataset) :: ds
ds = open_dataset('gfs.t00z.atmf240.nc')
```
* read an attribute.
```fortran
real(4), allocatable, dimension(:) :: ak,bk
character(len=32) charatt
! ak,bk are allocated and filled.
call read_attribute(ds, 'ak', ak)
call read_attribute(ds, 'bk', bk)
! read character variable attribute
call read_attribute(ds, 'long_name', charatt, 'vgrd')
```
* read a variable.
```fortran
real(4), allocatable, dimension(:) :: lats,lons
real(4), allocatable, dimension(:,:,:) :: psfc
! arrays must be of correct rank (but not necessarily
! the same type). They are allocated and filled.
! The entire variable is read at once.
call read_vardata(ds,'latitudes',lats)
call read_vardata(ds,'latitudes',lons)
call read_vardata(ds,'pressfc',psfc)
```
* create a new dataset from a template dataset.
```fortran
type(Dataset) :: dso
! copy_vardata is optional, default .false. means just copy
! variables, dimensions and attributes and coordinate variable 
! data (don't copy all variable data).
dso = create_dataset('gfs.t00z.atmf240_copy.nc', ds, copy_vardata=.true.)
```
* write a variable.
```fortran
real(8), allocatable, dimension(:) :: times
call read_vardata(dso, 'time', times)
! times is now allocated and filled with values from template dataset.
! now overwrite with new values and write back.
times = times + 6 ! add six hours.
call write_vardata(dso, 'time', times)
```
* quantize variable data before writing for better compression.
```fortran
! Lossy compression controlled by parameter nbits (1-31).
! The floating point data is quantized to improve compression
! See doi:10.5194/gmd-10-413-2017.  The method employed
! here is identical to the 'scaled linear packing' method in
! that paper, except that the data are scaling into an arbitrary
! range (2**nbits-1 not just 2**16-1) and are stored as re-scaled floats
! instead of short integers. The zlib algorithm does almost as
! well packing the rescaled floats as it does the scaled
! integers, and this avoids the need for the client to apply the
! rescaling (plus it allows the ability to adjust the packing range).
data_save = data
nbits = 14
call quantize_data(data_save, data, nbits, compress_err)
! compress_err is the max abs compression error (can be saved
! as a variable attribute.
```
* write an attribute.
```fortran
charatt = 'hours since 2016-01-04 06:00:00'
call write_attribute(dso, 'units', charatt, 'time')
```
* access Variable and Dimension derived data types.
```fortran
type(Variable) :: var
type(Dimension) :: dim
! see module_ncio.f90 for type definitions.
! type members can be used to the call netcdf-fortran90 interface
! directly.
var = get_var(ds, 'ugrd')
dim = get_dim(ds, 'time')
```
* close a dataset.
```fortran
call close_dataset(ds)
call close_dataset(dso)

_Generative AI tools are used to assist with developing this code. The code has been reviewed, edited, and validated by NWS staff._
