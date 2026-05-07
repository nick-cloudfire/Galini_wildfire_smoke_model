module galini_vars

    implicit none

    ! ------ GLOBAL PARAMS -------
    INTEGER, PARAMETER :: LUINPUT = 100
    character(14), PARAMETER :: GALINI_VER = 'GALINI-01.0705' 

    ! ------ PATHS -------
    character(64) :: INPUTS_DIR, DEM_FILENAME, DEM_FIRE_FILENAME, FLIN_FILENAME, WXS_FILENAME, AT_FILENAME, ROS_FILENAME, &
                        M10_FILENAME, OUTPUTS_DIR, FIRE_DIR
    real :: RAWS_HEIGHT

    ! ------ MISC -------
    character(64) :: SCRATCH_DIR, PATH_TO_GDAL
    logical :: CONVERT_TO_GEOTIFF
    integer :: WXS_UTC_OFFSET
    logical :: WXS_IN_UTC

    ! ------ SIMULATOR -------
    REAL :: INJECTION_HEIGHT_CONVERGENCE, FLAMING_TIME, SMOLDERING_TIME, TIMESTEP, DRY_WOOD_CALORIFIC_VALUE, &
        PM_EMISSION_FACTOR_FLAMING, PM_EMISSION_FACTOR_SMOLDERING
    LOGICAL :: DEBUG

    ! ------ TYPES ------- 

    type :: POINT_TYPE
        real :: x
        real :: y
    end type POINT_TYPE

    type :: RASTER_TYPE
        integer :: nrows
        integer :: ncols
        integer :: nbands
        integer :: nbits
        integer :: crs
        character(10) :: pixeltype
        character :: byteorder
        character(10) :: layout
        integer :: skipbytes
        real :: xllcorner
        real :: yllcorner
        real :: nodatavalue
        real :: cellsize
        integer :: bandrowbytes
        integer :: totalrowbytes
        integer :: bandgapbytes
        REAL, POINTER, DIMENSION(:,:,:) :: R4 => NULL()
        INTEGER*2, POINTER, DIMENSION(:,:,:) :: I2 => NULL()
    end type RASTER_TYPE

    type WXS_TYPE
        integer*2 :: year
        integer*2 :: month
        integer*2 :: day
        integer*2 :: time
        integer*2 :: temp
        integer*2 :: rh
        real :: hrlypcp
        integer*2 :: windspd
        integer*2 :: winddir
        integer*2 :: cloudcov
    end type WXS_TYPE

    type NODE
        TYPE(NODE), POINTER :: NEXT => NULL()
        TYPE(NODE), POINTER :: PREV => NULL()
        type(POINT_TYPE) :: point
        real :: height
        real :: mdot_flaming
        real :: mdot_smoldering
        real :: M10
        real :: flin
        real :: ros
    end type NODE

    type DLL_TYPE
        TYPE(NODE), POINTER :: HEAD => NULL()
        TYPE(NODE), POINTER :: TAIL => NULL()
        integer :: numNodes
    end type DLL_TYPE

    ! ------ DERIVED TYPE VARS ------- 

    type(DLL_TYPE) :: emissions
    type(RASTER_TYPE) :: dem, dem_fire, flin, at, ros, m10, conc, flaming_mult, smoldering_mult
    type(WXS_TYPE), allocatable, dimension(:) :: wxs
    integer :: raws_elevation
    real :: T, DT, LAT, LON
    character(1) :: atmoStabilityClass 
    real, dimension(7) :: disp_coeffs
    character(5) :: dem_epsg, fire_epsg


end module galini_vars

