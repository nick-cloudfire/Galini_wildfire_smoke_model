module galini_namelists

use galini_vars

implicit none

CONTAINS

subroutine strip_trailing_slash(s)
    character(*), intent(inout) :: s
    integer :: n
    n = len_trim(s)
    if (n > 0 .and. s(n:n) == '/') s(n:n) = ' '
end subroutine strip_trailing_slash

subroutine read_paths
    integer :: IOS

    NAMELIST /PATHS/ INPUTS_DIR, DEM_FILENAME, DEM_FIRE_FILENAME, FLIN_FILENAME, WXS_FILENAME, AT_FILENAME, ROS_FILENAME, &
            M10_FILENAME, RAWS_HEIGHT, OUTPUTS_DIR, FIRE_DIR

    write(*,*) 'Reading PATHS namelist group'

    INPUTS_DIR = '/'
    FIRE_DIR = '/'
    OUTPUTS_DIR = '/'
    DEM_FILENAME = ''
    DEM_FIRE_FILENAME = ''
    FLIN_FILENAME = ''
    WXS_FILENAME = ''
    AT_FILENAME = ''
    ROS_FILENAME = ''
    M10_FILENAME = ''
    RAWS_HEIGHT = 10

    READ(LUINPUT,NML=PATHS,IOSTAT=IOS)
    IF (IOS > 0) THEN
        WRITE(*,*) 'Error: Problem with namelist group &PATHS.'
        STOP
    ENDIF

    call strip_trailing_slash(INPUTS_DIR)
    call strip_trailing_slash(FIRE_DIR)
    call strip_trailing_slash(OUTPUTS_DIR)

end subroutine read_paths

subroutine read_misc
    integer :: IOS
    character(400) :: SHELLSTR

    NAMELIST /MISC/ SCRATCH_DIR, PATH_TO_GDAL, CONVERT_TO_GEOTIFF, WXS_UTC_OFFSET, WXS_IN_UTC

    write(*,*) 'Reading MISC namelist group'

    SCRATCH_DIR = '/scratch'
    PATH_TO_GDAL = '/usr/bin'
    CONVERT_TO_GEOTIFF = .TRUE.
    WXS_UTC_OFFSET = 0
    WXS_IN_UTC = .FALSE.

    READ(LUINPUT,NML=MISC,IOSTAT=IOS)
    IF (IOS > 0) THEN
        WRITE(*,*) 'Error: Problem with namelist group &MISC.'
        STOP
    ENDIF

    call strip_trailing_slash(SCRATCH_DIR)
    call strip_trailing_slash(PATH_TO_GDAL)

    SHELLSTR = "mkdir -p " // SCRATCH_DIR
    CALL EXECUTE_COMMAND_LINE(TRIM(SHELLSTR))

end subroutine read_misc

subroutine read_simulator
    integer :: IOS

    NAMELIST /SIMULATOR/ INJECTION_HEIGHT_CONVERGENCE, FLAMING_TIME, SMOLDERING_TIME, TIMESTEP, DRY_WOOD_CALORIFIC_VALUE, &
        PM_EMISSION_FACTOR_FLAMING, PM_EMISSION_FACTOR_SMOLDERING, DEBUG

    write(*,*) 'Reading SIMULATOR namelist group'

    INJECTION_HEIGHT_CONVERGENCE = 0.05 
    FLAMING_TIME = 60.0 !s
    SMOLDERING_TIME = 3600.0 !s
    TIMESTEP = 10.0 !s
    DRY_WOOD_CALORIFIC_VALUE = 19 ! MJ/kg
    PM_EMISSION_FACTOR_FLAMING = 17.4 ! g/kg
    PM_EMISSION_FACTOR_SMOLDERING = 49.8 ! g/kg
    DEBUG = .FALSE.

    READ(LUINPUT,NML=SIMULATOR,IOSTAT=IOS)
    IF (IOS > 0) THEN
        WRITE(*,*) 'Error: Problem with namelist group &SIMULATOR.'
        STOP
    ENDIF
end subroutine read_simulator




end module
