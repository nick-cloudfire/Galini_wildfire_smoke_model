program galini

    use galini_vars
    use galini_namelists
    use galini_io
    use galini_subs
    use galini_atmoStab

    implicit none


    integer :: IOS, i, j, k
    real :: currWind, currDir, currTemp, elapsedT
    real, dimension(2) :: emission_mults
    type(POINT_TYPE) :: point, source, destination
    type(NODE), pointer :: C
    real, dimension(2) :: injection_heights, winds
    real :: windAtHeight, injectionHeight, prevInjectionHeight 
    character(64) :: NAMELIST_FN

    print *, GALINI_VER
    CALL GET_COMMAND_ARGUMENT(1,NAMELIST_FN)
    IF (NAMELIST_FN(1:1)==' ') THEN
        WRITE(*,*) "Error, no input file specified."
        WRITE(*,*) "Hit Enter to continue."
        READ(5,*)
        STOP
    ENDIF

    OPEN(LUINPUT,FILE=TRIM(NAMELIST_FN),FORM='FORMATTED',STATUS='OLD',IOSTAT=IOS)
    IF (IOS .GT. 0) THEN
        WRITE(*,*) 'Problem opening input file ', TRIM(NAMELIST_FN)
        STOP
    ENDIF

    call read_paths
    rewind(LUINPUT); call read_misc
    rewind(LUINPUT); call read_simulator
    close(LUINPUT)

    call clean_prev_run

    call parse_raster_input(trim(INPUTS_DIR)//'/'//trim(DEM_FILENAME), dem)
    if (DEM_FIRE_FILENAME .eq. '') then
        dem_fire = dem
        allocate(dem_fire%R4, source=dem%R4)
    else
        call parse_raster_input(trim(INPUTS_DIR)//'/'//trim(DEM_FIRE_FILENAME), dem_fire)
    endif
    call parse_raster_input(trim(FIRE_DIR)//'/'//trim(FLIN_FILENAME), flin)
    call parse_raster_input(trim(FIRE_DIR)//'/'//trim(AT_FILENAME), at)
    call parse_raster_input(trim(FIRE_DIR)//'/'//trim(ROS_FILENAME), ros)
    call parse_raster_input(trim(INPUTS_DIR)//'/'//trim(M10_FILENAME), m10)
    call parse_wxs_input

    dem_epsg = get_epsg(trim(INPUTS_DIR)//'/'//trim(DEM_FILENAME))
    fire_epsg = get_epsg(trim(FIRE_DIR)//'/'//trim(FLIN_FILENAME))
    call XY_TO_LATLON(flin%xllcorner, flin%yllcorner) !To get LAT LON for atmospheric stbaility calcs

    if (DEBUG) then
        flaming_mult = flin
        allocate(flaming_mult%R4, source=flin%R4)
        flaming_mult%R4(:,:,:) = 0
        smoldering_mult = flin
        allocate(smoldering_mult%R4, source=flin%R4)
        smoldering_mult%R4(:,:,:) = 0
    endif

    atmoStabilityClass = 'E'
    disp_coeffs = get_dispersion_coefficients("rural")

    conc = dem
    allocate(conc%R4, source=dem%R4)
    conc%pixeltype    = 'Float32'
    conc%nbits        = 32
    conc%bandrowbytes = 4 * conc%ncols

    T = 0
    elapsedT = 0

    call get_atmo_stability()
    do while (T .lt. maxval(at%R4(:,:,1))) 
        print *, "Time: ", T, "of ",maxval(at%R4(:,:,1)), ", TOTAL EMITTING POINTS: ", emissions%numNodes
        call get_emitting_points
        call calc_max_emission_rates

        if (elapsedT .ge. 3600) then
            call get_atmo_stability
            elapsedT = 0
        endif
        elapsedT = elapsedT + TIMESTEP

        conc%R4(:,:,:) = 0
        if (DEBUG) then
            flaming_mult%R4(:,:,:) = 0
            smoldering_mult%R4(:,:,:) = 0
        endif

        currWind = linear_interp(real(wxs(int(T/3600)+1)%windspd),real(wxs(int(T/3600)+2)%windspd))
        currDir = angle_interp(real(wxs(int(T/3600)+1)%winddir),real(wxs(int(T/3600)+2)%winddir))
        currTemp = linear_interp(real(wxs(int(T/3600)+1)%temp),real(wxs(int(T/3600)+2)%temp))

        C => emissions%head
        do k = 1 , emissions%numNodes
            do i = 1 , 2
                windAtHeight = currWind
                
                injectionHeight = 1
                prevInjectionHeight = 0
                do while (abs(injectionHeight - prevInjectionHeight)/injectionHeight .gt. INJECTION_HEIGHT_CONVERGENCE)
                    prevInjectionHeight = injectionHeight
                    injectionHeight = briggs_injection_height(&
                                        atmoStabilityClass,C%height,C%flin*(0.3+0.7*(i-1)),&
                                        windAtHeight/3.6,currTemp+273,at%cellsize)
                    windAtHeight = currWind * (injectionHeight / (C%height + RAWS_HEIGHT))**disp_coeffs(7)
                end do
                injection_heights(i) = injectionHeight
                winds(i)=windAtHeight
            enddo

            source=C%point
            source%x = source%x * ros%cellsize + ros%xllcorner
            source%y = source%y * ros%cellsize + ros%yllcorner

            emission_mults = get_emission_multipliers(T-at%R4(int(C%point%x), int(C%point%y),1),C%ros)
            if (DEBUG) then
                flaming_mult%R4(int(C%point%x), int(C%point%y),1) = emission_mults(1)
                smoldering_mult%R4(int(C%point%x), int(C%point%y),1) = emission_mults(2)
            endif

            !$OMP PARALLEL DO PRIVATE(j, destination, point) SCHEDULE(static)
            do i = 1 , dem%nrows
                do j = 1, dem%ncols
                    destination%x = j * dem%cellsize + dem%xllcorner
                    destination%y = i * dem%cellsize + dem%yllcorner
                
                    point = get_relative_coordinates(source, destination, currDir)
                
                    conc%R4(j,i,1) = conc%R4(j,i,1) + &
                    gaussian_dispersion_at_point(point,1.0 + dem%R4(j,i,1),C, dem%R4(j,i,1), &
                        emission_mults, injection_heights, winds)
                enddo
            enddo
            !$OMP END PARALLEL DO
            C => C%next
        end do

        call append_output(conc, trim(OUTPUTS_DIR)//'/'//'galini')
        conc%nbands = conc%nbands + 1
        if (DEBUG) then
            call append_output(flaming_mult, trim(OUTPUTS_DIR)//'/'//"flaming_mult")
            call append_output(smoldering_mult, trim(OUTPUTS_DIR)//'/'//"smoldering_mult")
            flaming_mult%nbands = flaming_mult%nbands + 1
            smoldering_mult%nbands = smoldering_mult%nbands + 1
        endif

        T = T + TIMESTEP    
    end do

    call finalise_output("galini", trim(DEM_FILENAME))
    if (DEBUG) then
        call finalise_output("flaming_mult", trim(FLIN_FILENAME))
        call finalise_output("smoldering_mult", trim(FLIN_FILENAME))
    endif

end program galini