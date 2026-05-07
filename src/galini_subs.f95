module galini_subs

    use galini_vars

    implicit none

    contains

    

    function briggs_injection_height(atmoStabilityIndex, elevation_m, flin_kWm, windMag_ms, temp_K, cellsize_m)
        character(1), intent(in) :: atmoStabilityIndex ! char A-F
        real, intent(in) :: elevation_m, flin_kWm, windMag_ms, temp_K, cellsize_m
        real :: briggs_injection_height
        real :: F, d_theta, S, hFLW, hFS, hFNUS, wind

        wind = max(windMag_ms, 0.5) ! so solutions dont blow up

        F =  8.8021 * flin_kWm * cellsize_m * 0.001
        d_theta = 0
        if (atmoStabilityIndex .eq. 'E') d_theta = 0.01
        if (atmoStabilityIndex .eq. 'F') d_theta = 0.02

        if (F<=51.6) then
            hFNUS = 21.425 * (F ** 0.75) / wind   ! H Final, Unstable
        else
            hFNUS = 38.710 * (F ** 0.6) / wind
        endif 

        if (d_theta > 0.001) then
            S = 9.80665 * d_theta / temp_K                      
            hFLW = 5*(F**0.25)*(S**(-0.375))                ! H Final, light wind
            hFS = 2.4 * (F / (wind * S)) ** 0.333     ! H Final, stable
            briggs_injection_height = min(hFS, hFLW, hFNUS) + elevation_m
        else
            briggs_injection_height = hFNUS + elevation_m
        endif
    end function briggs_injection_height

    function hellmann_adjusted_wind(windSpeed, height, weatherHeight)
        real, intent(in) :: windSpeed, height, weatherHeight
        real :: hellmannExponent
        real :: hellmann_adjusted_wind

        select case (atmoStabilityClass) 
            case ('A':'B')
                hellmannExponent = 0.27
            case ('C':'D')
                hellmannExponent = 0.34
            case ('E':'F')
                hellmannExponent = 0.60
            case default
                hellmannExponent = 0.0
        end select

        hellmann_adjusted_wind = windSpeed * (height / weatherHeight)**hellmannExponent

    end function hellmann_adjusted_wind

    function get_dispersion_coefficients(surfaceRoughness)

        real, dimension(7) :: get_dispersion_coefficients ! y1, y2, y3, z1, z2, z3, p
        character(5), intent(in) :: surfaceRoughness

        select case (surfaceRoughness)
        case ("rural")
            select case (atmoStabilityClass)
            case ('A')
                get_dispersion_coefficients = [0.22, 0.0001, -0.5, 0.20, 0.0,    0.0,  0.07]
            case ('B')
                get_dispersion_coefficients = [0.16, 0.0001, -0.5, 0.12, 0.0,    0.0,  0.07]
            case ('C')
                get_dispersion_coefficients = [0.11, 0.0010, -0.5, 0.08, 0.0002, -0.5, 0.10]
            case ('D')
                get_dispersion_coefficients = [0.08, 0.0001, -0.5, 0.06, 0.0015, -0.5, 0.15]
            case ('E')
                get_dispersion_coefficients = [0.06, 0.0001, -0.5, 0.03, 0.0003, -1.0, 0.35]
            case ('F')
                get_dispersion_coefficients = [0.04, 0.0010, -0.5, 0.016,0.0003, -1.0, 0.55]
            case default
                error stop 'Invalid stability class'
            end select

        case ('urban')
            select case (atmoStabilityClass)
            case ('A':'B')
                get_dispersion_coefficients = [0.32, 0.0004, -0.5, 0.24, 0.0001,  0.5, 0.15]
            case ('C')
                get_dispersion_coefficients = [0.22, 0.0004, -0.5, 0.20, 0.0,     0.0, 0.20]
            case ('D')
                get_dispersion_coefficients = [0.16, 0.0004, -0.5, 0.20, 0.0003, -0.5, 0.25]
            case ('E':'F')
                get_dispersion_coefficients = [0.11, 0.0004, -0.5, 0.08, 0.0015, -0.5, 0.30]
            case default
                error stop 'Invalid stability class'
            end select
        case default
            error stop 'Invalid surface roughness'
        end select

    end function get_dispersion_coefficients

    function gaussian_dispersion_at_point(point, z, source, targetHeight, emission_mults, injectionheights, winds)
        type(POINT_TYPE), intent(in) :: point
        type(NODE), intent(in) :: source
        real, intent(in), dimension(2) :: emission_mults, injectionHeights, winds
        real, intent(in) :: z, targetHeight
        real :: gaussian_dispersion_at_point

        if (point%x .le. 0) then
            gaussian_dispersion_at_point = 0
            return
        endif
        
        !flaming
        gaussian_dispersion_at_point = emission_mults(1) * gaussian_eqn(injectionHeights(1), winds(1), source%mdot_flaming)
        
        !smoldering
        gaussian_dispersion_at_point = gaussian_dispersion_at_point + &
                                       emission_mults(2) * gaussian_eqn(injectionHeights(2), winds(2), source%mdot_smoldering)

        
        contains

        function gaussian_eqn(injection, wind_in, mdot)
            real, intent(in) :: injection, wind_in, mdot
            real :: sigma_y, sigma_z, gaussian_eqn
            sigma_y = disp_coeffs(1) * point%x * (1 + disp_coeffs(2)*point%x)**disp_coeffs(3)
            sigma_z = disp_coeffs(4) * point%x * (1 + disp_coeffs(5)*point%x)**disp_coeffs(6)
            gaussian_eqn = (mdot / (6.28 * wind_in * sigma_y * sigma_z)) * &
                            exp(-point%y**2/(2*sigma_y**2)) * &
                            (exp(-(z - injection)**2/(2*sigma_z**2)) + &
                            exp(-(z + injection - 2*targetHeight)**2/(2*sigma_z**2)))
        end function gaussian_eqn
    
    end function gaussian_dispersion_at_point

    function get_relative_coordinates(source, dest, winddir)
        type(POINT_TYPE), intent(in):: source, dest
        real, intent(in) :: winddir
        type(POINT_TYPE) :: get_relative_coordinates
        real :: theta

        theta = (270.0 - winddir)*3.14159265/180
        
        get_relative_coordinates%x = (dest%x-source%x)*cos(theta) - (dest%y-source%y)*sin(theta)
        get_relative_coordinates%y = (dest%x-source%x)*sin(theta) + (dest%y-source%y)*cos(theta)

    end function get_relative_coordinates

    function get_emission_multipliers(relative_t, ros_mmin)
        real, intent(in):: ros_mmin, relative_t
        real, dimension(2) :: get_emission_multipliers
        real :: ros_ms

        ros_ms = ros_mmin / 60.0 ! to m/s

        if (relative_t .lt. FLAMING_TIME) then
            get_emission_multipliers(1) = (relative_t/FLAMING_TIME) * ros_ms * FLAMING_TIME / at%cellsize
            get_emission_multipliers(2) = 0
        else if (relative_t .lt. at%cellsize/ros_ms) then
            get_emission_multipliers(1) = ros_ms * FLAMING_TIME / at%cellsize
            get_emission_multipliers(2) = (relative_t-FLAMING_TIME)/(at%cellsize/ros_ms) * ros_ms * SMOLDERING_TIME / at%cellsize
        else if (relative_t .lt. FLAMING_TIME + at%cellsize/ros_ms) then
            get_emission_multipliers(1) = (FLAMING_TIME - (relative_t-at%cellsize/ros_ms))/FLAMING_TIME * ros_ms * FLAMING_TIME / &
                                         at%cellsize
            get_emission_multipliers(2) = (relative_t-FLAMING_TIME)/(at%cellsize/ros_ms) * ros_ms * SMOLDERING_TIME / at%cellsize
        else if (relative_t .lt. FLAMING_TIME + SMOLDERING_TIME) then
            get_emission_multipliers(1) = 0
            get_emission_multipliers(2) = ros_ms * SMOLDERING_TIME / at%cellsize
        else if (relative_t .lt. FLAMING_TIME + SMOLDERING_TIME + at%cellsize/ros_ms) then
            get_emission_multipliers(1) = 0
            get_emission_multipliers(2) = (FLAMING_TIME + SMOLDERING_TIME + at%cellsize/ros_ms-relative_t)/(at%cellsize/ros_ms) * &
            ros_ms * SMOLDERING_TIME / at%cellsize
        else
            get_emission_multipliers(1) = 0
            get_emission_multipliers(2) = 0
        endif
        get_emission_multipliers(1) = min(get_emission_multipliers(1),1.0)
        get_emission_multipliers(2) = min(get_emission_multipliers(2),1.0)

    end function get_emission_multipliers

    subroutine get_emitting_points
        integer :: row, col
        type(POINT_TYPE) :: emitpoint

        call clear_emissions

        do row = 1, at%nrows
            do col = 1, at%ncols
                if (at%R4(col,row,1) .lt. T .and. at%R4(col,row,1) .ne. at%nodatavalue .and. &
                flin%R4(col,row,1) .gt. 0.0 .and. ros%R4(col,row,1) .gt. 0.0 .and. &
                T - at%R4(col,row,1) .lt. FLAMING_TIME + SMOLDERING_TIME + at%cellsize/(ros%R4(col,row,1)/60) ) then
                    emitpoint%x=col
                    emitpoint%y=row
                    call append(emissions, emitpoint)
                endif
            ENDDO
        enddo
    end subroutine get_emitting_points

    subroutine clear_emissions
        type(NODE), pointer :: C, next
        integer :: i

        C => emissions%HEAD
        do i = 1, emissions%numNodes
            next => C%NEXT
            deallocate(C)
            c => next
        enddo
        emissions%numNodes = 0
    end subroutine clear_emissions

    subroutine calc_max_emission_rates
        real :: wet_wood_calorific_value, CELLENERGYRELEASE
        type(NODE), POINTER :: C
        integer :: i
        
        C => emissions%HEAD
        do i = 1, emissions%numNodes
            wet_wood_calorific_value = DRY_WOOD_CALORIFIC_VALUE*(1-C%M10/100)-2.44*C%M10/100
            CELLENERGYRELEASE = 0.06*(C%flin) * at%cellsize**2 / (C%ros / 60)
            C%mdot_flaming = PM_EMISSION_FACTOR_FLAMING * CELLENERGYRELEASE / wet_wood_calorific_value 
            C%mdot_smoldering = 0.43 * PM_EMISSION_FACTOR_SMOLDERING * CELLENERGYRELEASE / wet_wood_calorific_value
            C => C%NEXT

        enddo
    end subroutine calc_max_emission_rates
        
    subroutine append(dll, point)
        type(DLL_TYPE), intent(inout) :: dll
        type(POINT_TYPE), intent(in) :: point
        type(NODE), pointer :: new

        dll%numNodes = dll%numNodes + 1

        allocate(new)

        new%point = point
        new%next => null()
        new%height = dem_fire%R4(int(point%x), int(point%y), 1)
        new%mdot_flaming = 0
        new%mdot_smoldering = 0
        if (m10%nbands .gt. 1) then
            new%M10 = linear_interp(m10%R4(int(point%x), int(point%y), int(T/3600.0)+1),& 
                                    m10%R4(int(point%x), int(point%y), int(T/3600.0)+2))
        else
            new%M10 = m10%R4(int(point%x), int(point%y),1)
        endif
        new%flin = flin%R4(int(point%x), int(point%y), 1)
        new%ros = ros%R4(int(point%x), int(point%y), 1)

        if (dll%numNodes .eq. 1) then
            dll%HEAD => new
            dll%TAIL => new
            new%prev => null()
        else
            dll%TAIL%next => new
            new%prev => dll%TAIL
            dll%tail => new
        endif

    end subroutine append

    function linear_interp(v1, v2)
        real, intent(in) :: v1, v2
        real :: linear_interp

        linear_interp = v1 + (v2-v1)*mod(T,3600.0)/3600.0
    end function linear_interp

    function angle_interp(a1, a2)
        real, intent(in) :: a1, a2
        real :: angle_interp, diff
        ! shortest-path difference, wrapped into [-180, 180]
        diff = mod(a2 - a1 + 540.0, 360.0) - 180.0
        angle_interp = mod(a1 + diff * mod(T,3600.0)/3600.0 + 360.0, 360.0)
    end function angle_interp

end module galini_subs