module galini_atmoStab

    use galini_vars

    implicit none

    contains 

    subroutine get_atmo_stability
        real, dimension(2) :: sunrise_sunset
        real :: solar_elevation, currWindSpd
        integer :: currHour, DAY_OF_YEAR
        type(WXS_TYPE) :: wxs_curr
        ! values from https://www.ready.noaa.gov/READYpgclass.php
        wxs_curr = wxs(int(T/3600.0)+1)

        CALL GET_DAY_OF_YEAR(wxs_curr%year, wxs_curr%month, wxs_curr%day, DAY_OF_YEAR)        
        call get_sunrise_sunset(sunrise_sunset)

        currHour = wxs_curr%time/100
        currWindSpd = wxs_curr%windspd * 0.278

        if (currHour .lt. sunrise_sunset(1) + 1 .or. currHour .gt. sunrise_sunset(2) - 1) then !night
            if (currWindSpd .lt. 3.0) then
                if (wxs_curr%cloudcov .gt. 0.5) then
                    atmoStabilityClass = 'E'
                else
                    atmoStabilityClass = 'F'
                endif
            else if (currWindSpd .lt. 5.0) then
                if (wxs_curr%cloudcov .gt. 0.5) then
                    atmoStabilityClass = 'D'
                else
                    atmoStabilityClass = 'E'
                endif
            else
                atmoStabilityClass = 'D'
            end if
        else !day
            if (WXS_IN_UTC) then
                solar_elevation = solar_elevation_deg(DAY_OF_YEAR, wxs_curr%time/100, 0)
            else
                solar_elevation = solar_elevation_deg(DAY_OF_YEAR, wxs_curr%time/100, WXS_UTC_OFFSET)
            end if
            if (currWindSpd .lt. 2.0) then
                if (solar_elevation .gt. 60) then
                    atmoStabilityClass = 'A'
                else if (solar_elevation .gt. 35) then
                    atmoStabilityClass = 'B'
                else
                    atmoStabilityClass = 'B'
                endif
            else if (currWindSpd .lt. 3.0) then
                if (solar_elevation .gt. 60) then
                    atmoStabilityClass = 'A'
                else if (solar_elevation .gt. 35) then
                    atmoStabilityClass = 'B'
                else
                    atmoStabilityClass = 'c'
                endif
            else if (currWindSpd .lt. 5.0) then
                if (solar_elevation .gt. 60) then
                    atmoStabilityClass = 'B'
                else if (solar_elevation .gt. 35) then
                    atmoStabilityClass = 'C'
                else
                    atmoStabilityClass = 'C'
                endif
            else if (currWindSpd .lt. 6.0) then
                if (solar_elevation .gt. 60) then
                    atmoStabilityClass = 'C'
                else if (solar_elevation .gt. 35) then
                    atmoStabilityClass = 'C'
                else
                    atmoStabilityClass = 'D'
                endif
            else
                if (solar_elevation .gt. 60) then
                    atmoStabilityClass = 'C'
                else if (solar_elevation .gt. 35) then
                    atmoStabilityClass = 'D'
                else
                    atmoStabilityClass = 'D'
                endif
            end if
        endif
    end subroutine get_atmo_stability

    real function solar_elevation_deg(nday, hour, utc_offset_hours)
        integer, intent(in) :: nday
        integer, intent(in) :: hour
        integer, intent(in) :: utc_offset_hours

        real(8), parameter :: pi = 3.1415

        real(8) :: gamma
        real(8) :: eqtime_min
        real(8) :: decl_rad
        real(8) :: time_offset_min
        real(8) :: tst_min
        real(8) :: ha_deg, ha_rad
        real(8) :: lat_rad
        real(8) :: cos_zenith
        real(8) :: zenith_rad
        real(8) :: frac_hour

        frac_hour = dble(hour)

        ! Fractional year in radians, hour-accurate only
        gamma = 2.0d0*pi/365.0d0 * (dble(nday) - 1.0d0 + (frac_hour - 12.0d0)/24.0d0)

        ! Equation of time in minutes
        eqtime_min = 229.18d0 * ( &
            0.000075d0 &
            + 0.001868d0*cos(gamma) &
            - 0.032077d0*sin(gamma) &
            - 0.014615d0*cos(2.0d0*gamma) &
            - 0.040849d0*sin(2.0d0*gamma) )

        ! Solar declination in radians
        decl_rad = &
            0.006918d0 &
            - 0.399912d0*cos(gamma) &
            + 0.070257d0*sin(gamma) &
            - 0.006758d0*cos(2.0d0*gamma) &
            + 0.000907d0*sin(2.0d0*gamma) &
            - 0.002697d0*cos(3.0d0*gamma) &
            + 0.001480d0*sin(3.0d0*gamma)

        ! Time offset in minutes
        ! lon_deg: east positive, west negative
        time_offset_min = eqtime_min + 4.0d0*LON - 60.0d0*utc_offset_hours

        ! True solar time in minutes
        tst_min = frac_hour*60.0d0 + time_offset_min
        tst_min = modulo(tst_min, 1440.0d0)

        ! Hour angle in degrees
        ha_deg = tst_min/4.0d0 - 180.0d0
        ha_rad = ha_deg * pi / 180.0d0
        print *, "DEBUG solar: nday=", nday, " hour=", hour, " LON=", LON, " LAT=", LAT, &
                 " utc_off=", utc_offset_hours, " tst=", tst_min, " ha_deg=", ha_deg, &
                 " decl_deg=", decl_rad*180.0d0/pi

        lat_rad = LAT * pi / 180.0d0

        cos_zenith = sin(lat_rad)*sin(decl_rad) + cos(lat_rad)*cos(decl_rad)*cos(ha_rad)
        cos_zenith = max(-1.0d0, min(1.0d0, cos_zenith))

        zenith_rad = acos(cos_zenith)

        solar_elevation_deg = 90.0d0 - zenith_rad * 180.0d0 / pi
    end function solar_elevation_deg

    subroutine GET_DAY_OF_YEAR(year, month, day, day_of_year)
        integer*2, intent(in) :: year, month, day
        integer, intent(out) :: day_of_year
        integer :: i
        integer, dimension(12) :: mdays

        mdays = (/31,28,31,30,31,30,31,31,30,31,30,31/)

        if ((mod(year,4) .EQ. 0)) mdays(2) = 29

        day_of_year = day
        do i = 1, month-1
            day_of_year = day_of_year + mdays(i)
        end do

    end subroutine GET_DAY_OF_YEAR

    subroutine GET_HOUR_OF_YEAR(hour, day_of_year, hour_of_year)
        integer, intent(in) :: day_of_year, hour
        integer, intent(out) :: hour_of_year

        hour_of_year = day_of_year * 24 + hour
    end subroutine GET_HOUR_OF_YEAR


    subroutine get_sunrise_sunset(sunrise_sunset)
        real, dimension(2), intent(out) :: sunrise_sunset
        !stolen from ELMFIRE because just look at it
        LOGICAL :: LEAPYEAR
        INTEGER :: DAY_OF_YEAR
        REAL :: DAYS_PER_YEAR, GAMMA, EQTIME, DECL, HA_SUNRISE, LAT_RAD, LON_RAD, &
                SUNRISE_MIN_UTC, SUNRISE_H_UTC, SUNSET_MIN_UTC, HA_SUNSET, SUNSET_H_UTC, PI

        PI = 3.1415

        CALL GET_DAY_OF_YEAR(wxs(int(T/3600)+1)%year, wxs(int(T/3600)+1)%month, wxs(int(T/3600)+1)%day, DAY_OF_YEAR)

        LON_RAD = LON * PI / 180.
        LAT_RAD = LAT * PI / 180.

        LEAPYEAR = .FALSE.
        IF (MOD(wxs(int(T/3600)+1)%year,4) .EQ. 0) LEAPYEAR = .TRUE.
        DAYS_PER_YEAR = 365.
        IF (LEAPYEAR) DAYS_PER_YEAR = 366.

        GAMMA = 2.0 * (PI/DAYS_PER_YEAR) * (DAY_OF_YEAR - 1)

        EQTIME = 229.18 * ( 0.000075 + 0.001868*COS(GAMMA) - 0.032077*SIN(GAMMA) - &
        0.014615*COS(2.*GAMMA) - 0.040849*SIN(2.*GAMMA) )
        DECL   = 0.006918 - 0.399912*COS(GAMMA) + 0.070257*SIN(GAMMA) - 0.006758*COS(2.*GAMMA) + &
        0.000907*SIN(2.*GAMMA) - 0.002697*COS(3.*GAMMA) + 0.00148*SIN(3.*GAMMA)

        HA_SUNRISE = ACOS( COS(90.833*PI/180) / (COS(LAT_RAD)*COS(DECL)) -TAN(LAT_RAD)*TAN(DECL) )
        SUNRISE_MIN_UTC = 720. - 4.*(LON + HA_SUNRISE*180./PI) - EQTIME
        SUNRISE_H_UTC = SUNRISE_MIN_UTC / 60.

        HA_SUNSET = -HA_SUNRISE
        SUNSET_MIN_UTC = 720. - 4.*(LON + HA_SUNSET*180./PI) - EQTIME
        SUNSET_H_UTC = SUNSET_MIN_UTC / 60.

        if (WXS_IN_UTC) then
            sunrise_sunset(1) = SUNRISE_H_UTC
            sunrise_sunset(2) = SUNSET_H_UTC
        else
            sunrise_sunset(1) = SUNRISE_H_UTC + WXS_UTC_OFFSET
            sunrise_sunset(2) = SUNSET_H_UTC + WXS_UTC_OFFSET
        end if

    end subroutine get_sunrise_sunset

    SUBROUTINE XY_TO_LATLON(X, Y)
        REAL, INTENT(IN)  :: X, Y              ! projected coordinates (meters)

        INTEGER :: Z
        CHARACTER(256) :: SHELLSTR, TMPIN, TMPOUT
        INTEGER :: LUIN, LUOUT, IOS

        TMPIN  = TRIM(SCRATCH_DIR) // 'gdal_xy_to_ll_in.txt'
        TMPOUT = TRIM(SCRATCH_DIR) // 'gdal_xy_to_ll_out.txt'

        OPEN(NEWUNIT=LUIN, FILE=TMPIN, STATUS='REPLACE', ACTION='WRITE', IOSTAT=IOS)
        WRITE(LUIN,'(F24.8,1X,F24.8)') X, Y
        CLOSE(LUIN)

        SHELLSTR = TRIM(PATH_TO_GDAL) // 'gdaltransform -s_srs EPSG:"' // TRIM(fire_epsg) // '"' // &
                    ' -t_srs EPSG:4326 < ' // TRIM(TMPIN) // ' > ' // TRIM(TMPOUT)
        CALL EXECUTE_COMMAND_LINE(TRIM(SHELLSTR), EXITSTAT=IOS)

        ! 3. Read lon, lat, z from output file
        OPEN(NEWUNIT=LUOUT, FILE=TMPOUT, STATUS='OLD', ACTION='READ', IOSTAT=IOS)
        READ(LUOUT,*,IOSTAT=IOS) LON, LAT, Z
        CLOSE(LUOUT)

        CALL EXECUTE_COMMAND_LINE('rm -f ' // TRIM(TMPIN)  // ' ' // TRIM(TMPOUT))
    END SUBROUTINE XY_TO_LATLON

end module galini_atmoStab