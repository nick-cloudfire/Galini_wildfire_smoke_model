module galini_io

    use galini_vars

    implicit none

    contains

    subroutine parse_raster_input(filename, raster)
        type(RASTER_TYPE), intent(inout) :: raster
        character(*), intent(in) :: filename
        character(256) :: name, stem
        character(6) :: extension
        integer :: dot_pos, slash_pos

        print *, "READING FILE: ", trim(filename)

        dot_pos   = scan(trim(filename), '.', back=.true.)
        slash_pos = scan(trim(filename), '/', back=.true.)

        extension = trim(filename(dot_pos+1:))
        name      = trim(filename(1:dot_pos-1))          ! full path without extension
        stem      = trim(filename(slash_pos+1:dot_pos-1)) ! basename without extension

        if (extension .eq. 'tif') then
            call gtiff_to_bsq(trim(filename), trim(SCRATCH_DIR) // "/" // trim(stem) // ".bsq")
            call read_bsq(trim(SCRATCH_DIR) // "/" // trim(stem), raster)
        else if (extension .eq. 'bsq') then
            call read_bsq(trim(name), raster)
        else
            print *, "ERROR: ", filename, ": INVALID EXTENTION"
            stop
        endif

    end subroutine parse_raster_input

    subroutine clean_prev_run
        call execute_command_line("rm -rf "//OUTPUTS_DIR)
        call execute_command_line("rm -rf " // SCRATCH_DIR)
        call execute_command_line("mkdir -p " // SCRATCH_DIR // " " // OUTPUTS_DIR)
    end subroutine clean_prev_run

    subroutine append_output(raster, filename)
        type(RASTER_TYPE), intent(in) :: raster
        character(*), intent(in) :: filename
        logical :: exists
        integer :: i, j

        inquire(file=filename//".bsq", exist=exists)
        if (.not. exists) then
            open(13, file=filename//'.bsq', status='new', action='write', form='unformatted', access='stream')
        else
            open(13, file=filename//'.bsq', status='old', position='append', action='write', form='unformatted', access='stream')
        endif

        do i = 1, raster%nrows
            do j = 1 , raster%ncols
                if (raster%R4(j,i,1) .eq. 0.0) raster%R4(j,i,1) = raster%nodatavalue
                write(13) raster%R4(j,i,1)
            enddo
        enddo

        close(13)

        OPEN(15,FILE=filename//'.hdr',FORM='FORMATTED',STATUS='REPLACE')

        WRITE(15, *) 'BYTEORDER      ', "I"
        WRITE(15, *) 'LAYOUT         ', "bsq"
        WRITE(15, *) 'NROWS          ', raster%NROWS 
        WRITE(15, *) 'NCOLS          ', raster%NCOLS
        WRITE(15, *) 'NBANDS         ', raster%NBANDS
        WRITE(15, *) 'NBITS          ', raster%NBITS
        WRITE(15, *) 'BANDROWBYTES   ', raster%BANDROWBYTES  !4*RASTER%NCOLS
        WRITE(15, *) 'TOTALROWBYTES  ', raster%TOTALROWBYTES !4*RASTER%NBANDS*RASTER%NCOLS 
        WRITE(15, *) 'PIXELTYPE      ', TRIM(raster%PIXELTYPE)
        WRITE(15, *) 'XLLCORNER      ', raster%xllcorner
        WRITE(15, *) 'YLLCORNER      ', raster%yllcorner
        WRITE(15, *) 'XDIM           ', raster%CELLSIZE
        WRITE(15, *) 'YDIM           ', raster%CELLSIZE
        WRITE(15, *) 'NODATA         ', raster%nodatavalue
        CLOSE(15)


    end subroutine append_output

    subroutine finalise_output(filename, source_filename)
        character(*), intent(in) :: filename, source_filename

        call execute_command_line(trim(PATH_TO_GDAL)//'/'//'gdal_translate -co COMPRESS=DEFLATE -co ZLEVEL=9 ' // &
        trim(OUTPUTS_DIR)//'/'//filename//'.bsq ' // &
        trim(OUTPUTS_DIR)//'/'//filename//'.tif -a_srs EPSG:'//trim(dem_epsg))

        call execute_command_line('rm -f '//trim(OUTPUTS_DIR)//'/'//filename//'.bsq '//trim(OUTPUTS_DIR)//'/'//filename//'.hdr '// &
        trim(OUTPUTS_DIR)//'/'//filename//'.bsq.aux.xml ')
    end subroutine finalise_output

    function get_epsg(source_filename)
        character(5) :: get_epsg
        character(*), intent(in) :: source_filename
        integer :: locIndex, endIndex, IOS
        character(32) :: targetStr
        character(200) :: line
        call execute_command_line(trim(PATH_TO_GDAL) //'/'// 'gdalsrsinfo -o wkt '//source_filename//' > '// & 
        trim(SCRATCH_DIR)//'/srs.txt')

        open(16, file=trim(SCRATCH_DIR)//'/srs.txt', status='old', action='read')

        do ! until we run out of file 
            read(16, '(A)', IOSTAT=IOS) line
            IF (IOS .ne. 0) EXIT 

            targetStr = 'ID["EPSG",'
            locIndex = index(line,trim(targetStr))
            endIndex = index(line,trim(']]'))
            if (locIndex > 0) read(line(locIndex+len_trim(targetStr):endIndex-1),'(A)') get_epsg
        enddo
        close(16)
    end function get_epsg

    subroutine gtiff_to_bsq(gtiff, bsq)
        character(400) :: SHELLSTR
        character(*), intent(in) :: gtiff, bsq

        SHELLSTR = TRIM(PATH_TO_GDAL) // "/" // 'gdal_translate -of ENVI -co "INTERLEAVE=BSQ" ' // TRIM(gtiff) // " " // TRIM(bsq)
        WRITE(*,100) TRIM(SHELLSTR)
        CALL EXECUTE_COMMAND_LINE(TRIM(SHELLSTR))

        100 FORMAT(A)
    end subroutine gtiff_to_bsq

    subroutine read_bsq(filename, raster)
        character(*), intent(in) :: filename
        type(RASTER_TYPE), intent(inout) :: raster
        INTEGER :: IOS, iband, bandDataLength, IROW1

        REAL, ALLOCATABLE, DIMENSION(:) :: R4VALUES
        REAL, ALLOCATABLE, DIMENSION(:,:) :: R4TEMP
        INTEGER*2, ALLOCATABLE, DIMENSION(:) :: I2VALUES
        INTEGER*2, ALLOCATABLE, DIMENSION(:,:) :: I2TEMP

        call set_bsq_hdr_data

        if (trim(raster%pixeltype) .eq. 'Float32') then
            if (.not. associated(raster%R4)) allocate(raster%R4(1:raster%ncols, 1:raster%nrows, 1:raster%nbands))
            ALLOCATE(R4VALUES(1:raster%nrows*raster%ncols))
            ALLOCATE(R4TEMP(1:raster%ncols,1:raster%nrows))

            raster%R4 = int(raster%nodatavalue)
            
            inquire (iolength=bandDataLength) R4VALUES(:)

            OPEN(LUINPUT, FILE=TRIM(filename//'.bsq'), ACCESS='DIRECT', STATUS='OLD', RECL=bandDataLength, IOSTAT=IOS) 
            IF (IOS .GT. 0) THEN
                WRITE(*,*) 'Problem opening raster file ', TRIM(filename//'.bsq')
                STOP
            ENDIF
            do iband=1,raster%nbands
                read(LUINPUT, REC=IBAND,IOSTAT=IOS) R4VALUES(:)
                R4TEMP(:,:) = reshape(R4VALUES, (/raster%ncols, raster%nrows/))
                DO IROW1 = 1, raster%nrows
                    raster%R4(:,IROW1,iband) = R4TEMP(:,IROW1)
                ENDDO
            enddo
        else if (trim(raster%pixeltype) .eq. 'Int16') then
            if (.not. associated(raster%I2)) allocate(raster%I2(1:raster%ncols, 1:raster%nrows, 1:raster%nbands))
            if (.not. associated(raster%R4)) allocate(raster%R4(1:raster%ncols, 1:raster%nrows, 1:raster%nbands))
            ALLOCATE(I2VALUES(1:raster%nrows*raster%ncols))
            ALLOCATE(I2TEMP(1:raster%ncols,1:raster%nrows))

            raster%I2 = int(raster%nodatavalue, kind=2)
            
            inquire (iolength=bandDataLength) I2VALUES(:)

            OPEN(LUINPUT, FILE=TRIM(filename//'.bsq'), ACCESS='DIRECT', STATUS='OLD', RECL=bandDataLength, IOSTAT=IOS) 
            IF (IOS .GT. 0) THEN
                WRITE(*,*) 'Problem opening raster file ', TRIM(filename//'.bsq')
                STOP
            ENDIF
            do iband=1,raster%nbands
                read(LUINPUT, REC=IBAND,IOSTAT=IOS) I2VALUES(:)
                I2TEMP(:,:) = reshape(I2VALUES, (/raster%ncols, raster%nrows/))
                DO IROW1 = 1, raster%nrows
                    raster%I2(:,IROW1,iband) = I2TEMP(:,IROW1)
                ENDDO
            enddo

            raster%R4 = real(raster%I2)
        else
            print *, "Unsupported data type for ", filename, ' (',trim(raster%pixeltype),')'
            stop
        endif

        contains

        subroutine set_bsq_hdr_data
            INTEGER :: locIndex, endIndex
            character(400) :: line, command, targetStr

            command = trim(PATH_TO_GDAL)//'/'//"gdalinfo " // filename // '.bsq' // ' > '//trim(SCRATCH_DIR)//'/gdalinfo.txt'
            call execute_command_line(command)
            open(UNIT=10, FILE=trim(SCRATCH_DIR)//'/gdalinfo.txt', STATUS="OLD", ACTION='READ', IOSTAT=IOS)
            IF (IOS /= 0) THEN
                PRINT *, 'ERROR OPENING HDR FILE: ', filename//".hdr"
                STOP
            ENDIF

            raster%nbands = 0
            raster%byteorder = '0'
            do ! until we run out of file 
                read(10, '(A)', IOSTAT=IOS) line
                IF (IOS .ne. 0) EXIT 

                targetStr = "Band_"
                locIndex = index(line,trim(targetStr))
                endIndex = len_trim(line)
                if (locIndex > 0) raster%nbands = raster%nbands + 1

                targetStr="Lower Left  (  "
                locIndex = index(line,trim(targetStr))
                endIndex = index(line, ') (')
                if (locIndex > 0) read(line(locIndex+len_trim(targetStr):endIndex-1), *) raster%xllcorner, raster%yllcorner

                targetStr="Pixel Size = ("
                locIndex = index(line,trim(targetStr))
                endIndex = index(line,",")
                if (locIndex > 0) read(line(locIndex+len_trim(targetStr):endIndex-1),*) raster%cellsize
                
                targetStr="Size is "
                locIndex = index(line,trim(targetStr))
                endIndex = len_trim(line)
                if (locIndex > 0) read(line(locIndex+len_trim(targetStr):endIndex), *) raster%ncols, raster%nrows

                targetStr='INTERLEAVE='
                locIndex = index(line, trim(targetStr))
                endIndex = len_trim(line)
                if (locIndex > 0) raster%layout = line(locIndex+len_trim(targetStr):endIndex)

                targetStr='NoData Value='
                locIndex = index(line, trim(targetStr))
                endIndex = len_trim(line)
                if (locIndex > 0) read(line(locIndex+len_trim(targetStr):endIndex),*) raster%nodatavalue

                targetStr=' Type='
                locIndex = index(line, trim(targetStr))
                endIndex = index(line, ", ColorInterp")
                if (locIndex > 0 .and. endIndex > 0) raster%pixeltype = line(locIndex+len_trim(targetStr):endIndex-1)
            end do

            close(10, IOSTAT=IOS)

            if (trim(raster%pixeltype) .eq. "Int16") raster%nbits = 16
            if (trim(raster%pixeltype) .eq. "Float32") raster%nbits = 32

            raster%bandrowbytes  = (raster%nbits/8) * raster%ncols
            raster%totalrowbytes = raster%bandrowbytes * raster%nbands
 
        end subroutine set_bsq_hdr_data

    end subroutine read_bsq

    subroutine parse_wxs_input
        integer:: IOS, startIndex, endIndex, count
        character(400) :: line
        character(40), dimension(10) :: record

        print *, 'PARSING WEATHER FILE: ', WXS_FILENAME
        
        open(UNIT=20, FILE=trim(INPUTS_DIR) // '/' // trim(WXS_FILENAME), status='old', iostat=IOS)
        if (IOS .ne. 0) then
            print *, 'Problem opening weather file.'
            stop
        endif

        read(20, '(A)', IOSTAT=IOS) line
        startIndex=index(line,': ')
        endIndex=len_trim(line)
        do while (line(1:startIndex-1) .ne. 'RAWS_ELEVATION')
            read(20, '(A)', IOSTAT=IOS) line
            startIndex=index(line,': ')
            endIndex=len_trim(line)
        enddo
        read(line(startIndex+2:endIndex),*) raws_elevation

        record(1)=""
        do while (trim(record(1)) .ne. "Year")
            read(20, '(A)', IOSTAT=IOS) line
            read(line(1:index(trim(line),' ')),*)record(1)
        end do

        count = 1
        do  ! get number of weather records
            read(20, '(A)', IOSTAT=IOS) line
            if (IOS .ne. 0) exit
            count = count + 1
        end do

        allocate(wxs(1:count))
        rewind(20)
        record(1)=""
        do while (trim(record(1)) .ne. "Year")
            read(20, '(A)', IOSTAT=IOS) line
            read(line(1:index(trim(line),' ')),*)record(1)
        end do

        count=0
        do ! until we run out of file 
            read(20, '(A)', IOSTAT=IOS) line
            IF (IOS .ne. 0) EXIT 
            read(line, *) record
            count = count + 1
            read(record(1),*) wxs(count)%year
            read(record(2),*) wxs(count)%month
            read(record(3),*) wxs(count)%day
            read(record(4),*) wxs(count)%time
            read(record(5),*) wxs(count)%temp
            read(record(6),*) wxs(count)%rh
            read(record(7),*) wxs(count)%hrlypcp
            read(record(8),*) wxs(count)%windspd
            read(record(9),*) wxs(count)%winddir
            read(record(10),*) wxs(count)%cloudcov
        enddo

        close(20, IOSTAT=IOS)
    end subroutine parse_wxs_input



end module