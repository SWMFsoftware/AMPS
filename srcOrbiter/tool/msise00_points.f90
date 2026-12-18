! Read NRLMSISE-00 source inputs in the archived GOCE driver order.
! Link against the NRL source as built by goce_oxygen_coverage.py.
program msise00_points
    use, intrinsic :: iso_fortran_env, only: input_unit, iostat_end
    implicit none
    integer :: status, doy
    real :: sec, alt_km, lat_deg, lon_deg, local_time_h, f107a, f107
    real :: ap(7), switches(25), density(9), temperature(2)
    external :: GTD7, METERS, TSELEC

    switches = 1.0
    switches(9) = -1.0  ! Use the seven Ap history inputs.
    call TSELEC(switches)
    call METERS(.true.)  ! Densities in m^-3 and aggregate mass in kg/m^3.

    do
        read(input_unit, *, iostat=status) doy, sec, alt_km, lat_deg, lon_deg, f107a, f107, ap
        if (status == iostat_end) exit
        if (status /= 0) error stop "Invalid NRLMSISE-00 point input"
        ! Use the mean solar-time relation documented in GTD7. The
        ! UT, longitude and solar-time inputs must remain consistent.
        lon_deg = modulo(lon_deg, 360.0)
        local_time_h = sec / 3600.0 + lon_deg / 15.0
        call GTD7(doy, sec, alt_km, lat_deg, lon_deg, local_time_h, f107a, f107, ap, 48, density, temperature)
        ! Native member order, including Ar and anomalous oxygen.
        write(*, '(11(ES25.16E3,1X))') density, temperature
    end do
end program
