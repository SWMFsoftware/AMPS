! Batch adapter for the unmodified NRL HWM14 single-precision API.
! Input begins with a row count, followed by rows of YYDDD, UTC seconds,
! declared altitude in km, geodetic latitude and longitude in degrees,
! and current GFZ three-hour ap. Wind outputs are north/east in m/s.
program hwm14_points
  use, intrinsic :: iso_fortran_env, only: input_unit, output_unit, real32, int32, iostat_end
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  integer :: point_count, point, rc
  integer(int32) :: iyd
  real(real32) :: seconds, altitude_km, latitude, longitude, ap_value
  real(real32) :: ap(2), quiet(2), total(2)
  character(1) :: extra_input
  external :: hwm14

  read(input_unit,*,iostat=rc) point_count
  if (rc /= 0) error stop 'Bad HWM14 point count'
  if (point_count <= 0) error stop 'Empty HWM14 point batch'
  do point=1,point_count
    read(input_unit,*,iostat=rc) iyd, seconds, altitude_km, latitude, longitude, ap_value
    if (rc /= 0) error stop 'Malformed HWM14 point'
    if (.not.all(ieee_is_finite([seconds, altitude_km, latitude, longitude, ap_value]))) &
      error stop 'Nonfinite HWM14 argument'
    if (seconds < 0 .or. seconds >= 86400 .or. altitude_km < 0) error stop 'Invalid HWM14 time or altitude'
    if (abs(latitude) > 90 .or. abs(longitude) > 180) error stop 'Invalid HWM14 geodetic location'
    if (mod(iyd,1000) < 1 .or. mod(iyd,1000) > 366 .or. ap_value < 0 .or. ap_value > 400) &
      error stop 'Invalid HWM14 day or ap'
    ! hwm14 refreshes the quiet latitude state before calling its own
    ! disturbance routine. Never call dwm07 directly in this process.
    ! Zero ap includes the disturbance at Kp=0. A negative ap requests
    ! a quiet-only calculation. STL and F10.7 are unused by HWM14.
    ap=[0.0_real32,-1.0_real32]
    call hwm14(iyd,seconds,altitude_km,latitude,longitude,0.0_real32,0.0_real32,0.0_real32,ap,quiet)
    ap(2)=ap_value
    call hwm14(iyd,seconds,altitude_km,latitude,longitude,0.0_real32,0.0_real32,0.0_real32,ap,total)
    if (.not.all(ieee_is_finite([quiet,total]))) error stop 'Nonfinite HWM14 winds'
    write(output_unit,'(I0,4(1X,ES17.9E3))') point, quiet, total
  end do
  read(input_unit,*,iostat=rc) extra_input
  if (rc /= iostat_end) error stop 'Unexpected trailing HWM14 input'
end program hwm14_points
