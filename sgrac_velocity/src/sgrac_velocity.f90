program sgrac_velocity
  ! Prepare a triangular rupture mesh for a later first-arrival calculation.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit
  use generic, only: pr, pin, infinity
  use forparse, only: parse_arg, parse_ok
  use sgrac_vtk_field_io, only: line_len, read_vtk_mesh_and_lines, write_added_mesh_scalars
  implicit none

  character(len=256) :: infile, outfile, law, velocity_arg, source_arg
  character(len=line_len), allocatable :: lines(:)
  integer :: status, source, nlines, npoints, ncells, geometry_end
  integer(pin), allocatable :: cell(:,:)
  real(pr) :: velocity_value
  real(pr), allocatable :: px(:), py(:), pz(:), velocity(:), rupt_time(:)

  infile = '-'
  outfile = '-'
  status = parse_arg('in', infile)
  status = parse_arg('out', outfile)

  status = parse_arg('type', law)
  if (status /= parse_ok) call fail('provide type=constant')
  if (law /= 'constant') call fail('unsupported velocity law; use type=constant')

  ! Read the forparse value at mesh precision.
  status = parse_arg('velocity', velocity_arg)
  if (status /= parse_ok) call fail('provide velocity=<m/s>')
  if (verify(trim(velocity_arg), '0123456789+-.eEdD') /= 0) call fail('velocity must be finite and strictly positive')
  read(velocity_arg, *, iostat=status) velocity_value
  if (status /= 0) call fail('velocity must be finite and strictly positive')
  if (.not. ieee_is_finite(velocity_value)) call fail('velocity must be finite and strictly positive')
  if (velocity_value <= 0._pr) call fail('velocity must be finite and strictly positive')

  ! The command-line source is a Fortran 1-based position in POINTS order.
  status = parse_arg('source', source_arg)
  if (status /= parse_ok) call fail('provide source=<1-based node index>')
  if (verify(trim(source_arg), '0123456789+-') /= 0) call fail('source must be an integer')
  read(source_arg, *, iostat=status) source
  if (status /= 0) call fail('source must be an integer')

  call read_vtk_mesh_and_lines(infile, lines, nlines, px, py, pz, cell, npoints, ncells, geometry_end)
  if (source < 1 .or. source > npoints) then
     write(error_unit,'(a,i0,a,i0)') 'sgrac-velocity: source ', source, ' outside valid range 1..', npoints
     stop 1
  endif

  ! Propagation speed belongs to each triangle, while arrival time belongs to each node.
  ! trilat-time uses the finite sentinel from generic for nodes awaiting a first arrival.
  allocate(velocity(ncells), rupt_time(npoints))
  velocity(:) = velocity_value
  rupt_time(:) = infinity
  rupt_time(source) = 0._pr

  ! Preserve geometry, slip and other attributes for downstream source-processing stages.
  call write_added_mesh_scalars(outfile, lines, nlines, geometry_end, 'velocity', velocity, 'rupt_time', rupt_time)

contains

  subroutine fail(message)
    character(*), intent(in) :: message

    write(error_unit,'(a)') 'sgrac-velocity: '//message
    stop 1
  end subroutine fail

end program sgrac_velocity
