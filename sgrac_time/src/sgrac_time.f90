program sgrac_time
  ! Compute first arrivals from the mesh and initial conditions supplied upstream.
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit
  use generic, only: pr, infinity, verbose
  use forparse, only: parse_arg
  use lists, only: containern
  use lat_mesh, only: mesh, compnton, free_nton
  use lat_time, only: diff, kappa, mode
  use time, only: timeonevsall2d
  use sgrac_vtk_field_io, only: line_len, scalar_records, read_vtk_mesh_and_lines, &
                               read_required_mesh_scalars, write_updated_scalar_values
  implicit none

  ! Match the source cutoff used by timeonevsall2d.
  real(pr), parameter :: source_limit = 0.9_pr * infinity
  character(len=256) :: infile, outfile
  character(len=line_len), allocatable :: lines(:)
  integer :: status, nlines, geometry_end, unreached
  type(mesh) :: amesh
  type(diff) :: adiff
  type(containern), allocatable :: nton(:)
  type(scalar_records) :: arrival_records
  real(pr), allocatable :: velocity(:), rupt_time(:)

  infile = '-'
  outfile = '-'
  status = parse_arg('in', infile)
  status = parse_arg('out', outfile)

  call read_vtk_mesh_and_lines(infile, lines, nlines, amesh%px, amesh%py, amesh%pz, amesh%cell, &
                               amesh%nnodes, amesh%ncells, geometry_end)

  ! Speeds belong to triangles. The node times are the kernel's initial conditions,
  ! including any initialized nodes with different start times.
  allocate(velocity(amesh%ncells), rupt_time(amesh%nnodes))
  call read_required_mesh_scalars(lines, nlines, geometry_end, 'velocity', amesh%ncells, velocity, &
                                 'rupt_time', amesh%nnodes, rupt_time, arrival_records)
  if (any(.not. ieee_is_finite(velocity))) call fail('velocity must be finite and strictly positive')
  if (any(velocity <= 0._pr)) call fail('velocity must be finite and strictly positive')
  if (any(.not. ieee_is_finite(rupt_time))) call fail('initial rupt_time must be finite')
  if (any(rupt_time < 0._pr .or. (rupt_time > source_limit .and. rupt_time /= infinity))) &
     call fail('initial rupt_time must be a nonnegative source time or the trilat-time sentinel')
  if (.not. any(rupt_time <= source_limit)) call fail('rupt_time has no initialized source node')

  ! Build the kernel's node-to-node adjacency and edge records directly so
  ! the input initial conditions reach the solver intact.
  allocate(nton(amesh%nnodes))
  verbose = 0
  call compnton(amesh, nton)
  ! Scotia uses fast mode, a single propagation pass without secondary diffraction passes.
  adiff%fast = .true.
  adiff%ndiffnodes = 0
  call timeonevsall2d(amesh, velocity, rupt_time, nton, adiff)
  call free_nton(nton)
  deallocate(nton)
  if (allocated(kappa)) deallocate(kappa)
  if (allocated(mode)) deallocate(mode)

  if (any(.not. ieee_is_finite(rupt_time))) call fail('trilat-time returned nonfinite rupture times')
  if (any(rupt_time < 0._pr .or. rupt_time > infinity)) call fail('trilat-time returned out-of-range rupture times')
  unreached = count(rupt_time == infinity)
  if (unreached > 0) write(error_unit,'(a,i0,a)') 'sgrac-time: ', unreached, ' node(s) remain unreached'

  ! Copy the original VTK records around the updated values to preserve
  ! geometry, slip, velocity and any unrelated attributes and metadata.
  call write_updated_scalar_values(outfile, lines, nlines, arrival_records, rupt_time)

contains

  subroutine fail(message)
    character(*), intent(in) :: message

    write(error_unit,'(a)') 'sgrac-time: '//message
    stop 1
  end subroutine fail
end program sgrac_time
