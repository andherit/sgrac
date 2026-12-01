program sgrac_extract
  use, intrinsic :: iso_fortran_env, only: error_unit
  use generic
  use forparse
  use sgrac_vtk_extract_io
  implicit none

  character(len=256) :: infile, outfile, field
  integer :: ierr, value, npoints, ncells, nchild_points, nchild_cells
  integer :: i, j, icell, source_count, source_indexes(2), ordered_count, node
  real(pr), allocatable :: px(:), py(:), pz(:), child_px(:), child_py(:), child_pz(:)
  real(pr), allocatable :: dg_f1(:), dg_f2(:)
  integer(pin), allocatable :: cell(:,:), child_cell(:,:), field_values(:), old2new(:)
  logical, allocatable :: selected(:), used(:), ordered(:)
  logical :: metadata_present, has_foci_distances

  infile = '-'
  outfile = '-'
  field = 'mask'
  value = 1

  ierr = parse_arg('in', infile)
  ierr = parse_arg('out', outfile)
  ierr = parse_arg('field', field)
  ierr = parse_arg('value', value)
  if (ierr == PARSE_TYPE_ERROR) then
     write(error_unit,'(a)') 'sgrac-extract: invalid value=<integer>'
     stop 1
  endif

  call read_parent_vtk(trim(infile), trim(field), px, py, pz, cell, field_values, npoints, ncells, &
                       metadata_present, source_count, source_indexes, dg_f1, dg_f2, has_foci_distances)

  allocate(selected(ncells), used(npoints), old2new(npoints), ordered(npoints))
  selected = field_values == int(value, pin)
  nchild_cells = count(selected)
  if (nchild_cells == 0) then
     write(error_unit,'(a,a,a,i0)') 'sgrac-extract: no cells selected for field ', trim(field), ' value ', value
     stop 1
  endif

  used = .false.
  do i=1,ncells
     if (.not. selected(i)) cycle
     do j=1,3
        if (cell(i,j) < 1 .or. cell(i,j) > npoints) then
           write(error_unit,'(a,i0)') 'sgrac-extract: cell references invalid parent node ', cell(i,j)
           stop 1
        endif
        used(cell(i,j)) = .true.
     enddo
  enddo

  ! Source indexes are deliberately promoted to the front of the child mesh.
  ! This gives downstream filters a stable convention: source 1 is child node
  ! 1 (VTK id 0), and foci 1/2 are child nodes 1/2.  The remaining nodes keep
  ! the historical ascending-parent-index order.
  ordered = .false.
  old2new = 0_pin
  ordered_count = 0
  if (metadata_present .and. (source_count == 1 .or. source_count == 2)) then
     do i=1,source_count
        node = source_indexes(i)
        if (node < 1 .or. node > npoints) stop 'sgrac-extract: source metadata node is outside parent mesh'
        if (.not. used(node)) stop 'sgrac-extract: source metadata node is absent from selected mesh'
        if (.not. ordered(node)) then
           ordered_count = ordered_count + 1
           old2new(node) = int(ordered_count, pin)
           ordered(node) = .true.
        endif
     enddo
  else if (metadata_present .and. source_count /= 0) then
     stop 'sgrac-extract: unsupported distance_source_count in metadata'
  endif

  ! For foci ellipses, choose a discrete midpoint after the two foci.  We
  ! first restrict to nearly equidistant nodes, then minimize d1+d2.  The
  ! tolerance is one percent of the focus separation, with a small numerical
  ! floor; if the mesh has no such node, the closest-to-equal node is used.
  if (metadata_present .and. source_count == 2) then
     if (.not. has_foci_distances) stop 'sgrac-extract: foci metadata requires dg_f1 and dg_f2 point fields'
     call choose_foci_midpoint(used, dg_f1, dg_f2, source_indexes, node)
     if (.not. ordered(node)) then
        ordered_count = ordered_count + 1
        old2new(node) = int(ordered_count, pin)
        ordered(node) = .true.
     endif
  endif

  nchild_points = ordered_count
  do i=1,npoints
     if (used(i) .and. .not. ordered(i)) then
        nchild_points = nchild_points + 1
        old2new(i) = int(nchild_points, pin)
        ordered(i) = .true.
     endif
  enddo

  allocate(child_px(nchild_points), child_py(nchild_points), child_pz(nchild_points))
  do i=1,npoints
     if (old2new(i) > 0) then
        child_px(old2new(i)) = px(i)
        child_py(old2new(i)) = py(i)
        child_pz(old2new(i)) = pz(i)
     endif
  enddo

  allocate(child_cell(nchild_cells,3))
  icell = 0
  do i=1,ncells
     if (.not. selected(i)) cycle
     icell = icell + 1
     do j=1,3
        child_cell(icell,j) = old2new(cell(i,j))
     enddo
  enddo

  call write_child_vtk(trim(outfile), child_px, child_py, child_pz, child_cell)
contains

subroutine choose_foci_midpoint(used, dg1, dg2, foci, midpoint)
  logical, intent(in) :: used(:)
  real(pr), intent(in) :: dg1(:), dg2(:)
  integer, intent(in) :: foci(2)
  integer, intent(out) :: midpoint
  integer :: i
  real(pr) :: separation, tolerance, imbalance, best_imbalance, sumdist, best_sum
  logical :: have_near_equal

  separation = abs(dg1(foci(2)))
  tolerance = max(1.0e-8_pr, 0.01_pr * separation)
  have_near_equal = .false.
  midpoint = foci(1)
  best_imbalance = huge(1._pr)
  best_sum = huge(1._pr)

  do i=1,size(used)
     if (.not. used(i) .or. i == foci(1) .or. i == foci(2)) cycle
     imbalance = abs(dg1(i) - dg2(i))
     sumdist = dg1(i) + dg2(i)
     if (imbalance <= tolerance) then
        if (.not. have_near_equal .or. sumdist < best_sum .or. &
            (sumdist == best_sum .and. i < midpoint)) then
           have_near_equal = .true.
           best_sum = sumdist
           midpoint = i
        endif
     else if (.not. have_near_equal .and. (imbalance < best_imbalance .or. &
             (imbalance == best_imbalance .and. sumdist < best_sum))) then
        best_imbalance = imbalance
        best_sum = sumdist
        midpoint = i
     endif
  enddo
end subroutine choose_foci_midpoint
end program sgrac_extract
