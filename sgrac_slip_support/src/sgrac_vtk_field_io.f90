module sgrac_vtk_field_io
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use, intrinsic :: iso_fortran_env, only: error_unit, input_unit, output_unit, int64, iostat_end, iostat_eor
  use generic
  implicit none
  integer, parameter :: line_len = 512
  private
  type, public :: scalar_records
     private
     integer :: first = 0, last = 0
     character(len=line_len) :: dtype = ''
  end type scalar_records
  public :: read_required_mesh_scalars, write_updated_scalar_values
  public :: line_len
  public :: read_vtk_mesh_and_lines
  public :: write_added_mesh_scalars
  public :: read_cell_scalar
  public :: remove_cell_scalar
  public :: write_or_replace_cell_scalar
  public :: write_replace_and_remove_cell_scalars
contains

subroutine read_vtk_mesh_and_lines(filename, lines, nlines, px, py, pz, cell, npoints, ncells, geometry_end)
  character(*), intent(in) :: filename
  character(len=line_len), allocatable, intent(out) :: lines(:)
  integer, intent(out) :: nlines, npoints, ncells
  real(pr), allocatable, intent(out) :: px(:), py(:), pz(:)
  integer(pin), allocatable, intent(out) :: cell(:,:)

  integer, intent(out), optional :: geometry_end
  integer :: i, ios
  character(len=line_len) :: key, dtype

  call read_text_file(filename, lines, nlines, strict_records=present(geometry_end))
  if (present(geometry_end)) then
     if (nlines < 5) call vtk_error('incomplete VTK header')
     if (trim(adjustl(lines(3))) /= 'ASCII') call vtk_error('input must be legacy VTK ASCII')
     read(lines(4),*,iostat=ios) key, dtype
     if (ios /= 0 .or. key /= 'DATASET' .or. dtype /= 'POLYDATA') call vtk_error('DATASET must be POLYDATA')
     i = 5
     call skip_blank_lines(lines, nlines, i)
     call read_points(lines, nlines, px, py, pz, npoints, i)
     call skip_blank_lines(lines, nlines, i)
     if (i <= nlines) then
        read(lines(i),*,iostat=ios) key
        if (ios == 0 .and. key == 'METADATA') call skip_metadata(lines, nlines, i)
     endif
     call skip_blank_lines(lines, nlines, i)
     call read_triangles(lines, nlines, cell, ncells, i)
     geometry_end = i - 1
     if (any(cell > npoints)) call vtk_error('POLYGONS node index outside POINTS range')
  else
     call require_polydata(lines, nlines)
     call read_points(lines, nlines, px, py, pz, npoints)
     call read_triangles(lines, nlines, cell, ncells)
  endif
end subroutine read_vtk_mesh_and_lines

! Validate before opening the output, then copy records in their original order.
subroutine write_added_mesh_scalars(filename, lines, nlines, geometry_end, cell_name, cell_values, point_name, point_values)
  character(*), intent(in) :: filename, cell_name, point_name
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, geometry_end
  real(pr), intent(in) :: cell_values(:), point_values(:)
  integer :: i, unit, cell_insert, point_insert

  call scan_mesh_attributes(lines, nlines, geometry_end, cell_name, size(cell_values), &
                            point_name, size(point_values), cell_insert, point_insert)
  call open_vtk_output(filename, unit)
  do i=1,nlines+1
     if (i == cell_insert) call write_scalar_real(unit, cell_name, cell_values, size(cell_values), .true.)
     if (i == point_insert) call write_scalar_real(unit, point_name, point_values, size(point_values), .true.)
     if (i <= nlines) write(unit,'(a)') trim(lines(i))
  enddo
  if (cell_insert == 0) then
     write(unit,'(a,i0)') 'CELL_DATA ', size(cell_values)
     call write_scalar_real(unit, cell_name, cell_values, size(cell_values), .true.)
  endif
  if (point_insert == 0) then
     write(unit,'(a,i0)') 'POINT_DATA ', size(point_values)
     call write_scalar_real(unit, point_name, point_values, size(point_values), .true.)
  endif
  if (unit /= output_unit) close(unit)
end subroutine write_added_mesh_scalars

subroutine read_required_mesh_scalars(lines, nlines, geometry_end, cell_name, ncells, cell_values, &
                                      point_name, npoints, point_values, point_records)
  character(*), intent(in) :: cell_name, point_name
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, geometry_end, ncells, npoints
  real(pr), intent(out) :: cell_values(ncells), point_values(npoints)
  type(scalar_records), intent(out) :: point_records
  type(scalar_records) :: cell_records
  integer :: cell_insert, point_insert, ios

  call scan_mesh_attributes(lines, nlines, geometry_end, cell_name, ncells, point_name, npoints, &
                            cell_insert, point_insert, cell_records, point_records)
  if (cell_records%first == 0) call vtk_error('missing CELL_DATA scalar '//cell_name)
  if (point_records%first == 0) call vtk_error('missing POINT_DATA scalar '//point_name)
  if (point_records%dtype /= 'float' .and. point_records%dtype /= 'double') &
     call vtk_error('updated POINT_DATA scalar must use float or double: '//point_name)
  read(lines(cell_records%first:cell_records%last),*,iostat=ios) cell_values
  if (ios /= 0) call vtk_error('cannot read CELL_DATA scalar '//cell_name)
  read(lines(point_records%first:point_records%last),*,iostat=ios) point_values
  if (ios /= 0) call vtk_error('cannot read POINT_DATA scalar '//point_name)
end subroutine read_required_mesh_scalars

subroutine write_updated_scalar_values(filename, lines, nlines, records, values)
  character(*), intent(in) :: filename
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  type(scalar_records), intent(in) :: records
  real(pr), intent(in) :: values(:)
  integer :: unit, i

  call open_vtk_output(filename, unit)
  do i=1,records%first-1
     write(unit,'(a)') trim(lines(i))
  enddo
  call write_real_values(unit, values, .true.)
  do i=records%last+1,nlines
     write(unit,'(a)') trim(lines(i))
  enddo
  if (unit /= output_unit) close(unit)
end subroutine write_updated_scalar_values

subroutine open_vtk_output(filename, unit)
  character(*), intent(in) :: filename
  integer, intent(out) :: unit
  integer :: ios

  unit = output_unit
  if (len_trim(filename) /= 0 .and. filename /= '-') then
     open(newunit=unit, file=filename, status='replace', action='write', iostat=ios)
     if (ios /= 0) call vtk_error('cannot open output file: '//trim(filename))
  endif
end subroutine open_vtk_output

subroutine scan_mesh_attributes(lines, nlines, geometry_end, cell_name, ncells, point_name, npoints, &
                                cell_insert, point_insert, cell_records, point_records)
  character(*), intent(in) :: cell_name, point_name
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, geometry_end, ncells, npoints
  integer, intent(out) :: cell_insert, point_insert
  type(scalar_records), optional, intent(inout) :: cell_records, point_records
  integer :: i, ios, tuples, count
  character(len=line_len) :: key, target, association

  cell_insert = 0
  point_insert = 0
  tuples = 0
  target = ''
  association = ''
  i = geometry_end + 1
  do while (i <= nlines)
     if (verify(lines(i), ' '//achar(9)) == 0) then
        i = i + 1
        cycle
     endif
     read(lines(i),*,iostat=ios) key
     if (ios /= 0) call vtk_error('malformed VTK attribute header')
     select case (key)
     case ('CELL_DATA', 'POINT_DATA')
        read(lines(i),*,iostat=ios) key, count
        if (ios /= 0) call vtk_error('malformed '//trim(key)//' count')
        if (association == 'CELL_DATA') cell_insert = i
        if (association == 'POINT_DATA') point_insert = i
        association = key
        if (key == 'CELL_DATA') then
           if (cell_insert /= 0) call vtk_error('repeated CELL_DATA section')
           tuples = ncells
           target = cell_name
        else
           if (point_insert /= 0) call vtk_error('repeated POINT_DATA section')
           tuples = npoints
           target = point_name
        endif
        if (count /= tuples) call vtk_error(trim(key)//' count does not match mesh')
        i = i + 1
     case default
        if (association == 'CELL_DATA') then
           call scan_attribute(lines, nlines, i, key, tuples, target, cell_records)
        else
           call scan_attribute(lines, nlines, i, key, tuples, target, point_records)
        endif
     end select
  enddo

  if (association == 'CELL_DATA') cell_insert = nlines + 1
  if (association == 'POINT_DATA') point_insert = nlines + 1

end subroutine scan_mesh_attributes

subroutine scan_attribute(lines, nlines, i, key, tuples, target, records)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, tuples
  integer, intent(inout) :: i
  character(*), intent(in) :: key, target
  type(scalar_records), optional, intent(inout) :: records
  integer :: ios, components, fields, j, field_tuples
  logical :: requested
  character(len=line_len) :: label, name, dtype

  if (key == 'METADATA') then
     call skip_metadata(lines, nlines, i)
     return
  endif

  read(lines(i),*,iostat=ios) label, name
  if (ios /= 0) call vtk_error('malformed '//trim(key)//' header')
  if (key == 'FIELD') then
     read(lines(i),*,iostat=ios) label, name, fields
     if (ios /= 0 .or. fields < 0) call vtk_error('malformed FIELD header')
     i = i + 1
     do j=1,fields
        if (i > nlines) call vtk_error('truncated FIELD')
        read(lines(i),*,iostat=ios) name, components, field_tuples, dtype
        if (ios /= 0) call vtk_error('malformed FIELD array header')
        if (components < 1 .or. field_tuples < 0) call vtk_error('invalid FIELD array size')
        if (name == target) call vtk_error('attribute already exists: '//trim(name))
        i = i + 1
        call scan_values(lines, nlines, i, int(components,int64)*field_tuples)
     enddo
     return
  endif

  if (tuples == 0) call vtk_error('unexpected record after POLYGONS: '//trim(key))
  requested = key /= 'LOOKUP_TABLE' .and. name == target
  if (requested) then
     if (.not. present(records)) call vtk_error('attribute already exists: '//trim(name))
     if (records%first /= 0) call vtk_error('attribute already exists: '//trim(name))
     if (key /= 'SCALARS') call vtk_error('expected a scalar attribute for '//trim(name))
  endif
  select case (key)
  case ('SCALARS')
     read(lines(i),*,iostat=ios) label, name, dtype
     if (ios /= 0) call vtk_error('malformed SCALARS header')
     components = 1
     read(lines(i),*,iostat=ios) label, name, dtype, components
     if (ios > 0 .or. components < 1 .or. components > 4) call vtk_error('invalid SCALARS component count')
     if (requested .and. components /= 1) call vtk_error('expected one value per tuple for '//trim(name))
     i = i + 1
     if (i > nlines) call vtk_error('missing SCALARS LOOKUP_TABLE')
     read(lines(i),*,iostat=ios) label, name
     if (ios /= 0 .or. label /= 'LOOKUP_TABLE') call vtk_error('missing SCALARS LOOKUP_TABLE')
  case ('VECTORS', 'NORMALS', 'TENSORS')
     read(lines(i),*,iostat=ios) label, name, dtype
     if (ios /= 0) call vtk_error('malformed '//trim(key)//' header')
     components = 3
     if (key == 'TENSORS') components = 9
  case ('COLOR_SCALARS', 'TEXTURE_COORDINATES', 'LOOKUP_TABLE')
     read(lines(i),*,iostat=ios) label, name, components
     if (ios /= 0 .or. components < 1) call vtk_error('invalid '//trim(key)//' size')
     if (key == 'LOOKUP_TABLE') then
        i = i + 1
        call scan_values(lines, nlines, i, 4_int64*components)
        return
     endif
  case default
     call vtk_error('unsupported VTK attribute: '//trim(key))
  end select
  i = i + 1
  if (requested) then
     records%first = i
     records%dtype = dtype
  endif
  call scan_values(lines, nlines, i, int(components,int64)*tuples)
  if (requested) records%last = i - 1
end subroutine scan_attribute

! VTK permits multiple values per line and arbitrary wrapping of numeric tuples.
subroutine scan_values(lines, nlines, i, count)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  integer, intent(inout) :: i
  integer(int64), intent(in) :: count
  integer(int64) :: remaining
  integer :: first, last, ios
  real(pr) :: value
  character(*), parameter :: whitespace = ' '//achar(9)

  remaining = count
  do while (remaining > 0)
     if (i > nlines) call vtk_error('truncated VTK attribute values')
     first = verify(lines(i), whitespace)
     do while (first > 0)
        last = scan(lines(i)(first:), whitespace)
        if (last == 0) last = line_len - first + 2
        if (verify(lines(i)(first:first+last-2), '0123456789+-.eEdD') /= 0) &
           call vtk_error('invalid or truncated VTK numeric values')
        read(lines(i)(first:first+last-2),*,iostat=ios) value
        if (ios /= 0) call vtk_error('invalid VTK numeric value')
        remaining = remaining - 1
        if (remaining < 0) call vtk_error('too many VTK attribute values')
        first = first + last - 1
        if (first > line_len) exit
        last = verify(lines(i)(first:), whitespace)
        if (last == 0) exit
        first = first + last - 1
     enddo
     i = i + 1
  enddo
end subroutine scan_values

subroutine skip_metadata(lines, nlines, i)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  integer, intent(inout) :: i

  ! Legacy array metadata ends at a blank record.
  i = i + 1
  do while (i <= nlines)
     if (verify(lines(i), ' '//achar(9)) == 0) return
     i = i + 1
  enddo
  call vtk_error('missing blank record after METADATA')
end subroutine skip_metadata

subroutine skip_blank_lines(lines, nlines, i)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  integer, intent(inout) :: i

  do while (i <= nlines)
     if (verify(lines(i), ' '//achar(9)) /= 0) exit
     i = i + 1
  enddo
end subroutine skip_blank_lines

subroutine vtk_error(message)
  character(*), intent(in) :: message

  write(error_unit,'(a)') 'sgrac-vtk-field-io: '//message
  stop 1
end subroutine vtk_error

subroutine read_cell_scalar(lines, nlines, fieldname, ncells, found, vals)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, ncells
  character(*), intent(in) :: fieldname
  logical, intent(out) :: found
  real(pr), allocatable, intent(out) :: vals(:)
  integer :: cell_data_line, cell_data_end, cell_count, scalar_line, scalar_end
  integer :: i, lookup_line, ios

  allocate(vals(ncells))
  vals = 0._pr
  found = .false.

  call find_cell_data_section(lines, nlines, cell_data_line, cell_data_end, cell_count)
  if (cell_data_line < 0) return
  call validate_cell_data_count(cell_count, ncells)

  call find_cell_scalar_block(lines, nlines, fieldname, ncells, cell_data_line, cell_data_end, &
                              scalar_line, scalar_end)
  if (scalar_line < 0) return

  lookup_line = scalar_line + 1
  if (lookup_line > nlines) stop 'sgrac-vtk-field-io: malformed CELL_DATA scalar'
  do i=1,ncells
     if (lookup_line + i > nlines) stop 'sgrac-vtk-field-io: CELL_DATA scalar is truncated'
     read(lines(lookup_line+i),*,iostat=ios) vals(i)
     if (ios /= 0) stop 'sgrac-vtk-field-io: error reading CELL_DATA scalar values'
  enddo
  found = .true.
end subroutine read_cell_scalar

subroutine write_or_replace_cell_scalar(filename, lines, nlines, fieldname, vals, ncells)
  character(*), intent(in) :: filename, fieldname
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, ncells
  real(pr), intent(in) :: vals(ncells)
  integer :: unit, ios, i
  integer :: cell_data_line, cell_data_end, cell_count, point_data_line
  integer :: scalar_line, scalar_end, insert_line

  if (len_trim(filename) == 0 .or. trim(filename) == '-') then
     unit = 6
  else
     open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
     if (ios /= 0) stop 'sgrac-vtk-field-io: cannot open output file'
  endif

  call find_cell_data_section(lines, nlines, cell_data_line, cell_data_end, cell_count)
  if (cell_data_line > 0) call validate_cell_data_count(cell_count, ncells)

  if (cell_data_line > 0) then
     call find_cell_scalar_block(lines, nlines, fieldname, ncells, cell_data_line, cell_data_end, &
                                 scalar_line, scalar_end)
  else
     scalar_line = -1
     scalar_end = -1
  endif

  point_data_line = find_point_data_line(lines, nlines)

  if (cell_data_line < 0) then
     if (point_data_line > 0) then
        insert_line = point_data_line
     else
        insert_line = nlines + 1
     endif
     do i=1,insert_line-1
        write(unit,'(a)') trim(lines(i))
     enddo
     write(unit,'(a,i0)') 'CELL_DATA ', ncells
     call write_scalar_real(unit, fieldname, vals, ncells)
     do i=insert_line,nlines
        write(unit,'(a)') trim(lines(i))
     enddo
  else if (scalar_line > 0) then
     do i=1,scalar_line-1
        write(unit,'(a)') trim(lines(i))
     enddo
     call write_scalar_real(unit, fieldname, vals, ncells)
     do i=scalar_end+1,nlines
        write(unit,'(a)') trim(lines(i))
     enddo
  else
     insert_line = cell_data_end + 1
     do i=1,insert_line-1
        write(unit,'(a)') trim(lines(i))
     enddo
     call write_scalar_real(unit, fieldname, vals, ncells)
     do i=insert_line,nlines
        write(unit,'(a)') trim(lines(i))
     enddo
  endif

  if (unit /= 6) close(unit)
end subroutine write_or_replace_cell_scalar

subroutine remove_cell_scalar(filename, lines, nlines, fieldname, ncells)
  character(*), intent(in) :: filename, fieldname
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, ncells
  character(len=64) :: remove_fields(1)
  real(pr) :: dummy_vals(1)

  remove_fields(1) = fieldname
  dummy_vals = 0._pr
  call write_filtered_cell_data(filename, lines, nlines, '', dummy_vals, ncells, &
                                remove_fields, 1, .false.)
end subroutine remove_cell_scalar

subroutine write_replace_and_remove_cell_scalars(filename, lines, nlines, fieldname, vals, ncells, remove_fields, nremove)
  character(*), intent(in) :: filename, fieldname
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, ncells, nremove
  real(pr), intent(in) :: vals(ncells)
  character(len=*), intent(in) :: remove_fields(nremove)

  call write_filtered_cell_data(filename, lines, nlines, fieldname, vals, ncells, remove_fields, nremove, .true.)
end subroutine write_replace_and_remove_cell_scalars

subroutine write_filtered_cell_data(filename, lines, nlines, fieldname, vals, ncells, remove_fields, nremove, write_new_scalar)
  character(*), intent(in) :: filename, fieldname
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, ncells, nremove
  real(pr), intent(in) :: vals(:)
  character(len=*), intent(in) :: remove_fields(nremove)
  logical, intent(in) :: write_new_scalar
  integer :: unit, ios, i, next_i
  integer :: cell_data_line, cell_data_end, cell_count, point_data_line, insert_line
  character(len=64) :: key

  if (len_trim(filename) == 0 .or. trim(filename) == '-') then
     unit = 6
  else
     open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
     if (ios /= 0) stop 'sgrac-vtk-field-io: cannot open output file'
  endif

  call find_cell_data_section(lines, nlines, cell_data_line, cell_data_end, cell_count)
  if (cell_data_line > 0) call validate_cell_data_count(cell_count, ncells)
  point_data_line = find_point_data_line(lines, nlines)

  if (cell_data_line < 0) then
     if (point_data_line > 0) then
        insert_line = point_data_line
     else
        insert_line = nlines + 1
     endif
     do i=1,insert_line-1
        write(unit,'(a)') trim(lines(i))
     enddo
     if (write_new_scalar) then
        write(unit,'(a,i0)') 'CELL_DATA ', ncells
        call write_scalar_real(unit, fieldname, vals, ncells)
     endif
     do i=insert_line,nlines
        write(unit,'(a)') trim(lines(i))
     enddo
  else
     insert_line = cell_data_end + 1
     i = 1
     do while (i <= nlines)
        if (i == insert_line .and. write_new_scalar) call write_scalar_real(unit, fieldname, vals, ncells)

        if (i > cell_data_line .and. i <= cell_data_end) then
           key = ''
           read(lines(i),*,iostat=ios) key
           if (ios == 0 .and. trim(key) == 'SCALARS' .and. &
               should_remove_scalar(lines(i), fieldname, remove_fields, nremove, write_new_scalar)) then
              next_i = i + 2 + ncells
              if (next_i - 1 > cell_data_end) stop 'sgrac-vtk-field-io: existing CELL_DATA scalar is truncated'
              i = next_i
              cycle
           endif
        endif

        write(unit,'(a)') trim(lines(i))
        i = i + 1
     enddo
     if (insert_line == nlines + 1 .and. write_new_scalar) call write_scalar_real(unit, fieldname, vals, ncells)
  endif

  if (unit /= 6) close(unit)
end subroutine write_filtered_cell_data

subroutine read_text_file(filename, lines, nlines, strict_records)
  character(*), intent(in) :: filename
  character(len=line_len), allocatable, intent(out) :: lines(:)
  integer, intent(out) :: nlines
  character(len=line_len), allocatable :: tmp(:)
  logical, intent(in) :: strict_records
  character(len=line_len+1) :: line
  integer :: unit, ios, cap

  if (len_trim(filename) == 0 .or. trim(filename) == '-') then
     unit = input_unit
  else
     open(newunit=unit, file=trim(filename), status='old', action='read', iostat=ios)
     if (ios /= 0) call vtk_error('cannot open input file')
  endif

  cap = 1024
  allocate(lines(cap))
  nlines = 0
  do
     if (strict_records) then
        read(unit,'(a)',advance='no',pad='yes',iostat=ios) line
        if (ios == 0) call vtk_error('input record exceeds VTK reader line limit')
        if (ios == iostat_eor) ios = 0
     else
        read(unit,'(a)',iostat=ios) line
     endif
     if (ios == iostat_end) exit
     if (ios /= 0) call vtk_error('error reading input file')
     if (nlines == cap) then
        allocate(tmp(cap))
        tmp = lines
        deallocate(lines)
        allocate(lines(2*cap))
        lines(1:cap) = tmp
        deallocate(tmp)
        cap = 2*cap
     endif
     nlines = nlines + 1
     lines(nlines) = line(:line_len)
  enddo

  if (unit /= input_unit) close(unit)
end subroutine read_text_file

subroutine require_polydata(lines, nlines)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  integer :: i, ios
  character(len=64) :: key, dtype

  do i=1,nlines
     key = ''
     dtype = ''
     read(lines(i),*,iostat=ios) key, dtype
     if (ios == 0 .and. trim(key) == 'DATASET') then
        if (trim(dtype) /= 'POLYDATA') call vtk_error('DATASET must be POLYDATA')
        return
     endif
  enddo
  call vtk_error('DATASET POLYDATA section not found')
end subroutine require_polydata

subroutine read_points(lines, nlines, px, py, pz, npoints, next_line)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  real(pr), allocatable, intent(out) :: px(:), py(:), pz(:)
  integer, intent(out) :: npoints
  character(len=64) :: key, dtype
  integer, intent(inout), optional :: next_line
  integer :: i, j, ios, point_line, first_line, last_line

  if (present(next_line)) then
     if (next_line > nlines) call vtk_error('POINTS section not found')
     read(lines(next_line),*,iostat=ios) key, npoints, dtype
     if (ios /= 0 .or. key /= 'POINTS') call vtk_error('POINTS section not found')
     if (npoints <= 0) call vtk_error('POINTS count must be positive')
     first_line = next_line + 1
     next_line = first_line
     call scan_values(lines, nlines, next_line, 3_int64*npoints)
     last_line = next_line - 1
     allocate(px(npoints), py(npoints), pz(npoints))
     read(lines(first_line:last_line),*,iostat=ios) (px(j), py(j), pz(j), j=1,npoints)
     if (ios /= 0) call vtk_error('error while reading POINTS')
     if (.not. all(ieee_is_finite(px) .and. ieee_is_finite(py) .and. ieee_is_finite(pz))) &
        call vtk_error('POINTS coordinates must be finite')
     return
  endif

  point_line = -1
  npoints = -1
  do i=1,nlines
     key = ''
     dtype = ''
     read(lines(i),*,iostat=ios) key, npoints, dtype
     if (ios == 0 .and. trim(key) == 'POINTS') then
        point_line = i
        exit
     endif
  enddo
  if (point_line < 0) call vtk_error('POINTS section not found')
  if (npoints <= 0) call vtk_error('POINTS count must be positive')
  if (npoints > nlines - point_line) call vtk_error('POINTS section is truncated')

  allocate(px(npoints), py(npoints), pz(npoints))
  do j=1,npoints
     read(lines(point_line+j),*,iostat=ios) px(j), py(j), pz(j)
     if (ios /= 0) call vtk_error('error while reading POINTS')
  enddo
end subroutine read_points

subroutine read_triangles(lines, nlines, cell, ncells, next_line)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  integer(pin), allocatable, intent(out) :: cell(:,:)
  integer, intent(out) :: ncells
  character(len=64) :: key
  integer, intent(inout), optional :: next_line
  integer :: i, j, ios, total_size, nverts, poly_line, first_line, last_line
  integer(pin), allocatable :: vertex_counts(:)

  if (present(next_line)) then
     if (next_line > nlines) call vtk_error('POLYGONS section not found')
     read(lines(next_line),*,iostat=ios) key, ncells, total_size
     if (ios /= 0 .or. key /= 'POLYGONS') call vtk_error('POLYGONS section not found')
     if (ncells <= 0) call vtk_error('POLYGONS count must be positive')
     if (total_size /= 4_int64*ncells) call vtk_error('POLYGONS size must match triangular connectivity')
     first_line = next_line + 1
     next_line = first_line
     call scan_values(lines, nlines, next_line, int(total_size,int64))
     last_line = next_line - 1
     allocate(cell(ncells,3), vertex_counts(ncells))
     read(lines(first_line:last_line),*,iostat=ios) (vertex_counts(j), cell(j,:), j=1,ncells)
     if (ios /= 0) call vtk_error('error while reading POLYGONS')
     if (any(vertex_counts /= 3)) call vtk_error('only triangular POLYGONS are supported')
     if (any(cell < 0_pin) .or. any(cell == huge(0_pin))) call vtk_error('POLYGONS node index outside POINTS range')
     cell = cell + 1_pin
     return
  endif

  poly_line = -1
  ncells = -1
  do i=1,nlines
     key = ''
     read(lines(i),*,iostat=ios) key, ncells, total_size
     if (ios == 0 .and. trim(key) == 'POLYGONS') then
        poly_line = i
        exit
     endif
     if (ios == 0 .and. trim(key) == 'CELLS') then
        call vtk_error('CELLS input is not supported; use POLYDATA POLYGONS')
     endif
  enddo
  if (poly_line < 0) call vtk_error('POLYGONS section not found')
  if (ncells <= 0) call vtk_error('POLYGONS count must be positive')
  if (total_size /= 4_int64 * ncells) call vtk_error('POLYGONS size must match triangular connectivity')
  if (ncells > nlines - poly_line) call vtk_error('POLYGONS section is truncated')

  allocate(cell(ncells,3))
  do j=1,ncells
     read(lines(poly_line+j),*,iostat=ios) nverts, cell(j,1), cell(j,2), cell(j,3)
     if (ios /= 0) call vtk_error('error while reading POLYGONS')
     if (nverts /= 3) call vtk_error('only triangular POLYGONS are supported')
     cell(j,1:3) = cell(j,1:3) + 1_pin
  enddo
end subroutine read_triangles

subroutine find_cell_data_section(lines, nlines, cell_data_line, cell_data_end, cell_count)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  integer, intent(out) :: cell_data_line, cell_data_end, cell_count
  integer :: i, ios
  character(len=64) :: key

  cell_data_line = -1
  cell_data_end = -1
  cell_count = -1
  do i=1,nlines
     key = ''
     read(lines(i),*,iostat=ios) key, cell_count
     if (ios == 0 .and. trim(key) == 'CELL_DATA') then
        cell_data_line = i
        exit
     endif
  enddo
  if (cell_data_line < 0) return

  cell_data_end = nlines
  do i=cell_data_line+1,nlines
     key = ''
     read(lines(i),*,iostat=ios) key
     if (ios == 0 .and. trim(key) == 'POINT_DATA') then
        cell_data_end = i - 1
        return
     endif
  enddo
end subroutine find_cell_data_section

subroutine validate_cell_data_count(cell_count, ncells)
  integer, intent(in) :: cell_count, ncells

  if (cell_count /= ncells) then
     write(error_unit,'(a,i0,a,i0)') 'sgrac-vtk-field-io: CELL_DATA count ', cell_count, &
        ' does not match POLYGONS count ', ncells
     stop 1
  endif
end subroutine validate_cell_data_count

subroutine find_cell_scalar_block(lines, nlines, fieldname, ncells, cell_data_line, cell_data_end, &
                                  scalar_line, scalar_end)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, ncells, cell_data_line, cell_data_end
  character(*), intent(in) :: fieldname
  integer, intent(out) :: scalar_line, scalar_end
  integer :: i, ios
  character(len=64) :: key

  scalar_line = -1
  scalar_end = -1
  i = cell_data_line + 1
  do while (i <= cell_data_end)
     key = ''
     read(lines(i),*,iostat=ios) key
     if (ios == 0 .and. trim(key) == 'SCALARS') then
        if (is_requested_scalar(lines(i), fieldname)) then
           if (i + 1 + ncells > cell_data_end) stop 'sgrac-vtk-field-io: existing CELL_DATA scalar is truncated'
           scalar_line = i
           scalar_end = i + 1 + ncells
           return
        endif
        i = i + 2 + ncells
     else if (ios == 0 .and. trim(key) == 'VECTORS') then
        i = i + 1 + ncells
     else if (ios == 0 .and. trim(key) == 'FIELD') then
        i = skip_field_data(lines, nlines, i, cell_data_end)
     else
        i = i + 1
     endif
  enddo
end subroutine find_cell_scalar_block

integer function skip_field_data(lines, nlines, field_line, section_end) result(next_line)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines, field_line, section_end
  integer :: i, ifield, nfields, ncomp, ntuple, ios
  character(len=64) :: key, field_name, dtype

  read(lines(field_line),*,iostat=ios) key, field_name, nfields
  if (ios /= 0) stop 'sgrac-vtk-field-io: malformed FIELD data header'
  i = field_line + 1
  do ifield=1,nfields
     if (i > section_end) stop 'sgrac-vtk-field-io: FIELD data is truncated'
     read(lines(i),*,iostat=ios) field_name, ncomp, ntuple, dtype
     if (ios /= 0) stop 'sgrac-vtk-field-io: malformed FIELD data array'
     i = i + 1 + ntuple
     if (i - 1 > nlines) stop 'sgrac-vtk-field-io: FIELD data is truncated'
  enddo
  next_line = i
end function skip_field_data

integer function find_point_data_line(lines, nlines) result(point_data_line)
  character(len=line_len), intent(in) :: lines(:)
  integer, intent(in) :: nlines
  integer :: i, ios
  character(len=64) :: key

  point_data_line = -1
  do i=1,nlines
     key = ''
     read(lines(i),*,iostat=ios) key
     if (ios == 0 .and. trim(key) == 'POINT_DATA') then
        point_data_line = i
        return
     endif
  enddo
end function find_point_data_line

logical function is_requested_scalar(line, fieldname)
  character(len=line_len), intent(in) :: line
  character(*), intent(in) :: fieldname
  integer :: ios
  character(len=64) :: key, name

  key = ''
  name = ''
  read(line,*,iostat=ios) key, name
  is_requested_scalar = ios == 0 .and. trim(key) == 'SCALARS' .and. trim(name) == trim(fieldname)
end function is_requested_scalar

logical function should_remove_scalar(line, fieldname, remove_fields, nremove, remove_fieldname)
  character(len=line_len), intent(in) :: line
  character(*), intent(in) :: fieldname
  character(len=*), intent(in) :: remove_fields(nremove)
  integer, intent(in) :: nremove
  logical, intent(in) :: remove_fieldname
  integer :: i

  should_remove_scalar = .false.
  if (remove_fieldname .and. is_requested_scalar(line, fieldname)) then
     should_remove_scalar = .true.
     return
  endif
  do i=1,nremove
     if (is_requested_scalar(line, trim(remove_fields(i)))) then
        should_remove_scalar = .true.
        return
     endif
  enddo
end function should_remove_scalar

subroutine write_scalar_real(unit, name, vals, n, wide_exponent)
  integer, intent(in) :: unit, n
  character(*), intent(in) :: name
  real(pr), intent(in) :: vals(n)
  logical, intent(in), optional :: wide_exponent
  write(unit,'(a,a,a)') 'SCALARS ', trim(name), ' double 1'
  write(unit,'(a)') 'LOOKUP_TABLE default'
  call write_real_values(unit, vals, wide_exponent)
end subroutine write_scalar_real

subroutine write_real_values(unit, vals, wide_exponent)
  integer, intent(in) :: unit
  real(pr), intent(in) :: vals(:)
  logical, intent(in), optional :: wide_exponent
  character(len=12) :: value_format
  integer :: i

  value_format = '(es24.16)'
  if (present(wide_exponent)) then
     if (wide_exponent) value_format = '(es24.16e3)'
  endif
  do i=1,size(vals)
     write(unit,value_format) vals(i)
  enddo
end subroutine write_real_values

end module sgrac_vtk_field_io
