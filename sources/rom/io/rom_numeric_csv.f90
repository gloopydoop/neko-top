!> CSV writers for compact, replicated reduced numerical data.
module rom_numeric_csv
  use num_types, only: rp
  use utils, only: neko_error
  implicit none
  private
  public :: rom_write_matrix_csv, rom_write_vector_csv
contains
  subroutine rom_write_matrix_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:,:)
    integer :: unit, ios, i, j
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM matrix export')
    do i = 1,size(values,1)
       do j = 1,size(values,2)
          if (j > 1) write(unit,'(A)',advance='no') ','
          write(unit,'(ES27.16E3)',advance='no') values(i,j)
       end do
       write(unit,'(A)') ''
    end do
    close(unit)
  end subroutine rom_write_matrix_csv

  subroutine rom_write_vector_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:)
    integer :: unit, ios, i
    open(newunit=unit,file=trim(filename),status='replace',action='write',iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM vector export')
    do i = 1,size(values)
       write(unit,'(ES27.16E3)') values(i)
    end do
    close(unit)
  end subroutine rom_write_vector_csv
end module rom_numeric_csv
