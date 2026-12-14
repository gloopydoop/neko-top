!> Output routines for exported reduced BDF1 systems.
!! The ROM model remains independent of file formats and is supplied as a
!! read-only source to these writers.
module rom_model_export
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use rom_model, only: rom_model_t
  use rom_urans_closure, only: rom_urans_closure_t
  use rom_closure_contract, only: rom_auxiliary_state_closure_t
  use comm, only: pe_rank
  use utils, only: mkdir, neko_error
  implicit none
  private

  public :: rom_bdf1_export_context_t
  public :: rom_model_export_bdf1_system

  !> Optional pre-integration export metadata for one candidate BDF1 system.
  !! `directory` is the final, candidate-specific output directory.
  type, public :: rom_bdf1_export_context_t
     character(len=1024) :: directory = ''
     character(len=128) :: design_id = ''
     character(len=32) :: basis_forward = ''
     character(len=32) :: basis_adjoint = ''
     integer :: outer_iteration = -1
     integer :: inner_iteration = -1
     integer :: evaluation_index = -1
     integer :: trial_basis_rank = -1
     integer :: test_basis_rank = -1
     integer :: forward_basis_rank = -1
     integer :: adjoint_basis_rank = -1
     integer :: enriched_basis_rank = -1
     real(kind=rp) :: time_start = 0.0_rp
  end type rom_bdf1_export_context_t

contains

  !> Export one candidate reduced system using the standalone ROM reader's
  !! `metadata.json`, `H.csv`, `b.csv`, `linear_explicit.csv`,
  !! `linear_implicit.csv`, `Q.csv`, and `a0.csv` contract.
  subroutine rom_model_export_bdf1_system(this, initial_state, dt, n_steps, context, &
       closure, auxiliary)
    class(rom_model_t), intent(in) :: this
    type(vector_t), intent(in) :: initial_state
    real(kind=rp), intent(in) :: dt
    integer, intent(in) :: n_steps
    type(rom_bdf1_export_context_t), intent(in) :: context
    class(rom_urans_closure_t), intent(in), optional :: closure
    class(rom_auxiliary_state_closure_t), intent(in), optional :: auxiliary
    integer :: unit, ios, i, j, k, knot
    integer, allocatable :: memory_indices(:)
    real(kind=rp), allocatable :: memory_operator(:,:)
    real(kind=rp), allocatable :: closure_times(:), closure_operators(:,:,:), closure_lifts(:,:)
    real(kind=rp) :: memory_tau
    character(len=1024) :: filename

    if (pe_rank /= 0) return
    if (len_trim(context%directory) == 0) &
         call neko_error('ROM BDF1 export context has an empty directory')
    if (initial_state%size() /= this%n_state .or. n_steps < 0) &
         call neko_error('ROM BDF1 export context has inconsistent state dimensions')
    call mkdir(trim(context%directory))

    filename = trim(context%directory)//'/H.csv'
    call rom_model_write_matrix_csv(trim(filename), this%mass%x)
    filename = trim(context%directory)//'/b.csv'
    call rom_model_write_vector_csv(trim(filename), this%constant%x)
    filename = trim(context%directory)//'/linear_explicit.csv'
    call rom_model_write_matrix_csv(trim(filename), this%linear%x)
    filename = trim(context%directory)//'/linear_implicit.csv'
    call rom_model_write_matrix_csv(trim(filename), this%implicit_linear%x)
    filename = trim(context%directory)//'/a0.csv'
    call rom_model_write_vector_csv(trim(filename), initial_state%x)

    if (present(closure)) then
       call closure%validate_shape(this%n_state)
       call closure%copy_reduced_data(context%time_start,closure_times, &
            closure_operators,closure_lifts)
       filename = trim(context%directory)//'/closure_times.csv'
       ! The closure table stores times relative to the simulation origin.
       ! Export those in the case's absolute time coordinate; the integration
       ! offset is only used to query the closure during a restarted ROM solve.
       call rom_model_write_vector_csv(trim(filename), closure_times)
       filename = trim(context%directory)//'/closure_operators.csv'
       open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
       if (ios /= 0) call neko_error('could not open ROM closure operator export')
       write(unit, '(A)') 'knot,i,j,value'
       do knot = 1, size(closure_operators,3)
          do i = 1, this%n_state
             do j = 1, this%n_state
                write(unit, '(I0,",",I0,",",I0,",",ES27.16E3)') knot, i, j, &
                     closure_operators(i,j,knot)
             end do
          end do
       end do
       close(unit)
       filename = trim(context%directory)//'/closure_lifts.csv'
       open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
       if (ios /= 0) call neko_error('could not open ROM closure lift export')
       write(unit, '(A)') 'knot,i,value'
       do knot = 1, size(closure_lifts,2)
          do i = 1, this%n_state
             write(unit, '(I0,",",I0,",",ES27.16E3)') knot, i, &
                  closure_lifts(i,knot)
          end do
       end do
       close(unit)
       deallocate(closure_times,closure_operators,closure_lifts)
    end if

    if (present(auxiliary)) then
       if (auxiliary%has_runtime()) then
          call auxiliary%copy_runtime(memory_indices,memory_operator,memory_tau)
          call rom_model_write_matrix_csv(trim(context%directory)//'/memory_D.csv', &
               memory_operator)
          call rom_model_write_vector_csv(trim(context%directory)//'/memory_indices.csv', &
               real(memory_indices,rp))
       end if
    end if
    filename = trim(context%directory)//'/Q.csv'
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM BDF1 quadratic export')
    write(unit, '(A)') 'i,j,k,value'
    if (allocated(this%quadratic)) then
       do i = 1, this%n_state
          do j = 1, this%n_state
             do k = 1, this%n_state
                if (this%quadratic(i)%x(j,k) == 0.0_rp) cycle
                write(unit, '(I0,",",I0,",",I0,",",ES27.16E3)') &
                     i, j, k, this%quadratic(i)%x(j,k)
             end do
          end do
       end do
    end if
    close(unit)

    filename = trim(context%directory)//'/metadata.json'
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM BDF1 export metadata')
    write(unit, '(A)') '{'
    write(unit, '(A,I0,A)') '  "n_state": ', this%n_state, ','
    write(unit, '(A,I0,A)') '  "trial_basis_rank": ', context%trial_basis_rank, ','
    write(unit, '(A,I0,A)') '  "test_basis_rank": ', context%test_basis_rank, ','
    write(unit, '(A,I0,A)') '  "forward_basis_rank": ', context%forward_basis_rank, ','
    write(unit, '(A,I0,A)') '  "adjoint_basis_rank": ', context%adjoint_basis_rank, ','
    write(unit, '(A,I0,A)') '  "enriched_basis_rank": ', context%enriched_basis_rank, ','
    write(unit, '(A,I0,A)') '  "outer_iteration": ', context%outer_iteration, ','
    write(unit, '(A,I0,A)') '  "inner_iteration": ', context%inner_iteration, ','
    write(unit, '(A,I0,A)') '  "evaluation_index": ', context%evaluation_index, ','
    write(unit, '(A,A,A)') '  "design_id": "', trim(context%design_id), '",'
    write(unit, '(A,A,A)') '  "basis_forward": "', trim(context%basis_forward), '",'
    write(unit, '(A,A,A)') '  "basis_adjoint": "', trim(context%basis_adjoint), '",'
    write(unit, '(A)') '  "export_stage": "pre_forward_bdf1",'
    write(unit, '(A,ES27.16E3,A)') '  "time_start": ', context%time_start, ','
    write(unit, '(A,ES27.16E3,A)') '  "dt": ', dt, ','
    write(unit, '(A,I0,A)') '  "n_steps": ', n_steps, ','
    write(unit, '(A,ES27.16E3,A)') '  "time_end": ', &
         context%time_start + real(n_steps, rp) * dt, ','
    write(unit, '(A)') '  "basis_layout": "reduced coefficient space",'
    write(unit, '(A)') '  "q_indexing": "Q[i,j,k] = sum_jk coefficient for residual i",'
    write(unit, '(A)') '  "b_definition": "constant residual vector",'
    write(unit, '(A)') '  "linear_explicit_definition": "linear residual matrix",'
    write(unit, '(A)') '  "linear_implicit_definition": "implicit BDF1 residual matrix",'
    write(unit, '(A)') '  "time_varying_closure": '// &
         trim(rom_model_json_logical(present(closure)))//','
    if (present(auxiliary)) then
       if (auxiliary%has_runtime()) then
          write(unit, '(A,ES27.16E3,A)') '  "memory_tau": ', memory_tau, ','
          write(unit, '(A)') '  "memory_initialisation": "z0=S*a0",'
          write(unit, '(A)') '  "memory_update": "explicit D*(z-S*a), backward Euler z",'
          write(unit, '(A)') '  "memory_D_file": "memory_D.csv",'
          write(unit, '(A)') '  "memory_indices_file": "memory_indices.csv",'
       end if
    end if
    write(unit, '(A)') '  "files": {'
    write(unit, '(A)') '    "H": "H.csv", "b": "b.csv",'
    write(unit, '(A)') '    "linear_explicit": "linear_explicit.csv",'
    write(unit, '(A)') '    "linear_implicit": "linear_implicit.csv",'
    if (present(closure)) then
       write(unit, '(A)') '    "Q": "Q.csv", "a0": "a0.csv",'
       write(unit, '(A)') '    "closure_times": "closure_times.csv",'
       write(unit, '(A)') '    "closure_operators": "closure_operators.csv",'
       write(unit, '(A)') '    "closure_lifts": "closure_lifts.csv"'
    else
       write(unit, '(A)') '    "Q": "Q.csv", "a0": "a0.csv"'
    end if
    write(unit, '(A)') '  }'
    write(unit, '(A)') '}'
    flush(unit)
    close(unit)
  end subroutine rom_model_export_bdf1_system

  pure function rom_model_json_logical(value) result(text)
    logical, intent(in) :: value
    character(len=5) :: text
    if (value) then
       text = 'true '
    else
       text = 'false'
    end if
  end function rom_model_json_logical

  !> Write dense reduced rows using an explicit three-digit exponent.
  subroutine rom_model_write_matrix_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:, :)
    integer :: unit, ios, i, j
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM BDF1 matrix export')
    do i = 1, size(values,1)
       do j = 1, size(values,2)
          if (j > 1) write(unit, '(A)', advance='no') ','
          write(unit, '(ES27.16E3)', advance='no') values(i,j)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
  end subroutine rom_model_write_matrix_csv

  !> Write a reduced vector in the reader-compatible one-column CSV form.
  subroutine rom_model_write_vector_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:)
    integer :: unit, ios, i
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM BDF1 vector export')
    do i = 1, size(values)
       write(unit, '(ES27.16E3)') values(i)
    end do
    close(unit)
  end subroutine rom_model_write_vector_csv

end module rom_model_export
