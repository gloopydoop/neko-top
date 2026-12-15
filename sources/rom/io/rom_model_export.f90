!> Output metadata and closure data for exported reduced BDF1 systems.
!! The model writes its own governing operator data; this module handles the
!! surrounding trajectory/closure metadata and extension-specific exports.
module rom_model_export
  use num_types, only: rp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use rom_model, only: rom_model_t
  use rom_closure_contract, only: rom_auxiliary_state_closure_t, &
       rom_time_varying_closure_t
  use comm, only: pe_rank
  use utils, only: mkdir, neko_error
  use rom_numeric_csv, only: rom_model_write_matrix_csv => rom_write_matrix_csv, &
       rom_model_write_vector_csv => rom_write_vector_csv
  implicit none
  private

  public :: rom_bdf1_export_context_t
  public :: rom_model_export_bdf1_system
  public :: rom_model_write_matrix_csv, rom_model_write_vector_csv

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
    class(rom_time_varying_closure_t), intent(in), optional :: closure
    class(rom_auxiliary_state_closure_t), intent(in), optional :: auxiliary
    integer :: unit, ios, i, j, knot
    real(kind=rp), allocatable :: closure_times(:), closure_operators(:,:,:), closure_lifts(:,:)
    character(len=1024) :: filename
    logical :: has_auxiliary_runtime

    if (pe_rank /= 0) return
    if (len_trim(context%directory) == 0) &
         call neko_error('ROM BDF1 export context has an empty directory')
    if (initial_state%size() /= this%get_n_state() .or. n_steps < 0) &
         call neko_error('ROM BDF1 export context has inconsistent state dimensions')
    call mkdir(trim(context%directory))
    call this%write_operator_data(trim(context%directory))
    filename = trim(context%directory)//'/a0.csv'
    call rom_model_write_vector_csv(trim(filename), initial_state%x)

    if (present(closure)) then
       call closure%validate_shape(this%get_n_state())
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
          do i = 1, this%get_n_state()
             do j = 1, this%get_n_state()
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
          do i = 1, this%get_n_state()
             write(unit, '(I0,",",I0,",",ES27.16E3)') knot, i, &
                  closure_lifts(i,knot)
          end do
       end do
       close(unit)
       deallocate(closure_times,closure_operators,closure_lifts)
    end if

    has_auxiliary_runtime = .false.
    if (present(auxiliary)) then
       has_auxiliary_runtime = auxiliary%has_runtime()
       if (has_auxiliary_runtime) &
            call auxiliary%write_runtime_export(trim(context%directory))
    end if
    filename = trim(context%directory)//'/metadata.json'
    open(newunit=unit, file=trim(filename), status='replace', action='write', iostat=ios)
    if (ios /= 0) call neko_error('could not open ROM BDF1 export metadata')
    write(unit, '(A)') '{'
    write(unit, '(A,I0,A)') '  "n_state": ', this%get_n_state(), ','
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
    write(unit, '(A)') '  "auxiliary_state_runtime": '// &
         trim(rom_model_json_logical(has_auxiliary_runtime))//','
    if (has_auxiliary_runtime) &
         write(unit, '(A)') '  "auxiliary_state_file": "auxiliary_state.json",'
    write(unit, '(A)') '  "files": {'
    write(unit, '(A)') '    "H": "H.csv", "b": "b.csv",'
    write(unit, '(A)') '    "linear_explicit": "linear_explicit.csv",'
    write(unit, '(A)') '    "linear_implicit": "linear_implicit.csv",'
    if (present(closure)) then
       write(unit, '(A)') '    "Q": "Q.csv", "a0": "a0.csv",'
       write(unit, '(A)') '    "closure_times": "closure_times.csv",'
       write(unit, '(A)') '    "closure_operators": "closure_operators.csv",'
       if (has_auxiliary_runtime) then
          write(unit, '(A)') '    "closure_lifts": "closure_lifts.csv",'
          write(unit, '(A)') '    "auxiliary_state": "auxiliary_state.json"'
       else
          write(unit, '(A)') '    "closure_lifts": "closure_lifts.csv"'
       end if
    else
       if (has_auxiliary_runtime) then
          write(unit, '(A)') '    "Q": "Q.csv", "a0": "a0.csv",'
          write(unit, '(A)') '    "auxiliary_state": "auxiliary_state.json"'
       else
          write(unit, '(A)') '    "Q": "Q.csv", "a0": "a0.csv"'
       end if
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

end module rom_model_export
