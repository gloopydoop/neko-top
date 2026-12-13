!> Projection of Neko's canonical initial fields into an active ROM basis.
!! The basis owns the weighted projection; this component owns the reduced
!! Gram solve and the temporary field/vector leases shared by fixed and
!! adaptive assembly.
module rom_initial_projection
  use num_types, only: rp
  use vector, only: vector_t
  use field, only: field_t
  use matrix, only: matrix_t
  use simulation_m, only: simulation_t
  use rom_lift, only: rom_lift_t
  use scratch_registry, only: neko_scratch_registry
  use rom_basis, only: rom_basis_t
  use rom_dense_algebra, only: rom_dense_solve
  use utils, only: neko_error
  implicit none
  private
  public :: rom_project_initial_coefficients
  public :: rom_project_simulation_initial_state
contains
  !> Project the reset Neko simulation state using its active scalar policy.
  !! Fixed and adaptive operator assembly share this dispatch, including the
  !! same velocity/scalar lift subtraction and Gram solve.
  subroutine rom_project_simulation_initial_state(basis, weights, trial_mass, &
       lift, simulation, has_scalar, initial_state)
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(matrix_t), intent(in) :: trial_mass
    type(rom_lift_t), intent(inout) :: lift
    type(simulation_t), intent(inout) :: simulation
    logical, intent(in) :: has_scalar
    type(vector_t), intent(inout) :: initial_state

    if (has_scalar) then
       if (.not. associated(simulation%scalars)) call neko_error( &
            'ROM scalar initial-state projection has no scalar simulation')
       call rom_project_initial_coefficients(basis,weights,trial_mass, &
            lift%velocity,simulation%fluid%u,simulation%fluid%v, &
            simulation%fluid%w,basis%scalar_metric_weight,initial_state, &
            simulation%scalars%scalar_fields(1)%scalar%s,lift%scalar)
    else
       call rom_project_initial_coefficients(basis,weights,trial_mass, &
            lift%velocity,simulation%fluid%u,simulation%fluid%v, &
            simulation%fluid%w,basis%scalar_metric_weight,initial_state)
    end if
  end subroutine rom_project_simulation_initial_state

  subroutine rom_project_initial_coefficients(basis, weights, trial_mass, &
       velocity_lift, u, v, w, scalar_weight, initial_state, &
       scalar_state, scalar_lift)
    type(rom_basis_t), intent(in) :: basis
    type(vector_t), intent(in) :: weights
    type(matrix_t), intent(in) :: trial_mass
    type(field_t), intent(inout) :: velocity_lift(3)
    type(field_t), intent(in) :: u, v, w
    real(kind=rp), intent(in) :: scalar_weight
    type(vector_t), intent(inout) :: initial_state
    type(field_t), intent(in), optional :: scalar_state
    type(field_t), intent(inout), optional :: scalar_lift
    type(vector_t), pointer :: rhs, field_values
    type(field_t), pointer :: field_work
    integer :: rhs_index, field_values_index, field_work_index
    integer :: n, r
    character(len=256) :: message

    n = weights%size()
    r = basis%n_modes
    if (r < 1 .or. trial_mass%get_nrows() /= r .or. &
         trial_mass%get_ncols() /= r) then
       write(message,'(A,I0,A,I0,A,I0)') &
            'ROM initial projection rank/mass rows/cols: ',r,'/', &
            trial_mass%get_nrows(),'/',trial_mass%get_ncols()
       call neko_error(trim(message))
    end if
    call neko_scratch_registry%request_vector(rhs, rhs_index, r, .true.)
    call neko_scratch_registry%request_vector(field_values, field_values_index, n, .true.)
    call neko_scratch_registry%request_field(field_work, field_work_index, &
         velocity_lift(1)%dof, .true.)
    if (present(scalar_state)) then
       if (.not. present(scalar_lift)) call neko_error( &
            'ROM scalar initial projection requires its scalar lift')
       call basis%project_initial_state(weights, velocity_lift, u, v, w, &
            rhs, field_work, field_values, scalar_weight, scalar_state, scalar_lift)
    else
       if (present(scalar_lift)) call neko_error( &
            'ROM scalar lift supplied without a scalar initial state')
       call basis%project_initial_state(weights, velocity_lift, u, v, w, &
            rhs, field_work, field_values, scalar_weight)
    end if
    call rom_dense_solve(trial_mass, rhs, initial_state)
    call neko_scratch_registry%relinquish_field(field_work_index)
    call neko_scratch_registry%relinquish_vector([rhs_index, field_values_index])
    nullify(rhs, field_values, field_work)
  end subroutine rom_project_initial_coefficients
end module rom_initial_projection
