!> Owns backend-aware projection metrics and basis admissibility diagnostics.
!! The field operations retain the same Neko solver, mass and BC contracts used
!! by the basis handoff.
module rom_projection_metrics
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use vector_bc_projector, only: vector_bc_projector_t
  use field, only: field_t
  use field_math, only: field_add2s2, field_col3, field_rzero, field_copy
  use operators, only: div, ortho
  use gather_scatter, only: GS_OP_ADD
  use math, only: col2, glsc3
  use device_math, only: device_col2, device_glsc3
  use opr_device, only: device_ortho
  use device, only: device_event_sync, DEVICE_TO_HOST, HOST_TO_DEVICE
  use neko_config, only: NEKO_BCKND_DEVICE
  use num_types, only: rp
  use comm, only: pe_rank
  use, intrinsic :: iso_c_binding, only: c_ptr
  use logger, only: neko_log
  use utils, only: mkdir
  implicit none
  private

  public :: rom_col2_B, rom_col2_Binv, rom_weighted_norm
  public :: rom_apply_velocity_bc
  public :: rom_divergence_norm, rom_bc_residual_norm, rom_weak_continuity_norm
  public :: rom_record_rank_stage, rom_basis_diagnostics_path_for_outer
  public :: rom_integer_string, rom_basis_diagnostics_path

contains

  !> Multiply a mesh field by Neko's SEM diagonal on the active backend.
  !! The coefficient mirror is selected explicitly so a host `%x` write can
  !! never silently replace the device arithmetic on HIP/CUDA builds.
  subroutine rom_col2_B(field, fluid, n)
    type(field_t), intent(inout) :: field
    type(fluid_pnpn_t), intent(in) :: fluid
    integer, intent(in) :: n
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_col2(field%x_d, fluid%c_Xh%B_d, n)
    else
       call col2(field%x, fluid%c_Xh%B, n)
    end if
  end subroutine rom_col2_B

  !> Divide a mesh field by Neko's SEM diagonal on the active backend.
  !! This is the final step of the mass-weighted gather/average
  !! u_c = B^{-1} GS(B u) used to recover a continuous nodal field.
  subroutine rom_col2_Binv(field, fluid, n)
    type(field_t), intent(inout) :: field
    type(fluid_pnpn_t), intent(in) :: fluid
    integer, intent(in) :: n
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call device_col2(field%x_d, fluid%c_Xh%Binv_d, n)
    else
       call col2(field%x, fluid%c_Xh%Binv, n)
    end if
  end subroutine rom_col2_Binv

  !> Return a global SEM-weighted squared norm for a mesh field.
  function rom_weighted_norm(field, weight, weight_d, n) result(value)
    type(field_t), intent(in) :: field
    real(kind=rp), intent(in) :: weight(:,:,:,:)
    type(c_ptr), intent(in) :: weight_d
    integer, intent(in) :: n
    real(kind=rp) :: value
    if (NEKO_BCKND_DEVICE .eq. 1) then
       value = device_glsc3(field%x_d, weight_d, field%x_d, n)
    else
       value = glsc3(field%x, weight, field%x, n)
    end if
  end function rom_weighted_norm

  !> Apply the selected primal or adjoint velocity boundary projector.
  !! The optional projector is supplied only for the adjoint test-basis
  !! handoff; the forward trial path continues to use the fluid projector.
  subroutine rom_apply_velocity_bc(fluid, velocity_projector, u, v, w, n)
    type(fluid_pnpn_t), intent(inout) :: fluid
    class(vector_bc_projector_t), target, intent(inout) :: velocity_projector
    type(field_t), intent(inout) :: u, v, w
    integer, intent(in) :: n

    ! Preserve the identity of mapped field storage across the polymorphic
    ! projector call; assumed-shape forwarding can create a temporary on CCE.
    call velocity_projector%apply(u%x, v%x, w%x, n)
  end subroutine rom_apply_velocity_bc

  !> Measure the strong SEM divergence in the velocity mass norm.
  subroutine rom_divergence_norm(fluid, u, v, w, divergence, n, value)
    type(fluid_pnpn_t), intent(in) :: fluid
    type(field_t), intent(in) :: u, v, w
    type(field_t), intent(inout) :: divergence
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: value

    if (NEKO_BCKND_DEVICE .eq. 1) then
       call div(divergence%x_d, u%x_d, v%x_d, w%x_d, fluid%c_Xh)
    else
       call div(divergence%x, u%x, v%x, w%x, fluid%c_Xh)
    end if
    value = sqrt(max(0.0_rp, rom_weighted_norm(divergence, fluid%c_Xh%B, &
         fluid%c_Xh%B_d, n)))
  end subroutine rom_divergence_norm

  !> Measure the residual of Neko's homogeneous velocity projector.
  subroutine rom_bc_residual_norm(fluid, u, v, w, bc_u, bc_v, bc_w, n, value, &
       velocity_projector)
    type(fluid_pnpn_t), target, intent(inout) :: fluid
    type(field_t), intent(inout) :: u, v, w
    type(field_t), intent(inout) :: bc_u, bc_v, bc_w
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: value
    class(vector_bc_projector_t), target, intent(inout), optional :: velocity_projector
    real(kind=rp) :: norm_squared
    class(vector_bc_projector_t), pointer :: selected_projector

    if (present(velocity_projector)) then
       selected_projector => velocity_projector
    else
       selected_projector => fluid%bcs_vel_projector
    end if
    call field_copy(bc_u, u); call field_copy(bc_v, v); call field_copy(bc_w, w)
    call rom_apply_velocity_bc(fluid, selected_projector, bc_u, bc_v, bc_w, n)
    call field_add2s2(bc_u, u, -1.0_rp, n)
    call field_add2s2(bc_v, v, -1.0_rp, n)
    call field_add2s2(bc_w, w, -1.0_rp, n)
    norm_squared = rom_weighted_norm(bc_u, fluid%c_Xh%B, fluid%c_Xh%B_d, n) + &
         rom_weighted_norm(bc_v, fluid%c_Xh%B, fluid%c_Xh%B_d, n) + &
         rom_weighted_norm(bc_w, fluid%c_Xh%B, fluid%c_Xh%B_d, n)
    value = sqrt(max(0.0_rp, norm_squared))
  end subroutine rom_bc_residual_norm

  !> Measure Neko's assembled weak continuity residual for a velocity field.
  !!
  !! This follows the production Pn/Pn pressure-residual path: the force is
  !! formed as rho*u, weighted by the SEM diagonal B, evaluated by
  !! `prs_res%compute`, gathered and pressure-BC restricted, and finally
  !! measured with Neko's multiplicity metric.  It is deliberately not a
  !! pressure solve and is therefore safe for the direct-POD handoff.
  subroutine rom_weak_continuity_norm(fluid, u, v, w, p_work, p_rhs, f_x, f_y, &
       f_z, u_zero, v_zero, w_zero, event, n, value)
    type(fluid_pnpn_t), intent(inout) :: fluid
    type(field_t), intent(inout) :: u, v, w
    type(field_t), intent(inout) :: p_work, p_rhs, f_x, f_y, f_z
    type(field_t), intent(inout) :: u_zero, v_zero, w_zero
    type(c_ptr), intent(inout) :: event
    integer, intent(in) :: n
    real(kind=rp), intent(out) :: value

    call field_col3(f_x, u, fluid%rho)
    call field_col3(f_y, v, fluid%rho)
    call field_col3(f_z, w, fluid%rho)
    call rom_col2_B(f_x, fluid, n)
    call rom_col2_B(f_y, fluid, n)
    call rom_col2_B(f_z, fluid, n)
    call field_rzero(p_work)
    call fluid%prs_res%compute(p_work, p_rhs, u, v, w, u_zero, v_zero, w_zero, &
         f_x, f_y, f_z, fluid%c_Xh, fluid%gs_Xh, fluid%bc_prs_surface, &
         fluid%bc_sym_surface, fluid%Ax_prs, 0.0_rp, 1.0_rp, u_zero, &
         fluid%rho, event)
    if (.not. fluid%prs_dirichlet) then
       if (NEKO_BCKND_DEVICE .eq. 1) then
          call device_ortho(p_rhs%x_d, fluid%glb_n_points, n)
       else
          call ortho(p_rhs%x, fluid%glb_n_points, n)
       end if
    end if
    call fluid%gs_Xh%op(p_rhs, GS_OP_ADD, event)
    call device_event_sync(event)
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call p_rhs%copy_from(DEVICE_TO_HOST, sync=.true.)
    call fluid%bcs_prs_projector%apply(p_rhs%x, n)
    if (NEKO_BCKND_DEVICE .eq. 1) &
         call p_rhs%copy_from(HOST_TO_DEVICE, sync=.true.)
    value = sqrt(max(0.0_rp, rom_weighted_norm(p_rhs, fluid%c_Xh%mult, &
         fluid%c_Xh%mult_d, n)))
  end subroutine rom_weak_continuity_norm

  !> Append one measured rank transition to a family-specific CSV stream.
  !! Rank -1 and rejection count -1 mean that the stage is unknown or was not
  !! reached; status and reason distinguish those cases explicitly.
  subroutine rom_record_rank_stage(outer_iteration, family, stage, rank, status, &
       rejected_count, reason)
    integer, intent(in) :: outer_iteration, rank, rejected_count
    character(len=*), intent(in) :: family, stage, status, reason
    character(len=:), allocatable :: path
    integer :: unit, ios
    logical :: exists
    integer(kind=8) :: file_size

    if (pe_rank /= 0) return
    path = 'rom_rank_provenance_' // trim(family) // '.csv'
    call rom_basis_diagnostics_path_for_outer(outer_iteration, path)
    inquire(file=trim(path), exist=exists, size=file_size, iostat=ios)
    if (ios /= 0) then
       exists = .false.
       file_size = 0
    end if
    open(newunit=unit, file=trim(path), status='unknown', position='append', &
         action='write', iostat=ios)
    if (ios /= 0) then
       call neko_log%warning('Could not append ROM rank provenance: ' // trim(path))
       return
    end if
    if (.not. exists .or. file_size == 0) then
       write(unit, '(A)') &
            'outer_iteration,family,stage,rank,status,rejected_count,rejection_reason'
    end if
    write(unit, '(I0,",",A,",",A,",",I0,",",A,",",I0,",",A)') &
         outer_iteration, trim(family), trim(stage), rank, trim(status), &
         rejected_count, trim(reason)
    flush(unit)
    close(unit)
  end subroutine rom_record_rank_stage

  !> Resolve a provenance filename without needing the full simulation object.
  subroutine rom_basis_diagnostics_path_for_outer(outer_iteration, configured)
    integer, intent(in) :: outer_iteration
    character(len=:), allocatable, intent(inout) :: configured
    character(len=1024) :: basename, directory
    integer :: slash

    basename = trim(configured)
    slash = scan(trim(basename), '/', back=.true.)
    if (slash > 0) basename = basename(slash+1:)
    write(directory, '("rom_output/outer_",I3.3,"/basis_diagnostics/")') &
         outer_iteration
    call mkdir('rom_output')
    call mkdir(trim(directory))
    configured = trim(directory) // trim(basename)
  end subroutine rom_basis_diagnostics_path_for_outer

  function rom_integer_string(value) result(string)
    integer, intent(in) :: value
    character(len=:), allocatable :: string
    character(len=32) :: buffer

    write(buffer, '(I0)') value
    string = trim(buffer)
  end function rom_integer_string

  !> Place basis-admissibility diagnostics below the matching ROM outer output.
  !! @param[in] simulation Simulation carrying the current outer index.
  !! @param[inout] configured Configured diagnostic filename; its basename is
  !! retained while the ROM output directory is made authoritative.
  subroutine rom_basis_diagnostics_path(simulation, configured)
    type(simulation_t), intent(in) :: simulation
    character(len=:), allocatable, intent(inout) :: configured
    character(len=1024) :: basename, directory
    integer :: slash

    basename = trim(configured)
    slash = scan(trim(basename), '/', back=.true.)
    if (slash > 0) basename = basename(slash+1:)
    write(directory, '("rom_output/outer_",I3.3,"/basis_diagnostics/")') &
         simulation%current_design_iteration
    call mkdir('rom_output')
    call mkdir(trim(directory))
    configured = trim(directory)//trim(basename)
  end subroutine rom_basis_diagnostics_path

end module rom_projection_metrics
