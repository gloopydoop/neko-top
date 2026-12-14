!> Output routines for the ROM problem's reduced spatial and trajectory exports.
!! The view borrows live storage owned by rom_problem_t and is valid only for
!! the duration of these calls. Output may request explicit device-to-host copies
!! of its borrowed weights and lift vectors, matching the prior driver schedule.
module rom_problem_export
  use num_types, only: rp, dp
  use vector, only: vector_t
  use matrix, only: matrix_t
  use simulation_m, only: simulation_t
  use fluid_pnpn, only: fluid_pnpn_t
  use comm, only: pe_rank, pe_size, NEKO_COMM
  use mpi_f08, only: MPI_Barrier
  use device, only: DEVICE_TO_HOST
  use neko_config, only: NEKO_BCKND_DEVICE
  use utils, only: neko_error, mkdir
  use lapack_interfaces, only: dgesv, dgesvd
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  private
  public :: rom_problem_export_view_t
  public :: rom_problem_export_reduced_system
  public :: rom_problem_export_reference_trajectory
  public :: rom_problem_json_logical

  type :: rom_problem_export_view_t
     character(len=:), allocatable :: reduced_system_export_directory
     type(simulation_t), pointer :: simulation => null()
     type(matrix_t), pointer :: basis_modes => null(), test_basis_modes => null()
     type(matrix_t), pointer :: mass => null(), trial_mass => null(), enriched_mass => null()
     type(matrix_t), pointer :: fixed_linear => null(), fixed_implicit => null()
     type(matrix_t), pointer :: candidate_brinkman => null()
     type(matrix_t), pointer :: quadratic(:) => null()
     type(matrix_t), pointer :: states => null()
     type(matrix_t), pointer :: family_cross_mass => null()
     type(vector_t), pointer :: fixed_constant => null(), initial_state => null()
     type(vector_t), pointer :: candidate_brinkman_lift => null()
     type(vector_t), pointer :: weights => null(), scalar_lift => null()
     type(vector_t), pointer :: lift_velocity(:) => null()
     real(kind=rp), allocatable :: memory_D(:,:)
     character(len=128), allocatable :: closure_headers(:)
     real(kind=rp), allocatable :: closure_values(:)
     real(kind=rp), pointer :: pod_overlap_forward(:,:) => null()
     real(kind=rp), pointer :: pod_overlap_adjoint(:,:) => null()
     real(kind=rp), pointer :: cross_mass_singular_values(:) => null()
     integer, pointer :: forward_family_indices(:) => null()
     integer, pointer :: adjoint_family_indices(:) => null()
     integer :: basis_n_rows = 0, basis_n_modes = 0, basis_n_fields = 0
     integer :: test_basis_n_rows = 0, test_basis_n_modes = 0
     logical :: uses_dual_basis = .false., forward_constrained_enriched = .false.
     logical :: has_scalar = .false., dealias = .false.
     logical :: memory_closure_enabled = .false., memory_closure_use_history = .false.
     logical :: forward_galerkin = .false., separate_pod = .false.
     logical :: forward_enriched_adjoint = .false., enriched_galerkin = .false.
     logical :: differentiate_basis = .false.
     integer :: dealias_gl_order = 0, enriched_adjoint_rank = 0
     integer :: rank_forward = 0, rank_adjoint = 0, rank_enriched = 0
     integer :: dictionary_n_forward = 0, dictionary_n_adjoint = 0
     integer :: dictionary_numerical_rank = 0
     integer :: active_trial_mass_rank = 0, active_test_mass_rank = 0
     integer :: cross_mass_retained_rank = 0, n_steps = 0, substeps = 0
     real(kind=rp) :: dictionary_mass_condition = 0.0_rp
     real(kind=rp) :: dictionary_cross_mass_condition = 0.0_rp
     real(kind=rp) :: active_trial_mass_condition = 0.0_rp
     real(kind=rp) :: active_test_mass_condition = 0.0_rp
     real(kind=rp) :: cross_mass_sigma_min = 0.0_rp, cross_mass_sigma_max = 0.0_rp
     real(kind=rp) :: cross_mass_condition = 0.0_rp
     real(kind=rp) :: scalar_metric_weight = 0.0_rp, time_start = 0.0_rp
     real(kind=rp) :: time_end = 0.0_rp, dt = 0.0_rp, viscosity = 0.0_rp, density = 0.0_rp
     real(kind=rp) :: basis_transform_tau = 0.0_rp
     ! Legacy JSON field retained for existing reduced-system consumers.
     real(kind=rp) :: eddy_viscosity_ratio = 0.0_rp
     real(kind=rp) :: memory_closure_tau = 0.0_rp, admissibility_tolerance = 0.0_rp
     character(len=32) :: basis_forward = '', basis_adjoint = '', basis_transform = ''
     character(len=64) :: formulation = '', sensitivity_source = ''
  end type rom_problem_export_view_t

contains

  !> Preserve the existing exported cross-mass diagnostic and return its
  !! metadata value without mutating the borrowed read-only export view.
  function rom_problem_check_dictionary_cross_mass(cross_mass, tolerance) result(condition)
    real(kind=rp), intent(in) :: cross_mass(:,:), tolerance
    real(kind=rp) :: condition
    real(kind=rp), allocatable :: a(:,:), singular(:), u(:,:), vt(:,:), work(:)
    integer :: m, n, k, info, lwork
    real(kind=rp) :: threshold
    m = size(cross_mass,1); n = size(cross_mass,2); k = min(m,n)
    if (k < 1) then
       condition = huge(0.0_rp)
       return
    end if
    allocate(a(m,n), singular(k), u(1,1), vt(1,1))
    a = cross_mass
    lwork = -1
    allocate(work(1))
    call dgesvd('N', 'N', m, n, a, m, singular, u, 1, vt, 1, work, lwork, info)
    if (info /= 0 .or. .not. ieee_is_finite(work(1))) call neko_error( &
         'ROM family cross-mass SVD workspace query failed')
    lwork = max(1, ceiling(work(1)))
    deallocate(work)
    allocate(work(lwork))
    call dgesvd('N', 'N', m, n, a, m, singular, u, 1, vt, 1, work, lwork, info)
    if (info /= 0 .or. singular(1) <= 0.0_rp) then
       condition = huge(0.0_rp)
    else
       threshold = max(tolerance, 100.0_rp*epsilon(1.0_rp)) * singular(1)
       k = count(singular > threshold)
       condition = singular(1) / max(singular(max(1,k)), tiny(1.0_rp))
    end if
    deallocate(a, singular, u, vt, work)
  end function rom_problem_check_dictionary_cross_mass

  !> Write element-local projection data on every rank, keyed by global
  !! element ID. Basis rows retain native contiguous GLL order for each field
  !! and local element; no spatial gather or reorientation is performed.
  subroutine rom_problem_export_projection_shard(view)
    type(rom_problem_export_view_t), intent(inout) :: view
    type(fluid_pnpn_t), pointer :: fluid
    real(kind=dp), allocatable :: local_lift(:, :, :, :, :), basis64(:, :), weights64(:)
    integer :: unit, el, npts, nfields, nx, ny, nz
    character(len=6) :: rank_string
    character(len=512) :: filename

    if (.not. associated(view%simulation)) &
         call neko_error('projection shard export has no bound simulation')
    select type (fluid_in => view%simulation%fluid)
    type is (fluid_pnpn_t)
       fluid => fluid_in
    class default
       call neko_error('projection shard export requires a Pn/Pn fluid')
    end select

    write(rank_string, '(I6.6)') pe_rank
    nx = fluid%u%Xh%lx
    ny = fluid%u%Xh%ly
    nz = fluid%u%Xh%lz
    npts = fluid%u%dof%size()
    nfields = view%basis_n_fields
    if (nfields < 3 .or. nfields > 4 .or. &
         view%basis_n_rows /= nfields*npts .or. &
         npts /= nx*ny*nz*fluid%msh%nelv) then
       call neko_error('projection shard basis rows do not match local Neko fields')
    end if

    filename = trim(view%reduced_system_export_directory)// &
         '/elements_rank'//rank_string//'.csv'
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)') 'local_element_index,global_element_id'
    do el = 1, fluid%msh%nelv
       write(unit, '(I0,A,I0)') el, ',', fluid%msh%elements(el)%e%id()
    end do
    close(unit)

    filename = trim(view%reduced_system_export_directory)// &
         '/trial_basis_rank'//rank_string//'.bin'
    basis64 = real(view%basis_modes%x, kind=dp)
    call rom_problem_write_matrix_binary_dp(trim(filename), basis64)
    filename = trim(view%reduced_system_export_directory)// &
         '/test_basis_rank'//rank_string//'.bin'
    if (view%uses_dual_basis) then
       basis64 = real(view%test_basis_modes%x, kind=dp)
    else
       basis64 = real(view%basis_modes%x, kind=dp)
    end if
    call rom_problem_write_matrix_binary_dp(trim(filename), basis64)
    deallocate(basis64)

    ! `weights` is the same local GLL Jacobian/quadrature measure used by the
    ! native ROM assembly contractions, including their metric convention.
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call view%weights%copy_from(DEVICE_TO_HOST, sync=.true.)
       do el = 1, 3
          call view%lift_velocity(el)%copy_from(DEVICE_TO_HOST, sync=.true.)
       end do
       if (view%has_scalar) &
            call view%scalar_lift%copy_from(DEVICE_TO_HOST, sync=.true.)
    end if
    filename = trim(view%reduced_system_export_directory)// &
         '/weights_rank'//rank_string//'.bin'
    weights64 = real(view%weights%x, kind=dp)
    call rom_problem_write_vector_binary_dp(trim(filename), weights64)
    deallocate(weights64)

    allocate(local_lift(nx, ny, nz, fluid%msh%nelv, nfields))
    do el = 1, 3
       local_lift(:, :, :, :, el) = real(reshape(view%lift_velocity(el)%x, &
            [nx, ny, nz, fluid%msh%nelv]), kind=dp)
    end do
    if (nfields == 4) local_lift(:, :, :, :, 4) = real(reshape(view%scalar_lift%x, &
         [nx, ny, nz, fluid%msh%nelv]), kind=dp)
    filename = trim(view%reduced_system_export_directory)// &
         '/lift_rank'//rank_string//'.bin'
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) local_lift
    close(unit)
    deallocate(local_lift)
  end subroutine rom_problem_export_projection_shard

  !> Projection shards have a stable interchange precision independent of
  !! the precision selected for the linked Neko build.
  subroutine rom_problem_write_matrix_binary_dp(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: values(:, :)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_matrix_binary_dp

  subroutine rom_problem_write_vector_binary_dp(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=dp), intent(in) :: values(:)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_vector_binary_dp

  !> Export the exact reduced operators used by the current BDF1 solve.
  !! This reference-design inspection boundary writes the actual candidate
  !! objects passed to rom_model_t without altering operators or trajectories.
  subroutine rom_problem_export_reduced_system(view, constant, linear, implicit_linear, &
       dictionary_cross_mass_condition)
    type(rom_problem_export_view_t), intent(inout) :: view
    type(vector_t), intent(inout) :: constant
    type(matrix_t), intent(in) :: linear, implicit_linear
    integer :: unit, unit_map
    integer :: r, trial_rank, test_rank, i
    character(len=512) :: filename
    character(len=32) :: logical_string
    real(kind=rp), allocatable :: cross_mass(:, :), system(:, :), coordinates(:, :)
    integer, allocatable :: pivots(:)
    integer :: ierr
    integer :: info
    real(kind=rp), intent(out) :: dictionary_cross_mass_condition

    ! Reduced operators remain root-owned, while spatial basis shards are
    ! written independently by every Neko rank.  Establish the directory
    ! before any rank opens its shard files.
    dictionary_cross_mass_condition = view%dictionary_cross_mass_condition
    if (pe_rank == 0) call mkdir(trim(view%reduced_system_export_directory))
    call MPI_Barrier(NEKO_COMM, ierr)
    call rom_problem_export_projection_shard(view)
    if (pe_rank /= 0) return
    r = view%mass%get_nrows()
    trial_rank = view%basis_n_modes
    test_rank = trial_rank
    if (view%uses_dual_basis) &
         test_rank = view%test_basis_n_modes

    filename = trim(view%reduced_system_export_directory)//'/H.csv'
    call rom_problem_write_matrix_csv(trim(filename), view%mass%x)
    if (associated(view%pod_overlap_forward) .and. &
         associated(view%pod_overlap_adjoint)) then
       if (size(view%pod_overlap_forward,1) /= r .or. &
            size(view%pod_overlap_adjoint,1) /= r) call neko_error( &
            'POD coordinate maps do not match the enriched mass matrix')
       allocate(system(r,r), pivots(r))
       system = view%mass%x
       coordinates = view%pod_overlap_forward
       call dgesv(r, size(coordinates,2), system, r, pivots, coordinates, &
            r, info)
       if (info /= 0 .or. any(.not. ieee_is_finite(coordinates))) call neko_error( &
            'failed to solve forward POD coordinate map')
       filename = trim(view%reduced_system_export_directory)//'/T_F.csv'
       call rom_problem_write_matrix_csv(trim(filename), coordinates)
       deallocate(coordinates)
       system = view%mass%x
       coordinates = view%pod_overlap_adjoint
       call dgesv(r, size(coordinates,2), system, r, pivots, coordinates, &
            r, info)
       if (info /= 0 .or. any(.not. ieee_is_finite(coordinates))) call neko_error( &
            'failed to solve adjoint POD coordinate map')
       filename = trim(view%reduced_system_export_directory)//'/T_A.csv'
       call rom_problem_write_matrix_csv(trim(filename), coordinates)
       deallocate(system, coordinates, pivots)
    end if
    if (view%forward_constrained_enriched) then
       filename = trim(view%reduced_system_export_directory)//'/test_H.csv'
       call rom_problem_write_matrix_csv(trim(filename), view%enriched_mass%x)
    end if
    filename = trim(view%reduced_system_export_directory)//'/trial_mass.csv'
    call rom_problem_write_matrix_csv(trim(filename), view%trial_mass%x)
    filename = trim(view%reduced_system_export_directory)//'/b.csv'
    call rom_problem_write_vector_csv(trim(filename), constant%x)
    filename = trim(view%reduced_system_export_directory)//'/linear_explicit.csv'
    call rom_problem_write_matrix_csv(trim(filename), linear%x)
    filename = trim(view%reduced_system_export_directory)//'/linear_implicit.csv'
    call rom_problem_write_matrix_csv(trim(filename), implicit_linear%x)
    filename = trim(view%reduced_system_export_directory)//'/Q.csv'
    call rom_problem_write_quadratic_csv(trim(filename), view%quadratic)
    filename = trim(view%reduced_system_export_directory)//'/a0.csv'
    call rom_problem_write_vector_csv(trim(filename), view%initial_state%x)
    if (allocated(view%memory_D)) then
       call rom_problem_write_matrix_csv(trim(view%reduced_system_export_directory)//'/memory_D.csv', &
            view%memory_D)
       call rom_problem_write_vector_csv(trim(view%reduced_system_export_directory)//'/memory_indices.csv', &
            real(view%forward_family_indices,rp))
    end if

    if (associated(view%forward_family_indices) .and. &
         associated(view%adjoint_family_indices)) then
       filename = trim(view%reduced_system_export_directory)//'/family_indices.csv'
       open(newunit=unit_map, file=trim(filename), status='replace', action='write')
       write(unit_map, '(A)') 'family,family_index,dictionary_index'
       do i = 1, size(view%forward_family_indices)
          write(unit_map, '(A,",",I0,",",I0)') 'forward', i, &
               view%forward_family_indices(i)
       end do
       do i = 1, size(view%adjoint_family_indices)
          write(unit_map, '(A,",",I0,",",I0)') 'adjoint', i, &
               view%adjoint_family_indices(i)
       end do
       close(unit_map)
       if (allocated(view%family_cross_mass%x)) then
          cross_mass = view%family_cross_mass%x
       else
          allocate(cross_mass(0,0))
       end if
       if (size(cross_mass,1) > 0 .and. size(cross_mass,2) > 0) then
          dictionary_cross_mass_condition = &
               rom_problem_check_dictionary_cross_mass(cross_mass, view%admissibility_tolerance)
          filename = trim(view%reduced_system_export_directory)//'/cross_mass.csv'
          call rom_problem_write_matrix_csv(trim(filename), cross_mass)
       end if
       if (allocated(cross_mass)) deallocate(cross_mass)
    end if

    ! These split files make the lift and design-dependent pieces inspectable
    ! without changing the compact runtime files above.
    filename = trim(view%reduced_system_export_directory)//'/fixed_constant.csv'
    call rom_problem_write_vector_csv(trim(filename), view%fixed_constant%x)
    filename = trim(view%reduced_system_export_directory)//'/brinkman_lift.csv'
    call rom_problem_write_vector_csv(trim(filename), view%candidate_brinkman_lift%x)
    filename = trim(view%reduced_system_export_directory)//'/fixed_linear.csv'
    call rom_problem_write_matrix_csv(trim(filename), view%fixed_linear%x)
    filename = trim(view%reduced_system_export_directory)//'/fixed_implicit.csv'
    call rom_problem_write_matrix_csv(trim(filename), view%fixed_implicit%x)
    filename = trim(view%reduced_system_export_directory)//'/brinkman_operator.csv'
    call rom_problem_write_matrix_csv(trim(filename), view%candidate_brinkman%x)

    ! The final paired bases are written in Fortran column-major order.  The
    ! metadata records the shape and layout for numpy.reshape(order='F').
    filename = trim(view%reduced_system_export_directory)//'/trial_basis.bin'
    call rom_problem_write_matrix_binary(trim(filename), view%basis_modes%x)
    if (view%uses_dual_basis) then
       filename = trim(view%reduced_system_export_directory)//'/test_basis.bin'
       call rom_problem_write_matrix_binary(trim(filename), view%test_basis_modes%x)
    end if
    if (NEKO_BCKND_DEVICE .eq. 1) then
       call view%weights%copy_from(DEVICE_TO_HOST, sync=.true.)
       do i = 1, 3
          call view%lift_velocity(i)%copy_from(DEVICE_TO_HOST, sync=.true.)
       end do
       if (view%has_scalar) call view%scalar_lift%copy_from(DEVICE_TO_HOST, sync=.true.)
    end if
    filename = trim(view%reduced_system_export_directory)//'/weights.bin'
    call rom_problem_write_vector_binary(trim(filename), view%weights%x)
    filename = trim(view%reduced_system_export_directory)//'/lift_velocity.bin'
    call rom_problem_write_vector_matrix_binary(trim(filename), view%lift_velocity)
    if (view%has_scalar) then
       filename = trim(view%reduced_system_export_directory)//'/scalar_lift.bin'
       call rom_problem_write_vector_binary(trim(filename), view%scalar_lift%x)
    end if

    filename = trim(view%reduced_system_export_directory)//'/metadata.json'
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)') '{'
    logical_string = rom_problem_json_logical(view%dealias)
    write(unit, '(A,A,A)') '  "convection_dealias": ', trim(logical_string), ','
    write(unit, '(A,I0,A)') '  "convection_gl_points_per_direction": ', view%dealias_gl_order, ','
    write(unit, '(A,I0,A)') '  "n_state": ', r, ','
    write(unit, '(A,I0,A)') '  "retained_rank": ', r, ','
    write(unit, '(A,I0,A)') '  "trial_basis_rank": ', trial_rank, ','
    write(unit, '(A,I0,A)') '  "test_basis_rank": ', test_rank, ','
    write(unit, '(A,I0,A)') '  "enriched_adjoint_rank": ', &
         view%enriched_adjoint_rank, ','
    write(unit, '(A,A,A)') '  "basis_forward": "', &
         trim(view%basis_forward), '",'
    write(unit, '(A,A,A)') '  "basis_adjoint": "', &
         trim(view%basis_adjoint), '",'
    write(unit, '(A,I0,A)') '  "forward_retained_rank": ', &
         view%rank_forward, ','
    write(unit, '(A,I0,A)') '  "adjoint_retained_rank": ', &
         view%rank_adjoint, ','
    write(unit, '(A,I0,A)') '  "enriched_retained_rank": ', &
         view%rank_enriched, ','
    write(unit, '(A,I0,A)') '  "dictionary_forward_family_rank": ', &
         view%dictionary_n_forward, ','
    write(unit, '(A,I0,A)') '  "dictionary_adjoint_family_rank": ', &
         view%dictionary_n_adjoint, ','
    write(unit, '(A,I0,A)') '  "dictionary_mass_numerical_rank": ', &
         view%dictionary_numerical_rank, ','
    if (view%dictionary_numerical_rank > 0) then
       write(unit, '(A,ES26.16E3,A)') '  "dictionary_mass_condition": ', &
            view%dictionary_mass_condition, ','
    else
       write(unit, '(A)') '  "dictionary_mass_condition": null,'
    end if
    if (allocated(view%family_cross_mass%x)) then
       write(unit, '(A,ES26.16E3,A)') '  "dictionary_cross_mass_condition": ', &
            dictionary_cross_mass_condition, ','
    else
       write(unit, '(A)') '  "dictionary_cross_mass_condition": null,'
    end if
    write(unit, '(A,I0,A)') '  "active_trial_mass_rank": ', &
         view%active_trial_mass_rank, ','
    write(unit, '(A,I0,A)') '  "active_test_mass_rank": ', &
         view%active_test_mass_rank, ','
    write(unit, '(A,ES26.16E3,A)') '  "active_trial_mass_condition": ', &
         view%active_trial_mass_condition, ','
    write(unit, '(A,ES26.16E3,A)') '  "active_test_mass_condition": ', &
         view%active_test_mass_condition, ','
    write(unit, '(A)') '  "family_indices_file": "family_indices.csv",'
    if (allocated(view%family_cross_mass%x)) then
       write(unit, '(A)') '  "cross_mass_file": "cross_mass.csv",'
    else
       write(unit, '(A)') '  "cross_mass_file": null,'
    end if
    write(unit, '(A,I0,A)') '  "trial_basis_rows": ', view%basis_n_rows, ','
    write(unit, '(A)') '  "projection_shard_schema": "neko_element_local_gll_v1",'
    write(unit, '(A)') '  "projection_shards": {'
    write(unit, '(A)') '    "trial_basis_pattern": "trial_basis_rank%06d.bin",'
    write(unit, '(A)') '    "test_basis_pattern": "test_basis_rank%06d.bin",'
    write(unit, '(A)') '    "lift_pattern": "lift_rank%06d.bin",'
    write(unit, '(A)') '    "weights_pattern": "weights_rank%06d.bin",'
    write(unit, '(A)') '    "element_ids_pattern": "elements_rank%06d.csv",'
    write(unit, '(A)') '    "basis_layout": "[nx,ny,nz,nel_local,n_fields,n_modes] Fortran order",'
    write(unit, '(A)') '    "lift_layout": "[nx,ny,nz,nel_local,n_fields] Fortran order",'
    write(unit, '(A)') '    "weights_layout": "[nx,ny,nz,nel_local] Fortran order",'
    if (view%basis_n_fields == 4) then
       write(unit, '(A)') '    "field_order": ["u", "v", "w", "scalar"],'
    else
       write(unit, '(A)') '    "field_order": ["u", "v", "w"],'
    end if
    write(unit, '(A,I0,A)') '    "n_fields": ', view%basis_n_fields, ','
    if (view%basis_n_fields == 4 .and. associated(view%simulation%scalars)) then
       if (allocated(view%simulation%scalars%scalar_fields)) then
          if (size(view%simulation%scalars%scalar_fields) > 0) then
             if (allocated(view%simulation%scalars%scalar_fields(1)%scalar%name)) then
                write(unit, '(A,A,A)') '    "scalar_field_name": "', &
                     trim(view%simulation%scalars%scalar_fields(1)%scalar%name), '",'
             end if
          end if
       end if
    end if
    write(unit, '(A,I0,A)') '    "nx": ', view%simulation%fluid%u%Xh%lx, ','
    write(unit, '(A,I0,A)') '    "ny": ', view%simulation%fluid%u%Xh%ly, ','
    write(unit, '(A,I0,A)') '    "nz": ', view%simulation%fluid%u%Xh%lz, ','
    write(unit, '(A,I0,A)') '    "neko_shard_count": ', pe_size, ','
    write(unit, '(A,ES24.16,A)') '    "scalar_metric_weight": ', &
         view%scalar_metric_weight, ','
    write(unit, '(A)') '    "precision": "float64"'
    write(unit, '(A)') '  },'
    write(unit, '(A,I0,A)') '  "test_basis_rows": ', view%test_basis_n_rows, ','
    write(unit, '(A,A,A)') '  "formulation": "', trim(view%formulation), '",'
    write(unit, '(A,A,A)') '  "sensitivity_source": "', &
         trim(view%sensitivity_source), '",'
    write(unit, '(A,A,A)') '  "basis_transform": "', &
         trim(view%basis_transform), '",'
    logical_string = rom_problem_json_logical(view%differentiate_basis)
    write(unit, '(A,A,A)') '  "differentiate_basis": ', trim(logical_string), ','
    write(unit, '(A,ES24.16,A)') '  "basis_transform_tau": ', &
         view%basis_transform_tau, ','
    logical_string = rom_problem_json_logical(view%forward_constrained_enriched)
    write(unit, '(A,A,A)') '  "forward_constrained_enriched": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(view%forward_galerkin)
    write(unit, '(A,A,A)') '  "forward_galerkin": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(view%separate_pod)
    write(unit, '(A,A,A)') '  "separate_pod": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(view%forward_enriched_adjoint)
    write(unit, '(A,A,A)') '  "forward_enriched_adjoint": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(view%enriched_galerkin)
    write(unit, '(A,A,A)') '  "enriched_galerkin": ', trim(logical_string), ','
    logical_string = rom_problem_json_logical(view%has_scalar)
    write(unit, '(A,A,A)') '  "has_scalar": ', trim(logical_string), ','
    write(unit, '(A,ES24.16,A)') '  "scalar_metric_weight": ', &
         view%scalar_metric_weight, ','
    write(unit, '(A,ES24.16,A)') '  "time_start": ', view%time_start, ','
    write(unit, '(A,ES24.16,A)') '  "time_end": ', view%time_end, ','
    write(unit, '(A,ES24.16,A)') '  "dt": ', view%dt, ','
    write(unit, '(A,I0,A)') '  "n_steps": ', view%n_steps, ','
    write(unit, '(A,I0,A)') '  "substeps": ', view%substeps, ','
    write(unit, '(A,ES24.16,A)') '  "viscosity": ', view%viscosity, ','
    write(unit, '(A,ES24.16,A)') '  "density": ', view%density, ','
    write(unit, '(A,ES24.16,A)') '  "cross_mass_sigma_min": ', &
         view%cross_mass_sigma_min, ','
    write(unit, '(A,ES24.16,A)') '  "cross_mass_sigma_max": ', &
         view%cross_mass_sigma_max, ','
    write(unit, '(A,ES26.16E3,A)') '  "cross_mass_condition": ', &
         view%cross_mass_condition, ','
    write(unit, '(A,I0,A)') '  "cross_mass_retained_rank": ', &
         view%cross_mass_retained_rank, ','
    write(unit, '(A)', advance='no') '  "cross_mass_singular_values": ['
    if (associated(view%cross_mass_singular_values)) then
       do i = 1, size(view%cross_mass_singular_values)
          if (i > 1) write(unit, '(A)', advance='no') ', '
          write(unit, '(ES24.16)', advance='no') view%cross_mass_singular_values(i)
       end do
    end if
    write(unit, '(A)') '],'
    write(unit, '(A)') '  "basis_layout": "field-major, column-major float64 binary",'
    write(unit, '(A)') '  "q_indexing": "Q[i,j,k] = sum_jk coefficient for residual i",'
    write(unit, '(A)') '  "b_definition": "fixed_constant - candidate_brinkman_lift",'
    if (view%memory_closure_enabled) then
       write(unit, '(A)') '  "linear_explicit_definition": "fixed_linear + memory_A",'
       if (view%memory_closure_use_history) then
          write(unit, '(A)') '  "temporal_closure_type": "memory",'
          write(unit, '(A,ES27.16E3,A)') '  "memory_tau": ', view%memory_closure_tau, ','
          write(unit, '(A)') '  "memory_initialisation": "z0=S*a0",'
          write(unit, '(A)') '  "memory_update": "explicit D*(z-S*a), backward Euler z",'
          write(unit, '(A)') '  "memory_D_file": "memory_D.csv",'
          write(unit, '(A)') '  "memory_indices_file": "memory_indices.csv",'
       else
          write(unit, '(A)') '  "temporal_closure_type": "linear",'
       end if
    else
       write(unit, '(A)') '  "linear_explicit_definition": "fixed_linear",'
    end if
    write(unit, '(A,ES24.16,A)') '  "eddy_viscosity_ratio": ', &
         view%eddy_viscosity_ratio, ','
    write(unit, '(A)') '  "linear_implicit_definition": '// &
         '"(1 + eddy_viscosity_ratio) * fixed_implicit - candidate_brinkman",'
    write(unit, '(A)') '  "closure_diagnostics": {'
    if (allocated(view%closure_headers) .and. allocated(view%closure_values)) then
       if (size(view%closure_headers) /= size(view%closure_values)) call neko_error( &
            'ROM closure export diagnostic headers and values have different sizes')
       do i = 1,size(view%closure_headers)
          if (i < size(view%closure_headers)) then
             write(unit, '(A,A,A,ES24.16,A)') '    "',trim(view%closure_headers(i)), &
                  '": ',view%closure_values(i),','
          else
             write(unit, '(A,A,A,ES24.16)') '    "',trim(view%closure_headers(i)), &
                  '": ',view%closure_values(i)
          end if
       end do
    end if
    write(unit, '(A)') '  },'
    write(unit, '(A)') '  "files": {'
    write(unit, '(A)') '    "H": "H.csv", "trial_mass": "trial_mass.csv",'
    write(unit, '(A)') '    "b": "b.csv", "linear_explicit": "linear_explicit.csv",'
    write(unit, '(A)') '    "linear_implicit": "linear_implicit.csv", "Q": "Q.csv",'
    write(unit, '(A)') '    "a0": "a0.csv", "trial_basis": "trial_basis.bin",'
    if (view%uses_dual_basis) then
       write(unit, '(A)') '    "test_basis": "test_basis.bin",'
    end if
    write(unit, '(A)') '    "weights": "weights.bin", "lift_velocity": "lift_velocity.bin",'
    if (view%has_scalar) then
       write(unit, '(A)') '    "scalar_lift": "scalar_lift.bin",'
    end if
    write(unit, '(A)') '    "reference_trajectory": "reference_trajectory.csv"'
    write(unit, '(A)') '  }'
    write(unit, '(A)') '}'
    close(unit)
  end subroutine rom_problem_export_reduced_system

  !> Export the trajectory produced by the same reduced BDF1 call.
  subroutine rom_problem_export_reference_trajectory(view)
    type(rom_problem_export_view_t), intent(in) :: view
    integer :: unit, step, mode, r
    character(len=512) :: filename
    if (pe_rank /= 0) return
    r = view%states%get_nrows()
    filename = trim(view%reduced_system_export_directory)//'/reference_trajectory.csv'
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)', advance='no') 'step,time'
    do mode = 1, r
       write(unit, '(A,I0)', advance='no') ',a_', mode
    end do
    write(unit, '(A)') ''
    do step = 0, view%n_steps
       write(unit, '(I0,A,ES24.16)', advance='no') step, ',', &
            view%time_start + real(step, rp) * view%dt
       do mode = 1, r
          write(unit, '(A,ES24.16)', advance='no') ',', view%states%x(mode,step+1)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
  end subroutine rom_problem_export_reference_trajectory

  !> Write a dense reduced matrix as comma-separated rows.
  subroutine rom_problem_write_matrix_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:, :)
    integer :: unit, i, j
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    do i = 1, size(values,1)
       do j = 1, size(values,2)
          if (j > 1) write(unit, '(A)', advance='no') ','
          write(unit, '(ES24.16)', advance='no') values(i,j)
       end do
       write(unit, '(A)') ''
    end do
    close(unit)
  end subroutine rom_problem_write_matrix_csv

  !> Write a reduced vector as one value per CSV row.
  subroutine rom_problem_write_vector_csv(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:)
    integer :: unit, i
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    do i = 1, size(values)
       write(unit, '(ES24.16)') values(i)
    end do
    close(unit)
  end subroutine rom_problem_write_vector_csv

  !> Write the residual-row quadratic tensor as i,j,k,value CSV records.
  subroutine rom_problem_write_quadratic_csv(filename, values)
    character(len=*), intent(in) :: filename
    type(matrix_t), intent(in) :: values(:)
    integer :: unit, i, j, k
    open(newunit=unit, file=trim(filename), status='replace', action='write')
    write(unit, '(A)') 'i,j,k,value'
    do i = 1, size(values)
       do j = 1, values(i)%get_nrows()
          do k = 1, values(i)%get_ncols()
             write(unit, '(I0,A,I0,A,I0,A,ES24.16)') i, ',', j, ',', k, ',', &
                  values(i)%x(j,k)
          end do
       end do
    end do
    close(unit)
  end subroutine rom_problem_write_quadratic_csv

  !> Write a dense matrix in raw Fortran column-major float64 form.
  subroutine rom_problem_write_matrix_binary(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:, :)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_matrix_binary

  !> Write a reduced vector in raw float64 form.
  subroutine rom_problem_write_vector_binary(filename, values)
    character(len=*), intent(in) :: filename
    real(kind=rp), intent(in) :: values(:)
    integer :: unit
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    write(unit) values
    close(unit)
  end subroutine rom_problem_write_vector_binary

  !> Write three mesh vectors consecutively in component-major raw form.
  subroutine rom_problem_write_vector_matrix_binary(filename, values)
    character(len=*), intent(in) :: filename
    type(vector_t), intent(in) :: values(:)
    integer :: unit, i
    open(newunit=unit, file=trim(filename), status='replace', &
         access='stream', form='unformatted', action='write')
    do i = 1, size(values)
       write(unit) values(i)%x
    end do
    close(unit)
  end subroutine rom_problem_write_vector_matrix_binary

  !> Return a JSON-compatible lowercase logical literal.
  function rom_problem_json_logical(value) result(string)
    logical, intent(in) :: value
    character(len=5) :: string
    if (value) then
       string = 'true '
    else
       string = 'false'
    end if
  end function rom_problem_json_logical


end module rom_problem_export
