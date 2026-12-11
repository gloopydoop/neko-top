program rom_rugby_ball_blocked_projection_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_config, only: NEKO_BCKND_DEVICE
  use num_types, only: rp
  use rom_array_test_adapters, only: test_assemble_convection, &
       test_assemble_convection_local, test_assemble_convection_blocked_mxm, &
       test_assemble_convection_petrov, test_assemble_convection_local_petrov
  use utils, only: neko_error
  use mpi_f08, only: MPI_Wtime
  implicit none

  integer, parameter :: n = 203401, n_rect = 4096, rank_basis = 16
  integer, parameter :: test_rank = 17, panel_width = 16, repeats = 3
  real(kind=rp), parameter :: tolerance = 5.0e-12_rp
  real(kind=rp), allocatable :: weights(:), modes(:, :, :), gradients(:, :, :, :)
  real(kind=rp), allocatable :: reference(:, :, :), candidate(:, :, :)
  real(kind=rp), allocatable :: rect_test_modes(:, :, :), rect_trial_modes(:, :, :)
  real(kind=rp), allocatable :: rect_gradients(:, :, :, :)
  real(kind=rp), allocatable :: rect_reference(:, :, :), rect_candidate(:, :, :)
  real(kind=rp) :: reference_time, candidate_time, start, max_error, relative_error, scale
  real(kind=rp) :: rect_max_error, rect_relative_error, rect_scale
  integer :: point, field, mode, direction, repetition

  call neko_init()
  if (NEKO_BCKND_DEVICE /= 0) &
       call neko_error('blocked projection timing diagnostic requires CPU backend')
  allocate(weights(n), modes(n,3,rank_basis), gradients(n,3,rank_basis,3))
  allocate(reference(rank_basis,rank_basis,rank_basis), &
       candidate(rank_basis,rank_basis,rank_basis))
  do point = 1, n
     weights(point) = 0.9_rp + 0.1_rp*sin(0.001_rp*real(point,rp))
     do mode = 1, rank_basis
        do field = 1, 3
           modes(point,field,mode) = sin(0.003_rp*real(point+13*field+7*mode,rp))
           do direction = 1, 3
              gradients(point,field,mode,direction) = &
                   cos(0.002_rp*real(point+11*field+5*mode+3*direction,rp))
           end do
        end do
     end do
  end do

  call test_assemble_convection_local(weights, modes, gradients, reference)
  call test_assemble_convection_blocked_mxm(weights, modes, gradients, panel_width, candidate)
  max_error = maxval(abs(candidate-reference))
  scale = max(1.0_rp, maxval(abs(reference)))
  relative_error = sqrt(sum((candidate-reference)**2)) / &
       max(1.0_rp, sqrt(sum(reference**2)))
  if (max_error > tolerance*scale .or. relative_error > tolerance) &
       call neko_error('blocked mxm projection changed the reduced convection tensor')
  call test_assemble_convection(weights, modes, gradients, candidate)
  max_error = max(max_error,maxval(abs(candidate-reference)))
  relative_error = sqrt(sum((candidate-reference)**2)) / &
       max(1.0_rp, sqrt(sum(reference**2)))
  if (max_error > tolerance*scale .or. relative_error > tolerance) &
       call neko_error('production blocked projection differs from local reference')

  ! Exercise the true Petrov shape with distinct test/trial ranks.  The
  ! production dispatch still enters the blocked path because n and both
  ! reduced ranks exceed its documented thresholds.
  allocate(rect_test_modes(n_rect,3,test_rank), &
       rect_trial_modes(n_rect,3,rank_basis), &
       rect_gradients(n_rect,3,rank_basis,3))
  allocate(rect_reference(test_rank,rank_basis,rank_basis), &
       rect_candidate(test_rank,rank_basis,rank_basis))
  do point = 1, n_rect
     do mode = 1, test_rank
        do field = 1, 3
           rect_test_modes(point,field,mode) = &
                sin(0.004_rp*real(point+17*field+9*mode,rp))
        end do
     end do
     do mode = 1, rank_basis
        do field = 1, 3
           rect_trial_modes(point,field,mode) = &
                cos(0.003_rp*real(point+7*field+13*mode,rp))
           do direction = 1, 3
              rect_gradients(point,field,mode,direction) = &
                   sin(0.002_rp*real(point+11*field+5*mode+3*direction,rp))
           end do
        end do
     end do
  end do
  call test_assemble_convection_local_petrov(weights(1:n_rect), &
       rect_test_modes, rect_trial_modes, rect_gradients, rect_reference)
  call test_assemble_convection_petrov(weights(1:n_rect), rect_test_modes, &
       rect_trial_modes, rect_gradients, rect_candidate)
  rect_max_error = maxval(abs(rect_candidate-rect_reference))
  rect_scale = max(1.0_rp,maxval(abs(rect_reference)))
  rect_relative_error = sqrt(sum((rect_candidate-rect_reference)**2)) / &
       max(1.0_rp,sqrt(sum(rect_reference**2)))
  if (rect_max_error > tolerance*rect_scale .or. &
       rect_relative_error > tolerance) &
       call neko_error('rectangular blocked Petrov convection tensor mismatch')
  write(*,'(A,I0,A,I0,A,I0)') 'BLOCKED_PETROV_RECTANGULAR_SHAPE n=', &
       n_rect, ' test_rank=', test_rank, ' trial_rank=', rank_basis
  write(*,'(A,2(1X,ES14.6))') 'BLOCKED_PETROV_RECTANGULAR_ERRORS', &
       rect_max_error, rect_relative_error

  reference_time = 0.0_rp
  candidate_time = 0.0_rp
  do repetition = 1, repeats
     start = MPI_Wtime()
     call test_assemble_convection_local(weights, modes, gradients, reference)
     reference_time = reference_time + MPI_Wtime() - start
     start = MPI_Wtime()
     call test_assemble_convection(weights, modes, gradients, candidate)
     candidate_time = candidate_time + MPI_Wtime() - start
  end do
  reference_time = reference_time / real(repeats,rp)
  candidate_time = candidate_time / real(repeats,rp)
  write(*,'(A,I0,A,I0)') 'BLOCKED_PROJECTION_SHAPE n=', n, ' rank=', rank_basis
  write(*,'(A,2(1X,ES14.6))') 'BLOCKED_PROJECTION_ERRORS', max_error, relative_error
  write(*,'(A,2(1X,ES14.6),A,ES14.6)') 'BLOCKED_PROJECTION_SECONDS', &
       reference_time, candidate_time, ' speed_ratio=', reference_time/candidate_time
  call neko_finalize()
end program rom_rugby_ball_blocked_projection_diagnostic
