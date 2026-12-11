program rom_rugby_ball_blocked_projection_diagnostic
  use neko, only: neko_init, neko_finalize
  use neko_config, only: NEKO_BCKND_DEVICE
  use num_types, only: rp
  use rom_array_test_adapters, only: test_assemble_convection, &
       test_assemble_convection_local, test_assemble_convection_blocked_mxm
  use utils, only: neko_error
  use mpi_f08, only: MPI_Wtime
  implicit none

  integer, parameter :: n = 203401, rank_basis = 16, panel_width = 16, repeats = 3
  real(kind=rp), parameter :: tolerance = 5.0e-12_rp
  real(kind=rp), allocatable :: weights(:), modes(:, :, :), gradients(:, :, :, :)
  real(kind=rp), allocatable :: reference(:, :, :), candidate(:, :, :)
  real(kind=rp) :: reference_time, candidate_time, start, max_error, relative_error, scale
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
