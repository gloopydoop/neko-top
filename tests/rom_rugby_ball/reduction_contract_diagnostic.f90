program rom_reduction_contract_diagnostic
  use neko, only: neko_init, neko_finalize
  use comm, only: pe_rank, pe_size
  use num_types, only: rp
  use rom_assembly, only: rom_reduce_buffer
  use utils, only: neko_error
  implicit none

  real(kind=rp) :: values(2), expected
  real(kind=rp), parameter :: tolerance = 32.0_rp*epsilon(1.0_rp)

  call neko_init()
  if (pe_size < 1) call neko_error('ROM reduction diagnostic requires an MPI rank')

  ! Rank-local inputs must be summed once, independent of the selected
  ! backend. The rank values form the known sum 1 + ... + pe_size.
  values = real(pe_rank + 1, rp)
  call rom_reduce_buffer(values, already_global=.false.)
  expected = real(pe_size*(pe_size+1)/2, rp)
  if (any(abs(values-expected) > tolerance*max(1.0_rp,expected))) &
       call neko_error('Rank-local ROM reduction produced an incorrect sum')

  ! Already-global values must pass through unchanged, without another MPI
  ! reduction that would multiply them by the communicator size.
  values = 7.0_rp
  call rom_reduce_buffer(values, already_global=.true.)
  if (any(abs(values-7.0_rp) > tolerance)) &
       call neko_error('Already-global ROM values were reduced a second time')

  if (pe_rank == 0) write(*,'(A,I0,A)') &
       'ROM reduction communication contract passed on ', pe_size, ' rank(s)'
  call neko_finalize()
end program rom_reduction_contract_diagnostic
