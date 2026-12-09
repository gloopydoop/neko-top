!> @file state_recover.f90
!! @copyright
!! Copyright (c) 2025-2026, The Neko-TOP Authors
!! All rights reserved.
!!
!! Redistribution and use in source and binary forms, with or without
!! modification, are permitted provided that the following conditions
!! are met:
!!
!!   * Redistributions of source code must retain the above copyright
!!     notice, this list of conditions and the following disclaimer.
!!
!!   * Redistributions in binary form must reproduce the above
!!     copyright notice, this list of conditions and the following
!!     disclaimer in the documentation and/or other materials provided
!!     with the distribution.
!!
!!   * Neither the name of the authors nor the names of its
!!     contributors may be used to endorse or promote products derived
!!     from this software without specific prior written permission.
!!
!! THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
!! "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
!! LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS
!! FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE
!! COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
!! INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING,
!! BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
!! LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
!! CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
!! LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
!! ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
!! POSSIBILITY OF SUCH DAMAGE.
!
!> @brief Abstract interface for state recovery strategies.
!!
!! @par Factory API
!! `state_recover_factory(recover, neko_case, params)` allocates a recovery
!! implementation selected by the `type` entry in `params`, initializes it,
!! and associates it with `neko_case`. The allocatable `recover` argument is
!! replaced if it is already allocated.
!!
!! `state_recover_allocator(recover, recover_type)` only allocates the
!! implementation selected by `recover_type`; the caller remains responsible
!! for initializing it. The allocatable `recover` argument is replaced if it
!! is already allocated.
module state_recover
  use case, only: case_t
  use field, only: field_t
  use json_file_module, only: json_file
  use num_types, only: rp
  use mpi_f08, only: MPI_Abort, MPI_COMM_WORLD
  use, intrinsic :: iso_fortran_env, only: error_unit
  implicit none
  private

  !> Abstract base type for state recovery implementations.
  type, abstract, public :: state_recover_t
     private
     !> Case associated with this recovery strategy at initialization.
     class(case_t), pointer, public :: neko_case => null()
     !> Number of states recorded by this recovery strategy.
     integer :: n_timesteps = 0
   contains
     procedure(state_recover_init), pass(this), public, deferred :: init
     procedure(state_recover_free), pass(this), public, deferred :: free
     procedure(state_recover_reset), pass(this), public, deferred :: reset
     procedure(state_recover_save), pass(this), public, deferred :: save
     procedure(state_recover_restore), pass(this), public, deferred :: restore
     ! Optional hook after the solver's user initialization and before step 1.
     procedure, pass(this), public :: capture_initial => &
          state_recover_capture_initial
     ! Optional hook for bounded streaming of the physical adjoint.  The
     ! default is a no-op so checkpoint, DMD, and legacy POD recovery retain
     ! their existing behavior.
     procedure, pass(this), public :: save_adjoint => state_recover_save_adjoint
     ! Optional reverse-stream hook for a reduced basis header/payload.
     procedure, pass(this), public :: receive_rom_basis_header => &
          state_recover_receive_rom_basis_header
     procedure, pass(this), public :: receive_rom_basis_field => &
          state_recover_receive_rom_basis_field
     procedure, pass(this), public :: receive_urans_rom_closure => &
          state_recover_receive_urans_rom_closure
     procedure, pass(this), public :: get_n_timesteps => &
          state_recover_get_n_timesteps
     procedure, pass(this), public :: set_n_timesteps => &
          state_recover_set_n_timesteps
  end type state_recover_t

  abstract interface
     !> Initialize state recovery from JSON parameters.
     !! @param[inout] this State recovery instance.
     !! @param[inout] neko_case Case data structure.
     !! @param[inout] params JSON parameters.
     subroutine state_recover_init(this, neko_case, params)
       import state_recover_t, case_t, json_file
       class(state_recover_t), intent(inout) :: this
       class(case_t), target, intent(inout) :: neko_case
       type(json_file), intent(inout) :: params
     end subroutine state_recover_init

     !> Free state recovery resources.
     !! @param[inout] this State recovery instance.
     subroutine state_recover_free(this)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
     end subroutine state_recover_free

     !> Reset state recovery bookkeeping.
     !! @param[inout] this State recovery instance.
     subroutine state_recover_reset(this)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
     end subroutine state_recover_reset

     !> Save forward state for recovery.
     !! @param[inout] this State recovery instance.
     subroutine state_recover_save(this)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
     end subroutine state_recover_save

     !> Restore forward state for adjoint.
     !! @param[inout] this State recovery instance.
     !! @param[in] tstep Timestep to restore.
     subroutine state_recover_restore(this, tstep)
       import state_recover_t
       class(state_recover_t), intent(inout) :: this
       integer, intent(in) :: tstep
     end subroutine state_recover_restore
  end interface

  interface
     ! Construct and initialize a state recovery object from JSON parameters.
     module subroutine state_recover_factory(recover, neko_case, params)
       class(state_recover_t), allocatable, intent(inout) :: recover
       class(case_t), target, intent(inout) :: neko_case
       type(json_file), intent(inout) :: params
     end subroutine state_recover_factory
  end interface

  public :: state_recover_factory

contains

  subroutine state_recover_capture_initial(this)
    class(state_recover_t), intent(inout) :: this
    ! Deliberately unused in the default recovery implementation.
  end subroutine state_recover_capture_initial

  subroutine state_recover_save_adjoint(this, u, v, w, scalar, time_value)
    class(state_recover_t), intent(inout) :: this
    type(field_t), intent(inout), target :: u, v, w
    type(field_t), intent(inout), optional, target :: scalar
    real(kind=rp), intent(in) :: time_value
    ! Deliberately unused in the default recovery implementation.
  end subroutine state_recover_save_adjoint

  !> Default ROM-basis header hook for recovery strategies without a ROM peer.
  subroutine state_recover_receive_rom_basis_header(this, n_modes, n_fields)
    class(state_recover_t), intent(inout) :: this
    integer, intent(out) :: n_modes, n_fields

    n_modes = 0
    n_fields = 0
  end subroutine state_recover_receive_rom_basis_header

  !> Default ROM-basis payload hook for recovery strategies without a ROM peer.
  subroutine state_recover_receive_rom_basis_field(this, field)
    class(state_recover_t), intent(inout) :: this
    real(kind=rp), intent(inout) :: field(:,:,:,:)

  end subroutine state_recover_receive_rom_basis_field

  !> Fail closed when a recovery strategy does not implement the direct
  !! URANS closure handoff required by the ROM configuration.
  subroutine state_recover_receive_urans_rom_closure(this, expected_outer, &
       expected_scalar, times, fields)
    class(state_recover_t), intent(inout) :: this
    integer, intent(in) :: expected_outer
    logical, intent(in) :: expected_scalar
    real(kind=rp), allocatable, intent(out) :: times(:)
    type(field_t), allocatable, intent(out) :: fields(:)
    integer :: ierr

    write(error_unit, '(A)') 'Configured URANS ROM closure requires a recovery '// &
         'implementation with direct-knot receive support'
    call MPI_Abort(MPI_COMM_WORLD, 2, ierr)
  end subroutine state_recover_receive_urans_rom_closure

  !> Get the number of states recorded by this recovery strategy.
  !! @param[in] this State recovery instance.
  pure function state_recover_get_n_timesteps(this) result(n)
    class(state_recover_t), intent(in) :: this
    integer :: n

    n = this%n_timesteps
  end function state_recover_get_n_timesteps

  !> Set the number of states recorded by this recovery strategy.
  !! @param[inout] this State recovery instance.
  !! @param[in] n Number of recorded states.
  subroutine state_recover_set_n_timesteps(this, n)
    class(state_recover_t), intent(inout) :: this
    integer, intent(in) :: n

    this%n_timesteps = n
  end subroutine state_recover_set_n_timesteps

end module state_recover
