!> @file lapack_interfaces.f90
!! @copyright
!! Copyright (c) 2024-2025, The Neko-TOP Authors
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

module lapack_interfaces
  use num_types, only: rp

  implicit none
  private

  public :: dgesv, dgesvd, dsyev

  interface
     pure subroutine dgesv(n, nrhs, a, lda, ipiv, b, ldb, info)
       import :: rp
       integer, intent(in) :: n, nrhs, lda, ldb
       real(kind=rp), intent(inout), dimension(lda, n) :: a
       integer, intent(out), dimension(n) :: ipiv
       real(kind=rp), intent(inout), dimension(ldb, nrhs) :: b
       integer, intent(out) :: info
     end subroutine dgesv

     subroutine dgesvd(jobu, jobvt, m, n, a, lda, s, u, ldu, vt, ldvt, &
          work, lwork, info)
       import :: rp
       character(len=1), intent(in) :: jobu, jobvt
       integer, intent(in) :: m, n, lda, ldu, ldvt, lwork
       real(kind=rp), intent(inout) :: a(lda,*)
       real(kind=rp), intent(out) :: s(*), u(ldu,*), vt(ldvt,*), work(*)
       integer, intent(out) :: info
     end subroutine dgesvd

     subroutine dsyev(jobz, uplo, n, a, lda, w, work, lwork, info)
       import :: rp
       character(len=1), intent(in) :: jobz, uplo
       integer, intent(in) :: n, lda, lwork
       real(kind=rp), intent(inout) :: a(lda,*)
       real(kind=rp), intent(out) :: w(*), work(*)
       integer, intent(out) :: info
     end subroutine dsyev
  end interface

end module lapack_interfaces
