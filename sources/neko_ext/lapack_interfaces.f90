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
  use num_types, only: sp, dp, rp

  implicit none
  private

  public :: dgesv, dgesvd, dsyev, lapack_getrf, lapack_getrs

  interface lapack_getrf
     module procedure lapack_sgetrf, lapack_dgetrf
  end interface lapack_getrf

  interface lapack_getrs
     module procedure lapack_sgetrs, lapack_dgetrs
  end interface lapack_getrs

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

     subroutine sgetrf(m, n, a, lda, ipiv, info)
       import :: sp
       integer, intent(in) :: m, n, lda
       real(kind=sp), intent(inout) :: a(lda,*)
       integer, intent(out) :: ipiv(*)
       integer, intent(out) :: info
     end subroutine sgetrf

     subroutine dgetrf(m, n, a, lda, ipiv, info)
       import :: dp
       integer, intent(in) :: m, n, lda
       real(kind=dp), intent(inout) :: a(lda,*)
       integer, intent(out) :: ipiv(*)
       integer, intent(out) :: info
     end subroutine dgetrf

     subroutine sgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
       import :: sp
       character(len=1), intent(in) :: trans
       integer, intent(in) :: n, nrhs, lda, ldb
       real(kind=sp), intent(in) :: a(lda,*)
       integer, intent(in) :: ipiv(*)
       real(kind=sp), intent(inout) :: b(ldb,*)
       integer, intent(out) :: info
     end subroutine sgetrs

     subroutine dgetrs(trans, n, nrhs, a, lda, ipiv, b, ldb, info)
       import :: dp
       character(len=1), intent(in) :: trans
       integer, intent(in) :: n, nrhs, lda, ldb
       real(kind=dp), intent(in) :: a(lda,*)
       integer, intent(in) :: ipiv(*)
       real(kind=dp), intent(inout) :: b(ldb,*)
       integer, intent(out) :: info
     end subroutine dgetrs
  end interface

contains

  subroutine lapack_sgetrf(a, pivots, info)
    real(kind=sp), intent(inout) :: a(:,:)
    integer, intent(out) :: pivots(:), info
    integer :: m, n
    m = size(a,1); n = size(a,2)
    if (size(pivots) /= min(m,n)) then
       info = -100
       return
    end if
    call sgetrf(m, n, a, max(1,m), pivots, info)
  end subroutine lapack_sgetrf

  subroutine lapack_dgetrf(a, pivots, info)
    real(kind=dp), intent(inout) :: a(:,:)
    integer, intent(out) :: pivots(:), info
    integer :: m, n
    m = size(a,1); n = size(a,2)
    if (size(pivots) /= min(m,n)) then
       info = -100
       return
    end if
    call dgetrf(m, n, a, max(1,m), pivots, info)
  end subroutine lapack_dgetrf

  subroutine lapack_sgetrs(trans, a, pivots, rhs, info)
    character(len=1), intent(in) :: trans
    real(kind=sp), intent(in) :: a(:,:)
    integer, intent(in) :: pivots(:)
    real(kind=sp), intent(inout) :: rhs(:,:)
    integer, intent(out) :: info
    integer :: n, nrhs
    n = size(a,1); nrhs = size(rhs,2)
    if (size(a,2) /= n .or. size(pivots) /= n .or. size(rhs,1) /= n) then
       info = -100
       return
    end if
    call sgetrs(trans, n, nrhs, a, max(1,n), pivots, rhs, max(1,n), info)
  end subroutine lapack_sgetrs

  subroutine lapack_dgetrs(trans, a, pivots, rhs, info)
    character(len=1), intent(in) :: trans
    real(kind=dp), intent(in) :: a(:,:)
    integer, intent(in) :: pivots(:)
    real(kind=dp), intent(inout) :: rhs(:,:)
    integer, intent(out) :: info
    integer :: n, nrhs
    n = size(a,1); nrhs = size(rhs,2)
    if (size(a,2) /= n .or. size(pivots) /= n .or. size(rhs,1) /= n) then
       info = -100
       return
    end if
    call dgetrs(trans, n, nrhs, a, max(1,n), pivots, rhs, max(1,n), info)
  end subroutine lapack_dgetrs

end module lapack_interfaces
