!***********************************************************************
!                                                                      *
      SUBROUTINE LODISO
!                                                                      *
!   Loads the data from the  .iso  file.                               *
!                                                                      *
!   Written by Farid A. Parpia            Last revision: 29 Sep 1992   *
!                                                                      *
!***********************************************************************
!...Translated by Pacific-Sierra Research 77to90  4.3E  14:04:58   1/ 3/07
!...Modified by Charlotte Froese Fischer
!                     Gediminas Gaigalas  10/05/17
!-----------------------------------------------
!   M o d u l e s
!-----------------------------------------------
      USE vast_kind_param, ONLY: DOUBLE
      USE DEF_C
      USE NPAR_C
      USE NSMDAT_C,        ONLY: SQN, DMOMNM, QMOMB
      IMPLICIT NONE
!-----------------------------------------------
!   L o c a l   V a r i a b l e s
!-----------------------------------------------
      REAL(DOUBLE) :: A, APARM, CPARM, EMNAMU
      INTEGER :: IOS
!
!   Read and echo pertinent information from  .iso  file
!
!   Atomic number
!
      READ (22, *, IOSTAT=IOS) Z
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
!
!   Nuclear geometry
!
      READ (22, *, IOSTAT=IOS)
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS) A
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS)
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS) APARM
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS)
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS) CPARM
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
!
      IF (A /= 0.D0) THEN
         NPARM = 2
         PARM(1) = CPARM*FMTOAU
         PARM(2) = APARM*FMTOAU
      ELSE
         NPARM = 0
      ENDIF
!
!   Nuclear mass
!
      READ (22, *, IOSTAT=IOS)
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS) EMNAMU
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')

!
      IF (EMNAMU /= 0.D0) THEN
         EMN = EMNAMU/AUMAMU
      ELSE
         EMN = 0.D0
      ENDIF


!
!   Nuclear spin and moments
!
      READ (22, *, IOSTAT=IOS)
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS) SQN
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS)
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS) DMOMNM
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS)
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
      READ (22, *, IOSTAT=IOS) QMOMB
      IF (IOS /= 0) CALL HFS_MPI_FAIL('LODISO: malformed or truncated isodata')
!
!   Grid parameters from isodata
!   Jon Grumer (Lund, 2013)
!
!     READ (22,*)
!     READ (22,*) RNT
!     READ (22,*)
!     READ (22,*) H
!     READ (22,*)
!     READ (22,*) HP
!     READ (22,*)
!     READ (22,*) N

      RETURN
      END SUBROUTINE LODISO
