!**********************************************************************************
!**********************************************************************************
!**                                                                              ** 
!**  **  ** *****  ****   ******* ***** ***** **     **       *       **     **  **
!**  **  ** **    **  **      **  **    **    ***   ***      ***      ***    **  **
!**  **  ** **    **         **   **    **    ** * * **     ** **     ** *   **  **
!**  ****** ****   ****     **    ****  ****  **  *  **    **   **    **  *  **  **
!**  **  ** **        **   **     **    **    **     **   *********   **   * **  **
!**  **  ** **    **  **  **      **    **    **     **  **       **  **    ***  **
!**  **  ** **     ****  *******  ***** ***** **     ** **         ** **     **  **
!**                                                                              **
!**                                                                              **
!**                  Relativistic Hyperfine and Zeeman Program                   **
!**                               GRASP2K Version                                **
!**                               Dynamic Storage                                **
!**                                                                              **
!**  =========================================================================   **
!**  Copyright (c) 2006 by M Andersson, P Jonsson                                **
!**  =========================================================================   **
!**   All rights reserved.  No part of this software or its accompanying docu-   **
!**   mentation may be reproduced,  stored in a retrieval system, or transmit-   **
!**   ted, in any form or by any  means, electronic, mechanical, photocopying,   **
!**   recording,  or otherwise,  without the  prior written  permission of the   **
!**   authors.                                                                   **
!**                                                                              **
!**                                Disclaimer                                    **
!**                                ==========                                    **
!**   The authors make no warranties,  express or implied,  that this software   **
!**   or its accompanying  documentation are  free of error or that  they will   **
!**   meet your  requirements  for any  particular  application.  Neither this   **
!**   software  nor its accompanying  documentation should  be relied upon for   **
!**   solving problems if an incorrect solution could result in injury or loss   **
!**   of, or damage to, property. If you use this software or its accompanying   **
!**   documentation, you do so entirely at your own risk; the authors disclaim   **
!**   all liability for direct or consequential damage.                          **
!**                                                                              **
!**********************************************************************************
!**********************************************************************************
!*                                                                                *
      PROGRAM HFSZEEMAN06
!*                                                                                *
!*   Entry routine for HFSZEEMAN. Controls the entire computation.                *
!*                                                                                *
!*   Call(s) to: [LIB92]: GETMIXA, GETMIXC, SETCSL, SETMC, SETCON.                *
!*               [HFSZEEMAN06]: CHKPLT, GETHFD, GETMIXBLOCK, HFSZEEMAN, SETDBG,   *
!*                               SETSUM, STRSUM.                                  *
!*               [NJGRAF]: FACTT.                                                 *
!*                                                                                *
!*      M. Andersson and P Jönsson                               2006             *
!*                                                                                *
!*   Translated by Wenxian Li F77 to F90 12/28/18                                 *
!*********************************************************************************
!
!-----------------------------------------------
!   M o d u l e s 
!-----------------------------------------------
      USE vast_kind_param, ONLY:  DOUBLE
      USE default_C
      USE iounit_C
      USE debug_C, ONLY: LDBPA, LDBPG, LDBPR
      USE mpi_C
!-----------------------------------------------
!   I n t e r f a c e   B l o c k s 
!-----------------------------------------------
      USE getyn_I 
      USE setdbg_I 
      USE setmc_I 
      USE setcon_I 
      USE setsum_I 
      USE setcsla_I 
      USE gethfd_I 
      USE getmixblock_I 
      USE strsum_I 
      USE factt_I 
      USE hfszeeman_I 
      IMPLICIT NONE
!-----------------------------------------------
!   L o c a l   V a r i a b l e s 
!-----------------------------------------------
      INTEGER   :: K, NCI, NCORE_NOT_USED, NOFFD, NCOUNT1, LENSTART
      LOGICAL   :: YES, FOUND
      CHARACTER :: NAME*24 
      CHARACTER(LEN=4096) :: STARTDIR, PERMDIR, TMPDIR
      CHARACTER(LEN=256) :: INFILE, OUTFILE
!-----------------------------------------------

      CALL startmpi2 (myid, nprocs, host, lenhost, ncount1, &
                      startdir, permdir, tmpdir, 'RHFSZEEMAN95_MPI')
!     The existing input files and node-0 output files reside in STARTDIR.
!     CPATH has already established the standard MPI_TMP/disks directories.
      LENSTART = LEN_TRIM(STARTDIR)
      CALL sys_chdir(STARTDIR, LENSTART, ierr)
      IF (ierr /= 0) CALL MPI_ABORT(MPI_COMM_WORLD, ierr, K)

      IF (myid == 0) THEN
!
      WRITE (ISTDE, *)
      WRITE (ISTDE, *) 'HFSZEEMAN95'
      WRITE (ISTDE, *) 'This is the magnetic interaction program'
      WRITE (ISTDE, *) 'Input files:  isodata, name.c, name.(c)m, name.w'
      WRITE (ISTDE, *) 'Output files: name.(c)h, name.(c)gjhfs'
      WRITE (ISTDE,*)
      WRITE (ISTDE,*) 'HFSZEEMAN95: Execution begins ...'

      WRITE (ISTDE,*)
      WRITE (ISTDE,*) 'Default settings?'
      YES = GETYN ()
      WRITE (ISTDE,*)
      IF (YES) THEN
         NDEF = 0
      ELSE
         NDEF = 1
      ENDIF

   10 CONTINUE
      WRITE (ISTDE,*) 'Name of state'
      READ(*,'(A)',IOSTAT=K) NAME
      IF (K /= 0) CALL HFS_MPI_FAIL('driver: failed to read state name')
      K=INDEX(NAME,' ')
      IF (K == 1) THEN
         WRITE (ISTDE,*) 'Names may not start with a blank'
         GOTO 10
      ENDIF
      WRITE (ISTDE,*)
      WRITE (ISTDE,*) 'Mixing coefficients from a CI calc.?'
      YES = GETYN ()
      IF (YES) THEN
         NCI = 0
      ELSE
         NCI = 1
      ENDIF
      WRITE (ISTDE,*)
      WRITE (ISTDE,*) 'Calculate off-diagonal matrix elements? '
      YES = GETYN ()
      IF (YES) THEN
         NOFFD = 0
      ELSE
         NOFFD = 1
      ENDIF
      ENDIF
      CALL MPI_Bcast(NDEF, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      CALL HFS_MPI_CHECK(ierr, 'driver: NDEF broadcast')
      CALL MPI_Bcast(NAME, 24, MPI_CHARACTER, 0, MPI_COMM_WORLD, ierr)
      CALL HFS_MPI_CHECK(ierr, 'driver: NAME broadcast')
      CALL MPI_Bcast(NCI, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      CALL HFS_MPI_CHECK(ierr, 'driver: NCI broadcast')
      CALL MPI_Bcast(NOFFD, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr)
      CALL HFS_MPI_CHECK(ierr, 'driver: NOFFD broadcast')
!     Fail collectively before a serial file routine can STOP on node 0.
      IF (myid == 0) THEN
         K = INDEX(NAME,' ')
         INQUIRE(FILE='isodata', EXIST=FOUND)
         IF (.NOT.FOUND) THEN
            WRITE (ISTDE,*) 'Missing input file: isodata'
            CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
         ENDIF
         INFILE = NAME(1:K-1)//'.c'
         INQUIRE(FILE=TRIM(INFILE), EXIST=FOUND)
         IF (.NOT.FOUND) THEN
            WRITE (ISTDE,*) 'Missing input file: ',TRIM(INFILE)
            CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
         ENDIF
         INFILE = NAME(1:K-1)//'.w'
         INQUIRE(FILE=TRIM(INFILE), EXIST=FOUND)
         IF (.NOT.FOUND) THEN
            WRITE (ISTDE,*) 'Missing input file: ',TRIM(INFILE)
            CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
         ENDIF
         IF (NCI == 0) THEN
            INFILE = NAME(1:K-1)//'.cm'
            OUTFILE = NAME(1:K-1)//'.ch'
         ELSE
            INFILE = NAME(1:K-1)//'.m'
            OUTFILE = NAME(1:K-1)//'.h'
         ENDIF
         INQUIRE(FILE=TRIM(INFILE), EXIST=FOUND)
         IF (.NOT.FOUND) THEN
            WRITE (ISTDE,*) 'Missing input file: ',TRIM(INFILE)
            CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
         ENDIF
         INQUIRE(FILE=TRIM(OUTFILE), EXIST=FOUND)
         IF (FOUND) THEN
            WRITE (ISTDE,*) 'Output file already exists: ',TRIM(OUTFILE)
            CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
         ENDIF
         IF (NOFFD == 0) THEN
            IF (NCI == 0) THEN
               OUTFILE = NAME(1:K-1)//'.cgjhfs'
            ELSE
               OUTFILE = NAME(1:K-1)//'.gjhfs'
            ENDIF
            INQUIRE(FILE=TRIM(OUTFILE), EXIST=FOUND)
            IF (FOUND) THEN
               WRITE (ISTDE,*) 'Output file already exists: ',TRIM(OUTFILE)
               CALL MPI_ABORT(MPI_COMM_WORLD, 1, ierr)
            ENDIF
         ENDIF
      ENDIF
!
!   Check compatibility of plant substitutions
!
!     CALL CHKPLT
!
!   Determine if there is to be any debug printout; this will be
!   made on the  .dbg  file
!
      IF (myid == 0) THEN
         CALL SETDBG
      ELSE
         LDBPA = .FALSE.
         LDBPG = .FALSE.
         LDBPR = .FALSE.
      ENDIF
!
!   Perform machine- and installation-dependent setup
!
      CALL SETMC
!
!   Set up the physical constants
!
      CALL SETCON
!
!   Open the  .sum  file
!
      IF (myid == 0) CALL SETSUM(NAME,NCI,NOFFD)
!
!   Open, check, load data from, and close, the  .csl  file
!
      CALL SETCSLA(NAME, NCORE_NOT_USED)
!
!   Get the remaining information
!
      CALL GETHFD(NAME)
!
!   Get the eigenvectors
!
!      WRITE(ISTDE,*) 'Block format?'
!      YES = GETYN ()
!      WRITE (ISTDE,*)
!      IF (YES) THEN
         CALL GETMIXBLOCK(NAME,NCI)
!      ELSE
!         IF (NCI == 0) THEN
!            CALL GETMIXC(NAME)
!         ELSE
!            CALL GETMIXA(NAME)
!         ENDIF
!      ENDIF
!
!   Append a summary of the inputs to the  .sum  file
!
      IF (myid == 0) CALL STRSUM
!
!   Set up the table of logarithms of factorials
!
      CALL FACTT
!
!   Proceed with the HFSZEEMAN calculation
!
      CALL HFSZEEMAN(NOFFD)
!
!   Print completion message
!
      IF (myid == 0) THEN
         WRITE (ISTDE,*)
         WRITE (ISTDE,*) 'HFSZEEMAN95_MPI: Execution complete.'
      ENDIF

      CALL stopmpi2 (myid, nprocs, host, lenhost, ncount1, &
                     'RHFSZEEMAN95_MPI')
!
      STOP
      END PROGRAM HFSZEEMAN06
