      MODULE HDF5

C     *************************************************************************
C
C     HDF5
C     ====
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED FOR DNS CODE SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB HDF5 MODULE FOR TESTING ONLY
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
C      INCLUDE 'mpif.h'
C     -------------------------------------------------------------------------


C     PARAMETERS
C     ==========
      INTEGER HID_T
      PARAMETER(HID_T = 4)
      INTEGER HSIZE_T
      PARAMETER(HSIZE_T = 4)

      INTEGER H5P_FILE_ACCESS_F
      PARAMETER(H5P_FILE_ACCESS_F = 1)
      INTEGER H5P_DATASET_CREATE_F
      PARAMETER(H5P_DATASET_CREATE_F = 2)
      INTEGER H5P_DATASET_XFER_F
      PARAMETER(H5P_DATASET_XFER_F = 3)

      INTEGER H5F_ACC_TRUNC_F
      PARAMETER(H5F_ACC_TRUNC_F = 1)
      INTEGER H5F_ACC_RDONLY_F
      PARAMETER(H5F_ACC_RDONLY_F = 2)
      INTEGER H5F_ACC_RDWR_F
      PARAMETER(H5F_ACC_RDWR_F = 3)
      INTEGER H5FD_MPIO_COLLECTIVE_F
      PARAMETER(H5FD_MPIO_COLLECTIVE_F = 4)

      INTEGER H5S_UNLIMITED_F
      PARAMETER(H5S_UNLIMITED_F = 1)
      INTEGER H5S_SELECT_SET_F
      PARAMETER(H5S_SELECT_SET_F = 2)

      INTEGER H5T_NATIVE_INTEGER
      PARAMETER(H5T_NATIVE_INTEGER = 1)
      INTEGER H5T_NATIVE_DOUBLE
      PARAMETER(H5T_NATIVE_DOUBLE = 2)


      CONTAINS

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5OPEN_F(IERROR)

C     *************************************************************************
C
C     H5OPEN_F
C     ========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENT
C     ========
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5CLOSE_F(IERROR)

C     *************************************************************************
C
C     H5CLOSE_F
C     =========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25_JUL--2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENT
C     ========
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5PCREATE_F(H5P_FILE_ACCESS_ARG,ID_PLIST,IERROR)

C     *************************************************************************
C
C     H5PCREATE_F
C     ===========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER H5P_FILE_ACCESS_ARG
      INTEGER(HID_T) ID_PLIST
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5PSET_FAPL_MPIO_F(ID_PLIST,
     +                              MPI_COMM_WORLD_ARG,
     +                              MPI_INFO_NULL_ARG,
     +                              IERROR)

C     *************************************************************************
C
C     H5PSET_FAPL_MPIO_F
C     ==================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_PLIST
      INTEGER MPI_COMM_WORLD_ARG
      INTEGER MPI_INFO_NULL_ARG
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5PSET_DXPL_MPIO_F(ID_PLIST,H5FD_MPIO_COLLECTIVE_ARG,
     +                              IERROR)

C     *************************************************************************
C
C     H5PSET_DXPL_MPIO_F
C     ==================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_PLIST
      INTEGER H5FD_MPIO_COLLECTIVE_ARG
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5PSET_CHUNK_F(ID_PLIST,NARG2,NCHSCL,IERROR)

C     *************************************************************************
C
C     H5PSET_CHUNK_F
C     ==============
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_PLIST
      INTEGER(HSIZE_T) NCHSCL(3)
      INTEGER NARG2
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5PCLOSE_F(ID_PLIST,IERROR)

C     *************************************************************************
C
C     H5PCLOSE_F
C     ==========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_PLIST
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5FOPEN_F(FNDMPO_ARG,H5F_ACC_RDONLY_ARG,ID_FILE,
     +                     IERROR,ACCESS_PRP)

C     *************************************************************************
C
C     H5FOPEN_F
C     =========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ACCESS_PRP
      INTEGER H5F_ACC_RDONLY_ARG
      INTEGER(HID_T) ID_FILE
      INTEGER IERROR
      CHARACTER*60 FNDMPO_ARG


C     BEGIN
C     =====
      IERROR = 0

 
      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5FCREATE_F(FNDMPO_ARG,H5F_ACC_TRUNC_F,ID_FILE,
     +                     IERROR,ACCESS_PRP)

C     *************************************************************************
C
C     H5FCREATE_F
C     ===========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ACCESS_PRP
      INTEGER H5F_ACC_TRUNC_F
      INTEGER(HID_T) ID_FILE
      INTEGER IERROR
      CHARACTER*60 FNDMPO_ARG


C     BEGIN
C     =====
      IERROR = 0

 
      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5FCLOSE_F(ID_FILE,IERROR)

C     *************************************************************************
C
C     H5FCLOSE_F
C     ==========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_FILE
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5SCREATE_SIMPLE_F(NARG2,NHDIMS,ID_SPACE,IERROR,
     +                              EXTRA_ARG)

C     *************************************************************************
C
C     H5SCREATE_SIMPLE_F
C     ==================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER NARG2
      INTEGER(HSIZE_T) NHDIMS(3)
      INTEGER(HID_T) ID_SPACE
      INTEGER IERROR
      INTEGER(HSIZE_T), OPTIONAL :: EXTRA_ARG(3)


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_ARG,
     +                                 NHOFST,NHDIMS,IERROR)

C     *************************************************************************
C
C     H5SSELECT_HYPERSLAB_F
C     =====================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_SPACE
      INTEGER H5S_SELECT_SET_ARG
      INTEGER NHOFST(3)
      INTEGER(HSIZE_T) NHDIMS(3)
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5SCLOSE_F(ID_SPACE,IERROR)

C     *************************************************************************
C
C     H5SCLOSE_F
C     ==========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_SPACE
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5DCREATE_F(ID_FILE,DSET_NAME,
     +                     H5T_NATIVE_INTEGER_ARG,
     +                     ID_SPACE,ID_DSET,IERROR,EXTRA_ARG)

C     *************************************************************************
C
C     H5DCREATE_F
C     ===========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_FILE,ID_SPACE,ID_DSET
      INTEGER H5T_NATIVE_INTEGER_ARG
      INTEGER IERROR
      INTEGER(HID_T), OPTIONAL :: EXTRA_ARG
      CHARACTER*5 DSET_NAME


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)

C     *************************************************************************
C
C     H5DOPEN_F
C     =========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_FILE,ID_DSET
      INTEGER IERROR
      CHARACTER*5 DSET_NAME


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)

C     *************************************************************************
C
C     H5DGET_SPACE_F
C     ==============
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_DSET,ID_SPACE
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)

C     *************************************************************************
C
C     H5DSET_EXTENT_F
C     ===============
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_DSET
      INTEGER(HSIZE_T) NXDIMS(3)
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5DREAD_F(ID_DSET,H5T_NATIVE_TYPE_ARG,
     +                     RHDATA,NHVAL1,IERROR,
     +                     FILE_SPACE_ID,
     +                     MEM_SPACE_ID,
     +                     XFER_PRP)

C     *************************************************************************
C
C     H5DREAD_F
C     =========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      DOUBLE PRECISION RHDATA(5)
      INTEGER(HID_T) ID_DSET
      INTEGER(HID_T) FILE_SPACE_ID,MEM_SPACE_ID,XFER_PRP
      INTEGER(HSIZE_T) NHVAL1(1)
      INTEGER H5T_NATIVE_TYPE_ARG
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5DWRITE_F(ID_DSET,H5T_NATIVE_TYPE_ARG,
     +                      RHDATA,
     +                      NHVAL1,IERROR,
     +                      FILE_SPACE_ID,
     +                      MEM_SPACE_ID,
     +                      XFER_PRP)

C     *************************************************************************
C
C     H5DWRITE_F
C     ==========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      DOUBLE PRECISION RHDATA(5)
      INTEGER(HID_T) ID_DSET
      INTEGER(HID_T) FILE_SPACE_ID,MEM_SPACE_ID,XFER_PRP
      INTEGER(HSIZE_T) NHVAL1(1)
      INTEGER H5T_NATIVE_TYPE_ARG
      INTEGER IERROR



C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE H5DCLOSE_F(ID_DSET,IERROR)

C     *************************************************************************
C
C     H5DCLOSE_F
C     ==========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     25-JUL-2023:  CREATED
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     STUB FOR TESTING
C
C     *************************************************************************


C     ARGUMENTS
C     =========
      INTEGER(HID_T) ID_DSET
      INTEGER IERROR


C     BEGIN
C     =====
      IERROR = 0


      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      END MODULE HDF5
