      MODULE HDF5IO

C     *************************************************************************
C
C     HDF5IO
C     ======
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     03-AUG-2021:  CREATED FOR DNS CODE HAMISH
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY 2021
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     HANDLES PARALLEL I/O USING HDF5
C
C     HDF5 DUMP FILE FORMAT
C
C     NOTE THAT NLCELL = NXNODE*NYNODE*NZNODE
C
C     CONSISTS OF 6 DATASETS: FIRST DIMENSION OF EACH IS EQUAL TO
C     THE NUMBER OF MPI PROCESSES
C     '/HDIN' 2D ARRAY (NPROC,5) NPROC,NXNODE,NYNODE,NZNODE,NSPEC
C     '/HDRE' 2D ARRAY (NPROC,7) XGDLEN,YGDLEN,ZGDLEN;
C                                ETIME,TSTEP,ERROLD,ERRLDR
C     '/DRH5': 2D ARRAY (NPROC,NLCELL)
C              USED FOR BOTH DRUN,ERUN
C     '/URH5': 3D ARRAY (NPROC,3,NLCELL)
C     '/YRH5': 3D ARRAY (NPROC,NSPEC,NLCELL)
C
C     HDF5 RESULTS FILE FORMAT
C
C     CONSISTS OF 8 DATASETS: FIRST DIMENSION OF EACH IS EQUAL TO
C     THE NUMBER OF MPI PROCESSES
C     '/HDIN' 2D ARRAY (NPROC,5) NPROC,NXNODE,NYNODE,NZNODE,NSPEC
C     '/HDRE' 2D ARRAY (NPROC,7) XGDLEN,YGDLEN,ZGDLEN;
C                                ETIME,TSTEP,ERROLD,ERRLDR
C     '/DRH5': 2D ARRAY (NPROC,NLCELL)
C              USED FOR DRUN,ERUN,TRUN,PRUN
C     '/URH5': 3D ARRAY (NPROC,3,NLCELL)
C     '/YRH5': 3D ARRAY (NPROC,NSPEC,NLCELL)
C
C     SUBROUTINES ARE:
C       - CREATE_H5_DUMPFILE
C       - READ_H5_DUMPFILE
C       - WRITE_H5_DUMPFILE
C       - CREATE_H5_RESFILE
C       - WRITE_H5_RESFILE
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      USE HDF5
C     -------------------------------------------------------------------------
      INCLUDE 'mpif.h'
C     -------------------------------------------------------------------------


C     PARAMETER
C     =========
      INTEGER H5_SPECIFIED_CHUNK_SIZE
      PARAMETER(H5_SPECIFIED_CHUNK_SIZE = 16384)


C     LOCAL DATA
C     ==========
      CHARACTER*60 H5_FNDMPO(2)
      CHARACTER*60 H5_FNRESO


      CONTAINS

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE HDF5_INIT()

C     *************************************************************************
C
C     HDF_INIT
C     ========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     03-AUG-2021:  CREATED
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     INITIALISES PARALLEL I/O USING HDF5
C
C     *************************************************************************


C     LOCAL DATA
C     ==========
      INTEGER IERROR


C     BEGIN
C     =====
      CALL H5OPEN_F(IERROR)
      IF(IERROR/=0)WRITE(6,*)'HDF5_INIT: error opening HDF5 library'

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE HDF5_CLOSE()

C     *************************************************************************
C
C     HDF_CLOSE
C     =========
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     03-AUG-2021:  CREATED
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     TERMINATES PARALLEL I/O USING HDF5
C
C     *************************************************************************


C     LOCAL DATA
C     ==========
      INTEGER IERROR


C     BEGIN
C     =====
      CALL H5CLOSE_F(IERROR)
      IF(IERROR/=0)WRITE(6,*)'HDF5_CLOSE: error closing HDF5 library'

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE CREATE_H5_DUMPFILE()

C     *************************************************************************
C
C     CREATE_H5_DUMPFILE
C     ==================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     03-AUG-2021:  CREATED
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     CREATES DUMP FILES IN HDF5 FORMAT
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
      INCLUDE 'com_s2HDF5.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      INTEGER(HID_T) ID_DUMPFILE(2)
      INTEGER(HID_T) ID_SPACE,ID_DSET,ID_PLIST
      INTEGER(HSIZE_T) NHDIMS(3)
      INTEGER(HSIZE_T) NMDIMS(3)
      INTEGER(HSIZE_T) NCHSCL(3),NCHVEC(3),NCHSPC(3)
      INTEGER NLCELL,NGCELL,NCHUNK
      INTEGER IERROR,IC
      CHARACTER*5 DSET_NAME
      LOGICAL FHDUMP


C     BEGIN
C     =====

C     -------------------------------------------------------------------------

C     CREATE BOTH DUMP FILES
      DO IC = 1,2

C       -----------------------------------------------------------------------

C       CHECK AND INITIALISE DUMP FILE
        INQUIRE(FILE=H5_FNDMPO(IC),EXIST=FHDUMP)
        IF(.NOT.FHDUMP)THEN

C         ---------------------------------------------------------------------

C         INITIALISE PROPERTY LIST
          CALL H5PCREATE_F(H5P_FILE_ACCESS_F,ID_PLIST,IERROR)
          CALL H5PSET_FAPL_MPIO_F(ID_PLIST,MPI_COMM_WORLD,MPI_INFO_NULL,
     +                            IERROR)

C         ---------------------------------------------------------------------

C         CREATE DUMP FILE
C         ----------------
          CALL H5FCREATE_F(H5_FNDMPO(IC),H5F_ACC_TRUNC_F,
     +                     ID_DUMPFILE(IC),IERROR,ACCESS_PRP=ID_PLIST)
          IF(IERROR/=0)
     +    WRITE(6,*)'CREATE_H5_DUMPFILE: error creating HDF5 dump file'

C         ---------------------------------------------------------------------

C         CREATE DATASETS
C         ----------------

C         FIND GLOBAL MAX VALUE OF CELL COUNT
          NLCELL = NXNODE*NYNODE*NZNODE
          CALL P_GMXI(NLCELL,NGCELL)

C         DATASET MAX SIZES
          NMDIMS(1) = H5S_UNLIMITED_F
          NMDIMS(2) = H5S_UNLIMITED_F
          NMDIMS(3) = H5S_UNLIMITED_F

C         FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
          NHDIMS(1) = NPROC

C         SET THE CHUNK SIZE
          NCHUNK = H5_SPECIFIED_CHUNK_SIZE

C         FIRST CHUNK ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
          NCHSCL(1) = 1
          NCHVEC(1) = 1
          NCHSPC(1) = 1

C         ---------------------------------------------------------------------

C         HEADER DATA: INTEGERS
          NHDIMS(2) = 5

          DSET_NAME = "/HDIN"
          CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_SPACE,IERROR)
          CALL H5DCREATE_F(ID_DUMPFILE(IC),DSET_NAME,
     +                     H5T_NATIVE_INTEGER,ID_SPACE,ID_DSET,IERROR)
          CALL H5DCLOSE_F(ID_DSET,IERROR)
          CALL H5SCLOSE_F(ID_SPACE,IERROR)

C         ---------------------------------------------------------------------

C         HEADER DATA: REALS
          NHDIMS(2) = 7

          DSET_NAME = "/HDRE"
          CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_SPACE,IERROR)
          CALL H5DCREATE_F(ID_DUMPFILE(IC),DSET_NAME,
     +                     H5T_NATIVE_DOUBLE,ID_SPACE,ID_DSET,IERROR)
          CALL H5DCLOSE_F(ID_DSET,IERROR)
          CALL H5SCLOSE_F(ID_SPACE,IERROR)

C         ---------------------------------------------------------------------

C         SET UP CHUNKING FOR SCALAR DATASETS
          NCHSCL(2) = NCHUNK
          CALL H5PCLOSE_F(ID_PLIST,IERROR)
          CALL H5PCREATE_F(H5P_DATASET_CREATE_F,ID_PLIST,IERROR)
          CALL H5PSET_CHUNK_F(ID_PLIST,2,NCHSCL,IERROR)

C         ---------------------------------------------------------------------

C         DENSITY, INTERNAL ENERGY
          NHDIMS(2) = NGCELL

          CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_SPACE,IERROR,NMDIMS)

          DSET_NAME = "/DRUN"
          CALL H5DCREATE_F(ID_DUMPFILE(IC),DSET_NAME,H5T_NATIVE_DOUBLE,
     +                     ID_SPACE,ID_DSET,IERROR,ID_PLIST)
          CALL H5DCLOSE_F(ID_DSET,IERROR)

          DSET_NAME = "/ERUN"
          CALL H5DCREATE_F(ID_DUMPFILE(IC),DSET_NAME,H5T_NATIVE_DOUBLE,
     +                     ID_SPACE,ID_DSET,IERROR,ID_PLIST)
          CALL H5DCLOSE_F(ID_DSET,IERROR)

          CALL H5SCLOSE_F(ID_SPACE,IERROR)

C         ---------------------------------------------------------------------

C         SET UP CHUNKING FOR VECTOR DATASETS
          NCHVEC(2) = 1
          NCHVEC(3) = NCHUNK
          CALL H5PCLOSE_F(ID_PLIST,IERROR)
          CALL H5PCREATE_F(H5P_DATASET_CREATE_F,ID_PLIST,IERROR)
          CALL H5PSET_CHUNK_F(ID_PLIST,3,NCHVEC,IERROR)

C         ---------------------------------------------------------------------

C         VELOCITY VECTOR
          NHDIMS(2) = 3
          NHDIMS(3) = NGCELL

          CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_SPACE,IERROR,NMDIMS)

          DSET_NAME = "/URUN"
          CALL H5DCREATE_F(ID_DUMPFILE(IC),DSET_NAME,H5T_NATIVE_DOUBLE,
     +                     ID_SPACE,ID_DSET,IERROR,ID_PLIST)
          CALL H5DCLOSE_F(ID_DSET,IERROR)

          CALL H5SCLOSE_F(ID_SPACE,IERROR)

C         ---------------------------------------------------------------------

C         SET UP CHUNKING FOR SPECIES DATASET
          NCHSPC(2) = 1
          NCHSPC(3) = NCHUNK
          CALL H5PCLOSE_F(ID_PLIST,IERROR)
          CALL H5PCREATE_F(H5P_DATASET_CREATE_F,ID_PLIST,IERROR)
          CALL H5PSET_CHUNK_F(ID_PLIST,3,NCHSPC,IERROR)

C         ---------------------------------------------------------------------

C         SPECIES MASS FRACTIONS
          NHDIMS(2) = NSPEC
          NHDIMS(3) = NGCELL

          DSET_NAME = "/YRUN"
          CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_SPACE,IERROR,NMDIMS)
          CALL H5DCREATE_F(ID_DUMPFILE(IC),DSET_NAME,H5T_NATIVE_DOUBLE,
     +                     ID_SPACE,ID_DSET,IERROR,ID_PLIST)
          CALL H5DCLOSE_F(ID_DSET,IERROR)
          CALL H5SCLOSE_F(ID_SPACE,IERROR)

C         ---------------------------------------------------------------------

C         CLOSE DUMP FILE
          CALL H5FCLOSE_F(ID_DUMPFILE(IC),IERROR)

C         ---------------------------------------------------------------------

C         CLOSE PROPERTY LIST
          CALL H5PCLOSE_F(ID_PLIST,IERROR)

C         ---------------------------------------------------------------------

        ENDIF
C       CHECK AND INITIALISE DUMP FILE

C       -----------------------------------------------------------------------

      ENDDO
C     BOTH DUMP FILES

C     -------------------------------------------------------------------------

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE READ_H5_DUMPFILE()

C     *************************************************************************
C
C     READ_H5_DUMPFILE
C     ================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     03-AUG-2021:  CREATED
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     READS DUMP FILE IN HDF5 FORMAT
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
      INCLUDE 'com_s2HDF5.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION YRH5(NSPCMX,NSIZMX)
      DOUBLE PRECISION URH5(3,NSIZMX)
      DOUBLE PRECISION DRH5(NSIZMX)
      DOUBLE PRECISION RHDATA(7)
      INTEGER(HID_T) ID_SPACE,ID_DSET,ID_PLIST,ID_FILE,ID_MEMSPACE
      INTEGER(HSIZE_T) NHDIMS(3)
      INTEGER(HSIZE_T) NHVAL1(1)
      INTEGER(HSIZE_T) NHVAL2(2)
      INTEGER(HSIZE_T) NHOFST(3)
      INTEGER IHDATA(5)
      INTEGER NXDSIZ,NYDSIZ,NZDSIZ
      INTEGER JLCELL,NLCELL
      INTEGER JDSPEC,NDSPEC
      INTEGER IC,JC,KC
      INTEGER IERROR
      CHARACTER*5 DSET_NAME


C     BEGIN
C     =====

C     -------------------------------------------------------------------------

C     INITIALISE PROPERTY LIST
      CALL H5PCREATE_F(H5P_FILE_ACCESS_F,ID_PLIST,IERROR)
      CALL H5PSET_FAPL_MPIO_F(ID_PLIST,MPI_COMM_WORLD,MPI_INFO_NULL,
     +                        IERROR)

C     -------------------------------------------------------------------------

C     CHECK AND OPEN DUMP FILE
      CALL H5FOPEN_F(H5_FNDMPO(1),H5F_ACC_RDONLY_F,ID_FILE,
     +               IERROR,ACCESS_PRP=ID_PLIST)
      IF(IERROR/=0)
     +  WRITE(6,*)'READ_H5_DUMPFILE: error opening HDF5 dump file'

C     -------------------------------------------------------------------------

C     RE-INITIALISE PROPERTY LIST
      CALL H5PCLOSE_F(ID_PLIST,IERROR)
      CALL H5PCREATE_F(H5P_DATASET_XFER_F,ID_PLIST,IERROR)
      CALL H5PSET_DXPL_MPIO_F(ID_PLIST,H5FD_MPIO_COLLECTIVE_F,IERROR)

C     -------------------------------------------------------------------------

C     READ DATASETS
C     -------------

C     FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
      NHDIMS(1) = 1
      NHOFST(1) = IPROC
      NHOFST(2) = 0
      NHOFST(3) = 0

C     -------------------------------------------------------------------------

C     HEADER DATA: INTEGERS
      NHDIMS(2) = 5
      NHVAL1(1) = 5

      DSET_NAME = "/HDIN"
      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
C      CALL H5DREAD_F(ID_DSET,H5T_NATIVE_INTEGER,IHDATA,NHVAL1,IERROR,
C     +               FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
C     +               XFER_PRP=ID_PLIST)
      CALL H5DREAD_F(ID_DSET,H5T_NATIVE_DOUBLE,RHDATA,NHVAL1,IERROR,
     +               FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +               XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C      NPROC  = IHDATA(1)
C      NXDSIZ = IHDATA(2)
C      NYDSIZ = IHDATA(3)
C      NZDSIZ = IHDATA(4)
C      NDSPEC = IHDATA(5)

      NPROC  = INT(RHDATA(1))
      NXDSIZ = INT(RHDATA(2))
      NYDSIZ = INT(RHDATA(3))
      NZDSIZ = INT(RHDATA(4))
      NDSPEC = INT(RHDATA(5))

C     SIZE ERROR CHECK
      IF(NXDSIZ.NE.NXNODE)WRITE(6,*)'Dump input size error: x'
      IF(NYDSIZ.NE.NYNODE)WRITE(6,*)'Dump input size error: y'
      IF(NZDSIZ.NE.NZNODE)WRITE(6,*)'Dump input size error: z'
      IF(NDSPEC.NE.NSPEC)WRITE(6,*)'Dump input size error: species'

      NLCELL = NXNODE*NYNODE*NZNODE

C     -------------------------------------------------------------------------

C     HEADER DATA: REALS
      NHDIMS(2) = 7
      NHVAL1(1) = 7

      DSET_NAME = "/HDRE"
      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DREAD_F(ID_DSET,H5T_NATIVE_DOUBLE,RHDATA,NHVAL1,IERROR,
     +               FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +               XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

      XGDLEN = RHDATA(1)
      YGDLEN = RHDATA(2)
      ZGDLEN = RHDATA(3)
      ETIME  = RHDATA(4)
      TSTEP  = RHDATA(5)
      ERROLD = RHDATA(6)
      ERRLDR = RHDATA(7)

C     -------------------------------------------------------------------------

C     DENSITY, INTERNAL ENERGY
      NHDIMS(2) = NLCELL
      NHVAL1(1) = NLCELL

      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)

      DSET_NAME = "/DRUN"
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DREAD_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +               FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +               XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            DRUN(IC,JC,KC) = DRH5(JLCELL)
          ENDDO
        ENDDO
      ENDDO
 
      DSET_NAME = "/ERUN"
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DREAD_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +               FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +               XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            ERUN(IC,JC,KC) = DRH5(JLCELL)
          ENDDO
        ENDDO
      ENDDO
 
C     -------------------------------------------------------------------------

C     VELOCITY VECTOR
      NHOFST(3) = 0
      NHDIMS(2) = 3
      NHDIMS(3) = NLCELL
      NHVAL2(1) = 3
      NHVAL2(2) = NLCELL


      DSET_NAME = "/URUN"
      CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DREAD_F(ID_DSET,H5T_NATIVE_DOUBLE,URH5,NHVAL2,IERROR,
     +               FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +               XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            URUN(IC,JC,KC) = URH5(1,JLCELL)
            VRUN(IC,JC,KC) = URH5(2,JLCELL)
            WRUN(IC,JC,KC) = URH5(3,JLCELL)
          ENDDO
        ENDDO
      ENDDO
 
C     -------------------------------------------------------------------------

C     SPECIES MASS FRACTIONS
      NHOFST(3) = 0
      NHDIMS(2) = NSPEC
      NHDIMS(3) = NLCELL
      NHVAL2(1) = NSPEC
      NHVAL2(2) = NLCELL

      CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_MEMSPACE,IERROR)

      DSET_NAME = "/YRUN"
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DREAD_F(ID_DSET,H5T_NATIVE_DOUBLE,YRH5,NHVAL2,IERROR,
     +               FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +               XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

      DO JDSPEC = 1, NSPEC
        JLCELL = 0
        DO KC = 1, NZNODE
          DO JC = 1, NYNODE
            DO IC = 1, NXNODE
              JLCELL = JLCELL + 1
              YRUN(IC,JC,KC,JDSPEC) = YRH5(JDSPEC,JLCELL)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
 
C     -------------------------------------------------------------------------

C     CLOSE DUMP FILE
      CALL H5FCLOSE_F(ID_FILE,IERROR)

C     CLOSE PROPERTY LIST
      CALL H5PCLOSE_F(ID_PLIST,IERROR)

C     -------------------------------------------------------------------------

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE WRITE_H5_DUMPFILE()

C     *************************************************************************
C
C     WRITE_H5_DUMPFILE
C     =================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     03-AUG-2021:  CREATED
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     WRITES DUMP FILE IN HDF5 FORMAT
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
      INCLUDE 'com_s2HDF5.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION YRH5(NSPCMX,NSIZMX)
      DOUBLE PRECISION URH5(3,NSIZMX)
      DOUBLE PRECISION DRH5(NSIZMX)
      DOUBLE PRECISION RHDATA(7)
      INTEGER(HID_T) ID_SPACE,ID_DSET,ID_PLIST,ID_FILE,ID_MEMSPACE
      INTEGER(HSIZE_T) NHDIMS(3)
      INTEGER(HSIZE_T) NXDIMS(3)
      INTEGER(HSIZE_T) NHVAL1(1)
      INTEGER(HSIZE_T) NHVAL2(2)
      INTEGER(HSIZE_T) NHOFST(3)
      INTEGER IHDATA(5)
      INTEGER JLCELL,NLCELL,NGCELL
      INTEGER JDSPEC
      INTEGER IC,JC,KC
      INTEGER IERROR
      CHARACTER*5 DSET_NAME


C     BEGIN
C     =====

C     -------------------------------------------------------------------------

C     INITIALISE PROPERTY LIST
      CALL H5PCREATE_F(H5P_FILE_ACCESS_F,ID_PLIST,IERROR)
      CALL H5PSET_FAPL_MPIO_F(ID_PLIST,MPI_COMM_WORLD,MPI_INFO_NULL,
     +                        IERROR)

C     -------------------------------------------------------------------------

C     CHECK AND OPEN DUMP FILE
      CALL H5FOPEN_F(H5_FNDMPO(IDFLAG+1),H5F_ACC_RDWR_F,ID_FILE,
     +               IERROR,ACCESS_PRP=ID_PLIST)
      IF(IERROR/=0)
     +  WRITE(6,*)'WRITE_H5_DUMPFILE: error opening HDF5 dump file'

C     -------------------------------------------------------------------------

C     RE-INITIALISE PROPERTY LIST
      CALL H5PCLOSE_F(ID_PLIST,IERROR)
      CALL H5PCREATE_F(H5P_DATASET_XFER_F,ID_PLIST,IERROR)
      CALL H5PSET_DXPL_MPIO_F(ID_PLIST,H5FD_MPIO_COLLECTIVE_F,IERROR)

C     -------------------------------------------------------------------------

C     WRITE DATASETS
C     --------------

C     FIND GLOBAL MAX VALUE OF CELL COUNT
      NLCELL = NXNODE*NYNODE*NZNODE
      CALL P_GMXI(NLCELL,NGCELL)

C     FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
      NHDIMS(1) = 1
      NXDIMS(1) = NPROC
      NHOFST(1) = IPROC
      NHOFST(2) = 0
      NHOFST(3) = 0

C     -------------------------------------------------------------------------

C     HEADER DATA: INTEGERS
      NHDIMS(2) = 5
      NHVAL1(1) = 5

      DSET_NAME = "/HDIN"

C      IHDATA(1) = NPROC
C      IHDATA(2) = NXNODE
C      IHDATA(3) = NYNODE
C      IHDATA(4) = NZNODE
C      IHDATA(5) = NSPEC

      RHDATA(1) = REAL(NPROC)
      RHDATA(2) = REAL(NXNODE)
      RHDATA(3) = REAL(NYNODE)
      RHDATA(4) = REAL(NZNODE)
      RHDATA(5) = REAL(NSPEC)

      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
C      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_INTEGER,IHDATA,NHVAL1,IERROR,
C     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
C     +                XFER_PRP=ID_PLIST)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,RHDATA,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     HEADER DATA: REALS
      NHDIMS(2) = 7
      NHVAL1(1) = 7

      DSET_NAME = "/HDRE"

      RHDATA(1) = XGDLEN
      RHDATA(2) = YGDLEN
      RHDATA(3) = ZGDLEN
      RHDATA(4) = ETIME
      RHDATA(5) = TSTEP
      RHDATA(6) = ERROLD
      RHDATA(7) = ERRLDR

      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,RHDATA,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     DENSITY, INTERNAL ENERGY
      NHDIMS(2) = NGCELL
      NXDIMS(2) = NGCELL
      NHVAL1(1) = NLCELL

      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)

      DSET_NAME = "/DRUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            DRH5(JLCELL) = DRUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      DSET_NAME = "/ERUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            DRH5(JLCELL) = ERUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

C     -------------------------------------------------------------------------

C     VELOCITY VECTOR
      NHDIMS(2) = 3
      NHDIMS(3) = NGCELL
      NXDIMS(2) = 3
      NXDIMS(3) = NGCELL
      NHVAL2(1) = 3
      NHVAL2(2) = NLCELL

      DSET_NAME = "/URUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            URH5(1,JLCELL) = URUN(IC,JC,KC)
            URH5(2,JLCELL) = VRUN(IC,JC,KC)
            URH5(3,JLCELL) = WRUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,URH5,NHVAL2,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     SPECIES MASS FRACTIONS
      NHDIMS(2) = NSPEC
      NHDIMS(3) = NGCELL
      NXDIMS(2) = NSPEC
      NXDIMS(3) = NGCELL
      NHVAL2(1) = NSPEC
      NHVAL2(2) = NLCELL

      DSET_NAME = "/YRUN"

      DO JDSPEC = 1, NSPEC
        JLCELL = 0
        DO KC = 1, NZNODE
          DO JC = 1, NYNODE
            DO IC = 1, NXNODE
              JLCELL = JLCELL + 1
              YRH5(JDSPEC,JLCELL) = YRUN(IC,JC,KC,JDSPEC)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,YRH5,NHVAL2,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     CLOSE DUMP FILE
      CALL H5FCLOSE_F(ID_FILE,IERROR)

C     CLOSE PROPERTY LIST
      CALL H5PCLOSE_F(ID_PLIST,IERROR)

C     -------------------------------------------------------------------------

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE CREATE_H5_RESFILE()

C     *************************************************************************
C
C     CREATE_H5_RESFILE
C     =================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     27-AUG-2021:  CREATED
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     CREATES A RESULTS FILE IN HDF5 FORMAT
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
      INCLUDE 'com_s2HDF5.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      INTEGER(HID_T) ID_RESFILE
      INTEGER(HID_T) ID_SPACE,ID_DSET,ID_PLIST
      INTEGER(HSIZE_T) NHDIMS(3)
      INTEGER(HSIZE_T) NMDIMS(3)
      INTEGER(HSIZE_T) NCHSCL(3),NCHVEC(3),NCHSPC(3)
      INTEGER NLCELL,NGCELL,NCHUNK
      INTEGER IERROR
      CHARACTER*5 DSET_NAME
      LOGICAL FHRESO


C     BEGIN
C     =====

C     -------------------------------------------------------------------------

C     CHECK AND INITIALISE RESULTS FILE
      INQUIRE(FILE=H5_FNRESO,EXIST=FHRESO)
      IF(.NOT.FHRESO)THEN

C       INITIALISE PROPERTY LIST
        CALL H5PCREATE_F(H5P_FILE_ACCESS_F,ID_PLIST,IERROR)
        CALL H5PSET_FAPL_MPIO_F(ID_PLIST,MPI_COMM_WORLD,MPI_INFO_NULL,
     +                          IERROR)

C       -----------------------------------------------------------------------

C       CREATE RESULTS FILE
C       -------------------
        CALL H5FCREATE_F(H5_FNRESO,H5F_ACC_TRUNC_F,
     +                   ID_RESFILE,IERROR,ACCESS_PRP=ID_PLIST)
        IF(IERROR/=0)
     +  WRITE(6,*)'CREATE_H5_RESFILE: error creating HDF5 results file'

C       -----------------------------------------------------------------------

C       CREATE DATASETS
C       ----------------

C       SET THE CHUNK SIZE
        NCHUNK = H5_SPECIFIED_CHUNK_SIZE

C       FIND GLOBAL MAX VALUE OF CELL COUNT
        NLCELL = NXNODE*NYNODE*NZNODE
        CALL P_GMXI(NLCELL,NGCELL)

C       DATASET MAX SIZES
        NMDIMS(1) = H5S_UNLIMITED_F
        NMDIMS(2) = H5S_UNLIMITED_F
        NMDIMS(3) = H5S_UNLIMITED_F

C       FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
        NHDIMS(1) = NPROC

C       FIRST CHUNK ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
        NCHSCL(1) = 1
        NCHVEC(1) = 1
        NCHSPC(1) = 1

C       -----------------------------------------------------------------------

C       HEADER DATA: INTEGERS
        NHDIMS(2) = 5

        DSET_NAME = "/HDIN"
        CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_SPACE,IERROR)
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,
     +                   H5T_NATIVE_INTEGER,ID_SPACE,ID_DSET,IERROR)
        CALL H5DCLOSE_F(ID_DSET,IERROR)
        CALL H5SCLOSE_F(ID_SPACE,IERROR)

C       -----------------------------------------------------------------------

C       HEADER DATA: REALS
        NHDIMS(2) = 7

        DSET_NAME = "/HDRE"
        CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_SPACE,IERROR)
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,
     +                   H5T_NATIVE_DOUBLE,ID_SPACE,ID_DSET,IERROR)
        CALL H5DCLOSE_F(ID_DSET,IERROR)
        CALL H5SCLOSE_F(ID_SPACE,IERROR)

C       -----------------------------------------------------------------------

C       SET UP CHUNKING FOR SCALAR DATASETS
        NCHSCL(2) = NCHUNK
        CALL H5PCLOSE_F(ID_PLIST,IERROR)
        CALL H5PCREATE_F(H5P_DATASET_CREATE_F,ID_PLIST,IERROR)
        CALL H5PSET_CHUNK_F(ID_PLIST,2,NCHSCL,IERROR)

C       -----------------------------------------------------------------------

C       DENSITY, INTERNAL ENERGY, TEMPERATURE, PRESSURE
        NHDIMS(2) = NGCELL

        CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_SPACE,IERROR,NMDIMS)

        DSET_NAME = "/DRUN"
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,H5T_NATIVE_DOUBLE,
     +                   ID_SPACE,ID_DSET,IERROR,ID_PLIST)
        CALL H5DCLOSE_F(ID_DSET,IERROR)

        DSET_NAME = "/ERUN"
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,H5T_NATIVE_DOUBLE,
     +                   ID_SPACE,ID_DSET,IERROR,ID_PLIST)
        CALL H5DCLOSE_F(ID_DSET,IERROR)

        DSET_NAME = "/TRUN"
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,H5T_NATIVE_DOUBLE,
     +                   ID_SPACE,ID_DSET,IERROR,ID_PLIST)
        CALL H5DCLOSE_F(ID_DSET,IERROR)

        DSET_NAME = "/PRUN"
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,H5T_NATIVE_DOUBLE,
     +                   ID_SPACE,ID_DSET,IERROR,ID_PLIST)
        CALL H5DCLOSE_F(ID_DSET,IERROR)

        CALL H5SCLOSE_F(ID_SPACE,IERROR)

C       -----------------------------------------------------------------------

C       SET UP CHUNKING FOR VECTOR DATASETS
        NCHVEC(2) = 1
        NCHVEC(3) = NCHUNK
        CALL H5PCLOSE_F(ID_PLIST,IERROR)
        CALL H5PCREATE_F(H5P_DATASET_CREATE_F,ID_PLIST,IERROR)
        CALL H5PSET_CHUNK_F(ID_PLIST,3,NCHVEC,IERROR)

C       -----------------------------------------------------------------------

C       VELOCITY VECTOR
        NHDIMS(2) = 3
        NHDIMS(3) = NGCELL

        DSET_NAME = "/URUN"
        CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_SPACE,IERROR,NMDIMS)
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,H5T_NATIVE_DOUBLE,
     +                   ID_SPACE,ID_DSET,IERROR,ID_PLIST)
        CALL H5DCLOSE_F(ID_DSET,IERROR)

        CALL H5SCLOSE_F(ID_SPACE,IERROR)

C       -----------------------------------------------------------------------

C       SET UP CHUNKING FOR SPECIES DATASET
        NCHSPC(2) = 1
        NCHSPC(3) = NCHUNK
        CALL H5PCLOSE_F(ID_PLIST,IERROR)
        CALL H5PCREATE_F(H5P_DATASET_CREATE_F,ID_PLIST,IERROR)
        CALL H5PSET_CHUNK_F(ID_PLIST,3,NCHSPC,IERROR)

C       -----------------------------------------------------------------------

C       SPECIES MASS FRACTIONS
        NHDIMS(2) = NSPEC
        NHDIMS(3) = NGCELL

        DSET_NAME = "/YRUN"
        CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_SPACE,IERROR,NMDIMS)
        CALL H5DCREATE_F(ID_RESFILE,DSET_NAME,H5T_NATIVE_DOUBLE,
     +                   ID_SPACE,ID_DSET,IERROR,ID_PLIST)
        CALL H5DCLOSE_F(ID_DSET,IERROR)
        CALL H5SCLOSE_F(ID_SPACE,IERROR)

C       -----------------------------------------------------------------------

C       CLOSE RESULTS FILE
        CALL H5FCLOSE_F(ID_RESFILE,IERROR)

C       -----------------------------------------------------------------------

C       CLOSE PROPERTY LIST
        CALL H5PCLOSE_F(ID_PLIST,IERROR)

C       -----------------------------------------------------------------------

      ENDIF
C     CHECK AND INITIALISE DUMP FILE

C     -------------------------------------------------------------------------

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      SUBROUTINE WRITE_H5_RESFILE

C     *************************************************************************
C
C     WRITE_H5_RESFILE
C     ================
C
C     AUTHOR
C     ------
C     R.S.CANT - CAMBRIDGE UNIVERSITY ENGINEERING DEPARTMENT
C
C     CHANGE RECORD
C     -------------
C     27-AUG-2021:  CREATED
C                   BASED ON HDF5 IMPLEMENTATION IN SENGA2
C                   BY JUDICAEL GRASSET, DARESBURY LABORATORY
C     25-JUL-2023:  RSC MODIFIED FOR SENGA2
C
C     DESCRIPTION
C     -----------
C     DNS CODE SENGA2
C     WRITES A RESULTS FILE IN HDF5 FORMAT
C
C     *************************************************************************


C     GLOBAL DATA
C     ===========
C     -------------------------------------------------------------------------
      INCLUDE 'com_senga2.h'
      INCLUDE 'com_s2HDF5.h'
C     -------------------------------------------------------------------------


C     LOCAL DATA
C     ==========
      DOUBLE PRECISION YRH5(NSPCMX,NSIZMX)
      DOUBLE PRECISION URH5(3,NSIZMX)
      DOUBLE PRECISION DRH5(NSIZMX)
      DOUBLE PRECISION RHDATA(7)
      INTEGER(HID_T) ID_SPACE,ID_DSET,ID_PLIST,ID_FILE,ID_MEMSPACE
      INTEGER(HSIZE_T) NHDIMS(3)
      INTEGER(HSIZE_T) NXDIMS(3)
      INTEGER(HSIZE_T) NHVAL1(1)
      INTEGER(HSIZE_T) NHVAL2(2)
      INTEGER(HSIZE_T) NHOFST(3)
      INTEGER IHDATA(5)
      INTEGER JLCELL,NLCELL,NGCELL
      INTEGER JDSPEC
      INTEGER IC,JC,KC
      INTEGER IERROR
      CHARACTER*5 DSET_NAME


C     BEGIN
C     =====

C     -------------------------------------------------------------------------

C     INITIALISE PROPERTY LIST
      CALL H5PCREATE_F(H5P_FILE_ACCESS_F,ID_PLIST,IERROR)
      CALL H5PSET_FAPL_MPIO_F(ID_PLIST,MPI_COMM_WORLD,MPI_INFO_NULL,
     +                        IERROR)

C     -------------------------------------------------------------------------

C     CHECK AND OPEN RESULTS FILE
      CALL H5FOPEN_F(H5_FNRESO,H5F_ACC_RDWR_F,ID_FILE,
     +               IERROR,ACCESS_PRP=ID_PLIST)
      IF(IERROR/=0)
     +  WRITE(6,*)'WRITE_H5_RESFILE: error opening HDF5 results file'

C     -------------------------------------------------------------------------

C     RE-INITIALISE PROPERTY LIST
      CALL H5PCLOSE_F(ID_PLIST,IERROR)
      CALL H5PCREATE_F(H5P_DATASET_XFER_F,ID_PLIST,IERROR)
      CALL H5PSET_DXPL_MPIO_F(ID_PLIST,H5FD_MPIO_COLLECTIVE_F,IERROR)

C     -------------------------------------------------------------------------

C     WRITE DATASETS
C     --------------

C     FIND GLOBAL MAX VALUE OF CELL COUNT
      NLCELL = NXNODE*NYNODE*NZNODE
      CALL P_GMXI(NLCELL,NGCELL)

C     FIRST ARRAY DIMENSION IS THE SAME FOR ALL DATASETS
      NHDIMS(1) = 1
      NXDIMS(1) = NPROC
      NHOFST(1) = IPROC
      NHOFST(2) = 0
      NHOFST(3) = 0

C     -------------------------------------------------------------------------

C     HEADER DATA: INTEGERS
      NHDIMS(2) = 5
      NHVAL1(1) = 5

      DSET_NAME = "/HDIN"

C      IHDATA(1) = NPROC
C      IHDATA(2) = NXNODE
C      IHDATA(3) = NYNODE
C      IHDATA(4) = NZNODE
C      IHDATA(5) = NSPEC

      RHDATA(1) = REAL(NPROC)
      RHDATA(2) = REAL(NXNODE)
      RHDATA(3) = REAL(NYNODE)
      RHDATA(4) = REAL(NZNODE)
      RHDATA(5) = REAL(NSPEC)

      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
C      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_INTEGER,IHDATA,NHVAL1,IERROR,
C     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
C     +                XFER_PRP=ID_PLIST)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,RHDATA,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     HEADER DATA: REALS
      NHDIMS(2) = 7
      NHVAL1(1) = 7

      DSET_NAME = "/HDRE"

      RHDATA(1) = XGDLEN
      RHDATA(2) = YGDLEN
      RHDATA(3) = ZGDLEN
      RHDATA(4) = ETIME
      RHDATA(5) = TSTEP
      RHDATA(6) = ERROLD
      RHDATA(7) = ERRLDR

      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,RHDATA,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     DENSITY, INTERNAL ENERGY, TEMPERATURE, PRESSURE
      NHDIMS(2) = NGCELL
      NXDIMS(2) = NGCELL
      NHVAL1(1) = NLCELL

      CALL H5SCREATE_SIMPLE_F(2,NHDIMS,ID_MEMSPACE,IERROR)

      DSET_NAME = "/DRUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            DRH5(JLCELL) = DRUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      DSET_NAME = "/ERUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            DRH5(JLCELL) = ERUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      DSET_NAME = "/TRUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            DRH5(JLCELL) = TRUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      DSET_NAME = "/PRUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            DRH5(JLCELL) = PRUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,DRH5,NHVAL1,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

C     -------------------------------------------------------------------------

C     VELOCITY VECTOR
      NHDIMS(2) = 3
      NHDIMS(3) = NGCELL
      NXDIMS(2) = 3
      NXDIMS(3) = NGCELL
      NHVAL2(1) = 3
      NHVAL2(2) = NLCELL

      DSET_NAME = "/URUN"

      JLCELL = 0
      DO KC = 1, NZNODE
        DO JC = 1, NYNODE
          DO IC = 1, NXNODE
            JLCELL = JLCELL + 1
            URH5(1,JLCELL) = URUN(IC,JC,KC)
            URH5(2,JLCELL) = VRUN(IC,JC,KC)
            URH5(3,JLCELL) = WRUN(IC,JC,KC)
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,URH5,NHVAL2,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)

      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     SPECIES MASS FRACTIONS
      NHDIMS(2) = NSPEC
      NHDIMS(3) = NGCELL
      NXDIMS(2) = NSPEC
      NXDIMS(3) = NGCELL
      NHVAL2(1) = NSPEC
      NHVAL2(2) = NLCELL

      DSET_NAME = "/YRUN"

      DO JDSPEC = 1, NSPEC
        JLCELL = 0
        DO KC = 1, NZNODE
          DO JC = 1, NYNODE
            DO IC = 1, NXNODE
              JLCELL = JLCELL + 1
              YRH5(JDSPEC,JLCELL) = YRUN(IC,JC,KC,JDSPEC)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
 
      CALL H5SCREATE_SIMPLE_F(3,NHDIMS,ID_MEMSPACE,IERROR)
      CALL H5DOPEN_F(ID_FILE,DSET_NAME,ID_DSET,IERROR)
      CALL H5DSET_EXTENT_F(ID_DSET,NXDIMS,IERROR)
      CALL H5DGET_SPACE_F(ID_DSET,ID_SPACE,IERROR)
      CALL H5SSELECT_HYPERSLAB_F(ID_SPACE,H5S_SELECT_SET_F,NHOFST,
     +                           NHDIMS,IERROR)
      CALL H5DWRITE_F(ID_DSET,H5T_NATIVE_DOUBLE,YRH5,NHVAL2,IERROR,
     +                FILE_SPACE_ID=ID_SPACE,MEM_SPACE_ID=ID_MEMSPACE,
     +                XFER_PRP=ID_PLIST)
      CALL H5SCLOSE_F(ID_SPACE,IERROR)
      CALL H5DCLOSE_F(ID_DSET,IERROR)
      CALL H5SCLOSE_F(ID_MEMSPACE,IERROR)

C     -------------------------------------------------------------------------

C     CLOSE DUMP FILE
      CALL H5FCLOSE_F(ID_FILE,IERROR)

C     CLOSE PROPERTY LIST
      CALL H5PCLOSE_F(ID_PLIST,IERROR)

C     -------------------------------------------------------------------------

      END SUBROUTINE

C     -------------------------------------------------------------------------
C     xxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C     -------------------------------------------------------------------------

      END MODULE HDF5IO
