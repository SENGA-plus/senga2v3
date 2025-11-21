C     HSIZES-------------------------------------------------------------------

C     MAX NO OF SPECIES
      INTEGER NSPCMX
      PARAMETER(NSPCMX = 18)

C     HSIZES-------------------------------------------------------------------
C     CHMDIF-------------------------------------------------------------------

C     CHEMISTRY FOR MOLECULAR TRANSPORT

C     SPECIES STRINGS
      CHARACTER*10 SPCDIF(NSPCMX)

      COMMON/CHMDIF/SPCDIF

C     CHMDIF-------------------------------------------------------------------
C     DIFFUS-------------------------------------------------------------------

C     MIXTURE AVERAGED TRANSPORT

C     MAX NUMBERS OF POLYNOMIAL COEFFICIENTS
      INTEGER NDCFMX,NVCFMX,NCCFMX
      PARAMETER(NDCFMX = 10, NVCFMX = 10, NCCFMX = 10)

C     MOLECULAR TRANSPORT DATA
      DOUBLE PRECISION DIFFCO(NDCFMX,NSPCMX,NSPCMX)
      DOUBLE PRECISION TDRCCO(NDCFMX,NSPCMX,NSPCMX)
      DOUBLE PRECISION WILKO1(NSPCMX,NSPCMX),WILKO2(NSPCMX,NSPCMX)
      DOUBLE PRECISION VISCCO(NVCFMX,NSPCMX)
      DOUBLE PRECISION CONDCO(NCCFMX,NSPCMX)
      DOUBLE PRECISION PDIFGB,TDIFGB
      DOUBLE PRECISION WMLTDR

      INTEGER ISPTDR(NSPCMX)
      INTEGER NSPTDR
      INTEGER NFMAVT,NFMDUF,NFMSOR
      INTEGER NCODIF,NCOTDR,NCOVIS,NCOCON
      INTEGER NCODM1,NCOTM1,NCOVM1,NCOCM1

C     CONTROL FLAGS
      LOGICAL FLMAVT,FLMTDR,FLMSOR,FLMDUF

      COMMON/DIFFUS/DIFFCO,TDRCCO,WILKO1,WILKO2,VISCCO,CONDCO,
     +              PDIFGB,TDIFGB,WMLTDR,
     +              ISPTDR,NSPTDR,
     +              NFMAVT,NFMSOR,NFMDUF,
     +              NCODIF,NCOTDR,NCOVIS,NCOCON,
     +              NCODM1,NCOTM1,NCOVM1,NCOCM1,
     +              FLMAVT,FLMTDR,FLMSOR,FLMDUF

C     DIFFUS-------------------------------------------------------------------
C     ACSIZE-------------------------------------------------------------------

C     ACTUAL SIZES
      INTEGER NSPEC

      COMMON/ACSIZE/NSPEC

C     ACSIZE-------------------------------------------------------------------
C     PARAMS-------------------------------------------------------------------

C     NUMBERS
      DOUBLE PRECISION ZERO,ONE,TWO,THREE,FOUR,SIX,TEN,
     +                 HALF,THRF,THRD,TTHD,FTHD,QRTR,SXTH,EIGHTH,TWLFTH
      PARAMETER(ZERO=0.0D0, ONE=1.0D0, TWO=2.0D0, THREE=3.0D0,
     +          FOUR=4.0D0, SIX=6.0D0, TEN = 1.0D1)
      PARAMETER(HALF=ONE/TWO,  THRF=THREE*HALF,  THRD=ONE/THREE,
     +          TTHD=TWO*THRD, FTHD=TWO*TTHD,    QRTR=ONE/FOUR,
     +          SXTH=THRD/TWO, EIGHTH=QRTR*HALF, TWLFTH = THRD*QRTR)

C     UNIT NUMBERS
      INTEGER NCDIFF,NCOUTP,NCREPT
      PARAMETER(NCDIFF=5, NCOUTP=2, NCREPT=6)

C     FILENAMES
      CHARACTER*10 FNOUTP
      PARAMETER(FNOUTP='diffit.dif')
      CHARACTER*8 FNDIFF
      PARAMETER(FNDIFF='diff.dif')

C     PARAMS-------------------------------------------------------------------
