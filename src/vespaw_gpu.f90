!
!     ..........................................................................
MODULE GPU_MODULE
!     **************************************************************************
!     **  STATE OF THE GPU BACKEND (SEE DOCS/GPU_DESIGN.md)                    **
!     **                                                                      **
!     **  THE GPU BUILD (-DCPPVAR_GPU, NVFORTRAN -ACC) BINDS ONE DEVICE PER   **
!     **  MPI TASK. ALL OTHER BUILDS COMPILE THIS FILE TO NO-OPS: GPU$ON()    **
!     **  AND GPU$USE() ARE .FALSE., NOTHING IS WRITTEN, AND THE LIBRARY      **
!     **  ROUTINES BELOW STOP WITH AN ERROR IF THEY ARE EVER CALLED.          **
!     **                                                                      **
!     **  RUN-TIME SWITCH: ENVIRONMENT VARIABLE VESPAW_GPU                    **
!     **    AUTO  (DEFAULT) GPU KERNELS ABOVE THEIR SIZE THRESHOLDS           **
!     **    ON    SAME AS AUTO                                                **
!     **    OFF   CPU CODE PATHS ONLY, EVEN IN THE GPU BUILD                  **
!     **    FORCE ALL THRESHOLDS ZERO (TESTING)                               **
!     **                                                                      **
!     **  THRESHOLDS (ENVIRONMENT, OPTIONAL):                                 **
!     **    VESPAW_GPU_FFT_MIN   MINIMUM NR1*NR2*NR3*NFFT OF A PLANE-WAVE FFT **
!     **    VESPAW_GPU_GEMM_MIN  MINIMUM ARITHMETIC INTENSITY                 **
!     **                         M*N*K/(M*K+K*N+M*N) OF A MATRIX PRODUCT      **
!     **    VESPAW_GPU_EIG_MIN   MINIMUM DIMENSION OF AN EIGENVALUE PROBLEM   **
!     **                                                                      **
!     **  STAGE 1: EACH CALL COPIES ITS OPERANDS TO THE DEVICE AND THE RESULT **
!     **  BACK. THE NUMERICS ARE THOSE OF CUFFT/CUBLAS/CUSOLVER: SAME         **
!     **  MATHEMATICAL OPERATION AS THE CPU LIBRARY, DIFFERENT ROUNDING.      **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
USE CUBLAS_V2
USE CUSOLVERDN
#ENDIF
IMPLICIT NONE
LOGICAL(4)    :: TINI=.FALSE.
LOGICAL(4)    :: TON=.FALSE.     ! GPU CODE PATHS ACTIVE
LOGICAL(4)    :: TFORCE=.FALSE.  ! IGNORE SIZE THRESHOLDS
LOGICAL(4)    :: TDISTGRID=.FALSE. ! THE K-GROUP OF THIS TASK SPLITS THE GRID
CHARACTER(8)  :: MODE='OFF'
INTEGER(4)    :: NDEV=0          ! #(DEVICES VISIBLE TO THIS TASK)
INTEGER(4)    :: IDEV=-1         ! DEVICE USED BY THIS TASK (0-BASED)
INTEGER(4)    :: LOCALRANK=0
CHARACTER(128):: DEVNAME=' '
!== THRESHOLDS (AUTO MODE) =====================================================
INTEGER(8)    :: FFTMIN=65536_8  ! NR*NFFT
REAL(8)       :: GEMMMIN=256.D0  ! ARITHMETIC INTENSITY (SI64 SWEEP: 64 TOO LOW)
INTEGER(4)    :: EIGMIN=200      ! MATRIX DIMENSION (SI64: ZHEGVD N=288 12X FASTER)
!== STATISTICS =================================================================
INTEGER(4),PARAMETER :: NKIND=7
CHARACTER(8),PARAMETER :: KINDNAME(NKIND)=(/'FFT     ','GEMM    ','HERK    ','EIG     ' &
                                          ,'VPSI    ','PMIX    ','DRES    '/)
INTEGER(8)    :: PMIXMIN=4194304_8 ! NDIM*NPRO*NK*NIC OF A PROJECTION MIX
INTEGER(8)    :: DRESMIN=262144_8  ! NG*NB OF A DAVIDSON BLOCK KEPT ON THE DEVICE
INTEGER(8)    :: NGPUCALL(NKIND)=0
INTEGER(8)    :: NCPUCALL(NKIND)=0
INTEGER(8)    :: NPWFFT=0          ! #(GPU$PWFFT CALLS), SEE GPU$NPWFFT
#IF DEFINED(CPPVAR_GPU)
!== LIBRARY HANDLES ============================================================
LOGICAL(4)    :: THANDLES=.FALSE.
TYPE(CUBLASHANDLE)     :: HBLAS
TYPE(CUSOLVERDNHANDLE) :: HSOLV
!== COMPLEX ALPHA/BETA PASSED TO CUBLAS. CUBLASLT READS COMPLEX(8) HOST
!== SCALARS WITH 16-BYTE ALIGNED LOADS. A CALLER'S LITERAL (1.D0,0.D0) MAY SIT
!== AT AN 8-BYTE BOUNDARY (SEGFAULT INSIDE CUBLASLT). AN ALLOCATED ARRAY IS
!== 16-BYTE ALIGNED (CHECKED IN GPU_HANDLES).
COMPLEX(8),ALLOCATABLE :: ZAB(:)
!== CUFFT PLAN CACHE ===========================================================
INTEGER(4),PARAMETER :: NPLANX=32
INTEGER(4)    :: NPLAN=0
INTEGER(4)    :: PLANKEY(4,NPLANX)=0   ! NR1,NR2,NR3,NBATCH
INTEGER(4)    :: PLANID(NPLANX)=0
INTEGER(8)    :: PLANUSE(NPLANX)=0
!== 1D AND 2D PLANS OF THE DISTRIBUTED FFT (GPU$DFFT1/2), SAME LRU SCHEME ======
INTEGER(4)    :: NPLANR=0
INTEGER(4)    :: PLANRKEY(4,NPLANX)=0  ! RANK,N1,N2,NBATCH
INTEGER(4)    :: PLANRID(NPLANX)=0
INTEGER(8)    :: PLANRUSE(NPLANX)=0
INTEGER(8)    :: PLANCLOCK=0
INTEGER(8),PARAMETER :: FFTBYTESX=536870912_8 ! 512 MIB OF DEVICE DATA PER BATCH
#ENDIF
END MODULE GPU_MODULE
!
!     ..........................................................................
      SUBROUTINE GPU$INIT()
!     **************************************************************************
!     **  SELECT AND INITIALIZE THE DEVICE OF THIS TASK. CALLED ONCE, RIGHT   **
!     **  AFTER MPE$INIT. NO-OP WITHOUT CPPVAR_GPU.                           **
!     **************************************************************************
      USE GPU_MODULE
#IF DEFINED(CPPVAR_GPU)
      USE OPENACC
#ENDIF
      IMPLICIT NONE
      CHARACTER(32) :: STRING
      INTEGER(4)    :: LENG,ISTAT,I
!     **************************************************************************
      IF(TINI) RETURN
      TINI=.TRUE.
#IF DEFINED(CPPVAR_GPU)
!
!     == RUN-TIME MODE =========================================================
      MODE='AUTO'
      CALL GET_ENVIRONMENT_VARIABLE('VESPAW_GPU',STRING,LENG,ISTAT)
      IF(ISTAT.EQ.0.AND.LENG.GT.0) THEN
        DO I=1,LENG
          IF(STRING(I:I).GE.'a'.AND.STRING(I:I).LE.'z') &
     &       STRING(I:I)=ACHAR(IACHAR(STRING(I:I))-32)
        ENDDO
        SELECT CASE(TRIM(STRING))
          CASE('AUTO','ON','OFF','FORCE')
            MODE=TRIM(STRING)
          CASE DEFAULT
            CALL ERROR$MSG('VESPAW_GPU MUST BE AUTO, ON, OFF OR FORCE')
            CALL ERROR$CHVAL('VESPAW_GPU',TRIM(STRING))
            CALL ERROR$STOP('GPU$INIT')
        END SELECT
      END IF
      IF(MODE.EQ.'OFF') RETURN
!
!     == THRESHOLDS ============================================================
      CALL GET_ENVIRONMENT_VARIABLE('VESPAW_GPU_FFT_MIN',STRING,LENG,ISTAT)
      IF(ISTAT.EQ.0.AND.LENG.GT.0) READ(STRING(1:LENG),*)FFTMIN
      CALL GET_ENVIRONMENT_VARIABLE('VESPAW_GPU_GEMM_MIN',STRING,LENG,ISTAT)
      IF(ISTAT.EQ.0.AND.LENG.GT.0) READ(STRING(1:LENG),*)GEMMMIN
      CALL GET_ENVIRONMENT_VARIABLE('VESPAW_GPU_EIG_MIN',STRING,LENG,ISTAT)
      IF(ISTAT.EQ.0.AND.LENG.GT.0) READ(STRING(1:LENG),*)EIGMIN
      CALL GET_ENVIRONMENT_VARIABLE('VESPAW_GPU_DRES_MIN',STRING,LENG,ISTAT)
      IF(ISTAT.EQ.0.AND.LENG.GT.0) READ(STRING(1:LENG),*)DRESMIN
!
!     == LOCAL RANK ON THIS NODE (OPEN MPI, SLURM, PMI) ========================
      LOCALRANK=0
      CALL GET_ENVIRONMENT_VARIABLE('OMPI_COMM_WORLD_LOCAL_RANK',STRING,LENG,ISTAT)
      IF(ISTAT.NE.0.OR.LENG.EQ.0) &
     &  CALL GET_ENVIRONMENT_VARIABLE('SLURM_LOCALID',STRING,LENG,ISTAT)
      IF(ISTAT.NE.0.OR.LENG.EQ.0) &
     &  CALL GET_ENVIRONMENT_VARIABLE('PMI_LOCAL_RANK',STRING,LENG,ISTAT)
      IF(ISTAT.EQ.0.AND.LENG.GT.0) READ(STRING(1:LENG),*)LOCALRANK
!
!     == BIND ONE DEVICE PER TASK ==============================================
      NDEV=ACC_GET_NUM_DEVICES(ACC_DEVICE_NVIDIA)
      IF(NDEV.LT.1) THEN
        CALL ERROR$MSG('GPU BUILD BUT NO NVIDIA DEVICE VISIBLE')
        CALL ERROR$MSG('SET VESPAW_GPU=OFF TO RUN ON THE CPU')
        CALL ERROR$STOP('GPU$INIT')
      END IF
      IDEV=MOD(LOCALRANK,NDEV)
      CALL ACC_SET_DEVICE_NUM(IDEV,ACC_DEVICE_NVIDIA)
      CALL ACC_INIT(ACC_DEVICE_NVIDIA)
      CALL ACC_GET_PROPERTY_STRING(IDEV,ACC_DEVICE_NVIDIA,ACC_PROPERTY_NAME &
     &                            ,DEVNAME)
      TON=.TRUE.
      TFORCE=(MODE.EQ.'FORCE')
#ENDIF
      RETURN
      END SUBROUTINE GPU$INIT
!
!     ..........................................................................
      LOGICAL(4) FUNCTION GPU$ON()
!     **************************************************************************
!     **  .TRUE. IF GPU CODE PATHS ARE ACTIVE IN THIS RUN                     **
!     **************************************************************************
      USE GPU_MODULE, ONLY : TON
      IMPLICIT NONE
!     **************************************************************************
      GPU$ON=TON
      RETURN
      END FUNCTION GPU$ON
!
!     ..........................................................................
      INTEGER(8) FUNCTION GPU$NPWFFT()
!     **************************************************************************
!     **  NUMBER OF GPU$PWFFT CALLS SO FAR. A CALLER THAT HOLDS F(R) ON THE   **
!     **  DEVICE COMPARES IT BEFORE AND AFTER PLANEWAVE$FFT: UNCHANGED MEANS   **
!     **  THE TRANSFORM RAN ON THE HOST, AND THE DEVICE COPY IS STALE.         **
!     **************************************************************************
      USE GPU_MODULE, ONLY : NPWFFT
      IMPLICIT NONE
!     **************************************************************************
      GPU$NPWFFT=NPWFFT
      RETURN
      END FUNCTION GPU$NPWFFT
!
!     ..........................................................................
      LOGICAL(4) FUNCTION GPU$USE(ID,N1,N2,N3)
!     **************************************************************************
!     **  DECIDES WHETHER ONE LIBRARY CALL GOES TO THE DEVICE                 **
!     **    ID='FFT'   N1=NR1*NR2*NR3, N2=NFFT                                **
!     **    ID='GEMM'  N1=M, N2=N, N3=K OF C(M,N)=A(M,K)*B(K,N)               **
!     **    ID='GEMMA' AS GEMM, BUT A IS ALREADY ON THE DEVICE (GPU$KEEPC8)   **
!     **    ID='GEMMB' AS GEMM, BUT B IS ALREADY ON THE DEVICE                **
!     **    ID='HERK'  N1=N, N3=K OF C(N,N)=A^H(N,K)*A(K,N)  (N2 IGNORED)     **
!     **    ID='EIG'   N1=MATRIX DIMENSION                                    **
!     **    ID='VPSI'  N1=NR1*NR2*NR3, N2=#(BANDS)  (SAME THRESHOLD AS FFT)    **
!     **    ID='PMIX'  N1=NDIM*NPRO, N2=NK, N3=NIC OF GPU$PROJMIX             **
!     **  ALWAYS .FALSE. IN CPU BUILDS, WITH VESPAW_GPU=OFF AND INSIDE AN     **
!     **  OPENMP PARALLEL REGION (ONE HOST THREAD DRIVES THE DEVICE).         **
!     **************************************************************************
      USE GPU_MODULE
#IF DEFINED(CPPVAR_GPU)
      USE OMP_LIB, ONLY : OMP_IN_PARALLEL
#ENDIF
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: ID
      INTEGER(4)  ,INTENT(IN) :: N1,N2,N3
      REAL(8)                 :: M,N,K,SVAR
      INTEGER(4)              :: IKIND
!     **************************************************************************
      GPU$USE=.FALSE.
#IF DEFINED(CPPVAR_GPU)
      IF(.NOT.TON) RETURN
      IF(OMP_IN_PARALLEL()) RETURN
      SELECT CASE(ID)
        CASE('FFT')
          IKIND=1
          IF(N1.LE.0.OR.N2.LE.0) RETURN
          GPU$USE=TFORCE.OR.(INT(N1,8)*INT(N2,8).GE.FFTMIN)
        CASE('GEMM')
          IKIND=2
          IF(N1.LE.0.OR.N2.LE.0.OR.N3.LE.0) RETURN
          M=REAL(N1,8)
          N=REAL(N2,8)
          K=REAL(N3,8)
          SVAR=M*N*K/(M*K+K*N+M*N)
          GPU$USE=TFORCE.OR.(SVAR.GE.GEMMMIN)
        CASE('GEMMA','GEMMB')
!         == A (GEMMA) OR B (GEMMB) IS ALREADY ON THE DEVICE: ITS TRANSFER  ==
!         == DOES NOT COUNT                                                 ==
          IKIND=2
          IF(N1.LE.0.OR.N2.LE.0.OR.N3.LE.0) RETURN
          M=REAL(N1,8)
          N=REAL(N2,8)
          K=REAL(N3,8)
          IF(ID.EQ.'GEMMA') THEN
            SVAR=M*N*K/(K*N+M*N)
          ELSE
            SVAR=M*N*K/(M*K+M*N)
          END IF
          GPU$USE=TFORCE.OR.(SVAR.GE.GEMMMIN)
        CASE('HERK')
          IKIND=3
          IF(N1.LE.0.OR.N3.LE.0) RETURN
          N=REAL(N1,8)
          K=REAL(N3,8)
          SVAR=N*N*K/(N*K+N*N)
          GPU$USE=TFORCE.OR.(SVAR.GE.GEMMMIN)
        CASE('EIG')
          IKIND=4
          IF(N1.LE.1) RETURN
          GPU$USE=TFORCE.OR.(N1.GE.EIGMIN)
        CASE('PMIX')
          IKIND=6
          IF(N1.LE.0.OR.N2.LE.0.OR.N3.LE.0) RETURN
          GPU$USE=TFORCE.OR.(INT(N1,8)*INT(N2,8)*INT(N3,8).GE.PMIXMIN)
        CASE('VPSI')
          IKIND=5
          IF(N1.LE.0.OR.N2.LE.0) RETURN
          GPU$USE=TFORCE.OR.(INT(N1,8)*INT(N2,8).GE.FFTMIN)
        CASE('DRES')
!         == N1*N2 = NG*NB OF THE DAVIDSON BLOCK (DAVIDSON_BLOCK_SWEEP)      ==
!         == THE DEVICE-RESIDENT PATHS ASSUME THAT THIS TASK HOLDS ALL G    ==
!         == VECTORS AND THE WHOLE GRID OF ITS K-POINTS (GPU$SETDISTGRID)    ==
          IKIND=7
          IF(N1.LE.0.OR.N2.LE.0) RETURN
          IF(TDISTGRID) RETURN
          GPU$USE=TFORCE.OR.(INT(N1,8)*INT(N2,8).GE.DRESMIN)
        CASE DEFAULT
          CALL ERROR$MSG('UNKNOWN ID')
          CALL ERROR$CHVAL('ID',ID)
          CALL ERROR$STOP('GPU$USE')
      END SELECT
      IF(GPU$USE) THEN
        NGPUCALL(IKIND)=NGPUCALL(IKIND)+1
      ELSE
        NCPUCALL(IKIND)=NCPUCALL(IKIND)+1
      END IF
#ENDIF
      RETURN
      END FUNCTION GPU$USE
!
!     ..........................................................................
      SUBROUTINE GPU$REPORT(NFIL)
!     **************************************************************************
!     **  ONE BLOCK IN THE PROTOCOL. WRITES NOTHING WITHOUT CPPVAR_GPU, SO     **
!     **  THE OUTPUT OF CPU BUILDS IS UNCHANGED.                              **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      INTEGER(4),INTENT(IN) :: NFIL
      INTEGER(4)            :: I
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      WRITE(NFIL,FMT='(80("="))')
      WRITE(NFIL,FMT='("GPU BUILD (NVFORTRAN, OPENACC)")')
      WRITE(NFIL,FMT='("  VESPAW_GPU MODE ",T30,A)')TRIM(MODE)
      IF(TON) THEN
        WRITE(NFIL,FMT='("  DEVICE OF TASK 1",T30,I3," OF ",I3,": ",A)') &
     &        IDEV,NDEV,TRIM(DEVNAME)
        IF(.NOT.TFORCE) THEN
          WRITE(NFIL,FMT='("  THRESHOLD FFT  NR*NFFT",T30,I12)')FFTMIN
          WRITE(NFIL,FMT='("  THRESHOLD GEMM INTENSITY",T30,F12.1)')GEMMMIN
          WRITE(NFIL,FMT='("  THRESHOLD EIG  DIMENSION",T30,I12)')EIGMIN
          WRITE(NFIL,FMT='("  THRESHOLD DRES NG*NB",T30,I12)')DRESMIN
        END IF
        WRITE(NFIL,FMT='("  CALLS (TASK 1)",T30,"       ON GPU       ON CPU")')
        DO I=1,NKIND
          WRITE(NFIL,FMT='("    ",A,T30,2I13)')KINDNAME(I),NGPUCALL(I),NCPUCALL(I)
        ENDDO
      ELSE
        WRITE(NFIL,FMT='("  GPU CODE PATHS ",T30,"OFF")')
      END IF
#ENDIF
      RETURN
      END SUBROUTINE GPU$REPORT
!
!     ..........................................................................
      SUBROUTINE GPU_HANDLES()
!     **************************************************************************
!     **  CREATE THE CUBLAS AND CUSOLVER HANDLES ON FIRST USE AND PUT THEM ON **
!     **  THE CUDA STREAM OF THE SYNCHRONOUS OPENACC QUEUE, SO THAT LIBRARY   **
!     **  CALLS AND OPENACC DATA MOVEMENT ARE ORDERED.                        **
!     **************************************************************************
      USE GPU_MODULE
#IF DEFINED(CPPVAR_GPU)
      USE OPENACC
#ENDIF
      IMPLICIT NONE
      INTEGER(4) :: ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      IF(THANDLES) RETURN
      ISTAT=CUBLASCREATE(HBLAS)
      IF(ISTAT.NE.CUBLAS_STATUS_SUCCESS) THEN
        CALL ERROR$MSG('CUBLASCREATE FAILED')
        CALL ERROR$I4VAL('STATUS',ISTAT)
        CALL ERROR$STOP('GPU_HANDLES')
      END IF
      ISTAT=CUBLASSETSTREAM(HBLAS,ACC_GET_CUDA_STREAM(ACC_ASYNC_SYNC))
      ISTAT=CUSOLVERDNCREATE(HSOLV)
      IF(ISTAT.NE.CUSOLVER_STATUS_SUCCESS) THEN
        CALL ERROR$MSG('CUSOLVERDNCREATE FAILED')
        CALL ERROR$I4VAL('STATUS',ISTAT)
        CALL ERROR$STOP('GPU_HANDLES')
      END IF
      ISTAT=CUSOLVERDNSETSTREAM(HSOLV,ACC_GET_CUDA_STREAM(ACC_ASYNC_SYNC))
      ALLOCATE(ZAB(2))
      IF(MOD(LOC(ZAB(1)),16_8).NE.0) THEN
        CALL ERROR$MSG('COMPLEX SCALAR BUFFER NOT 16-BYTE ALIGNED')
        CALL ERROR$STOP('GPU_HANDLES')
      END IF
      THANDLES=.TRUE.
#ELSE
      CALL ERROR$MSG('GPU LIBRARY CALLED IN A CPU BUILD')
      CALL ERROR$STOP('GPU_HANDLES')
#ENDIF
      RETURN
      END SUBROUTINE GPU_HANDLES
!
!     ..........................................................................
      SUBROUTINE GPU_CHECK(ISTAT,ID,WHERE)
!     **************************************************************************
!     **  STOP ON A NONZERO CUDA-LIBRARY STATUS                               **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4)  ,INTENT(IN) :: ISTAT
      CHARACTER(*),INTENT(IN) :: ID
      CHARACTER(*),INTENT(IN) :: WHERE
!     **************************************************************************
      IF(ISTAT.EQ.0) RETURN
      CALL ERROR$MSG('CUDA LIBRARY CALL FAILED')
      CALL ERROR$CHVAL('CALL',ID)
      CALL ERROR$I4VAL('STATUS',ISTAT)
      CALL ERROR$STOP(WHERE)
      END SUBROUTINE GPU_CHECK
!
!     ..........................................................................
      SUBROUTINE GPU$ZGEMM(TA,TB,M,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
!     **************************************************************************
!     **  C = ALPHA*OP(A)*OP(B) + BETA*C ON THE DEVICE (CUBLAS ZGEMM)         **
!     **  SAME ARGUMENTS AS BLAS ZGEMM                                        **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: TA,TB
      INTEGER(4)  ,INTENT(IN)    :: M,N,K,LDA,LDB,LDC
      COMPLEX(8)  ,INTENT(IN)    :: ALPHA,BETA
      COMPLEX(8)  ,INTENT(IN)    :: A(LDA,*)
      COMPLEX(8)  ,INTENT(IN)    :: B(LDB,*)
      COMPLEX(8)  ,INTENT(INOUT) :: C(LDC,*)
      INTEGER(4)                 :: KA,KB,OPA,OPB,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      ZAB(1)=ALPHA
      ZAB(2)=BETA
      CALL GPU_OP(TA,M,K,OPA,KA)
      CALL GPU_OP(TB,K,N,OPB,KB)
      IF(BETA.EQ.(0.D0,0.D0)) THEN
!$acc data copyin(A(1:LDA,1:KA),B(1:LDB,1:KB)) copyout(C(1:LDC,1:N))
!$acc host_data use_device(A,B,C)
        ISTAT=CUBLASZGEMM_V2(HBLAS,OPA,OPB,M,N,K,ZAB(1),A,LDA,B,LDB,ZAB(2),C,LDC)
!$acc end host_data
!$acc end data
      ELSE
!$acc data copyin(A(1:LDA,1:KA),B(1:LDB,1:KB)) copy(C(1:LDC,1:N))
!$acc host_data use_device(A,B,C)
        ISTAT=CUBLASZGEMM_V2(HBLAS,OPA,OPB,M,N,K,ZAB(1),A,LDA,B,LDB,ZAB(2),C,LDC)
!$acc end host_data
!$acc end data
      END IF
      CALL GPU_CHECK(ISTAT,'CUBLASZGEMM','GPU$ZGEMM')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ZGEMM
!
!     ..........................................................................
      SUBROUTINE GPU$DGEMM(TA,TB,M,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
!     **************************************************************************
!     **  C = ALPHA*OP(A)*OP(B) + BETA*C ON THE DEVICE (CUBLAS DGEMM)         **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: TA,TB
      INTEGER(4)  ,INTENT(IN)    :: M,N,K,LDA,LDB,LDC
      REAL(8)     ,INTENT(IN)    :: ALPHA,BETA
      REAL(8)     ,INTENT(IN)    :: A(LDA,*)
      REAL(8)     ,INTENT(IN)    :: B(LDB,*)
      REAL(8)     ,INTENT(INOUT) :: C(LDC,*)
      INTEGER(4)                 :: KA,KB,OPA,OPB,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      CALL GPU_OP(TA,M,K,OPA,KA)
      CALL GPU_OP(TB,K,N,OPB,KB)
      IF(BETA.EQ.0.D0) THEN
!$acc data copyin(A(1:LDA,1:KA),B(1:LDB,1:KB)) copyout(C(1:LDC,1:N))
!$acc host_data use_device(A,B,C)
        ISTAT=CUBLASDGEMM_V2(HBLAS,OPA,OPB,M,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
!$acc end host_data
!$acc end data
      ELSE
!$acc data copyin(A(1:LDA,1:KA),B(1:LDB,1:KB)) copy(C(1:LDC,1:N))
!$acc host_data use_device(A,B,C)
        ISTAT=CUBLASDGEMM_V2(HBLAS,OPA,OPB,M,N,K,ALPHA,A,LDA,B,LDB,BETA,C,LDC)
!$acc end host_data
!$acc end data
      END IF
      CALL GPU_CHECK(ISTAT,'CUBLASDGEMM','GPU$DGEMM')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$DGEMM
!
!     ..........................................................................
      SUBROUTINE GPU_OP(T,NROW,NCOL,OP,NCOLSTORED)
!     **************************************************************************
!     **  TRANSLATE A BLAS TRANSPOSE FLAG. OP(X) HAS NROW ROWS AND NCOL       **
!     **  COLUMNS. NCOLSTORED IS THE NUMBER OF COLUMNS OF X AS STORED.        **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE CUBLAS_V2
#ENDIF
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)  :: T
      INTEGER(4)  ,INTENT(IN)  :: NROW,NCOL
      INTEGER(4)  ,INTENT(OUT) :: OP
      INTEGER(4)  ,INTENT(OUT) :: NCOLSTORED
!     **************************************************************************
      OP=0
#IF DEFINED(CPPVAR_GPU)
      SELECT CASE(T)
        CASE('N','n')
          OP=CUBLAS_OP_N
          NCOLSTORED=NCOL
        CASE('T','t')
          OP=CUBLAS_OP_T
          NCOLSTORED=NROW
        CASE('C','c')
          OP=CUBLAS_OP_C
          NCOLSTORED=NROW
        CASE DEFAULT
          CALL ERROR$MSG('TRANSPOSE FLAG MUST BE N, T OR C')
          CALL ERROR$CHVAL('T',T)
          CALL ERROR$STOP('GPU_OP')
      END SELECT
#ELSE
      NCOLSTORED=NCOL
#ENDIF
      RETURN
      END SUBROUTINE GPU_OP
!
!     ..........................................................................
      SUBROUTINE GPU$ZHERK(UPLO,TRANS,N,K,ALPHA,A,LDA,BETA,C,LDC)
!     **************************************************************************
!     **  C = ALPHA*OP(A)*OP(A)^H + BETA*C, ONE TRIANGLE (CUBLAS ZHERK)       **
!     **  SAME ARGUMENTS AS BLAS ZHERK. ONLY THE TRIANGLE UPLO OF C IS SET.   **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: UPLO,TRANS
      INTEGER(4)  ,INTENT(IN)    :: N,K,LDA,LDC
      REAL(8)     ,INTENT(IN)    :: ALPHA,BETA
      COMPLEX(8)  ,INTENT(IN)    :: A(LDA,*)
      COMPLEX(8)  ,INTENT(INOUT) :: C(LDC,*)
      INTEGER(4)                 :: KA,OP,FILL,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      CALL GPU_OP(TRANS,N,K,OP,KA)
      CALL GPU_FILL(UPLO,FILL)
!     == COPY C BOTH WAYS: THE OTHER TRIANGLE MUST COME BACK UNCHANGED =========
!$acc data copyin(A(1:LDA,1:KA)) copy(C(1:LDC,1:N))
!$acc host_data use_device(A,C)
      ISTAT=CUBLASZHERK_V2(HBLAS,FILL,OP,N,K,ALPHA,A,LDA,BETA,C,LDC)
!$acc end host_data
!$acc end data
      CALL GPU_CHECK(ISTAT,'CUBLASZHERK','GPU$ZHERK')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ZHERK
!
!     ..........................................................................
      SUBROUTINE GPU$DSYRK(UPLO,TRANS,N,K,ALPHA,A,LDA,BETA,C,LDC)
!     **************************************************************************
!     **  C = ALPHA*OP(A)*OP(A)^T + BETA*C, ONE TRIANGLE (CUBLAS DSYRK)       **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: UPLO,TRANS
      INTEGER(4)  ,INTENT(IN)    :: N,K,LDA,LDC
      REAL(8)     ,INTENT(IN)    :: ALPHA,BETA
      REAL(8)     ,INTENT(IN)    :: A(LDA,*)
      REAL(8)     ,INTENT(INOUT) :: C(LDC,*)
      INTEGER(4)                 :: KA,OP,FILL,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      CALL GPU_OP(TRANS,N,K,OP,KA)
      CALL GPU_FILL(UPLO,FILL)
!$acc data copyin(A(1:LDA,1:KA)) copy(C(1:LDC,1:N))
!$acc host_data use_device(A,C)
      ISTAT=CUBLASDSYRK_V2(HBLAS,FILL,OP,N,K,ALPHA,A,LDA,BETA,C,LDC)
!$acc end host_data
!$acc end data
      CALL GPU_CHECK(ISTAT,'CUBLASDSYRK','GPU$DSYRK')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$DSYRK
!
!     ..........................................................................
      SUBROUTINE GPU_FILL(UPLO,FILL)
!     **************************************************************************
!     **  TRANSLATE A BLAS/LAPACK UPLO FLAG                                   **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE CUBLAS_V2
#ENDIF
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)  :: UPLO
      INTEGER(4)  ,INTENT(OUT) :: FILL
!     **************************************************************************
      FILL=0
#IF DEFINED(CPPVAR_GPU)
      SELECT CASE(UPLO)
        CASE('U','u')
          FILL=CUBLAS_FILL_MODE_UPPER
        CASE('L','l')
          FILL=CUBLAS_FILL_MODE_LOWER
        CASE DEFAULT
          CALL ERROR$MSG('UPLO MUST BE U OR L')
          CALL ERROR$CHVAL('UPLO',UPLO)
          CALL ERROR$STOP('GPU_FILL')
      END SELECT
#ENDIF
      RETURN
      END SUBROUTINE GPU_FILL
!
!     ..........................................................................
      SUBROUTINE GPU$ZHEEVD(UPLO,N,A,W)
!     **************************************************************************
!     **  ALL EIGENVALUES AND EIGENVECTORS OF A HERMITIAN MATRIX              **
!     **  (CUSOLVER ZHEEVD). ON ENTRY A HOLDS THE MATRIX (TRIANGLE UPLO IS    **
!     **  READ), ON EXIT THE ORTHONORMAL EIGENVECTORS. W ASCENDING.           **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: UPLO
      INTEGER(4)  ,INTENT(IN)    :: N
      COMPLEX(8)  ,INTENT(INOUT) :: A(N,N)
      REAL(8)     ,INTENT(OUT)   :: W(N)
      COMPLEX(8)  ,ALLOCATABLE   :: WORK(:)
      INTEGER(4)                 :: FILL,LWORK,INFO,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      CALL GPU_FILL(UPLO,FILL)
      INFO=0
!$acc data copy(A) copyout(W) copyin(INFO)
!$acc host_data use_device(A,W)
      ISTAT=CUSOLVERDNZHEEVD_BUFFERSIZE(HSOLV,CUSOLVER_EIG_MODE_VECTOR,FILL &
     &                                 ,N,A,N,W,LWORK)
!$acc end host_data
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNZHEEVD_BUFFERSIZE','GPU$ZHEEVD')
      ALLOCATE(WORK(MAX(1,LWORK)))
!$acc data create(WORK)
!$acc host_data use_device(A,W,WORK,INFO)
      ISTAT=CUSOLVERDNZHEEVD(HSOLV,CUSOLVER_EIG_MODE_VECTOR,FILL &
     &                      ,N,A,N,W,WORK,LWORK,INFO)
!$acc end host_data
!$acc end data
!$acc update self(INFO)
!$acc end data
      DEALLOCATE(WORK)
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNZHEEVD','GPU$ZHEEVD')
      CALL GPU_CHECK(INFO,'CUSOLVERDNZHEEVD:INFO','GPU$ZHEEVD')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ZHEEVD
!
!     ..........................................................................
      SUBROUTINE GPU$DSYEVD(UPLO,N,A,W)
!     **************************************************************************
!     **  ALL EIGENVALUES AND EIGENVECTORS OF A REAL SYMMETRIC MATRIX         **
!     **  (CUSOLVER DSYEVD). CONVENTIONS AS GPU$ZHEEVD.                       **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: UPLO
      INTEGER(4)  ,INTENT(IN)    :: N
      REAL(8)     ,INTENT(INOUT) :: A(N,N)
      REAL(8)     ,INTENT(OUT)   :: W(N)
      REAL(8)     ,ALLOCATABLE   :: WORK(:)
      INTEGER(4)                 :: FILL,LWORK,INFO,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      CALL GPU_FILL(UPLO,FILL)
      INFO=0
!$acc data copy(A) copyout(W) copyin(INFO)
!$acc host_data use_device(A,W)
      ISTAT=CUSOLVERDNDSYEVD_BUFFERSIZE(HSOLV,CUSOLVER_EIG_MODE_VECTOR,FILL &
     &                                 ,N,A,N,W,LWORK)
!$acc end host_data
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNDSYEVD_BUFFERSIZE','GPU$DSYEVD')
      ALLOCATE(WORK(MAX(1,LWORK)))
!$acc data create(WORK)
!$acc host_data use_device(A,W,WORK,INFO)
      ISTAT=CUSOLVERDNDSYEVD(HSOLV,CUSOLVER_EIG_MODE_VECTOR,FILL &
     &                      ,N,A,N,W,WORK,LWORK,INFO)
!$acc end host_data
!$acc end data
!$acc update self(INFO)
!$acc end data
      DEALLOCATE(WORK)
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNDSYEVD','GPU$DSYEVD')
      CALL GPU_CHECK(INFO,'CUSOLVERDNDSYEVD:INFO','GPU$DSYEVD')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$DSYEVD
!
!     ..........................................................................
      SUBROUTINE GPU$ZHEGVD(UPLO,N,A,B,W)
!     **************************************************************************
!     **  GENERALIZED HERMITIAN-DEFINITE EIGENVALUE PROBLEM A*X=W*B*X         **
!     **  (CUSOLVER ZHEGVD, ITYPE=1). ON EXIT A HOLDS THE B-ORTHONORMAL       **
!     **  EIGENVECTORS AND B ITS CHOLESKY FACTOR, AS IN LAPACK ZHEGV(D).      **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: UPLO
      INTEGER(4)  ,INTENT(IN)    :: N
      COMPLEX(8)  ,INTENT(INOUT) :: A(N,N)
      COMPLEX(8)  ,INTENT(INOUT) :: B(N,N)
      REAL(8)     ,INTENT(OUT)   :: W(N)
      COMPLEX(8)  ,ALLOCATABLE   :: WORK(:)
      INTEGER(4)                 :: FILL,LWORK,INFO,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      CALL GPU_FILL(UPLO,FILL)
      INFO=0
!$acc data copy(A,B) copyout(W) copyin(INFO)
!$acc host_data use_device(A,B,W)
      ISTAT=CUSOLVERDNZHEGVD_BUFFERSIZE(HSOLV,CUSOLVER_EIG_TYPE_1 &
     &              ,CUSOLVER_EIG_MODE_VECTOR,FILL,N,A,N,B,N,W,LWORK)
!$acc end host_data
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNZHEGVD_BUFFERSIZE','GPU$ZHEGVD')
      ALLOCATE(WORK(MAX(1,LWORK)))
!$acc data create(WORK)
!$acc host_data use_device(A,B,W,WORK,INFO)
      ISTAT=CUSOLVERDNZHEGVD(HSOLV,CUSOLVER_EIG_TYPE_1 &
     &              ,CUSOLVER_EIG_MODE_VECTOR,FILL,N,A,N,B,N,W,WORK,LWORK,INFO)
!$acc end host_data
!$acc end data
!$acc update self(INFO)
!$acc end data
      DEALLOCATE(WORK)
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNZHEGVD','GPU$ZHEGVD')
      CALL GPU_CHECK(INFO,'CUSOLVERDNZHEGVD:INFO','GPU$ZHEGVD')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ZHEGVD
!
!     ..........................................................................
      SUBROUTINE GPU$DSYGVD(UPLO,N,A,B,W)
!     **************************************************************************
!     **  GENERALIZED SYMMETRIC-DEFINITE EIGENVALUE PROBLEM A*X=W*B*X         **
!     **  (CUSOLVER DSYGVD, ITYPE=1). CONVENTIONS AS GPU$ZHEGVD.              **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      CHARACTER(1),INTENT(IN)    :: UPLO
      INTEGER(4)  ,INTENT(IN)    :: N
      REAL(8)     ,INTENT(INOUT) :: A(N,N)
      REAL(8)     ,INTENT(INOUT) :: B(N,N)
      REAL(8)     ,INTENT(OUT)   :: W(N)
      REAL(8)     ,ALLOCATABLE   :: WORK(:)
      INTEGER(4)                 :: FILL,LWORK,INFO,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      CALL GPU_HANDLES()
      CALL GPU_FILL(UPLO,FILL)
      INFO=0
!$acc data copy(A,B) copyout(W) copyin(INFO)
!$acc host_data use_device(A,B,W)
      ISTAT=CUSOLVERDNDSYGVD_BUFFERSIZE(HSOLV,CUSOLVER_EIG_TYPE_1 &
     &              ,CUSOLVER_EIG_MODE_VECTOR,FILL,N,A,N,B,N,W,LWORK)
!$acc end host_data
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNDSYGVD_BUFFERSIZE','GPU$DSYGVD')
      ALLOCATE(WORK(MAX(1,LWORK)))
!$acc data create(WORK)
!$acc host_data use_device(A,B,W,WORK,INFO)
      ISTAT=CUSOLVERDNDSYGVD(HSOLV,CUSOLVER_EIG_TYPE_1 &
     &              ,CUSOLVER_EIG_MODE_VECTOR,FILL,N,A,N,B,N,W,WORK,LWORK,INFO)
!$acc end host_data
!$acc end data
!$acc update self(INFO)
!$acc end data
      DEALLOCATE(WORK)
      CALL GPU_CHECK(ISTAT,'CUSOLVERDNDSYGVD','GPU$DSYGVD')
      CALL GPU_CHECK(INFO,'CUSOLVERDNDSYGVD:INFO','GPU$DSYGVD')
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$DSYGVD
!
!     ..........................................................................
      SUBROUTINE GPU_FFTPLAN(NR1,NR2,NR3,NB,PLAN)
!     **************************************************************************
!     **  BATCHED 3D Z2Z CUFFT PLAN FOR NB ARRAYS F(NR1,NR2,NR3) STORED ONE   **
!     **  AFTER THE OTHER. PLANS ARE CACHED (LEAST RECENTLY USED IS DROPPED). **
!     **************************************************************************
      USE GPU_MODULE
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
      USE OPENACC
#ENDIF
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: NR1,NR2,NR3,NB
      INTEGER(4),INTENT(OUT) :: PLAN
      INTEGER(4)             :: I,IOLD,ISTAT,NR
      INTEGER(4)             :: NARR(3)
!     **************************************************************************
      PLAN=0
#IF DEFINED(CPPVAR_GPU)
      PLANCLOCK=PLANCLOCK+1
      DO I=1,NPLAN
        IF(PLANKEY(1,I).EQ.NR1.AND.PLANKEY(2,I).EQ.NR2.AND. &
     &     PLANKEY(3,I).EQ.NR3.AND.PLANKEY(4,I).EQ.NB) THEN
          PLAN=PLANID(I)
          PLANUSE(I)=PLANCLOCK
          RETURN
        END IF
      ENDDO
      IF(NPLAN.LT.NPLANX) THEN
        NPLAN=NPLAN+1
        I=NPLAN
      ELSE
        IOLD=1
        DO I=2,NPLAN
          IF(PLANUSE(I).LT.PLANUSE(IOLD)) IOLD=I
        ENDDO
        I=IOLD
        ISTAT=CUFFTDESTROY(PLANID(I))
      END IF
!     == C ORDER: SLOWEST INDEX FIRST =========================================
      NARR=(/NR3,NR2,NR1/)
      NR=NR1*NR2*NR3
      ISTAT=CUFFTPLANMANY(PLANID(I),3,NARR,NARR,1,NR,NARR,1,NR,CUFFT_Z2Z,NB)
      CALL GPU_CHECK(ISTAT,'CUFFTPLANMANY','GPU_FFTPLAN')
      ISTAT=CUFFTSETSTREAM(PLANID(I),ACC_GET_CUDA_STREAM(ACC_ASYNC_SYNC))
      CALL GPU_CHECK(ISTAT,'CUFFTSETSTREAM','GPU_FFTPLAN')
      PLANKEY(:,I)=(/NR1,NR2,NR3,NB/)
      PLANUSE(I)=PLANCLOCK
      PLAN=PLANID(I)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU_FFTPLAN
!
!     ..........................................................................
      SUBROUTINE GPU$PWFFT(ID,NR1,NR2,NR3,NGL,NFFT,NSTRIPEL,IGTOSTRIPE &
     &                    ,ISTRIPETOYZ,FOFG,FOFR)
!     **************************************************************************
!     **  PLANE-WAVE FFT OF ONE MPI TASK THAT HOLDS THE WHOLE GRID            **
!     **  (NTASKS=1 IN THE PLANEWAVE COMMUNICATOR)                            **
!     **    ID='GTOR': FOFR(R)=     SUM_G FOFG(G) EXP( I*G*R)                 **
!     **    ID='RTOG': FOFG(G)=1/NR SUM_R FOFR(R) EXP(-I*G*R)                 **
!     **                                                                      **
!     **  THE CPU ROUTINES (PLANEWAVE_FFTGTOR/RTOG(_MU)) DO THE SAME 3D       **
!     **  TRANSFORM AS THREE PASSES OF 1D FFTS THAT SKIP ZERO STRIPES. HERE   **
!     **  THE SPHERE IS SCATTERED INTO THE FULL BOX AND CUFFT DOES ONE        **
!     **  BATCHED 3D TRANSFORM. G VECTOR IG SITS AT BOX POSITION              **
!     **    IR1 + NR1*(I23-1),  IR1 = POSITION ALONG ITS STRIPE,              **
!     **    I23 = ISTRIPETOYZ(STRIPE) = IR2+NR2*(IR3-1),                      **
!     **  AND THE BOX IS STORED AS F(NR1,NR2,NR3), AS FOFR IS.                **
!     **************************************************************************
      USE GPU_MODULE
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
#ENDIF
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN)    :: ID
      INTEGER(4)  ,INTENT(IN)    :: NR1,NR2,NR3
      INTEGER(4)  ,INTENT(IN)    :: NGL
      INTEGER(4)  ,INTENT(IN)    :: NFFT
      INTEGER(4)  ,INTENT(IN)    :: NSTRIPEL
      INTEGER(4)  ,INTENT(IN)    :: IGTOSTRIPE(NGL)
      INTEGER(4)  ,INTENT(IN)    :: ISTRIPETOYZ(NSTRIPEL)
      COMPLEX(8)  ,INTENT(INOUT) :: FOFG(NGL,NFFT)
      COMPLEX(8)  ,INTENT(INOUT) :: FOFR(NR1*NR2*NR3,NFFT)
      INTEGER(4)  ,ALLOCATABLE   :: MAP(:)
      INTEGER(4)                 :: NR,NBMAX,NB,I0,I1,IG,ISTRIPE
      INTEGER(4)                 :: PLAN
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      NPWFFT=NPWFFT+1
      NR=NR1*NR2*NR3
!
!     == MAP G VECTOR -> BOX POSITION ==========================================
      ALLOCATE(MAP(NGL))
      DO IG=1,NGL
        ISTRIPE=(IGTOSTRIPE(IG)-1)/NR1+1
        MAP(IG)=IGTOSTRIPE(IG)-NR1*(ISTRIPE-1)+NR1*(ISTRIPETOYZ(ISTRIPE)-1)
      ENDDO
!
!     == LARGEST BATCH THAT FITS THE DEVICE BUDGET, ROUNDED DOWN TO A POWER  ==
!     == OF TWO. CHUNKS ARE POWERS OF TWO, SO AT MOST ~LOG2(NBMAX) PLANS PER ==
!     == GRID EXIST HOWEVER NFFT VARIES FROM CALL TO CALL.                   ==
      NBMAX=INT(MAX(1_8,FFTBYTESX/(16_8*INT(NR,8))))
      NB=1
      DO WHILE(2*NB.LE.NBMAX)
        NB=2*NB
      ENDDO
      NBMAX=NB
!
!$acc data copyin(MAP)
      I0=1
      DO WHILE(I0.LE.NFFT)
        NB=NBMAX
        DO WHILE(NB.GT.NFFT-I0+1)
          NB=NB/2
        ENDDO
        I1=I0+NB-1
        CALL GPU_FFTPLAN(NR1,NR2,NR3,NB,PLAN)
!       == ONE CHUNK AS WHOLE DUMMY ARRAYS: AN OPENACC DATA CLAUSE THEN     ==
!       == COVERS THE ARRAY IT NAMES (A SECTION WOULD BE "PARTIALLY PRESENT") ==
        CALL GPU_PWFFTCHUNK(ID,NR,NGL,NB,PLAN,MAP,FOFG(1,I0),FOFR(1,I0))
        I0=I1+1
      ENDDO
!$acc end data
      DEALLOCATE(MAP)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$PWFFT
!
!     ..........................................................................
      SUBROUTINE GPU_PWFFTCHUNK(ID,NR,NGL,NB,PLAN,MAP,FOFG,FOFR)
!     **************************************************************************
!     **  ONE BATCH OF GPU$PWFFT. MAP IS ALREADY ON THE DEVICE.               **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
#ENDIF
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN)    :: ID
      INTEGER(4)  ,INTENT(IN)    :: NR,NGL,NB,PLAN
      INTEGER(4)  ,INTENT(IN)    :: MAP(NGL)
      COMPLEX(8)  ,INTENT(INOUT) :: FOFG(NGL,NB)
      COMPLEX(8)  ,INTENT(INOUT) :: FOFR(NR,NB)
      INTEGER(4)                 :: IG,IR,IB,ISTAT
      REAL(8)                    :: SCALE
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      IF(ID.EQ.'GTOR') THEN
!$acc data copyin(FOFG) copyout(FOFR)
!$acc parallel loop collapse(2) present(FOFR)
        DO IB=1,NB
          DO IR=1,NR
            FOFR(IR,IB)=(0.D0,0.D0)
          ENDDO
        ENDDO
!$acc parallel loop collapse(2) present(FOFR,FOFG,MAP)
        DO IB=1,NB
          DO IG=1,NGL
            FOFR(MAP(IG),IB)=FOFG(IG,IB)
          ENDDO
        ENDDO
!$acc host_data use_device(FOFR)
        ISTAT=CUFFTEXECZ2Z(PLAN,FOFR,FOFR,CUFFT_INVERSE)
!$acc end host_data
        CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU_PWFFTCHUNK')
!$acc end data
      ELSE IF(ID.EQ.'RTOG') THEN
        SCALE=1.D0/REAL(NR,KIND=8)
!       == THE TRANSFORM RUNS IN PLACE ON THE DEVICE COPY: FOFR ON THE HOST ==
!       == STAYS UNCHANGED, AS IN THE CPU ROUTINE.                          ==
!$acc data copyin(FOFR) copyout(FOFG)
!$acc host_data use_device(FOFR)
        ISTAT=CUFFTEXECZ2Z(PLAN,FOFR,FOFR,CUFFT_FORWARD)
!$acc end host_data
        CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU_PWFFTCHUNK')
!$acc parallel loop collapse(2) present(FOFR,FOFG,MAP)
        DO IB=1,NB
          DO IG=1,NGL
            FOFG(IG,IB)=FOFR(MAP(IG),IB)*SCALE
          ENDDO
        ENDDO
!$acc end data
      ELSE
        CALL ERROR$MSG('ID MUST BE GTOR OR RTOG')
        CALL ERROR$CHVAL('ID',ID)
        CALL ERROR$STOP('GPU$PWFFT')
      END IF
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU_PWFFTCHUNK
!
!     ..........................................................................
      SUBROUTINE GPU$VPSI(TSUPER,NR1,NR2,NR3,NGL,NSTRIPEL,IGTOSTRIPE &
     &                   ,ISTRIPETOYZ,MINUSG,NGLPSI,NBH,PSI,V,HPSI)
!     **************************************************************************
!     **  LOCAL-POTENTIAL PART OF H|PSI> ON THE DEVICE, FOR A TASK THAT HOLDS **
!     **  THE WHOLE GRID:                                                     **
!     **      HPSI = FFT_RTOG[ V(R) * FFT_GTOR[PSI] ]                         **
!     **  THE SAME OPERATION AS THE NDIM=1 BRANCH OF WAVES_VPSI, BUT ONLY THE **
!     **  PLANE-WAVE COEFFICIENTS AND V CROSS THE BUS, NOT THE R-SPACE GRID.  **
!     **                                                                      **
!     **  TSUPER=.FALSE.: PSI(NGL,NBH), ONE COMPLEX FFT PER BAND, AS          **
!     **                  PLANEWAVE$FFT.                                      **
!     **  TSUPER=.TRUE. : PSI(NGLH,NBH) HALF-SPHERE COEFFICIENTS OF REAL      **
!     **                  ORBITALS. TWO BANDS SHARE ONE COMPLEX FFT, PACKED   **
!     **                  AND UNPACKED EXACTLY AS IN PLANEWAVE$SUPFFT.        **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      LOGICAL(4)  ,INTENT(IN)  :: TSUPER
      INTEGER(4)  ,INTENT(IN)  :: NR1,NR2,NR3
      INTEGER(4)  ,INTENT(IN)  :: NGL          ! #(G VECTORS, FULL SPHERE)
      INTEGER(4)  ,INTENT(IN)  :: NSTRIPEL
      INTEGER(4)  ,INTENT(IN)  :: IGTOSTRIPE(NGL)
      INTEGER(4)  ,INTENT(IN)  :: ISTRIPETOYZ(NSTRIPEL)
      INTEGER(4)  ,INTENT(IN)  :: MINUSG(NGL)
      INTEGER(4)  ,INTENT(IN)  :: NGLPSI       ! NGL, OR NGLH IF TSUPER
      INTEGER(4)  ,INTENT(IN)  :: NBH
      COMPLEX(8)  ,INTENT(IN)  :: PSI(NGLPSI,NBH)
      REAL(8)     ,INTENT(IN)  :: V(NR1*NR2*NR3)
      COMPLEX(8)  ,INTENT(OUT) :: HPSI(NGLPSI,NBH)
      INTEGER(4)  ,ALLOCATABLE :: MAP(:),P1(:),P2(:)
      INTEGER(4)               :: NR,IG,IGH,ISTRIPE,NFFT,NBMAX,NB,I0,NBAND
      INTEGER(4)               :: IB0,PLAN
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      NR=NR1*NR2*NR3
!
!     == G VECTOR -> BOX POSITION (SEE GPU$PWFFT) ==============================
      ALLOCATE(MAP(NGL))
      DO IG=1,NGL
        ISTRIPE=(IGTOSTRIPE(IG)-1)/NR1+1
        MAP(IG)=IGTOSTRIPE(IG)-NR1*(ISTRIPE-1)+NR1*(ISTRIPETOYZ(ISTRIPE)-1)
      ENDDO
!
!     == HALF SPHERE: BOX POSITIONS OF G (P1) AND -G (P2), IN THE ORDER IGH ===
!     == OF PLANEWAVE$SUPFFT (IG1 ASCENDING WITH MINUSG(IG1).GE.IG1)         ===
      ALLOCATE(P1(NGLPSI))
      ALLOCATE(P2(NGLPSI))
      IF(TSUPER) THEN
        IGH=0
        DO IG=1,NGL
          IF(MINUSG(IG).LT.IG) CYCLE
          IGH=IGH+1
          IF(IGH.GT.NGLPSI) EXIT
          P1(IGH)=MAP(IG)
          P2(IGH)=MAP(MINUSG(IG))
        ENDDO
        IF(IGH.NE.NGLPSI) THEN
          CALL ERROR$MSG('HALF-SPHERE SIZE INCONSISTENT')
          CALL ERROR$I4VAL('IGH',IGH)
          CALL ERROR$I4VAL('NGLPSI',NGLPSI)
          CALL ERROR$STOP('GPU$VPSI')
        END IF
        NFFT=(NBH+1)/2
      ELSE
        IF(NGLPSI.NE.NGL) THEN
          CALL ERROR$MSG('SIZE INCONSISTENT')
          CALL ERROR$STOP('GPU$VPSI')
        END IF
        DO IG=1,NGL
          P1(IG)=MAP(IG)
          P2(IG)=MAP(IG)
        ENDDO
        NFFT=NBH
      END IF
      DEALLOCATE(MAP)
!
!     == BATCHES OF POWER-OF-TWO SIZE (SEE GPU$PWFFT) ==========================
      NBMAX=INT(MAX(1_8,FFTBYTESX/(16_8*INT(NR,8))))
      NB=1
      DO WHILE(2*NB.LE.NBMAX)
        NB=2*NB
      ENDDO
      NBMAX=NB
!
!$acc data copyin(V,P1,P2)
      I0=1
      DO WHILE(I0.LE.NFFT)
        NB=NBMAX
        DO WHILE(NB.GT.NFFT-I0+1)
          NB=NB/2
        ENDDO
        CALL GPU_FFTPLAN(NR1,NR2,NR3,NB,PLAN)
        IF(TSUPER) THEN
          IB0=2*I0-1
          NBAND=MIN(2*NB,NBH-IB0+1)
        ELSE
          IB0=I0
          NBAND=NB
        END IF
        CALL GPU_VPSICHUNK(TSUPER,NR,NGLPSI,NB,NBAND,PLAN,P1,P2,V &
     &                    ,PSI(1,IB0),HPSI(1,IB0))
        I0=I0+NB
      ENDDO
!$acc end data
      DEALLOCATE(P1)
      DEALLOCATE(P2)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$VPSI
!
!     ..........................................................................
      SUBROUTINE GPU$SUPRHO(NR1,NR2,NR3,NGL,NSTRIPEL,IGTOSTRIPE,ISTRIPETOYZ &
     &                     ,MINUSG,NGLH,NBH,PSI,F,RHO)
!     **************************************************************************
!     **  DENSITY OF REAL (GAMMA-POINT SUPER) WAVE FUNCTIONS ON THE DEVICE:   **
!     **      RHO(R) = SUM_B F(B) PSI_B(R)**2                                 **
!     **  AS THE TSUPER BRANCH OF WAVES_DENSITY: BANDS PACKED IN PAIRS AS IN  **
!     **  PLANEWAVE$SUPFFT('GTOR') (SEE GPU$VPSI), AND FOR EACH POINT THE     **
!     **  BANDS ADDED IN ASCENDING ORDER, SKIPPING F(B)=0. ONLY THE PLANE-    **
!     **  WAVE COEFFICIENTS GO TO THE DEVICE AND ONLY RHO COMES BACK.         **
!     **************************************************************************
      USE GPU_MODULE
      IMPLICIT NONE
      INTEGER(4)  ,INTENT(IN)  :: NR1,NR2,NR3
      INTEGER(4)  ,INTENT(IN)  :: NGL          ! #(G VECTORS, FULL SPHERE)
      INTEGER(4)  ,INTENT(IN)  :: NSTRIPEL
      INTEGER(4)  ,INTENT(IN)  :: IGTOSTRIPE(NGL)
      INTEGER(4)  ,INTENT(IN)  :: ISTRIPETOYZ(NSTRIPEL)
      INTEGER(4)  ,INTENT(IN)  :: MINUSG(NGL)
      INTEGER(4)  ,INTENT(IN)  :: NGLH
      INTEGER(4)  ,INTENT(IN)  :: NBH
      COMPLEX(8)  ,INTENT(IN)  :: PSI(NGLH,NBH)
      REAL(8)     ,INTENT(IN)  :: F(NBH)
      REAL(8)     ,INTENT(OUT) :: RHO(NR1*NR2*NR3)
      INTEGER(4)  ,ALLOCATABLE :: MAP(:),P1(:),P2(:)
      INTEGER(4)               :: NR,IG,IGH,ISTRIPE,NFFT,NBMAX,NB,I0,NBAND
      INTEGER(4)               :: IB0,PLAN,IR
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      NR=NR1*NR2*NR3
      ALLOCATE(MAP(NGL))
      DO IG=1,NGL
        ISTRIPE=(IGTOSTRIPE(IG)-1)/NR1+1
        MAP(IG)=IGTOSTRIPE(IG)-NR1*(ISTRIPE-1)+NR1*(ISTRIPETOYZ(ISTRIPE)-1)
      ENDDO
      ALLOCATE(P1(NGLH))
      ALLOCATE(P2(NGLH))
      IGH=0
      DO IG=1,NGL
        IF(MINUSG(IG).LT.IG) CYCLE
        IGH=IGH+1
        IF(IGH.GT.NGLH) EXIT
        P1(IGH)=MAP(IG)
        P2(IGH)=MAP(MINUSG(IG))
      ENDDO
      IF(IGH.NE.NGLH) THEN
        CALL ERROR$MSG('HALF-SPHERE SIZE INCONSISTENT')
        CALL ERROR$I4VAL('IGH',IGH)
        CALL ERROR$I4VAL('NGLH',NGLH)
        CALL ERROR$STOP('GPU$SUPRHO')
      END IF
      DEALLOCATE(MAP)
      NFFT=(NBH+1)/2
      NBMAX=INT(MAX(1_8,FFTBYTESX/(16_8*INT(NR,8))))
      NB=1
      DO WHILE(2*NB.LE.NBMAX)
        NB=2*NB
      ENDDO
      NBMAX=NB
!$acc data copyin(P1,P2) create(RHO)
!$acc parallel loop
      DO IR=1,NR
        RHO(IR)=0.D0
      ENDDO
      I0=1
      DO WHILE(I0.LE.NFFT)
        NB=NBMAX
        DO WHILE(NB.GT.NFFT-I0+1)
          NB=NB/2
        ENDDO
        CALL GPU_FFTPLAN(NR1,NR2,NR3,NB,PLAN)
        IB0=2*I0-1
        NBAND=MIN(2*NB,NBH-IB0+1)
        CALL GPU_SUPRHOCHUNK(NR,NGLH,NB,NBAND,PLAN,P1,P2,PSI(1,IB0),F(IB0),RHO)
        I0=I0+NB
      ENDDO
!$acc update host(RHO)
!$acc end data
      DEALLOCATE(P1)
      DEALLOCATE(P2)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$SUPRHO
!
!     ..........................................................................
      SUBROUTINE GPU_SUPRHOCHUNK(NR,NGLH,NB,NBAND,PLAN,P1,P2,PSI,F,RHO)
!     **************************************************************************
!     **  ONE BATCH OF GPU$SUPRHO: NB BOXES HOLDING NBAND BANDS.              **
!     **  P1, P2, RHO ARE ON THE DEVICE.                                      **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
#ENDIF
      IMPLICIT NONE
      INTEGER(4)  ,INTENT(IN)    :: NR,NGLH,NB,NBAND,PLAN
      INTEGER(4)  ,INTENT(IN)    :: P1(NGLH),P2(NGLH)
      COMPLEX(8)  ,INTENT(IN)    :: PSI(NGLH,NBAND)
      REAL(8)     ,INTENT(IN)    :: F(NBAND)
      REAL(8)     ,INTENT(INOUT) :: RHO(NR)
      COMPLEX(8)  ,ALLOCATABLE   :: BOX(:,:)
      COMPLEX(8)  ,PARAMETER     :: CI=(0.D0,1.D0)
      COMPLEX(8)                 :: A,B
      INTEGER(4)                 :: IR,IG,IP,IA,IB,ISTAT
      REAL(8)                    :: SUM,X
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      ALLOCATE(BOX(NR,NB))
!$acc data copyin(PSI,F) create(BOX) present(P1,P2,RHO)
!$acc parallel loop collapse(2)
      DO IP=1,NB
        DO IR=1,NR
          BOX(IR,IP)=(0.D0,0.D0)
        ENDDO
      ENDDO
!     == AS PLANEWAVE$SUPFFT('GTOR'), SEE GPU_VPSICHUNK =======================
!$acc parallel loop collapse(2) private(A,B,IA,IB)
      DO IP=1,NB
        DO IG=1,NGLH
          IA=2*IP-1
          IB=2*IP
          A=PSI(IG,IA)
          IF(IB.LE.NBAND) THEN
            B=PSI(IG,IB)
          ELSE
            B=(0.D0,0.D0)
          END IF
          IF(P1(IG).EQ.P2(IG)) THEN
            BOX(P1(IG),IP)=CMPLX(REAL(A,KIND=8),REAL(B,KIND=8),KIND=8)
          ELSE
            BOX(P1(IG),IP)=A+CI*B
            BOX(P2(IG),IP)=CONJG(A)+CI*CONJG(B)
          END IF
        ENDDO
      ENDDO
!$acc host_data use_device(BOX)
      ISTAT=CUFFTEXECZ2Z(PLAN,BOX,BOX,CUFFT_INVERSE)
!$acc end host_data
      CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU_SUPRHOCHUNK')
!     == BAND 2IP-1 IS THE REAL PART, BAND 2IP THE IMAGINARY PART ==============
!$acc parallel loop private(SUM,X,IP,IA,IB)
      DO IR=1,NR
        SUM=RHO(IR)
!$acc loop seq
        DO IP=1,NB
          IA=2*IP-1
          IB=2*IP
          IF(F(IA).NE.0.D0) THEN
            X=REAL(BOX(IR,IP),KIND=8)
            SUM=SUM+F(IA)*X**2
          END IF
          IF(IB.LE.NBAND) THEN
            IF(F(IB).NE.0.D0) THEN
              X=AIMAG(BOX(IR,IP))
              SUM=SUM+F(IB)*X**2
            END IF
          END IF
        ENDDO
        RHO(IR)=SUM
      ENDDO
!$acc end data
      DEALLOCATE(BOX)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU_SUPRHOCHUNK
!
!     ..........................................................................
      SUBROUTINE GPU_VPSICHUNK(TSUPER,NR,NGLPSI,NB,NBAND,PLAN,P1,P2,V,PSI,HPSI)
!     **************************************************************************
!     **  ONE BATCH OF GPU$VPSI: NB FFT BOXES HOLDING NBAND BANDS             **
!     **  (NBAND=NB, OR 2*NB-1..2*NB FOR TSUPER). P1, P2, V ON THE DEVICE.     **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
#ENDIF
      IMPLICIT NONE
      LOGICAL(4)  ,INTENT(IN)  :: TSUPER
      INTEGER(4)  ,INTENT(IN)  :: NR,NGLPSI,NB,NBAND,PLAN
      INTEGER(4)  ,INTENT(IN)  :: P1(NGLPSI),P2(NGLPSI)
      REAL(8)     ,INTENT(IN)  :: V(NR)
      COMPLEX(8)  ,INTENT(IN)  :: PSI(NGLPSI,NBAND)
      COMPLEX(8)  ,INTENT(OUT) :: HPSI(NGLPSI,NBAND)
      COMPLEX(8)  ,ALLOCATABLE :: BOX(:,:)
      COMPLEX(8)  ,PARAMETER   :: CI=(0.D0,1.D0)
      COMPLEX(8)               :: A,B,F1,F2
      INTEGER(4)               :: IR,IG,IP,IA,IB,ISTAT
      REAL(8)                  :: SCALE
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      SCALE=1.D0/REAL(NR,KIND=8)
      ALLOCATE(BOX(NR,NB))
!$acc data copyin(PSI) copyout(HPSI) create(BOX) present(P1,P2,V)
!$acc parallel loop collapse(2)
      DO IP=1,NB
        DO IR=1,NR
          BOX(IR,IP)=(0.D0,0.D0)
        ENDDO
      ENDDO
!
!     == SCATTER THE SPHERE INTO THE BOX =======================================
      IF(TSUPER) THEN
!       == AS PLANEWAVE$SUPFFT('GTOR'): BAND 2IP-1 IN THE REAL PART, BAND 2IP ==
!       == IN THE IMAGINARY PART; G=-G POINTS KEEP ONLY THE REAL PARTS        ==
!$acc parallel loop collapse(2) private(A,B,IA,IB)
        DO IP=1,NB
          DO IG=1,NGLPSI
            IA=2*IP-1
            IB=2*IP
            A=PSI(IG,IA)
            IF(IB.LE.NBAND) THEN
              B=PSI(IG,IB)
            ELSE
              B=(0.D0,0.D0)
            END IF
            IF(P1(IG).EQ.P2(IG)) THEN
              BOX(P1(IG),IP)=CMPLX(REAL(A,KIND=8),REAL(B,KIND=8),KIND=8)
            ELSE
              BOX(P1(IG),IP)=A+CI*B
              BOX(P2(IG),IP)=CONJG(A)+CI*CONJG(B)
            END IF
          ENDDO
        ENDDO
      ELSE
!$acc parallel loop collapse(2)
        DO IP=1,NB
          DO IG=1,NGLPSI
            BOX(P1(IG),IP)=PSI(IG,IP)
          ENDDO
        ENDDO
      END IF
!
!     == TO R-SPACE, MULTIPLY WITH THE POTENTIAL, BACK TO G-SPACE ==============
!$acc host_data use_device(BOX)
      ISTAT=CUFFTEXECZ2Z(PLAN,BOX,BOX,CUFFT_INVERSE)
!$acc end host_data
      CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU_VPSICHUNK')
!$acc parallel loop collapse(2)
      DO IP=1,NB
        DO IR=1,NR
          BOX(IR,IP)=V(IR)*BOX(IR,IP)
        ENDDO
      ENDDO
!$acc host_data use_device(BOX)
      ISTAT=CUFFTEXECZ2Z(PLAN,BOX,BOX,CUFFT_FORWARD)
!$acc end host_data
      CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU_VPSICHUNK')
!
!     == GATHER THE SPHERE =====================================================
      IF(TSUPER) THEN
!       == AS PLANEWAVE$SUPFFT('RTOG') =========================================
!$acc parallel loop collapse(2) private(F1,F2,IA,IB)
        DO IP=1,NB
          DO IG=1,NGLPSI
            IA=2*IP-1
            IB=2*IP
            F1=BOX(P1(IG),IP)*SCALE
            F2=CONJG(BOX(P2(IG),IP)*SCALE)
            HPSI(IG,IA)=0.5D0*(F1+F2)
            IF(IB.LE.NBAND) HPSI(IG,IB)=0.5D0*CI*(F2-F1)
          ENDDO
        ENDDO
      ELSE
!$acc parallel loop collapse(2)
        DO IP=1,NB
          DO IG=1,NGLPSI
            HPSI(IG,IP)=BOX(P1(IG),IP)*SCALE
          ENDDO
        ENDDO
      END IF
!$acc end data
      DEALLOCATE(BOX)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU_VPSICHUNK
!
!     ..........................................................................
      SUBROUTINE GPU$KEEPC8(N,A)
!     **************************************************************************
!     **  KEEP A COPY OF A HOST ARRAY ON THE DEVICE UNTIL GPU$DROPC8. WHILE   **
!     **  IT IS THERE, THE DATA CLAUSES OF THE LIBRARY ROUTINES ABOVE FIND IT **
!     **  PRESENT AND DO NOT COPY IT AGAIN. THE HOST ARRAY MUST NOT CHANGE    **
!     **  WHILE IT IS KEPT, AND GPU$DROPC8 MUST BE CALLED BEFORE IT IS        **
!     **  DEALLOCATED (A LATER ARRAY AT THE SAME ADDRESS WOULD OTHERWISE BE   **
!     **  TAKEN FOR IT). NO-OP UNLESS THE GPU PATHS ARE ON.                   **
!     **************************************************************************
      USE GPU_MODULE, ONLY : TON
      IMPLICIT NONE
      INTEGER(4),INTENT(IN) :: N
      COMPLEX(8),INTENT(IN) :: A(N)
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      IF(.NOT.TON) RETURN
!$acc enter data copyin(A)
#ENDIF
      RETURN
      END SUBROUTINE GPU$KEEPC8
!
!     ..........................................................................
      SUBROUTINE GPU$DROPC8(N,A)
!     **************************************************************************
!     **  RELEASE THE DEVICE COPY MADE BY GPU$KEEPC8 (NO-OP IF THERE IS NONE) **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE OPENACC
#ENDIF
      USE GPU_MODULE, ONLY : TON
      IMPLICIT NONE
      INTEGER(4),INTENT(IN) :: N
      COMPLEX(8),INTENT(IN) :: A(N)
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      IF(.NOT.TON) RETURN
      IF(.NOT.ACC_IS_PRESENT(A)) RETURN
!$acc exit data delete(A)
#ENDIF
      RETURN
      END SUBROUTINE GPU$DROPC8
!
!     ..........................................................................
      LOGICAL(4) FUNCTION GPU$PRESENTC8(N,A)
!     **************************************************************************
!     **  .TRUE. IF ALL OF A(1:N) IS ON THE DEVICE (KEPT BY GPU$KEEPC8)       **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE OPENACC
#ENDIF
      USE GPU_MODULE, ONLY : TON
      IMPLICIT NONE
      INTEGER(4),INTENT(IN) :: N
      COMPLEX(8),INTENT(IN) :: A(N)
!     **************************************************************************
      GPU$PRESENTC8=.FALSE.
#IF DEFINED(CPPVAR_GPU)
      IF(.NOT.TON) RETURN
      IF(N.LE.0) RETURN
      GPU$PRESENTC8=ACC_IS_PRESENT(A)
#ENDIF
      RETURN
      END FUNCTION GPU$PRESENTC8

!
!     ..........................................................................
      SUBROUTINE GPU$CREATEC8(N,A)
!     **************************************************************************
!     **  RESERVE DEVICE MEMORY FOR A HOST ARRAY WITHOUT COPYING IT. UNTIL     **
!     **  GPU$DROPC8, THE DEVICE COPY IS THE VALID ONE FOR EVERY ELEMENT       **
!     **  WRITTEN THERE (GPU$TODEVC8, DEVICE KERNELS) AND THE HOST COPY IS     **
!     **  STALE UNTIL GPU$TOHOSTC8. ONLY CODE THAT KNOWS THIS MAY TOUCH A.     **
!     **************************************************************************
      USE GPU_MODULE, ONLY : TON
      IMPLICIT NONE
      INTEGER(4),INTENT(IN) :: N
      COMPLEX(8),INTENT(IN) :: A(N)
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      IF(.NOT.TON) RETURN
!$acc enter data create(A)
#ENDIF
      RETURN
      END SUBROUTINE GPU$CREATEC8
!
!     ..........................................................................
      SUBROUTINE GPU$TODEVC8(N,A)
!     **************************************************************************
!     **  COPY A(1:N) HOST -> DEVICE. A MAY BE A CONTIGUOUS PART OF AN ARRAY   **
!     **  CREATED WITH GPU$CREATEC8 OR KEPT WITH GPU$KEEPC8.                  **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN) :: N
      COMPLEX(8),INTENT(IN) :: A(N)
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      IF(N.LE.0) RETURN
!$acc update device(A)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$TODEVC8
!
!     ..........................................................................
      SUBROUTINE GPU$TOHOSTC8(N,A)
!     **************************************************************************
!     **  COPY A(1:N) DEVICE -> HOST (SEE GPU$TODEVC8)                        **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: N
      COMPLEX(8),INTENT(INOUT) :: A(N)
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      IF(N.LE.0) RETURN
!$acc update self(A)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$TOHOSTC8
!
!     ..........................................................................
      SUBROUTINE GPU$HPSIKIN(NGL,NB,G2,TBUCKET,BUCKET,PSI,HPSI)
!     **************************************************************************
!     **  KINETIC (AND BUCKET) TERM OF H|PSI> ON THE DEVICE, AS IN WAVES_VPSI:**
!     **      HPSI = HPSI + 0.5*G2*PSI   [ + BUCKET*PSI ]                     **
!     **  PSI AND HPSI MUST BE PRESENT ON THE DEVICE.                         **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NGL
      INTEGER(4),INTENT(IN)    :: NB
      REAL(8)   ,INTENT(IN)    :: G2(NGL)
      LOGICAL(4),INTENT(IN)    :: TBUCKET
      REAL(8)   ,INTENT(IN)    :: BUCKET(NGL)
      COMPLEX(8),INTENT(IN)    :: PSI(NGL,NB)
      COMPLEX(8),INTENT(INOUT) :: HPSI(NGL,NB)
      INTEGER(4)               :: IG,IB
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc data copyin(G2,BUCKET) present(PSI,HPSI)
!$acc parallel loop collapse(2)
      DO IB=1,NB
        DO IG=1,NGL
          HPSI(IG,IB)=HPSI(IG,IB)+0.5D0*G2(IG)*PSI(IG,IB)
        ENDDO
      ENDDO
      IF(TBUCKET) THEN
!$acc parallel loop collapse(2)
        DO IB=1,NB
          DO IG=1,NGL
            HPSI(IG,IB)=HPSI(IG,IB)+BUCKET(IG)*PSI(IG,IB)
          ENDDO
        ENDDO
      END IF
!$acc end data
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$HPSIKIN
!
!     ..........................................................................
      SUBROUTINE GPU$ZCOPYD(N,X,Y)
!     **************************************************************************
!     **  Y(1:N)=X(1:N) ON THE DEVICE. BOTH MUST BE PRESENT THERE.            **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: N
      COMPLEX(8),INTENT(IN)    :: X(N)
      COMPLEX(8),INTENT(INOUT) :: Y(N)
      INTEGER(4)               :: I
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop present(X,Y)
      DO I=1,N
        Y(I)=X(I)
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ZCOPYD
!
!     ..........................................................................
      SUBROUTINE GPU$ROWC8(LD,NC,IROW,A,V)
!     **************************************************************************
!     **  V(J)=A(IROW,J), J=1..NC, FROM AN ARRAY A(LD,NC) PRESENT ON THE      **
!     **  DEVICE TO THE HOST                                                  **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: LD,NC,IROW
      COMPLEX(8),INTENT(IN)  :: A(LD,NC)
      COMPLEX(8),INTENT(OUT) :: V(NC)
      INTEGER(4)             :: J
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop present(A) copyout(V)
      DO J=1,NC
        V(J)=A(IROW,J)
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ROWC8
!
!     ..........................................................................
      SUBROUTINE GPU$COLDOT(LD,NC,F1,F2,DOT)
!     **************************************************************************
!     **  DOT(J)=SUM_I CONJG(F1(I,J))*F2(I,J), J=1..NC, FOR F1 AND F2 PRESENT  **
!     **  ON THE DEVICE. THE RESULT GOES TO THE HOST.                         **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: LD,NC
      COMPLEX(8),INTENT(IN)  :: F1(LD,NC)
      COMPLEX(8),INTENT(IN)  :: F2(LD,NC)
      COMPLEX(8),INTENT(OUT) :: DOT(NC)
      REAL(8)                :: SR,SI
      INTEGER(4)             :: I,J
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop gang present(F1,F2) copyout(DOT) private(SR,SI)
      DO J=1,NC
        SR=0.D0
        SI=0.D0
!$acc loop vector reduction(+:SR,SI)
        DO I=1,LD
          SR=SR+REAL(F1(I,J),KIND=8)*REAL(F2(I,J),KIND=8) &
     &         +AIMAG(F1(I,J))*AIMAG(F2(I,J))
          SI=SI+REAL(F1(I,J),KIND=8)*AIMAG(F2(I,J)) &
     &         -AIMAG(F1(I,J))*REAL(F2(I,J),KIND=8)
        ENDDO
        DOT(J)=CMPLX(SR,SI,KIND=8)
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$COLDOT
!
!     ..........................................................................
      SUBROUTINE GPU$RESID(LD,NC,EPS,HB,OB,W)
!     **************************************************************************
!     **  W(:,J)=HB(:,J)-EPS(J)*OB(:,J) ON THE DEVICE (DAVIDSON RESIDUALS)    **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: LD,NC
      REAL(8)   ,INTENT(IN)  :: EPS(NC)
      COMPLEX(8),INTENT(IN)  :: HB(LD,NC)
      COMPLEX(8),INTENT(IN)  :: OB(LD,NC)
      COMPLEX(8),INTENT(OUT) :: W(LD,NC)
      INTEGER(4)             :: I,J
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop collapse(2) present(HB,OB,W) copyin(EPS)
      DO J=1,NC
        DO I=1,LD
          W(I,J)=HB(I,J)-CMPLX(EPS(J),0.D0,KIND=8)*OB(I,J)
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$RESID
!
!     ..........................................................................
      SUBROUTINE GPU$PRECOND(LD,NC,NS,ISRC,G2,P,W,D)
!     **************************************************************************
!     **  TETER PRECONDITIONER OF CG_PRECONDITION_FULL ON THE DEVICE:         **
!     **  D(:,S) = K(G2/EKIN) * W(:,ISRC(S)), EKIN FROM P(:,ISRC(S)),         **
!     **  S=1..NS. P, W AND D MUST BE PRESENT. D MUST NOT BE W.               **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: LD,NC,NS
      INTEGER(4),INTENT(IN)    :: ISRC(NS)
      REAL(8)   ,INTENT(IN)    :: G2(LD)
      COMPLEX(8),INTENT(IN)    :: P(LD,NC)
      COMPLEX(8),INTENT(IN)    :: W(LD,NC)
      COMPLEX(8),INTENT(INOUT) :: D(LD,NC)
      REAL(8)                  :: EKIN,FACT,X,SVAR
      INTEGER(4)               :: IG,IS,K
!     **************************************************************************
      IF(NS.LE.0) RETURN
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop gang present(P,W,D) copyin(ISRC,G2) private(K,EKIN,FACT)
      DO IS=1,NS
        K=ISRC(IS)
        EKIN=0.D0
!$acc loop vector reduction(+:EKIN)
        DO IG=1,LD
          EKIN=EKIN+0.5D0*G2(IG)*(REAL(P(IG,K),KIND=8)**2+AIMAG(P(IG,K))**2)
        ENDDO
        IF(EKIN.LT.0.5D0) EKIN=0.5D0
        FACT=0.5D0/EKIN
!$acc loop vector private(X,SVAR)
        DO IG=1,LD
          X=G2(IG)*FACT
          SVAR=27.D0+18.D0*X+12.D0*X**2+8.D0*X**3
          SVAR=SVAR/(SVAR+16.D0*X**4)
          D(IG,IS)=CMPLX(SVAR,KIND=8)*W(IG,K)
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$PRECOND
!
!     ..........................................................................
      SUBROUTINE GPU$ROWREAL(LD,NC,IROW,A)
!     **************************************************************************
!     **  A(IROW,J)=REAL(A(IROW,J)), J=1..NC, ON THE DEVICE (G=0 OF A REAL    **
!     **  WAVE FUNCTION AT GAMMA, SEE WAVES_HPSI)                             **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: LD,NC,IROW
      COMPLEX(8),INTENT(INOUT) :: A(LD,NC)
      INTEGER(4)               :: J
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop present(A)
      DO J=1,NC
        A(IROW,J)=CMPLX(REAL(A(IROW,J),KIND=8),0.D0,KIND=8)
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ROWREAL
!
!     ..........................................................................
      SUBROUTINE GPU$ZSUBD(N,X,Y,Z)
!     **************************************************************************
!     **  Z(1:N)=X(1:N)-Y(1:N) ON THE DEVICE. ALL THREE MUST BE PRESENT.      **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: N
      COMPLEX(8),INTENT(IN)    :: X(N)
      COMPLEX(8),INTENT(IN)    :: Y(N)
      COMPLEX(8),INTENT(INOUT) :: Z(N)
      INTEGER(4)               :: I
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop present(X,Y,Z)
      DO I=1,N
        Z(I)=X(I)-Y(I)
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ZSUBD
!
!     ..........................................................................
      SUBROUTINE GPU$RMMBMAT(LD,NS,NHX,NACT,IACT,NH,R,B)
!     **************************************************************************
!     **  RMM-DIIS: RAW OVERLAPS OF THE RESIDUAL HISTORY OF EACH ACTIVE BAND  **
!     **    B(J,K,KA)=SUM_G CONJG(R(G,L,J-1))*R(G,L,K-1), L=IACT(KA),         **
!     **  J,K=1..NH(L). R(LD,NS,0:NHX-1) MUST BE PRESENT. B GOES TO THE HOST. **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: LD,NS,NHX,NACT
      INTEGER(4),INTENT(IN)  :: IACT(NACT)
      INTEGER(4),INTENT(IN)  :: NH(NS)
      COMPLEX(8),INTENT(IN)  :: R(LD,NS,0:NHX-1)
      COMPLEX(8),INTENT(OUT) :: B(NHX,NHX,NACT)
      REAL(8)                :: SR,SI
      INTEGER(4)             :: KA,J,K,L,IG
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop gang collapse(3) present(R) copyin(IACT,NH) copyout(B) &
!$acc& private(L,SR,SI)
      DO KA=1,NACT
        DO K=1,NHX
          DO J=1,NHX
            L=IACT(KA)
            SR=0.D0
            SI=0.D0
            IF(J.LE.NH(L).AND.K.LE.NH(L)) THEN
!$acc loop vector reduction(+:SR,SI)
              DO IG=1,LD
                SR=SR+REAL(R(IG,L,J-1),KIND=8)*REAL(R(IG,L,K-1),KIND=8) &
     &               +AIMAG(R(IG,L,J-1))*AIMAG(R(IG,L,K-1))
                SI=SI+REAL(R(IG,L,J-1),KIND=8)*AIMAG(R(IG,L,K-1)) &
     &               -AIMAG(R(IG,L,J-1))*REAL(R(IG,L,K-1),KIND=8)
              ENDDO
            END IF
            B(J,K,KA)=CMPLX(SR,SI,KIND=8)
          ENDDO
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$RMMBMAT
!
!     ..........................................................................
      SUBROUTINE GPU$RMMCOMB(LD,NS,NHX,NACT,IACT,NH,ALPHA,X,R,XO,RO)
!     **************************************************************************
!     **  RMM-DIIS EXTRAPOLATION ON THE DEVICE, AS RMM_DIIS_COEFF:            **
!     **    XO(:,KA)=SUM_K ALPHA(K,KA)*X(:,L,K-1), RO LIKEWISE FROM R,        **
!     **  L=IACT(KA), K=1..NH(L) IN ASCENDING ORDER. ALL ARRAYS PRESENT       **
!     **  EXCEPT IACT, NH AND ALPHA.                                          **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: LD,NS,NHX,NACT
      INTEGER(4),INTENT(IN)    :: IACT(NACT)
      INTEGER(4),INTENT(IN)    :: NH(NS)
      REAL(8)   ,INTENT(IN)    :: ALPHA(NHX,NACT)
      COMPLEX(8),INTENT(IN)    :: X(LD,NS,0:NHX-1)
      COMPLEX(8),INTENT(IN)    :: R(LD,NS,0:NHX-1)
      COMPLEX(8),INTENT(INOUT) :: XO(LD,NS)
      COMPLEX(8),INTENT(INOUT) :: RO(LD,NS)
      COMPLEX(8)               :: CX,CR
      INTEGER(4)               :: KA,K,L,IG
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop collapse(2) present(X,R,XO,RO) copyin(IACT,NH,ALPHA) &
!$acc& private(L,CX,CR)
      DO KA=1,NACT
        DO IG=1,LD
          L=IACT(KA)
          CX=(0.D0,0.D0)
          CR=(0.D0,0.D0)
!$acc loop seq
          DO K=1,NH(L)
            CX=CX+CMPLX(ALPHA(K,KA),0.D0,KIND=8)*X(IG,L,K-1)
            CR=CR+CMPLX(ALPHA(K,KA),0.D0,KIND=8)*R(IG,L,K-1)
          ENDDO
          XO(IG,KA)=CX
          RO(IG,KA)=CR
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$RMMCOMB
!
!     ..........................................................................
      SUBROUTINE GPU$PROJMIX(NDIM,NB,NPRO,X,IXOFF,NIC,C,LDC,ICOFF,Y,NK,SGN,TZERO)
!     **************************************************************************
!     **  LINEAR COMBINATION OF PROJECTION COEFFICIENTS <P|PSI> ON THE DEVICE **
!     **    Y(:,K,:) = [0 OR Y(:,K,:)] + SGN * SUM_IC X(:,IXOFF+IC,:)*C(ICOFF+IC,K)
!     **  FOR K=1..NK, IC=1..NIC IN ASCENDING ORDER, WHICH IS THE ORDER OF    **
!     **  THE HOST LOOPS IN DAVIDSON_BLOCK_SWEEP THAT IT REPLACES.            **
!     **  X AND Y ARE (NDIM,NB,NPRO) ARRAYS AND MUST NOT BE THE SAME ARRAY.   **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NDIM,NB,NPRO,IXOFF,NIC,LDC,ICOFF,NK
      COMPLEX(8),INTENT(IN)    :: X(NDIM,NB,NPRO)
      COMPLEX(8),INTENT(IN)    :: C(LDC,NK)
      COMPLEX(8),INTENT(INOUT) :: Y(NDIM,NB,NPRO)
      REAL(8)   ,INTENT(IN)    :: SGN
      LOGICAL(4),INTENT(IN)    :: TZERO
      COMPLEX(8)               :: CSUM
      INTEGER(4)               :: IPRO,K,IDIM,IC
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc data copyin(X,C) copy(Y)
!$acc parallel loop collapse(3) private(CSUM)
      DO IPRO=1,NPRO
        DO K=1,NK
          DO IDIM=1,NDIM
            IF(TZERO) THEN
              CSUM=(0.D0,0.D0)
            ELSE
              CSUM=Y(IDIM,K,IPRO)
            END IF
!$acc loop seq
            DO IC=1,NIC
              CSUM=CSUM+SGN*X(IDIM,IXOFF+IC,IPRO)*C(ICOFF+IC,K)
            ENDDO
            Y(IDIM,K,IPRO)=CSUM
          ENDDO
        ENDDO
      ENDDO
!$acc end data
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$PROJMIX
!
!     ..........................................................................
      SUBROUTINE GPU$INVAVG(NGL,N,MINUSG,F)
!     **************************************************************************
!     **  F(G,J)=0.5*(F(G,J)+CONJG(F(-G,J))), J=1..N, ON THE DEVICE, WITH     **
!     **  -G=MINUSG(G) (THE TINV BRANCH OF WAVES_DEDPRO). EACH PAIR G,-G IS   **
!     **  DONE BY ONE THREAD FROM BOTH OLD VALUES, SO NO COPY IS NEEDED. EACH **
!     **  ELEMENT GETS THE SAME EXPRESSION AS ON THE HOST. F MUST BE PRESENT. **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NGL,N
      INTEGER(4),INTENT(IN)    :: MINUSG(NGL)
      COMPLEX(8),INTENT(INOUT) :: F(NGL,N)
      COMPLEX(8)               :: A,B
      INTEGER(4)               :: IG,MG,J
!     **************************************************************************
      IF(N.LE.0) RETURN
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop collapse(2) present(F) copyin(MINUSG) private(MG,A,B)
      DO J=1,N
        DO IG=1,NGL
          MG=MINUSG(IG)
          IF(MG.GE.IG) THEN
            A=F(IG,J)
            B=F(MG,J)
            F(IG,J)=0.5D0*(A+CONJG(B))
            IF(MG.NE.IG) F(MG,J)=0.5D0*(B+CONJG(A))
          END IF
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$INVAVG
!
!     ..........................................................................
      SUBROUTINE GPU$PROFORCE(NGL,NPRO,NAT,NBP,LMX,TSTRESS,TSUPER,NGAMMA &
     &                       ,IPAT,IPLN,IPLM,CIL,GVEC,GIJ,PRO,DPRO,YLM,SYLM &
     &                       ,EIGR,DEDPRO,FP,SP)
!     **************************************************************************
!     **  THE G SUMS OF WAVES_PROFORCE FOR ALL PROJECTORS AT ONCE ON THE      **
!     **  DEVICE. PROJECTOR IP BELONGS TO ATOM IPAT(IP), USES BARE PROJECTOR **
!     **  COLUMN IPLN(IP) OF PRO/DPRO, SPHERICAL HARMONIC IPLM(IP) AND THE    **
!     **  PHASE CIL(IP)=(-I)**L. RETURNS PER PROJECTOR                        **
!     **    FP(1:3,IP)  THE SUM F OF WAVES_PROFORCE                           **
!     **    SP(1:6,IP)  THE SUM S, SP(7,IP) THE SUM SDIAG (TSTRESS ONLY)      **
!     **  WITHOUT THE FACTORS GWEIGHT AND 2. TSUPER: EACH G STANDS FOR G AND  **
!     **  -G, SO IT COUNTS TWICE, EXCEPT G=0 (INDEX NGAMMA, 0 IF NOT LOCAL).  **
!     **  THIS IS 2*F(ALL)-F(G=0) OF WAVES$FORCE. DEDPRO MUST BE PRESENT.     **
!     **  ONLY THE SUMMATION ORDER DIFFERS FROM THE HOST.                     **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: NGL,NPRO,NAT,NBP,LMX
      LOGICAL(4),INTENT(IN)  :: TSTRESS,TSUPER
      INTEGER(4),INTENT(IN)  :: NGAMMA
      INTEGER(4),INTENT(IN)  :: IPAT(NPRO),IPLN(NPRO),IPLM(NPRO)
      COMPLEX(8),INTENT(IN)  :: CIL(NPRO)
      REAL(8)   ,INTENT(IN)  :: GVEC(3,NGL)
      REAL(8)   ,INTENT(IN)  :: GIJ(6,NGL)
      REAL(8)   ,INTENT(IN)  :: PRO(NGL,NBP)
      REAL(8)   ,INTENT(IN)  :: DPRO(NGL,NBP)
      REAL(8)   ,INTENT(IN)  :: YLM(NGL,LMX)
      REAL(8)   ,INTENT(IN)  :: SYLM(NGL,LMX,6)
      COMPLEX(8),INTENT(IN)  :: EIGR(NGL,NAT)
      COMPLEX(8),INTENT(IN)  :: DEDPRO(NGL,NPRO)
      REAL(8)   ,INTENT(OUT) :: FP(3,NPRO)
      REAL(8)   ,INTENT(OUT) :: SP(7,NPRO)
      COMPLEX(8),PARAMETER   :: CI=(0.D0,1.D0)
      COMPLEX(8)             :: CSVAR,CSVAR1,CSVAR2,CW
      REAL(8)                :: F1,F2,F3,S1,S2,S3,S4,S5,S6,SD
      REAL(8)                :: W,SVAR,SVAR1,SVAR2
      INTEGER(4)             :: IP,IG,IA,LN,LM
!     **************************************************************************
      FP(:,:)=0.D0
      SP(:,:)=0.D0
      IF(NPRO.LE.0) RETURN
#IF DEFINED(CPPVAR_GPU)
      IF(TSTRESS) THEN
!$acc parallel loop gang present(DEDPRO) &
!$acc copyin(IPAT,IPLN,IPLM,CIL,GVEC,GIJ,PRO,DPRO,YLM,SYLM,EIGR) copyout(FP,SP) &
!$acc private(IA,LN,LM,F1,F2,F3,S1,S2,S3,S4,S5,S6,SD)
        DO IP=1,NPRO
          IA=IPAT(IP)
          LN=IPLN(IP)
          LM=IPLM(IP)
          F1=0.D0; F2=0.D0; F3=0.D0
          S1=0.D0; S2=0.D0; S3=0.D0; S4=0.D0; S5=0.D0; S6=0.D0; SD=0.D0
!$acc loop vector private(W,CW,CSVAR,CSVAR1,CSVAR2,SVAR,SVAR1,SVAR2) &
!$acc reduction(+:F1,F2,F3,S1,S2,S3,S4,S5,S6,SD)
          DO IG=1,NGL
            W=1.D0
            IF(TSUPER.AND.IG.NE.NGAMMA) W=2.D0
            CW=CIL(IP)*EIGR(IG,IA)
            CSVAR =CONJG(DEDPRO(IG,IP))
            CSVAR1=CSVAR*(PRO(IG,LN)*CW)
            CSVAR2=CSVAR*(DPRO(IG,LN)*CW)
            SVAR  =W*REAL(CI*CSVAR1,KIND=8)*YLM(IG,LM)
            F1=F1+SVAR*GVEC(1,IG)
            F2=F2+SVAR*GVEC(2,IG)
            F3=F3+SVAR*GVEC(3,IG)
            SVAR1=W*REAL(CSVAR1,KIND=8)
            SVAR2=W*REAL(CSVAR2,KIND=8)*YLM(IG,LM)
            S1=S1-SVAR1*SYLM(IG,LM,1)-SVAR2*GIJ(1,IG)
            S2=S2-SVAR1*SYLM(IG,LM,2)-SVAR2*GIJ(2,IG)
            S3=S3-SVAR1*SYLM(IG,LM,3)-SVAR2*GIJ(3,IG)
            S4=S4-SVAR1*SYLM(IG,LM,4)-SVAR2*GIJ(4,IG)
            S5=S5-SVAR1*SYLM(IG,LM,5)-SVAR2*GIJ(5,IG)
            S6=S6-SVAR1*SYLM(IG,LM,6)-SVAR2*GIJ(6,IG)
            SD=SD-SVAR1*YLM(IG,LM)
          ENDDO
          FP(1,IP)=F1; FP(2,IP)=F2; FP(3,IP)=F3
          SP(1,IP)=S1; SP(2,IP)=S2; SP(3,IP)=S3
          SP(4,IP)=S4; SP(5,IP)=S5; SP(6,IP)=S6; SP(7,IP)=SD
        ENDDO
      ELSE
!$acc parallel loop gang present(DEDPRO) &
!$acc copyin(IPAT,IPLN,IPLM,CIL,GVEC,PRO,YLM,EIGR) copyout(FP) &
!$acc private(IA,LN,LM,F1,F2,F3)
        DO IP=1,NPRO
          IA=IPAT(IP)
          LN=IPLN(IP)
          LM=IPLM(IP)
          F1=0.D0; F2=0.D0; F3=0.D0
!$acc loop vector private(W,CW,SVAR) reduction(+:F1,F2,F3)
          DO IG=1,NGL
            W=1.D0
            IF(TSUPER.AND.IG.NE.NGAMMA) W=2.D0
            CW=CI*PRO(IG,LN)*CIL(IP)*EIGR(IG,IA)
            SVAR=W*REAL(CW*CONJG(DEDPRO(IG,IP)),KIND=8)*YLM(IG,LM)
            F1=F1+SVAR*GVEC(1,IG)
            F2=F2+SVAR*GVEC(2,IG)
            F3=F3+SVAR*GVEC(3,IG)
          ENDDO
          FP(1,IP)=F1; FP(2,IP)=F2; FP(3,IP)=F3
        ENDDO
      END IF
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$PROFORCE
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKCMAT(NGL,NAT,LMXX,LMAXX,NSP,NRLM,ISP,LMXC,IRLM0 &
     &                       ,EIGR,YLM,FG,C)
!     **************************************************************************
!     **  COMPENSATION-CHARGE MATRIX OF ONE PAIR-DENSITY SET (FOCK), ON THE   **
!     **  DEVICE:  C(G,I0+LM) = (-I)^L EXP(-IKR) Y_LM(K) F_L(|K|)            **
!     **  FOR ATOM R WITH I0=IRLM0(R) AND LM=1..LMXC(R). C MUST BE PRESENT.   **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NGL,NAT,LMXX,LMAXX,NSP,NRLM
      INTEGER(4),INTENT(IN)    :: ISP(NAT),LMXC(NAT),IRLM0(NAT)
      COMPLEX(8),INTENT(IN)    :: EIGR(NGL,NAT)
      REAL(8)   ,INTENT(IN)    :: YLM(NGL,LMXX)
      REAL(8)   ,INTENT(IN)    :: FG(NGL,0:LMAXX,NSP)
      COMPLEX(8),INTENT(INOUT) :: C(NGL,NRLM)
      COMPLEX(8)               :: CFAC(0:3)
      INTEGER(4)               :: IAT,IG,LM,L,IS,I0
!     **************************************************************************
      IF(NGL.LE.0.OR.NAT.LE.0) RETURN
#IF DEFINED(CPPVAR_GPU)
      CFAC(0)=(1.D0,0.D0)
      CFAC(1)=(0.D0,-1.D0)
      CFAC(2)=(-1.D0,0.D0)
      CFAC(3)=(0.D0,1.D0)
!$acc parallel loop collapse(2) present(C) private(IS,I0,L) &
!$acc& copyin(EIGR,YLM,FG,ISP,LMXC,IRLM0,CFAC)
      DO IAT=1,NAT
        DO IG=1,NGL
          IS=ISP(IAT)
          I0=IRLM0(IAT)
!$acc loop seq
          DO LM=1,LMXC(IAT)
            L=INT(SQRT(REAL(LM-1,KIND=8)+1.D-6))
            C(IG,I0+LM)=CFAC(MOD(L,4))*EIGR(IG,IAT)*YLM(IG,LM)*FG(IG,L,IS)
          ENDDO
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKCMAT
!
!     ..........................................................................
      SUBROUTINE GPU$ZEROC8(N,A)
!     **************************************************************************
!     **  A(1:N)=0 ON THE DEVICE. A MUST BE PRESENT THERE.                    **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: N
      COMPLEX(8),INTENT(INOUT) :: A(N)
      INTEGER(4)               :: I
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop present(A)
      DO I=1,N
        A(I)=(0.D0,0.D0)
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$ZEROC8
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKGATHER(NGL,NDIM,NBH,IS,IB0,NB,PSI,FG)
!     **************************************************************************
!     **  FOCK, ON THE DEVICE (PSI, FG PRESENT): FG(:,K)=PSI(:,IS,IB0+K-1),   **
!     **  K=1..NB                                                             **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NGL,NDIM,NBH,IS,IB0,NB
      COMPLEX(8),INTENT(IN)    :: PSI(NGL,NDIM,NBH)
      COMPLEX(8),INTENT(INOUT) :: FG(NGL,NB)
      INTEGER(4)               :: IG,K
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop collapse(2) present(PSI,FG)
      DO K=1,NB
        DO IG=1,NGL
          FG(IG,K)=PSI(IG,IS,IB0+K-1)
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKGATHER
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKSCATTER(NGL,NDIM,NBH,IS,IB0,NB,FG,HPSI)
!     **************************************************************************
!     **  FOCK, ON THE DEVICE (FG, HPSI PRESENT):                             **
!     **    HPSI(:,IS,IB0+K-1)=HPSI(:,IS,IB0+K-1)+FG(:,K), K=1..NB            **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NGL,NDIM,NBH,IS,IB0,NB
      COMPLEX(8),INTENT(IN)    :: FG(NGL,NB)
      COMPLEX(8),INTENT(INOUT) :: HPSI(NGL,NDIM,NBH)
      INTEGER(4)               :: IG,K
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop collapse(2) present(HPSI,FG)
      DO K=1,NB
        DO IG=1,NGL
          HPSI(IG,IS,IB0+K-1)=HPSI(IG,IS,IB0+K-1)+FG(IG,K)
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKSCATTER
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKCOMP(TPUT,NRL,NDIM,NB,IS,F,P)
!     **************************************************************************
!     **  FOCK, ON THE DEVICE: SPINOR COMPONENT IS OF A STACKED REAL-SPACE    **
!     **  ARRAY P(NRL*NDIM,NB). TPUT: P(COMPONENT IS)=F, ELSE F=P(...).       **
!     **************************************************************************
      IMPLICIT NONE
      LOGICAL(4),INTENT(IN)    :: TPUT
      INTEGER(4),INTENT(IN)    :: NRL,NDIM,NB,IS
      COMPLEX(8),INTENT(INOUT) :: F(NRL,NB)
      COMPLEX(8),INTENT(INOUT) :: P(NRL*NDIM,NB)
      INTEGER(4)               :: IR,K,I1
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      I1=(IS-1)*NRL
      IF(TPUT) THEN
!$acc parallel loop collapse(2) present(F,P)
        DO K=1,NB
          DO IR=1,NRL
            P(I1+IR,K)=F(IR,K)
          ENDDO
        ENDDO
      ELSE
!$acc parallel loop collapse(2) present(F,P)
        DO K=1,NB
          DO IR=1,NRL
            F(IR,K)=P(I1+IR,K)
          ENDDO
        ENDDO
      END IF
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKCOMP
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKRHO(NR1,NR2,NR3,NDIM,NB,NA,A,IA,NBB,B,IB,IG0,RHO)
!     **************************************************************************
!     **  FOCK PAIR DENSITIES ON THE DEVICE (A, B, RHO PRESENT), WHOLE GRID:  **
!     **    RHO(R,K) = SUM_S CONJG(A(R_S,IA(K))) B(R_S,IB(K)) EXP(I G0_K R)    **
!     **  R_S = R+NR*(S-1), G0_K = IG0(:,K) (INTEGER, IN UNITS OF THE         **
!     **  RECIPROCAL LATTICE VECTORS). THE PHASE IS APPLIED ONLY IF G0_K.NE.0.**
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NR1,NR2,NR3,NDIM,NB,NA,NBB
      COMPLEX(8),INTENT(IN)    :: A(NR1*NR2*NR3*NDIM,NA)
      INTEGER(4),INTENT(IN)    :: IA(NB)
      COMPLEX(8),INTENT(IN)    :: B(NR1*NR2*NR3*NDIM,NBB)
      INTEGER(4),INTENT(IN)    :: IB(NB)
      INTEGER(4),INTENT(IN)    :: IG0(3,NB)
      COMPLEX(8),INTENT(INOUT) :: RHO(NR1*NR2*NR3,NB)
      INTEGER(4)               :: NR,IR,K,IS,J,I1,I2,I3,JA,JB
      REAL(8)                  :: TWOPI,PH
      COMPLEX(8)               :: CSUM
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      NR=NR1*NR2*NR3
      TWOPI=8.D0*ATAN(1.D0)
!$acc parallel loop collapse(2) present(A,B,RHO) copyin(IA,IB,IG0) &
!$acc private(CSUM,J,I1,I2,I3,PH,JA,JB)
      DO K=1,NB
        DO IR=1,NR
          JA=IA(K)
          JB=IB(K)
          CSUM=CONJG(A(IR,JA))*B(IR,JB)
!$acc loop seq
          DO IS=2,NDIM
            CSUM=CSUM+CONJG(A(IR+NR*(IS-1),JA))*B(IR+NR*(IS-1),JB)
          ENDDO
          IF(IG0(1,K).NE.0.OR.IG0(2,K).NE.0.OR.IG0(3,K).NE.0) THEN
            J=IR-1
            I1=MOD(J,NR1)
            I2=MOD(J/NR1,NR2)
            I3=J/(NR1*NR2)
            PH=TWOPI*(REAL(MODULO(IG0(1,K)*I1,NR1),KIND=8)/REAL(NR1,KIND=8) &
     &               +REAL(MODULO(IG0(2,K)*I2,NR2),KIND=8)/REAL(NR2,KIND=8) &
     &               +REAL(MODULO(IG0(3,K)*I3,NR3),KIND=8)/REAL(NR3,KIND=8))
            CSUM=CSUM*CMPLX(COS(PH),SIN(PH),KIND=8)
          END IF
          RHO(IR,K)=CSUM
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKRHO
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKACC(NR1,NR2,NR3,NDIM,NB,W,PHI,IG0,RHO,ACC)
!     **************************************************************************
!     **  FOCK ON THE DEVICE (PHI, RHO, ACC PRESENT), WHOLE GRID:             **
!     **    ACC(R_S,K) += W PHI(R_S) RHO(R,K) EXP(-I G0 R)                    **
!     **  (SEE GPU$FOCKRHO FOR R_S AND G0)                                    **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NR1,NR2,NR3,NDIM,NB
      REAL(8)   ,INTENT(IN)    :: W
      COMPLEX(8),INTENT(IN)    :: PHI(NR1*NR2*NR3*NDIM)
      INTEGER(4),INTENT(IN)    :: IG0(3)
      COMPLEX(8),INTENT(IN)    :: RHO(NR1*NR2*NR3,NB)
      COMPLEX(8),INTENT(INOUT) :: ACC(NR1*NR2*NR3*NDIM,NB)
      INTEGER(4)               :: NR,IR,K,IS,J,I1,I2,I3,G1,G2,G3
      REAL(8)                  :: TWOPI,PH
      COMPLEX(8)               :: R
      LOGICAL(4)               :: TPH
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      NR=NR1*NR2*NR3
      TWOPI=8.D0*ATAN(1.D0)
      G1=IG0(1)
      G2=IG0(2)
      G3=IG0(3)
      TPH=(G1.NE.0.OR.G2.NE.0.OR.G3.NE.0)
!$acc parallel loop collapse(2) present(PHI,RHO,ACC) private(R,J,I1,I2,I3,PH)
      DO K=1,NB
        DO IR=1,NR
          R=RHO(IR,K)
          IF(TPH) THEN
            J=IR-1
            I1=MOD(J,NR1)
            I2=MOD(J/NR1,NR2)
            I3=J/(NR1*NR2)
            PH=TWOPI*(REAL(MODULO(G1*I1,NR1),KIND=8)/REAL(NR1,KIND=8) &
     &               +REAL(MODULO(G2*I2,NR2),KIND=8)/REAL(NR2,KIND=8) &
     &               +REAL(MODULO(G3*I3,NR3),KIND=8)/REAL(NR3,KIND=8))
            R=R*CMPLX(COS(PH),-SIN(PH),KIND=8)
          END IF
!$acc loop seq
          DO IS=1,NDIM
            ACC(IR+NR*(IS-1),K)=ACC(IR+NR*(IS-1),K)+W*PHI(IR+NR*(IS-1))*R
          ENDDO
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKACC
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKVKER(NGL,NB,V,F)
!     **************************************************************************
!     **  F(G,K)=F(G,K)*V(G) ON THE DEVICE (F PRESENT, V REAL, COPIED IN)     **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NGL,NB
      REAL(8)   ,INTENT(IN)    :: V(NGL)
      COMPLEX(8),INTENT(INOUT) :: F(NGL,NB)
      INTEGER(4)               :: IG,K
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
!$acc parallel loop collapse(2) present(F) copyin(V)
      DO K=1,NB
        DO IG=1,NGL
          F(IG,K)=F(IG,K)*V(IG)
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKVKER
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKPAIRE(NGL,NB,TSTRESS,LAMB,GW,VKER,DVK,GABS,GIJ &
     &                        ,RHOG,VGL,EP,SV,SK)
!     **************************************************************************
!     **  FOCK$FORCE, ONE BLOCK OF PAIRS ON THE DEVICE (RHOG, VGL PRESENT):  **
!     **    EP = SUM_K,G LAMB_K GW V(G) |RHO_K(G)|^2                         **
!     **    SV, SK = KERNEL STRESS TERMS (IF TSTRESS)                        **
!     **    VGL(G,K) = LAMB_K CONJG(V(G) RHO_K(G))                           **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NGL,NB
      LOGICAL(4),INTENT(IN)    :: TSTRESS
      REAL(8)   ,INTENT(IN)    :: LAMB(NB)
      REAL(8)   ,INTENT(IN)    :: GW
      REAL(8)   ,INTENT(IN)    :: VKER(NGL),DVK(NGL),GABS(NGL),GIJ(6,NGL)
      COMPLEX(8),INTENT(IN)    :: RHOG(NGL,NB)
      COMPLEX(8),INTENT(INOUT) :: VGL(NGL,NB)
      REAL(8)   ,INTENT(OUT)   :: EP,SV,SK(6)
      REAL(8)                  :: S1,S2,S3,S4,S5,S6,RHO2,CL,C
      INTEGER(4)               :: IG,K
!     **************************************************************************
      EP=0.D0
      SV=0.D0
      SK(:)=0.D0
#IF DEFINED(CPPVAR_GPU)
      S1=0.D0; S2=0.D0; S3=0.D0; S4=0.D0; S5=0.D0; S6=0.D0
      IF(TSTRESS) THEN
!$acc parallel loop collapse(2) present(RHOG,VGL) &
!$acc copyin(LAMB,VKER,DVK,GABS,GIJ) private(RHO2,CL,C) &
!$acc reduction(+:EP,SV,S1,S2,S3,S4,S5,S6)
        DO K=1,NB
          DO IG=1,NGL
            CL=LAMB(K)*GW
            RHO2=REAL(CONJG(RHOG(IG,K))*RHOG(IG,K),KIND=8)
            EP=EP+CL*VKER(IG)*RHO2
            IF(GABS(IG).LT.1.D-5) THEN
              SV=SV+CL*RHO2
            ELSE
              C=CL*DVK(IG)*RHO2
              S1=S1+C*GIJ(1,IG)
              S2=S2+C*GIJ(2,IG)
              S3=S3+C*GIJ(3,IG)
              S4=S4+C*GIJ(4,IG)
              S5=S5+C*GIJ(5,IG)
              S6=S6+C*GIJ(6,IG)
            END IF
            VGL(IG,K)=LAMB(K)*CONJG(VKER(IG)*RHOG(IG,K))
          ENDDO
        ENDDO
        SK=(/S1,S2,S3,S4,S5,S6/)
      ELSE
!$acc parallel loop collapse(2) present(RHOG,VGL) copyin(LAMB,VKER) &
!$acc private(RHO2,CL) reduction(+:EP)
        DO K=1,NB
          DO IG=1,NGL
            CL=LAMB(K)*GW
            RHO2=REAL(CONJG(RHOG(IG,K))*RHOG(IG,K),KIND=8)
            EP=EP+CL*VKER(IG)*RHO2
            VGL(IG,K)=LAMB(K)*CONJG(VKER(IG)*RHOG(IG,K))
          ENDDO
        ENDDO
      END IF
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKPAIRE
!
!     ..........................................................................
      SUBROUTINE GPU$FOCKACCG(NR1,NR2,NR3,NDIM,NB,NM,W,NA,PHI,IM,IG0,RHO,ACC)
!     **************************************************************************
!     **  FOCK ON THE DEVICE (PHI, RHO, ACC PRESENT), WHOLE GRID, NM STACKED  **
!     **  OCCUPIED ORBITALS: COLUMN (J-1)*NB+K OF RHO BELONGS TO ORBITAL      **
!     **  IM(J) AND BAND K.                                                   **
!     **    ACC(R_S,K) += SUM_J W(J) PHI(R_S,IM(J)) RHO(R,(J-1)NB+K)          **
!     **                    EXP(-I G0_J R)                                    **
!     **  (SEE GPU$FOCKRHO FOR R_S AND G0)                                    **
!     **************************************************************************
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)    :: NR1,NR2,NR3,NDIM,NB,NM,NA
      REAL(8)   ,INTENT(IN)    :: W(NM)
      COMPLEX(8),INTENT(IN)    :: PHI(NR1*NR2*NR3*NDIM,NA)
      INTEGER(4),INTENT(IN)    :: IM(NM)
      INTEGER(4),INTENT(IN)    :: IG0(3,NM)
      COMPLEX(8),INTENT(IN)    :: RHO(NR1*NR2*NR3,NB*NM)
      COMPLEX(8),INTENT(INOUT) :: ACC(NR1*NR2*NR3*NDIM,NB)
      INTEGER(4)               :: NR,IR,K,IS,J,JJ,I1,I2,I3
      REAL(8)                  :: TWOPI,PH
      COMPLEX(8)               :: R
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      NR=NR1*NR2*NR3
      TWOPI=8.D0*ATAN(1.D0)
!$acc parallel loop collapse(2) present(PHI,RHO,ACC) copyin(W,IM,IG0) &
!$acc private(R,J,JJ,I1,I2,I3,PH,IS)
      DO K=1,NB
        DO IR=1,NR
!$acc loop seq
          DO J=1,NM
            R=RHO(IR,(J-1)*NB+K)
            IF(IG0(1,J).NE.0.OR.IG0(2,J).NE.0.OR.IG0(3,J).NE.0) THEN
              JJ=IR-1
              I1=MOD(JJ,NR1)
              I2=MOD(JJ/NR1,NR2)
              I3=JJ/(NR1*NR2)
              PH=TWOPI*(REAL(MODULO(IG0(1,J)*I1,NR1),KIND=8)/REAL(NR1,KIND=8) &
     &                 +REAL(MODULO(IG0(2,J)*I2,NR2),KIND=8)/REAL(NR2,KIND=8) &
     &                 +REAL(MODULO(IG0(3,J)*I3,NR3),KIND=8)/REAL(NR3,KIND=8))
              R=R*CMPLX(COS(PH),-SIN(PH),KIND=8)
            END IF
!$acc loop seq
            DO IS=1,NDIM
              ACC(IR+NR*(IS-1),K)=ACC(IR+NR*(IS-1),K) &
     &                           +W(J)*PHI(IR+NR*(IS-1),IM(J))*R
            ENDDO
          ENDDO
        ENDDO
      ENDDO
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$FOCKACCG
!
!     ..........................................................................
      SUBROUTINE GPU_FFTPLANR(IRANK,N1,N2,NB,PLAN)
!     **************************************************************************
!     **  BATCHED 1D (IRANK=1, LENGTH N1) OR 2D (IRANK=2, F(N1,N2), N1       **
!     **  FASTEST) Z2Z CUFFT PLAN FOR NB ARRAYS STORED ONE AFTER THE OTHER.   **
!     **  CACHED LIKE GPU_FFTPLAN.                                            **
!     **************************************************************************
      USE GPU_MODULE
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
      USE OPENACC
#ENDIF
      IMPLICIT NONE
      INTEGER(4),INTENT(IN)  :: IRANK,N1,N2,NB
      INTEGER(4),INTENT(OUT) :: PLAN
      INTEGER(4)             :: I,IOLD,ISTAT,N
      INTEGER(4)             :: NARR(2)
!     **************************************************************************
      PLAN=0
#IF DEFINED(CPPVAR_GPU)
      PLANCLOCK=PLANCLOCK+1
      DO I=1,NPLANR
        IF(PLANRKEY(1,I).EQ.IRANK.AND.PLANRKEY(2,I).EQ.N1.AND. &
     &     PLANRKEY(3,I).EQ.N2.AND.PLANRKEY(4,I).EQ.NB) THEN
          PLAN=PLANRID(I)
          PLANRUSE(I)=PLANCLOCK
          RETURN
        END IF
      ENDDO
      IF(NPLANR.LT.NPLANX) THEN
        NPLANR=NPLANR+1
        I=NPLANR
      ELSE
        IOLD=1
        DO I=2,NPLANR
          IF(PLANRUSE(I).LT.PLANRUSE(IOLD)) IOLD=I
        ENDDO
        I=IOLD
        ISTAT=CUFFTDESTROY(PLANRID(I))
      END IF
      IF(IRANK.EQ.1) THEN
        NARR(1)=N1
        N=N1
        ISTAT=CUFFTPLANMANY(PLANRID(I),1,NARR(1:1),NARR(1:1),1,N,NARR(1:1),1,N &
     &                     ,CUFFT_Z2Z,NB)
      ELSE
!       == C ORDER: SLOWEST INDEX FIRST ========================================
        NARR=(/N2,N1/)
        N=N1*N2
        ISTAT=CUFFTPLANMANY(PLANRID(I),2,NARR,NARR,1,N,NARR,1,N,CUFFT_Z2Z,NB)
      END IF
      CALL GPU_CHECK(ISTAT,'CUFFTPLANMANY','GPU_FFTPLANR')
      ISTAT=CUFFTSETSTREAM(PLANRID(I),ACC_GET_CUDA_STREAM(ACC_ASYNC_SYNC))
      CALL GPU_CHECK(ISTAT,'CUFFTSETSTREAM','GPU_FFTPLANR')
      PLANRKEY(:,I)=(/IRANK,N1,N2,NB/)
      PLANRUSE(I)=PLANCLOCK
      PLAN=PLANRID(I)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU_FFTPLANR
!
!     ..........................................................................
      SUBROUTINE GPU$DFFT1(ID,NR,NR1,NSTRIPEL,NSTRIPELX,NTASKS,NR1LX,NR1LARR &
     &                    ,NGL,NB,IGTOSTRIPE,FOFG,UIU)
!     **************************************************************************
!     **  DISTRIBUTED PLANE-WAVE FFT ON THE DEVICE, THE PART ON THE LOCAL     **
!     **  STRIPES (SEE PLANEWAVE_FFTGTOR_MU). NB TRANSFORMS.                  **
!     **    'GTOR': FOFG -> STRIPES -> 1D FFT ALONG R1 -> UIU (BEFORE THE     **
!     **            TRANSPOSE)                                               **
!     **    'RTOG': UIU (AFTER THE TRANSPOSE) -> 1D FFT -> FOFG, WITH THE     **
!     **            WHOLE 1/NR OF THE 3D TRANSFORM (NR=NR1*NR2*NR3)          **
!     **  FOFG AND UIU ARE HOST ARRAYS (PRESENT-OR CLAUSES).                  **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
#ENDIF
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN)    :: ID
      INTEGER(4)  ,INTENT(IN)    :: NR,NR1,NSTRIPEL,NSTRIPELX,NTASKS,NR1LX,NGL,NB
      INTEGER(4)  ,INTENT(IN)    :: NR1LARR(NTASKS)
      INTEGER(4)  ,INTENT(IN)    :: IGTOSTRIPE(NGL)
      COMPLEX(8)                 :: FOFG(NGL,NB)   ! IN OR OUT (ID)
      COMPLEX(8)                 :: UIU(NR1LX,NSTRIPELX,NB,NTASKS)
      COMPLEX(8)  ,ALLOCATABLE   :: FG1(:,:)
      INTEGER(4)  ,ALLOCATABLE   :: IOFF(:)
      INTEGER(4)                 :: IB,IG,IS,IT,IR,PLAN,ISTAT,N1S
      REAL(8)                    :: SCALE
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      N1S=NR1*NSTRIPEL
      ALLOCATE(FG1(N1S,NB),IOFF(NTASKS))
      IOFF(1)=0
      DO IT=2,NTASKS
        IOFF(IT)=IOFF(IT-1)+NR1LARR(IT-1)
      ENDDO
      IF(NSTRIPEL.GT.0) CALL GPU_FFTPLANR(1,NR1,1,NSTRIPEL*NB,PLAN)
!$acc data create(FG1) copyin(IGTOSTRIPE,NR1LARR,IOFF)
      IF(ID.EQ.'GTOR') THEN
!$acc data copyin(FOFG) copyout(UIU)
!$acc parallel loop collapse(2) present(FG1)
        DO IB=1,NB
          DO IR=1,N1S
            FG1(IR,IB)=(0.D0,0.D0)
          ENDDO
        ENDDO
!$acc parallel loop collapse(2) present(FG1,FOFG,IGTOSTRIPE)
        DO IB=1,NB
          DO IG=1,NGL
            FG1(IGTOSTRIPE(IG),IB)=FOFG(IG,IB)
          ENDDO
        ENDDO
        IF(NSTRIPEL.GT.0) THEN
!$acc host_data use_device(FG1)
          ISTAT=CUFFTEXECZ2Z(PLAN,FG1,FG1,CUFFT_INVERSE)
!$acc end host_data
          CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU$DFFT1')
        END IF
!$acc parallel loop collapse(4) present(UIU,FG1,NR1LARR,IOFF)
        DO IT=1,NTASKS
          DO IB=1,NB
            DO IS=1,NSTRIPELX
              DO IR=1,NR1LX
                IF(IS.LE.NSTRIPEL.AND.IR.LE.NR1LARR(IT)) THEN
                  UIU(IR,IS,IB,IT)=FG1(NR1*(IS-1)+IOFF(IT)+IR,IB)
                ELSE
                  UIU(IR,IS,IB,IT)=(0.D0,0.D0)
                END IF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
!$acc end data
      ELSE IF(ID.EQ.'RTOG') THEN
        SCALE=1.D0/REAL(NR,KIND=8)
!$acc data copyin(UIU) copyout(FOFG)
!$acc parallel loop collapse(4) present(UIU,FG1,NR1LARR,IOFF)
        DO IT=1,NTASKS
          DO IB=1,NB
            DO IS=1,NSTRIPEL
              DO IR=1,NR1LX
                IF(IR.LE.NR1LARR(IT)) FG1(NR1*(IS-1)+IOFF(IT)+IR,IB)=UIU(IR,IS,IB,IT)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        IF(NSTRIPEL.GT.0) THEN
!$acc host_data use_device(FG1)
          ISTAT=CUFFTEXECZ2Z(PLAN,FG1,FG1,CUFFT_FORWARD)
!$acc end host_data
          CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU$DFFT1')
        END IF
!$acc parallel loop collapse(2) present(FG1,FOFG,IGTOSTRIPE)
        DO IB=1,NB
          DO IG=1,NGL
            FOFG(IG,IB)=FG1(IGTOSTRIPE(IG),IB)*SCALE
          ENDDO
        ENDDO
!$acc end data
      ELSE
        CALL ERROR$MSG('ID MUST BE GTOR OR RTOG')
        CALL ERROR$STOP('GPU$DFFT1')
      END IF
!$acc end data
      DEALLOCATE(FG1,IOFF)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$DFFT1
!
!     ..........................................................................
      SUBROUTINE GPU$DFFT2(ID,NR2,NR3,NR1L,NSTRIPELX,NTASKS,NSTRIPELARR &
     &                    ,ISTRIPETOYZ,NR1LX,NB,UIU,FOFR)
!     **************************************************************************
!     **  DISTRIBUTED PLANE-WAVE FFT ON THE DEVICE, THE PART ON THE LOCAL     **
!     **  PLANES IR1L=1..NR1L (SEE PLANEWAVE_FFTGTOR_MU). NB TRANSFORMS.      **
!     **    'GTOR': UIU (AFTER THE TRANSPOSE) -> PLANES -> 2D FFT OVER (R2,R3)**
!     **            -> FOFR(IR1L+NR1L*(I23-1)), I23=IR2+NR2*(IR3-1)          **
!     **    'RTOG': FOFR -> 2D FFT -> UIU (BEFORE THE TRANSPOSE), UNSCALED    **
!     **  FOFR AND UIU ARE HOST ARRAYS (PRESENT-OR CLAUSES).                  **
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      USE CUFFT
#ENDIF
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN)    :: ID
      INTEGER(4)  ,INTENT(IN)    :: NR2,NR3,NR1L,NSTRIPELX,NTASKS,NR1LX,NB
      INTEGER(4)  ,INTENT(IN)    :: NSTRIPELARR(NTASKS)
      INTEGER(4)  ,INTENT(IN)    :: ISTRIPETOYZ(NSTRIPELX,NTASKS)
      COMPLEX(8)                 :: UIU(NR1LX,NSTRIPELX,NB,NTASKS) ! IN OR OUT
      COMPLEX(8)                 :: FOFR(NR1L*NR2*NR3,NB)
      COMPLEX(8)  ,ALLOCATABLE   :: W(:,:,:)
      INTEGER(4)                 :: IB,IS,IT,IR,I23,N23,PLAN,ISTAT
!     **************************************************************************
#IF DEFINED(CPPVAR_GPU)
      N23=NR2*NR3
      ALLOCATE(W(N23,MAX(NR1L,1),NB))
      IF(NR1L.GT.0) CALL GPU_FFTPLANR(2,NR2,NR3,NR1L*NB,PLAN)
!$acc data create(W) copyin(NSTRIPELARR,ISTRIPETOYZ)
      IF(ID.EQ.'GTOR') THEN
!$acc data copyin(UIU) copyout(FOFR)
!$acc parallel loop collapse(3) present(W)
        DO IB=1,NB
          DO IR=1,NR1L
            DO I23=1,N23
              W(I23,IR,IB)=(0.D0,0.D0)
            ENDDO
          ENDDO
        ENDDO
!$acc parallel loop collapse(4) present(W,UIU,NSTRIPELARR,ISTRIPETOYZ)
        DO IT=1,NTASKS
          DO IB=1,NB
            DO IS=1,NSTRIPELX
              DO IR=1,NR1LX
                IF(IS.LE.NSTRIPELARR(IT).AND.IR.LE.NR1L) &
     &            W(ISTRIPETOYZ(IS,IT),IR,IB)=UIU(IR,IS,IB,IT)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
        IF(NR1L.GT.0) THEN
!$acc host_data use_device(W)
          ISTAT=CUFFTEXECZ2Z(PLAN,W,W,CUFFT_INVERSE)
!$acc end host_data
          CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU$DFFT2')
        END IF
!$acc parallel loop collapse(3) present(W,FOFR)
        DO IB=1,NB
          DO I23=1,N23
            DO IR=1,NR1L
              FOFR(IR+NR1L*(I23-1),IB)=W(I23,IR,IB)
            ENDDO
          ENDDO
        ENDDO
!$acc end data
      ELSE IF(ID.EQ.'RTOG') THEN
!$acc data copyin(FOFR) copyout(UIU)
!$acc parallel loop collapse(3) present(W,FOFR)
        DO IB=1,NB
          DO I23=1,N23
            DO IR=1,NR1L
              W(I23,IR,IB)=FOFR(IR+NR1L*(I23-1),IB)
            ENDDO
          ENDDO
        ENDDO
        IF(NR1L.GT.0) THEN
!$acc host_data use_device(W)
          ISTAT=CUFFTEXECZ2Z(PLAN,W,W,CUFFT_FORWARD)
!$acc end host_data
          CALL GPU_CHECK(ISTAT,'CUFFTEXECZ2Z','GPU$DFFT2')
        END IF
!$acc parallel loop collapse(4) present(W,UIU,NSTRIPELARR,ISTRIPETOYZ)
        DO IT=1,NTASKS
          DO IB=1,NB
            DO IS=1,NSTRIPELX
              DO IR=1,NR1LX
                IF(IS.LE.NSTRIPELARR(IT).AND.IR.LE.NR1L) THEN
                  UIU(IR,IS,IB,IT)=W(ISTRIPETOYZ(IS,IT),IR,IB)
                ELSE
                  UIU(IR,IS,IB,IT)=(0.D0,0.D0)
                END IF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
!$acc end data
      ELSE
        CALL ERROR$MSG('ID MUST BE GTOR OR RTOG')
        CALL ERROR$STOP('GPU$DFFT2')
      END IF
!$acc end data
      DEALLOCATE(W)
#ELSE
      CALL GPU_HANDLES()
#ENDIF
      RETURN
      END SUBROUTINE GPU$DFFT2
!
!     ..........................................................................
      SUBROUTINE GPU$SETDISTGRID(TDIST)
!     **************************************************************************
!     **  TDIST: THE PLANE WAVES AND THE GRID OF THIS TASK'S K-POINTS ARE     **
!     **  SPLIT OVER SEVERAL TASKS (K-GROUP WITH MORE THAN ONE TASK). THE     **
!     **  DEVICE-RESIDENT PATHS (GPU$USE 'DRES', WAVES_DENSITYDEV) ARE THEN   **
!     **  OFF, THE LIBRARY CALLS AND THE DISTRIBUTED FFT STAY ON.             **
!     **************************************************************************
      USE GPU_MODULE, ONLY : TDISTGRID
      IMPLICIT NONE
      LOGICAL(4),INTENT(IN) :: TDIST
!     **************************************************************************
      TDISTGRID=TDIST
      RETURN
      END SUBROUTINE GPU$SETDISTGRID
!
!     ..........................................................................
      LOGICAL(4) FUNCTION GPU$DISTGRID()
!     **************************************************************************
!     **  .TRUE. IF THIS TASK'S K-GROUP SPLITS THE GRID (GPU$SETDISTGRID)     **
!     **************************************************************************
      USE GPU_MODULE, ONLY : TDISTGRID
      IMPLICIT NONE
!     **************************************************************************
      GPU$DISTGRID=TDISTGRID
      RETURN
      END FUNCTION GPU$DISTGRID
