!........1.........2.........3.........4.........5.........6.........7.........8
!*******************************************************************************
!**  CLIENT OF THE I-PI SOCKET PROTOCOL                                       **
!**                                                                           **
!**  WITH !RDYN OPTIMIZER='SOCKET' VESPAW IS DRIVEN BY AN EXTERNAL PROGRAM    **
!**  (ASE SOCKETIOCALCULATOR, I-PI, ...). THE SERVER SENDS A GEOMETRY, VESPAW **
!**  CONVERGES THE SCF AND RETURNS ENERGY, FORCES AND VIRIAL, AND WAITS FOR   **
!**  THE NEXT GEOMETRY. WAVE FUNCTIONS AND DENSITY ARE KEPT BETWEEN THE       **
!**  GEOMETRIES (SEE RELAX$STEP IN VESPAW_ATOMS.F90).                         **
!**                                                                           **
!**  MESSAGES: 12-CHARACTER ASCII HEADERS, NUMBERS AS 8-BYTE REALS AND        **
!**  4-BYTE INTEGERS IN ATOMIC UNITS (HARTREE, BOHR), AS IN I-PI AND ASE.     **
!**    SERVER -> CLIENT  STATUS, INIT, POSDATA, GETFORCE, EXIT                **
!**    CLIENT -> SERVER  READY, NEEDINIT, HAVEDATA, FORCEREADY                **
!**    POSDATA:    H(3,3), H^(-1)(3,3), NAT, R(3,NAT)                         **
!**    FORCEREADY: E, NAT, F(3,NAT), VIRIAL(3,3), NBYTES, EXTRA STRING        **
!**  THE CELL ARRIVES AS THE 3X3 MATRIX WITH THE LATTICE VECTORS AS COLUMNS, **
!**  ROW BY ROW (C ORDER). FORCES AND POSITIONS ARE (3,NAT) IN FORTRAN ORDER. **
!**  THE VIRIAL IS -DE/DEPS [HARTREE].                                        **
!**                                                                           **
!**  THE SOCKET IS OPENED WITH THE C LIBRARY (SOCKET, CONNECT, SEND, RECV)    **
!**  THROUGH ISO_C_BINDING, SO THAT NO C SOURCE IS NEEDED. THE ADDRESS        **
!**  STRUCTURES DIFFER BETWEEN MACOS/BSD (LENGTH BYTE + FAMILY BYTE) AND      **
!**  LINUX (TWO-BYTE FAMILY). BOTH LAYOUTS ARE TRIED. ONLY THE FIRST MPI TASK **
!**  TALKS TO THE SERVER. THE CALLER BROADCASTS WHAT IT RECEIVES.             **
!*******************************************************************************
MODULE IPISOCKET_MODULE
USE ISO_C_BINDING
IMPLICIT NONE
INTEGER(C_INT)        :: SOCKFD=-1
LOGICAL(4)            :: TCONNECTED=.FALSE.
CHARACTER(12)         :: STATE='READY'
!== CONNECTION PARAMETERS (SET FROM !CONTROL!SOCKET) ===========================
CHARACTER(256)        :: UNIXNAME=' '        ! UNIX SOCKET /TMP/IPI_<NAME>
CHARACTER(64)         :: HOST='127.0.0.1'    ! INET HOST (DOTTED IPV4 OR LOCALHOST)
INTEGER(4)            :: PORT=31415
REAL(8)               :: TIMEOUT=600.D0      ! [S] WAIT FOR THE SERVER TO LISTEN
INTEGER(C_INT),PARAMETER :: AF_UNIX=1,AF_INET=2,SOCK_STREAM=1
INTERFACE
  FUNCTION C_SOCKET(DOMAIN,STYPE,PROTOCOL) BIND(C,NAME='socket')
    IMPORT :: C_INT
    INTEGER(C_INT),VALUE :: DOMAIN,STYPE,PROTOCOL
    INTEGER(C_INT)       :: C_SOCKET
  END FUNCTION
  FUNCTION C_CONNECT(FD,ADDR,ADDRLEN) BIND(C,NAME='connect')
    IMPORT :: C_INT,C_INT8_T,C_INT32_T
    INTEGER(C_INT),VALUE    :: FD
    INTEGER(C_INT8_T)       :: ADDR(*)
    INTEGER(C_INT32_T),VALUE:: ADDRLEN
    INTEGER(C_INT)          :: C_CONNECT
  END FUNCTION
  FUNCTION C_SEND(FD,BUF,N,FLAGS) BIND(C,NAME='send')
    IMPORT :: C_INT,C_PTR,C_SIZE_T,C_LONG
    INTEGER(C_INT),VALUE    :: FD,FLAGS
    TYPE(C_PTR),VALUE       :: BUF
    INTEGER(C_SIZE_T),VALUE :: N
    INTEGER(C_LONG)         :: C_SEND
  END FUNCTION
  FUNCTION C_RECV(FD,BUF,N,FLAGS) BIND(C,NAME='recv')
    IMPORT :: C_INT,C_PTR,C_SIZE_T,C_LONG
    INTEGER(C_INT),VALUE    :: FD,FLAGS
    TYPE(C_PTR),VALUE       :: BUF
    INTEGER(C_SIZE_T),VALUE :: N
    INTEGER(C_LONG)         :: C_RECV
  END FUNCTION
  FUNCTION C_CLOSE(FD) BIND(C,NAME='close')
    IMPORT :: C_INT
    INTEGER(C_INT),VALUE :: FD
    INTEGER(C_INT)       :: C_CLOSE
  END FUNCTION
  FUNCTION C_USLEEP(USEC) BIND(C,NAME='usleep')
    IMPORT :: C_INT,C_INT32_T
    INTEGER(C_INT32_T),VALUE :: USEC
    INTEGER(C_INT)           :: C_USLEEP
  END FUNCTION
END INTERFACE
CONTAINS
!      ..........................................................................
       SUBROUTINE IPI_SENDBYTES(BUF,N)
       INTEGER(C_INT8_T),TARGET,INTENT(IN) :: BUF(*)
       INTEGER(4)              ,INTENT(IN) :: N
       INTEGER(8)                          :: DONE
       INTEGER(C_LONG)                     :: K
       DONE=0
       DO WHILE(DONE.LT.N)
         K=C_SEND(SOCKFD,C_LOC(BUF(DONE+1)),INT(N-DONE,C_SIZE_T),0_C_INT)
         IF(K.LE.0) THEN
           CALL ERROR$MSG('SOCKET: SENDING TO THE SERVER FAILED')
           CALL ERROR$MSG('(THE SERVER HAS PROBABLY CLOSED THE CONNECTION)')
           CALL ERROR$STOP('IPI_SENDBYTES')
         END IF
         DONE=DONE+K
       ENDDO
       RETURN
       END SUBROUTINE IPI_SENDBYTES
!      ..........................................................................
       SUBROUTINE IPI_RECVBYTES(BUF,N,TCLOSED)
       INTEGER(C_INT8_T),TARGET,INTENT(OUT) :: BUF(*)
       INTEGER(4)              ,INTENT(IN)  :: N
       LOGICAL(4)              ,INTENT(OUT) :: TCLOSED
       INTEGER(8)                           :: DONE
       INTEGER(C_LONG)                      :: K
       TCLOSED=.FALSE.
       DONE=0
       DO WHILE(DONE.LT.N)
         K=C_RECV(SOCKFD,C_LOC(BUF(DONE+1)),INT(N-DONE,C_SIZE_T),0_C_INT)
         IF(K.LE.0) THEN
           TCLOSED=.TRUE.
           RETURN
         END IF
         DONE=DONE+K
       ENDDO
       RETURN
       END SUBROUTINE IPI_RECVBYTES
!      ..........................................................................
       SUBROUTINE IPI_SENDMSG(MSG)
       CHARACTER(*),INTENT(IN) :: MSG
       CHARACTER(12)           :: HEAD
       INTEGER(C_INT8_T)       :: B(12)
       HEAD=MSG
       B=TRANSFER(HEAD,B)
       CALL IPI_SENDBYTES(B,12)
       RETURN
       END SUBROUTINE IPI_SENDMSG
!      ..........................................................................
       SUBROUTINE IPI_RECVMSG(MSG)
!      ** RECEIVES A HEADER. A CLOSED CONNECTION IS TREATED AS 'EXIT' **********
       CHARACTER(12),INTENT(OUT) :: MSG
       INTEGER(C_INT8_T)         :: B(12)
       LOGICAL(4)                :: TCLOSED
       CALL IPI_RECVBYTES(B,12,TCLOSED)
       IF(TCLOSED) THEN
         MSG='EXIT'
         RETURN
       END IF
       MSG=TRANSFER(B,MSG)
       RETURN
       END SUBROUTINE IPI_RECVMSG
!      ..........................................................................
       SUBROUTINE IPI_RECVR8(X,N)
       INTEGER(4),INTENT(IN)  :: N
       REAL(8)   ,INTENT(OUT) :: X(N)
       INTEGER(C_INT8_T)      :: B(8*N)
       LOGICAL(4)             :: TCLOSED
       CALL IPI_RECVBYTES(B,8*N,TCLOSED)
       IF(TCLOSED) CALL IPI_LOST('IPI_RECVR8')
       X=TRANSFER(B,X)
       RETURN
       END SUBROUTINE IPI_RECVR8
!      ..........................................................................
       SUBROUTINE IPI_RECVI4(I)
       INTEGER(4),INTENT(OUT) :: I
       INTEGER(C_INT8_T)      :: B(4)
       LOGICAL(4)             :: TCLOSED
       CALL IPI_RECVBYTES(B,4,TCLOSED)
       IF(TCLOSED) CALL IPI_LOST('IPI_RECVI4')
       I=TRANSFER(B,I)
       RETURN
       END SUBROUTINE IPI_RECVI4
!      ..........................................................................
       SUBROUTINE IPI_SENDR8(X,N)
       INTEGER(4),INTENT(IN) :: N
       REAL(8)   ,INTENT(IN) :: X(N)
       INTEGER(C_INT8_T)     :: B(8*N)
       B=TRANSFER(X,B)
       CALL IPI_SENDBYTES(B,8*N)
       RETURN
       END SUBROUTINE IPI_SENDR8
!      ..........................................................................
       SUBROUTINE IPI_SENDI4(I)
       INTEGER(4),INTENT(IN) :: I
       INTEGER(C_INT8_T)     :: B(4)
       B=TRANSFER(I,B)
       CALL IPI_SENDBYTES(B,4)
       RETURN
       END SUBROUTINE IPI_SENDI4
!      ..........................................................................
       SUBROUTINE IPI_LOST(WHERE)
       CHARACTER(*),INTENT(IN) :: WHERE
       CALL ERROR$MSG('SOCKET: THE SERVER CLOSED THE CONNECTION IN THE MIDDLE OF A MESSAGE')
       CALL ERROR$STOP(WHERE)
       END SUBROUTINE IPI_LOST
END MODULE IPISOCKET_MODULE
!
!      ..1.........2.........3.........4.........5.........6.........7.........8
       SUBROUTINE IPI$SETCH(ID,VAL)
       USE IPISOCKET_MODULE, ONLY : UNIXNAME,HOST
       IMPLICIT NONE
       CHARACTER(*),INTENT(IN) :: ID
       CHARACTER(*),INTENT(IN) :: VAL
!      *************************************************************************
       IF(ID.EQ.'UNIX') THEN
         UNIXNAME=VAL
       ELSE IF(ID.EQ.'HOST') THEN
         HOST=VAL
       ELSE
         CALL ERROR$MSG('ID NOT RECOGNIZED')
         CALL ERROR$CHVAL('ID',ID)
         CALL ERROR$STOP('IPI$SETCH')
       END IF
       RETURN
       END
!
!      ..1.........2.........3.........4.........5.........6.........7.........8
       SUBROUTINE IPI$SETI4(ID,VAL)
       USE IPISOCKET_MODULE, ONLY : PORT
       IMPLICIT NONE
       CHARACTER(*),INTENT(IN) :: ID
       INTEGER(4)  ,INTENT(IN) :: VAL
!      *************************************************************************
       IF(ID.EQ.'PORT') THEN
         PORT=VAL
       ELSE
         CALL ERROR$MSG('ID NOT RECOGNIZED')
         CALL ERROR$CHVAL('ID',ID)
         CALL ERROR$STOP('IPI$SETI4')
       END IF
       RETURN
       END
!
!      ..1.........2.........3.........4.........5.........6.........7.........8
       SUBROUTINE IPI$SETR8(ID,VAL)
       USE IPISOCKET_MODULE, ONLY : TIMEOUT
       IMPLICIT NONE
       CHARACTER(*),INTENT(IN) :: ID
       REAL(8)     ,INTENT(IN) :: VAL
!      *************************************************************************
       IF(ID.EQ.'TIMEOUT') THEN
         TIMEOUT=VAL
       ELSE
         CALL ERROR$MSG('ID NOT RECOGNIZED')
         CALL ERROR$CHVAL('ID',ID)
         CALL ERROR$STOP('IPI$SETR8')
       END IF
       RETURN
       END
!
!      ..1.........2.........3.........4.........5.........6.........7.........8
       SUBROUTINE IPI$ADDRESS(TEXT)
!      ** THE ADDRESS FOR THE REPORT ********************************************
       USE IPISOCKET_MODULE, ONLY : UNIXNAME,HOST,PORT
       IMPLICIT NONE
       CHARACTER(*),INTENT(OUT) :: TEXT
       IF(LEN_TRIM(UNIXNAME).GT.0) THEN
         TEXT='UNIX SOCKET /tmp/ipi_'//TRIM(UNIXNAME)
       ELSE
         WRITE(TEXT,FMT='("INET ",A,":",I0)')TRIM(HOST),PORT
       END IF
       RETURN
       END
!
!      ..1.........2.........3.........4.........5.........6.........7.........8
       SUBROUTINE IPI$CONNECT()
!      *************************************************************************
!      **  CONNECTS TO THE SERVER. A UNIX SOCKET IS /TMP/IPI_<UNIX> AS IN     **
!      **  I-PI AND ASE. RETRIES UNTIL THE SERVER LISTENS OR TIMEOUT EXPIRES. **
!      *************************************************************************
       USE IPISOCKET_MODULE
       IMPLICIT NONE
       INTEGER(C_INT8_T)  :: ADDR(110)
       INTEGER(4)         :: LADDR,LAYOUT,I,J,IP(4),IOS,NTRY
       INTEGER(C_INT)     :: FD,RC,DOMAIN
       CHARACTER(256)     :: PATH
       CHARACTER(64)      :: H
       REAL(8)            :: WAITED
!      *************************************************************************
       IF(TCONNECTED) RETURN
       IF(LEN_TRIM(UNIXNAME).GT.0) THEN
         DOMAIN=AF_UNIX
         PATH='/tmp/ipi_'//TRIM(UNIXNAME)
         IF(LEN_TRIM(PATH).GT.100) THEN
           CALL ERROR$MSG('SOCKET: UNIX SOCKET NAME TOO LONG')
           CALL ERROR$CHVAL('PATH',PATH)
           CALL ERROR$STOP('IPI$CONNECT')
         END IF
       ELSE
         DOMAIN=AF_INET
         H=HOST
         IF(H.EQ.'localhost'.OR.H.EQ.'LOCALHOST') H='127.0.0.1'
         DO I=1,LEN_TRIM(H)
           IF(H(I:I).EQ.'.') H(I:I)=' '
         ENDDO
         READ(H,*,IOSTAT=IOS)IP
         IF(IOS.NE.0.OR.ANY(IP.LT.0).OR.ANY(IP.GT.255)) THEN
           CALL ERROR$MSG('SOCKET: HOST MUST BE AN IPV4 ADDRESS (E.G. 127.0.0.1) OR LOCALHOST')
           CALL ERROR$CHVAL('HOST',HOST)
           CALL ERROR$STOP('IPI$CONNECT')
         END IF
       END IF
!
!      == TRY BOTH ADDRESS LAYOUTS, AND RETRY WHILE THE SERVER IS NOT UP =====
       WAITED=0.D0
       NTRY=0
       DO
         NTRY=NTRY+1
         DO LAYOUT=1,2
           ADDR=0
           IF(DOMAIN.EQ.AF_UNIX) THEN
             LADDR=2+LEN_TRIM(PATH)+1
             DO J=1,LEN_TRIM(PATH)
               ADDR(2+J)=INT(ICHAR(PATH(J:J)),C_INT8_T)
             ENDDO
           ELSE
             LADDR=16
             ADDR(3)=INT(IBITS(PORT,8,8),C_INT8_T)    ! PORT, NETWORK BYTE ORDER
             ADDR(4)=INT(IBITS(PORT,0,8),C_INT8_T)
             DO J=1,4
               ADDR(4+J)=INT(IP(J),C_INT8_T)
             ENDDO
           END IF
           IF(LAYOUT.EQ.1) THEN       ! MACOS/BSD: LENGTH, FAMILY
             ADDR(1)=INT(LADDR,C_INT8_T)
             ADDR(2)=INT(DOMAIN,C_INT8_T)
           ELSE                        ! LINUX: 16-BIT FAMILY, LITTLE ENDIAN
             ADDR(1)=INT(DOMAIN,C_INT8_T)
             ADDR(2)=0
           END IF
           FD=C_SOCKET(DOMAIN,SOCK_STREAM,0_C_INT)
           IF(FD.LT.0) THEN
             CALL ERROR$MSG('SOCKET: SOCKET() FAILED')
             CALL ERROR$STOP('IPI$CONNECT')
           END IF
           RC=C_CONNECT(FD,ADDR,INT(LADDR,C_INT32_T))
           IF(RC.EQ.0) THEN
             SOCKFD=FD
             TCONNECTED=.TRUE.
             STATE='READY'
             RETURN
           END IF
           RC=C_CLOSE(FD)
         ENDDO
         IF(WAITED.GE.TIMEOUT) EXIT
         RC=C_USLEEP(500000_C_INT32_T)
         WAITED=WAITED+0.5D0
       ENDDO
       CALL ERROR$MSG('SOCKET: COULD NOT CONNECT TO THE SERVER')
       IF(DOMAIN.EQ.AF_UNIX) THEN
         CALL ERROR$CHVAL('UNIX SOCKET',PATH)
       ELSE
         CALL ERROR$CHVAL('HOST',HOST)
         CALL ERROR$I4VAL('PORT',PORT)
       END IF
       CALL ERROR$R8VAL('WAITED [S]',WAITED)
       CALL ERROR$STOP('IPI$CONNECT')
       END
!
!      ..1.........2.........3.........4.........5.........6.........7.........8
       SUBROUTINE IPI$EXCHANGE(TRESULT,NAT,E,F,VIRIAL,EXTRA,TEXIT,H,R)
!      *************************************************************************
!      **  WITH TRESULT, OFFERS ENERGY, FORCES AND VIRIAL OF THE LAST          **
!      **  GEOMETRY TO THE SERVER. THEN SERVES THE SERVER UNTIL IT SENDS THE   **
!      **  NEXT GEOMETRY (H, R; TEXIT=F) OR ENDS THE RUN (TEXIT=T). EXTRA IS   **
!      **  SENT AS THE FREE-FORM STRING OF THE RESULT (A SHORT JSON RECORD).   **
!      **  H(:,I) IS LATTICE VECTOR I, R(:,IAT) THE CARTESIAN POSITIONS [BOHR].**
!      *************************************************************************
       USE IPISOCKET_MODULE
       IMPLICIT NONE
       LOGICAL(4),INTENT(IN)  :: TRESULT
       INTEGER(4),INTENT(IN)  :: NAT
       REAL(8)   ,INTENT(IN)  :: E
       REAL(8)   ,INTENT(IN)  :: F(3,NAT)
       REAL(8)   ,INTENT(IN)  :: VIRIAL(3,3)
       CHARACTER(*),INTENT(IN):: EXTRA
       LOGICAL(4),INTENT(OUT) :: TEXIT
       REAL(8)   ,INTENT(OUT) :: H(3,3)
       REAL(8)   ,INTENT(OUT) :: R(3,NAT)
       CHARACTER(12)          :: MSG
       REAL(8)                :: X(9)
       INTEGER(4)             :: N,IBEAD,NB,I
       INTEGER(C_INT8_T)      :: BX(MAX(1,LEN_TRIM(EXTRA)))
       INTEGER(C_INT8_T),ALLOCATABLE :: B(:)
       LOGICAL(4)             :: TCLOSED
!      *************************************************************************
       TEXIT=.FALSE.
       H=0.D0
       R=0.D0
       IF(.NOT.TCONNECTED) CALL IPI$CONNECT()
       IF(TRESULT) STATE='HAVEDATA'
       DO
         CALL IPI_RECVMSG(MSG)
         IF(MSG.EQ.'STATUS') THEN
           CALL IPI_SENDMSG(STATE)
         ELSE IF(MSG.EQ.'INIT') THEN
           CALL IPI_RECVI4(IBEAD)
           CALL IPI_RECVI4(NB)
           IF(NB.GT.0) THEN
             ALLOCATE(B(NB))
             CALL IPI_RECVBYTES(B,NB,TCLOSED)
             DEALLOCATE(B)
             IF(TCLOSED) CALL IPI_LOST('IPI$EXCHANGE')
           END IF
           STATE='READY'
         ELSE IF(MSG.EQ.'POSDATA') THEN
           CALL IPI_RECVR8(X,9)
           H=TRANSPOSE(RESHAPE(X,(/3,3/)))   ! ROW-MAJOR MATRIX WITH THE LATTICE
!                                              VECTORS AS COLUMNS
           CALL IPI_RECVR8(X,9)                ! INVERSE CELL: NOT NEEDED
           CALL IPI_RECVI4(N)
           IF(N.NE.NAT) THEN
             CALL ERROR$MSG('SOCKET: THE SERVER SENT A DIFFERENT NUMBER OF ATOMS')
             CALL ERROR$I4VAL('#(ATOMS) IN VESPAW',NAT)
             CALL ERROR$I4VAL('#(ATOMS) FROM THE SERVER',N)
             CALL ERROR$STOP('IPI$EXCHANGE')
           END IF
           CALL IPI_RECVR8(R,3*NAT)
           STATE='BUSY'
           RETURN
         ELSE IF(MSG.EQ.'GETFORCE') THEN
           IF(STATE.NE.'HAVEDATA') THEN
             CALL ERROR$MSG('SOCKET: SERVER ASKED FOR FORCES BEFORE SENDING A GEOMETRY')
             CALL ERROR$STOP('IPI$EXCHANGE')
           END IF
           CALL IPI_SENDMSG('FORCEREADY')
           CALL IPI_SENDR8((/E/),1)
           CALL IPI_SENDI4(NAT)
           CALL IPI_SENDR8(F,3*NAT)
           CALL IPI_SENDR8(RESHAPE(TRANSPOSE(VIRIAL),(/9/)),9)
           N=LEN_TRIM(EXTRA)
           IF(N.EQ.0) THEN
             CALL IPI_SENDI4(1)
             CALL IPI_SENDBYTES((/0_C_INT8_T/),1)
           ELSE
             DO I=1,N
               BX(I)=INT(ICHAR(EXTRA(I:I)),C_INT8_T)
             ENDDO
             CALL IPI_SENDI4(N)
             CALL IPI_SENDBYTES(BX,N)
           END IF
           STATE='NEEDINIT'
         ELSE IF(MSG.EQ.'EXIT') THEN
           TEXIT=.TRUE.
           RETURN
         ELSE
           CALL ERROR$MSG('SOCKET: UNKNOWN MESSAGE FROM THE SERVER')
           CALL ERROR$CHVAL('MESSAGE',MSG)
           CALL ERROR$STOP('IPI$EXCHANGE')
         END IF
       ENDDO
       END
!
!      ..1.........2.........3.........4.........5.........6.........7.........8
       SUBROUTINE IPI$CLOSE()
       USE IPISOCKET_MODULE
       IMPLICIT NONE
       INTEGER(C_INT) :: RC
       IF(.NOT.TCONNECTED) RETURN
       RC=C_CLOSE(SOCKFD)
       TCONNECTED=.FALSE.
       SOCKFD=-1
       RETURN
       END
