!.......................................................................
MODULE ERROR_MODULE
!***********************************************************************
!**                                                                   **
!**  NAME: ERROR                                                      **
!**                                                                   **
!**  PURPOSE: COLLECTS AND REPORTS ERROR MESSAGES AND                 **
!**    STOPS THE PROGRAM                                              **
!**                                                                   **
!**  FUNCTIONS:                                                       **
!**    ERROR$MSG(MSG)                                                 **
!**    ERROR$R8VAL(NAME,VAL)                                          **
!**    ERROR$I4VAL(NAME,VAL)                                          **
!**    ERROR$L4VAL(NAME,VAL)                                          **
!**    ERROR$CHVAL(NAME,VAL)                                          **
!**    ERROR$STOP(ROUTINENAME)                                        **
!**    ERROR$NORMALSTOP                                               **
!**    ERROR$OVERFLOW  (SHOUD NOT BE USED)                            **
!**                                                                   **
!**  DEPENDECIES:                                                     **
!**    MPE(MPE$STOPALL,MPE$QUERY)                                     **
!**    FILEHANDLER(FILEHANDLER$UNIT,FILEHANDLER$CLOSEALL)             **
!**                                                                   **
!**  REMARKS:                                                         **
!**    THE DEPENDENCY WITH THE FILEHANDLER CAN CAUSE PROBLEMS         **
!**                                                                   **
!***********************************************************************
INTEGER(4),PARAMETER :: IMESSAGEX=50                                
CHARACTER(82)        :: MESSAGE(IMESSAGEX)                            
INTEGER(4)           :: IMESSAGE=0                                  
INTEGER(4)           :: NFILERR=0                                   
INTEGER(4)           :: NCODE=2                                     
INTEGER(4)           :: ITASK=0                                     
INTEGER(4)           :: NSTOP=0                                     
INTEGER(4)           :: NCALL=0                                     
END MODULE ERROR_MODULE                                             
!                                                                   
!     ..................................................................
      SUBROUTINE ERROR$MSG(MESSAGE_)
!     ******************************************************************
!     ** STORE ERROR MESSAGE                                          **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
!     ******************************************************************
      IMESSAGE=IMESSAGE+1
      IF(IMESSAGE.GT.IMESSAGEX) THEN
        IMESSAGE=IMESSAGE-1
        MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
      ELSE 
        MESSAGE(IMESSAGE)=MESSAGE_
      END IF
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR$OVERFLOW(MESSAGE_,IACTUAL,ITARGET)
!     ******************************************************************
!     ** STORE OVERFLOW MESSAGE                                       **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
      INTEGER(4)  ,INTENT(IN) :: IACTUAL
      INTEGER(4)  ,INTENT(IN) :: ITARGET
!     ******************************************************************
      IMESSAGE=IMESSAGE+1
      IF(IMESSAGE.GT.IMESSAGEX-1) THEN
        IMESSAGE=IMESSAGE-1
        MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
      ELSE 
        WRITE(MESSAGE(IMESSAGE),FMT='("VARIABLE ",A," OUT OF RANGE")') &
     &         MESSAGE_
        IMESSAGE=IMESSAGE+1
        WRITE(MESSAGE(IMESSAGE),FMT='("ACTUAL VALUE ",I10' &
     &        //'," MAXIMUM ALLOWED ",I10)')IACTUAL,ITARGET
      END IF
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR$C8VAL(MESSAGE_,C8VAL)
!     ******************************************************************
!     ** STORE MESSAGE WITH DOUBLE PRECISION VALUE                    **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
      COMPLEX(8)  ,INTENT(IN) :: C8VAL
!     ******************************************************************
      IMESSAGE=IMESSAGE+1
      IF(IMESSAGE.GT.IMESSAGEX-1) THEN
        IMESSAGE=IMESSAGE-1
        MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
      ELSE 
        WRITE(MESSAGE(IMESSAGE),FMT='("VARIABLE ",A' &
     &       //'," HAS THE VALUE (",E20.10,",",E20.10,")")')MESSAGE_,C8VAL
      END IF
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR$R8VAL(MESSAGE_,R8VAL)
!     ******************************************************************
!     ** STORE MESSAGE WITH DOUBLE PRECISION VALUE                    **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
      REAL(8)     ,INTENT(IN) :: R8VAL
!     ******************************************************************
      IMESSAGE=IMESSAGE+1
      IF(IMESSAGE.GT.IMESSAGEX-1) THEN
        IMESSAGE=IMESSAGE-1
        MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
      ELSE 
        WRITE(MESSAGE(IMESSAGE),FMT='("VARIABLE ",A' &
     &        //'," HAS THE VALUE ",E20.10)')MESSAGE_,R8VAL
      END IF
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR$I4VAL(MESSAGE_,I4VAL)
!     ******************************************************************
!     ** STORE MESSAGE WITH INTEGER VALUE                             **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
      INTEGER(4)  ,INTENT(IN) :: I4VAL
!     ******************************************************************
      IMESSAGE=IMESSAGE+1
      IF(IMESSAGE.GT.IMESSAGEX-1) THEN
        IMESSAGE=IMESSAGE-1
        MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
      ELSE 
        WRITE(MESSAGE(IMESSAGE),FMT='("VARIABLE ",A' &
     &        //'," HAS THE VALUE ",I10)')MESSAGE_,I4VAL
      END IF
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR$L4VAL(MESSAGE_,L4VAL)
!     ******************************************************************
!     ** STORE MESSAGE WITH INTEGER VALUE                             **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
      LOGICAL(4)  ,INTENT(IN) :: L4VAL
!     ******************************************************************
      IMESSAGE=IMESSAGE+1
      IF(IMESSAGE.GT.IMESSAGEX-1) THEN
        IMESSAGE=IMESSAGE-1
        MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
      ELSE 
        WRITE(MESSAGE(IMESSAGE),FMT='("VARIABLE ",A' &
     &        //'," HAS THE VALUE ",L7)')MESSAGE_,L4VAL
      END IF
      RETURN
      END
! 
!     ..................................................................
      SUBROUTINE ERROR$CHVAL(MESSAGE_,CHVAL)
!     ******************************************************************
!     ** STORE MESSAGE WITH CHARACTER VALUE                           **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
      CHARACTER(*),INTENT(IN) :: CHVAL
      INTEGER(4)              :: MAXLEN
      INTEGER(4)              :: I1,I2
      LOGICAL(4)              :: TFIRST
!     ******************************************************************
      TFIRST=.TRUE.
      MAXLEN=LEN(TRIM(CHVAL))+LEN(TRIM(MESSAGE_))+25
      IF(MAXLEN.LE.82) THEN
        IMESSAGE=IMESSAGE+1
        IF(IMESSAGE.GT.IMESSAGEX-1) THEN
          IMESSAGE=IMESSAGE-1
          MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
          RETURN
        end if
        WRITE(MESSAGE(IMESSAGE),FMT='("VARIABLE ",A' &
     &          //'," HAS THE VALUE ",A)')TRIM(MESSAGE_),TRIM(CHVAL)
      ELSE
        MAXLEN=LEN(TRIM(CHVAL))
        I1=1
        I2=0
        DO WHILE(I2.LT.MAXLEN)
          IMESSAGE=IMESSAGE+1
          IF(IMESSAGE.GT.IMESSAGEX-1) THEN
            IMESSAGE=IMESSAGE-1
            MESSAGE(IMESSAGE)='TOO MANY ERROR MESSAGE IN ERROR'
            RETURN
          ELSE 
            IF(TFIRST) THEN
              TFIRST=.FALSE.
              I2=82-LEN(TRIM(MESSAGE_))-25
              I2=MIN(I2,MAXLEN)
              I2=MAX(0,I2)
              MESSAGE(IMESSAGE)='VARIABLE '//TRIM(MESSAGE_)//' HAS THE VALUE '//CHVAL(I1:I2)
              I1=I2+1
            ELSE
              I2=I1-1+82
              I2=MIN(I2,MAXLEN)
              MESSAGE(IMESSAGE)=CHVAL(I1:I2)
              I1=I2+1
            END IF
          END IF
        ENDDO
      END IF
      RETURN
      END
!
!     ..................................................................
      recursive SUBROUTINE ERROR$STOP(MESSAGE_)
!     ******************************************************************
!     **  WRITE ERROR MESSAGE, FLUSH FILES AND STOP                   **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: MESSAGE_
      INTEGER(4)              :: NTASKNUM
      INTEGER(4)              :: NTASKID
      INTEGER(4)              :: NFILO
      INTEGER(4)              :: I
      CHARACTER(8)            :: CODE
      CHARACTER(400)          :: FIX
!     ******************************************************************
      CODE=' '
      FIX=' '
      NTASKNUM=1
      NTASKID=1
!     __ CATCHES ADDITIONAL ERRORS OCCURING DURING STOPPING
      NCALL=NCALL+1
!
!     ==================================================================
!     == WRITE ERROR MESSAGE ON STANDARD ERROR                        ==
!     ==================================================================
      IF(NCALL.LE.2) THEN
        NFILERR=0
        DO I=1,IMESSAGE
          WRITE(NFILERR,FMT='(A)')TRIM(MESSAGE(I))
        ENDDO
        WRITE(NFILERR,FMT='("STOP IN ",A)')TRIM(MESSAGE_)
        CALL MPE$QUERY('~',NTASKNUM,NTASKID)
        IF(NTASKNUM.GT.1) THEN
          WRITE(NFILERR,FMT='("PROCESSOR REQUESTING STOP: ",I3' &
     &                    //'," OF ",I3)')NTASKID,NTASKNUM
        END IF
!       == ERROR CATALOG: CODE, MEANING AND REMEDY (SEE ERROR_LOOKUP) =====
        CALL ERROR_LOOKUP(MESSAGE_,CODE,NCODE,FIX)
        CALL ERROR_WRITEREPORT(NFILERR,MESSAGE_,CODE,FIX)
      END IF
!
!     ================================================================
!     == WRITE ERROR MESSAGE ON PROTOCOLL                           ==
!     ================================================================
      IF(NCALL.LE.1) THEN
        CALL FILEHANDLER$UNIT('PROT',NFILO) 
        DO I=1,IMESSAGE
          WRITE(NFILO,FMT='(A)')TRIM(MESSAGE(I))
        ENDDO
        WRITE(NFILO,FMT='("STOP IN ",A)')TRIM(MESSAGE_)
        IF(NTASKNUM.GT.1) THEN
          WRITE(NFILO,FMT='("PROCESSOR REQUESTING STOP: ",I3' &
     &         //'," OF ",I3)')NTASKID,NTASKNUM
        END IF
        CALL ERROR_WRITEREPORT(NFILO,MESSAGE_,CODE,FIX)
        CALL ERROR_CRASHREPORT(MESSAGE_,CODE,NTASKID,NTASKNUM)
      END IF
!
!     ================================================================
!     == FLUSH ALL FILES                                            ==
!     ================================================================
!      CALL FLUSH_(6)
!      DO I=1000,1100
!        CALL FLUSH_(I)
!      ENDDO
!
!     ================================================================
!     == STOP                                                       ==
!     ================================================================
      IF(NCALL.LE.3) THEN
        CALL FILEHANDLER$CLOSEALL
      END IF
      CALL MPE$STOPALL(NCODE)
      STOP 'ERROR STOP'
      END
!
!     ..................................................................
      SUBROUTINE ERROR$NORMALSTOP
!     ******************************************************************
!     **  WRITE ERROR MESSAGE, FLUSH FILES AND STOP                   **
!     ******************************************************************
      CALL FILEHANDLER$CLOSEALL
      CALL MPE$EXIT
      STOP 'NORMAL STOP'
      END
!
!     ..................................................................
      LOGICAL(4) FUNCTION ERROR_HAS(PATTERN)
!     ******************************************************************
!     **  .TRUE. IF ONE OF THE STORED MESSAGE LINES CONTAINS PATTERN   **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: PATTERN
      INTEGER(4)              :: I
!     ******************************************************************
      ERROR_HAS=.FALSE.
      DO I=1,IMESSAGE
        IF(INDEX(MESSAGE(I),PATTERN).GT.0) THEN
          ERROR_HAS=.TRUE.
          RETURN
        END IF
      ENDDO
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR_LOOKUP(ROUTINE,CODE,IEXIT,FIX)
!     ******************************************************************
!     **  ERROR CATALOG: IDENTIFIES A STOP BY THE ROUTINE NAME AND THE **
!     **  MESSAGE TEXT AND RETURNS A CODE, THE EXIT STATUS AND WHAT TO **
!     **  DO. CATEGORIES AND EXIT STATUS:                             **
!     **    INP INPUT 2, RST RESTART FILE 2, SET PAW SETUP 3,          **
!     **    SCF CONVERGENCE OR NUMERICS 4, RES RESOURCES/FILES 5.      **
!     **  A STOP WITHOUT CATALOG ENTRY KEEPS EXIT STATUS 2 AND GETS A  **
!     **  CRASH REPORT. THE CODES ARE LISTED IN DOCS/ERRORS.MD.         **
!     ******************************************************************
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN)  :: ROUTINE
      CHARACTER(*),INTENT(OUT) :: CODE
      INTEGER(4)  ,INTENT(OUT) :: IEXIT
      CHARACTER(*),INTENT(OUT) :: FIX
      LOGICAL(4)  ,EXTERNAL    :: ERROR_HAS
      CHARACTER(64)            :: R
!     ******************************************************************
      R=ADJUSTL(ROUTINE)
      CODE=' '
      IEXIT=2
      FIX=' '
!
!     == INPUT ======================================================
      IF(R.EQ.'READIN_MERMIN'.AND.ERROR_HAS('SAFEORTHO=F')) THEN
        CODE='INP-101'
        FIX='SET SAFEORTHO=F IN !CONTROL!PSIDYN (WITH MERMIN OCCUPATIONS' &
     &    //' THE STATES MUST BE EIGENSTATES).'
      ELSE IF(R.EQ.'READIN_DFTTYPEFROMNAME') THEN
        CODE='INP-102'
        FIX='CHECK TYPE IN !CONTROL!DFT, E.G. ''PBE'', ''PBESOL'',' &
     &    //' ''SCAN'' (WITH TSCANDELOC=T) OR A NUMBER; SEE THE MANUAL.'
      ELSE IF(R.EQ.'WAVES_FOCKCHECK'.AND.ERROR_HAS('GAMMASUPER')) THEN
        CODE='INP-103'
        FIX='REMOVE GAMMASUPER=T FROM !CONTROL!DFT; THE STANDARD' &
     &    //' GAMMA-POINT STORAGE WORKS WITH HYBRIDS.'
      ELSE IF(R.EQ.'STRCIN_OCCUP'.AND.ERROR_HAS('SPIN[HBAR]')) THEN
        CODE='INP-104'
        FIX='A SPIN MOMENT NEEDS NSPIN=2 (COLLINEAR) IN' &
     &    //' !STRUCTURE!OCCUPATIONS; NSPIN=3 TAKES NO SPIN[HBAR].'
      ELSE IF(R.EQ.'STRCIN_ATOM'.AND.ERROR_HAS('NO SPECIES')) THEN
        CODE='INP-105'
        FIX='AN ATOM NAME MUST START WITH THE NAME OF ITS !SPECIES,' &
     &    //' E.G. SPECIES ''SI'' AND ATOMS ''SI1'', ''SI2''.'
      ELSE IF(R.EQ.'STRCIN_ATOM'.AND.ERROR_HAS('MUST BE DIFFERENT')) THEN
        CODE='INP-106'
        FIX='GIVE EVERY !ATOM A DIFFERENT NAME.'
      ELSE IF(R(1:14).EQ.'STRCIN_LATTICE') THEN
        CODE='INP-107'
        FIX='ADD !STRUCTURE!LATTICE T= A1 A2 A3 !END (NINE NUMBERS,' &
     &    //' IN UNITS OF LUNIT).'
      ELSE IF(R.EQ.'STRCIN'.AND.ERROR_HAS('MUTUALLY EXCLUSIVE')) THEN
        CODE='INP-108'
        FIX='GIVE EITHER LUNIT (BOHR) OR LUNIT[AA] IN' &
     &    //' !STRUCTURE!GENERIC, NOT BOTH.'
      ELSE IF(R.EQ.'STRCIN_KPOINT') THEN
        CODE='INP-109'
        FIX='CHECK !STRUCTURE!KPOINTS: DIV=N1 N2 N3 WITH POSITIVE' &
     &    //' INTEGERS, OR R=, NOT BOTH.'
      ELSE IF(R.EQ.'READIN_FILES') THEN
        CODE='INP-110'
        FIX='EVERY !CONTROL!FILES!FILE NEEDS ID= AND NAME=.'
      ELSE IF((R.EQ.'DYNOCC_MERMIN'.AND.ERROR_HAS('BANDS')).OR. &
     &        R.EQ.'DYNOCC_INIOCCBYNUMBER') THEN
        CODE='INP-111'
        FIX='TOO FEW BANDS: INCREASE EMPTY IN !STRUCTURE!OCCUPATIONS.'
      ELSE IF(R.EQ.'STRCIN_SPECIES'.AND.ERROR_HAS('NPRO')) THEN
        CODE='INP-112'
        FIX='ADD NPRO= (PROJECTORS PER S P D CHANNEL, E.G. NPRO=2 2 1)' &
     &    //' TO THE !SPECIES BLOCK.'
      ELSE IF(R.EQ.'READIN_DFT'.AND.ERROR_HAS('ANGULARXC')) THEN
        CODE='INP-113'
        FIX='ANGULARXC MUST BE ''EXACT'' OR ''TAYLOR''.'
      ELSE IF(R.EQ.'BUFFER$READ'.AND.ERROR_HAS('BLOCK STRUCTURE')) THEN
        CODE='INP-114'
        FIX='EVERY !BLOCK NEEDS EXACTLY ONE !END. AN EXTRA OR MISSING' &
     &    //' !END IN THE .CNTL OR .STRC FILE; ''VESPAW CHECK FILE.CNTL''' &
     &    //' SHOWS THE LINE.'
      ELSE IF(R.EQ.'ATOMLIB$SCNTLLOOKUPONE'.AND. &
     &        ERROR_HAS('NOT RECOGNIZED')) THEN
        CODE='INP-115'
        FIX='TYPE IN !SPECIES!AUGMENT MUST BE ''NDLSS'', ''HBS'' OR' &
     &    //' ''KERKER''.'
!
!     == RESTART FILE ===============================================
      ELSE IF((R.EQ.'RESTART$CHECK'.OR.R.EQ.'RESTART$SKIP') &
     &        .AND.ERROR_HAS('CORRUPTED')) THEN
        CODE='RST-201'
        FIX='THE RESTART FILE IS INCOMPLETE (A RUN STOPPED WHILE' &
     &    //' WRITING IT, OR THE DISK WAS FULL). START WITH START=T,' &
     &    //' OR USE A COPY OF AN EARLIER RESTART FILE.'
      ELSE IF(R.EQ.'READRESTART') THEN
        CODE='RST-202'
        FIX='NOT A VESPAW RESTART FILE. CHECK THE FILE OR START WITH' &
     &    //' START=T.'
      ELSE IF(R(1:12).EQ.'WAVES_READPS'.AND.(ERROR_HAS('K-POINT').OR. &
     &        ERROR_HAS('KPOINT'))) THEN
        CODE='RST-203'
        FIX='THE K-POINT MESH DIFFERS FROM THE RESTART FILE. KEEP THE' &
     &    //' MESH OR START WITH START=T.'
      ELSE IF(R(1:12).EQ.'WAVES_READPS'.AND.ERROR_HAS('GAMMASUPER')) THEN
        CODE='RST-204'
        FIX='THE RESTART FILE IS NOT FROM A GAMMA-POINT RUN. USE' &
     &    //' GAMMASUPER=F OR START=T.'
      ELSE IF(R(1:12).EQ.'WAVES_READPS'.AND.ERROR_HAS('TRANSFORMATION')) THEN
        CODE='RST-205'
        FIX='THE RESTART FILE HAS A DIFFERENT SPIN TREATMENT OR' &
     &    //' STORAGE THAT CANNOT BE CONVERTED. START WITH START=T.'
!
!     == PAW SETUPS =================================================
      ELSE IF(ERROR_HAS('OMAT NOT POSITIVE DEFINITE')) THEN
        CODE='SET-301'
        IEXIT=3
        FIX='THE PAW SETUP HAS NEGATIVE-NORM STATES. USE ANOTHER' &
     &    //' SETUP FROM VESPAW_POT (SEE VESPAW_POT/AUDIT.MD) OR' &
     &    //' CHANGE THE MATCHING RADII RCL.'
      ELSE IF(R.EQ.'SETUP_PAWDENSITY'.OR.R(1:12).EQ.'SETUP_NEWPRO' &
     &        .OR.R(1:11).EQ.'SETUP_OUTER') THEN
        CODE='SET-302'
        IEXIT=3
        FIX='THE CONSTRUCTION OF A PAW SETUP FAILED. CHECK THE' &
     &    //' !AUGMENT PARAMETERS OF THE SPECIES, OR USE A SETUP FROM' &
     &    //' VESPAW_POT (SEE VESPAW_POT/AUDIT.MD).'
!
!     == CONVERGENCE AND NUMERICS ===================================
      ELSE IF(R(1:10).EQ.'LIB_LAPACK'.OR.R(1:12).EQ.'LAPACK_ZHEGV' &
     &        .OR.R.EQ.'LIB$GENERALEIGENVALUEC8') THEN
        CODE='SCF-401'
        IEXIT=4
        FIX='A SUBSPACE MATRIX IS SINGULAR OR NOT A NUMBER: THE WAVE' &
     &    //' FUNCTIONS BECAME LINEARLY DEPENDENT OR DIVERGED. RESTART' &
     &    //' FROM THE LAST RESTART FILE WITH SAFEORTHO=T, A SMALLER' &
     &    //' TIME STEP, OR ANOTHER OPTIMIZER (DAV, RMM). FROM A COLD' &
     &    //' START, CONVERGE PBE FIRST.'
      ELSE IF(R.EQ.'DYNOCC_MERMIN'.AND.ERROR_HAS('NOT CONVERGED')) THEN
        CODE='SCF-402'
        IEXIT=4
        FIX='THE FERMI LEVEL COULD NOT BE FOUND. CHECK CHARGE, SPIN' &
     &    //' AND THE NUMBER OF BANDS (EMPTY).'
      ELSE IF(R.EQ.'DYNOCC__PROPAGATE'.AND.ERROR_HAS('EXTREME VALUES')) THEN
        CODE='SCF-403'
        IEXIT=4
        FIX='A BAND ENERGY IS FAR OUTSIDE THE PHYSICAL RANGE. A VALUE' &
     &    //' THOUSANDS OF HARTREE BELOW THE VALENCE IS A GHOST STATE OF' &
     &    //' A SETUP: USE ANOTHER SETUP (VESPAW_POT/AUDIT.MD). A NAN OR' &
     &    //' DIVERGING VALUE AFTER SOME ITERATIONS: RESTART WITH A' &
     &    //' SMALLER TIME STEP OR ANOTHER OPTIMIZER.'
      ELSE IF(R.EQ.'PROTREPORT$GHOSTCHECK') THEN
        CODE='SCF-404'
        IEXIT=4
        FIX='THE CONVERGED STATE HAS OCCUPIED BANDS FAR BELOW ANY ATOMIC' &
     &    //' VALENCE LEVEL: IT COLLAPSED INTO A GHOST STATE OF A SETUP.' &
     &    //' THE ENERGY IS NOT PHYSICAL. USE THE RECOMMENDED SETUP' &
     &    //' (VESPAW_POT/RECOMMENDED.TXT) OR ANOTHER ONE (AUDIT.MD).'
      ELSE IF(R.EQ.'ATOMS__INITIALIZE'.AND.ERROR_HAS('WAVE FUNCTION MASS')) THEN
        CODE='INP-116'
        IEXIT=2
        FIX='THE WAVE-FUNCTION MASS DRAGGED BY A LIGHT ATOM (USUALLY H)' &
     &    //' EXCEEDS 70% OF ITS MASS. THE DEFAULT MASS GROWS AS 10*DT**2:' &
     &    //' REDUCE DT IN !CONTROL!GENERIC, SET A SMALLER MPSI IN' &
     &    //' !CONTROL!PSIDYN, OR GIVE THE ATOM A LARGER MASS (M= IN !SPECIES).'
      ELSE IF(R.EQ.'WAVES_ORTHO_X'.AND.ERROR_HAS('ORTHOGONALIZATION')) THEN
        CODE='SCF-406'
        IEXIT=4
        FIX='THE WAVE FUNCTIONS COULD NOT BE ORTHONORMALIZED: THE WAVE-' &
     &    //'FUNCTION DYNAMICS DIVERGED. USE THE VARIATIONAL SCF (OPTIMIZER=' &
     &    //'''DAV'' MIXER=''VARIATIONAL''), OR FOR DAMPED DYNAMICS A SMALLER' &
     &    //' DT AT THE SAME MPSI, A LARGER FRIC, OR SAFEORTHO=F FOR THE' &
     &    //' FIRST 5 TO 10 STEPS.'
      ELSE IF(R.EQ.'PROTREPORT$ITERATION') THEN
        CODE='SCF-405'
        IEXIT=4
        FIX='THE TOTAL ENERGY BECAME NOT A NUMBER. RESTART FROM THE LAST' &
     &    //' RESTART FILE WITH A SMALLER TIME STEP, SAFEORTHO=T OR' &
     &    //' ANOTHER OPTIMIZER (DAV). FROM A COLD START, CONVERGE PBE' &
     &    //' FIRST OR USE STARTWAVE=''ATOMIC''.'
!
!     == RESOURCES AND FILES ========================================
      ELSE IF(R(1:11).EQ.'FILEHANDLER') THEN
        CODE='RES-501'
        IEXIT=5
        FIX='A FILE COULD NOT BE OPENED OR CLOSED. CHECK THAT THE' &
     &    //' DIRECTORY EXISTS AND IS WRITABLE, THE DISK SPACE, AND' &
     &    //' THAT NO OTHER RUN USES THE SAME FILES.'
      END IF
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR_WRITEREPORT(NFIL,ROUTINE,CODE,FIX)
!     ******************************************************************
!     **  UNIFORM ERROR REPORT BLOCK (STDERR AND PROTOCOL)             **
!     ******************************************************************
      IMPLICIT NONE
      INTEGER(4)  ,INTENT(IN) :: NFIL
      CHARACTER(*),INTENT(IN) :: ROUTINE
      CHARACTER(*),INTENT(IN) :: CODE
      CHARACTER(*),INTENT(IN) :: FIX
      INTEGER(4)              :: I1,I2,L
!     ******************************************************************
      WRITE(NFIL,FMT='(72("="))')
      IF(CODE.NE.' ') THEN
        WRITE(NFIL,FMT='("VESPAW ERROR ",A," (STOP IN ",A,")")') &
     &        TRIM(CODE),TRIM(ROUTINE)
!       __ WRAP THE REMEDY AT ABOUT 70 CHARACTERS
        L=LEN_TRIM(FIX)
        I1=1
        DO WHILE(I1.LE.L)
          I2=MIN(L,I1+67)
          IF(I2.LT.L) THEN
            DO WHILE(I2.GT.I1+30.AND.FIX(I2:I2).NE.' ')
              I2=I2-1
            ENDDO
          END IF
          IF(I1.EQ.1) THEN
            WRITE(NFIL,FMT='("WHAT TO DO: ",A)')TRIM(FIX(I1:I2))
          ELSE
            WRITE(NFIL,FMT='("            ",A)')TRIM(FIX(I1:I2))
          END IF
          I1=I2+1
          DO WHILE(I1.LE.L.AND.FIX(I1:I1).EQ.' ')
            I1=I1+1
          ENDDO
        ENDDO
        WRITE(NFIL,FMT='("ALL ERROR CODES: ERRORS.MD IN THE DOCUMENTATION")')
      ELSE
        WRITE(NFIL,FMT='("VESPAW STOPPED IN ",A," (NO CATALOG ENTRY)")') &
     &        TRIM(ROUTINE)
        WRITE(NFIL,FMT='("IF THE INPUT IS CORRECT THIS MAY BE A BUG: PLEASE")')
        WRITE(NFIL,FMT='("OPEN AN ISSUE AND ATTACH THE .CRASH FILE WRITTEN")')
        WRITE(NFIL,FMT='("NEXT TO THE .PROT FILE.")')
      END IF
      WRITE(NFIL,FMT='(72("="))')
      RETURN
      END
!
!     ..................................................................
      SUBROUTINE ERROR_CRASHREPORT(ROUTINE,CODE,NTASKID,NTASKNUM)
!     ******************************************************************
!     **  WRITES ROOT.CRASH (ROOT.CRASH_<TASK> UNDER MPI) FOR A STOP   **
!     **  WITHOUT CATALOG ENTRY: MESSAGES, ROUTINE, VERSION, BUILD,    **
!     **  AND THE CALL HISTORY IF TRACING IS ON (!CONTROL!GENERIC      **
!     **  TRACE=T).                                                    **
!     ******************************************************************
      USE ERROR_MODULE
      IMPLICIT NONE
      CHARACTER(*),INTENT(IN) :: ROUTINE
      CHARACTER(*),INTENT(IN) :: CODE
      INTEGER(4)  ,INTENT(IN) :: NTASKID,NTASKNUM
      CHARACTER(512)          :: PROTNAME,NAME
      CHARACTER(256)          :: VAL
      CHARACTER(8)            :: DATE
      CHARACTER(10)           :: TIME
      INTEGER(4)              :: NFIL,I,IOS
!     ******************************************************************
      IF(CODE.NE.' ') RETURN
      PROTNAME=' '
      CALL FILEHANDLER$FILENAME('PROT',PROTNAME)
      IF(LEN_TRIM(PROTNAME).EQ.0) RETURN
      I=INDEX(PROTNAME,'.',BACK=.TRUE.)
      IF(I.GT.1) THEN
        NAME=PROTNAME(1:I-1)//'.crash'
      ELSE
        NAME=TRIM(PROTNAME)//'.crash'
      END IF
      IF(NTASKNUM.GT.1) WRITE(NAME,FMT='(A,"_",I0)')TRIM(NAME),NTASKID
      OPEN(NEWUNIT=NFIL,FILE=TRIM(NAME),STATUS='REPLACE',ACTION='WRITE' &
     &    ,IOSTAT=IOS)
      IF(IOS.NE.0) RETURN
      CALL DATE_AND_TIME(DATE,TIME)
      WRITE(NFIL,FMT='("VESPAW CRASH REPORT ",A,"-",A,"-",A," ",A,":",A)') &
     &     DATE(1:4),DATE(5:6),DATE(7:8),TIME(1:2),TIME(3:4)
      WRITE(NFIL,FMT='("STOP IN    : ",A)')TRIM(ROUTINE)
      WRITE(NFIL,FMT='("TASK       : ",I0," OF ",I0)')NTASKID,NTASKNUM
      CALL PROVENANCE$GET('VERSION',VAL)
      WRITE(NFIL,FMT='("VERSION    : ",A)')TRIM(VAL)
      CALL PROVENANCE$GET('REVISION',VAL)
      WRITE(NFIL,FMT='("REVISION   : ",A)')TRIM(VAL)
      CALL PROVENANCE$GET('GITSTATE',VAL)
      WRITE(NFIL,FMT='("GIT STATE  : ",A)')TRIM(VAL)
      CALL PROVENANCE$GET('COMPILER',VAL)
      WRITE(NFIL,FMT='("COMPILER   : ",A)')TRIM(VAL)
      CALL PROVENANCE$GET('MPI',VAL)
      WRITE(NFIL,FMT='("MPI        : ",A)')TRIM(VAL)
      WRITE(NFIL,FMT='("PROTOCOL   : ",A)')TRIM(PROTNAME)
      WRITE(NFIL,FMT='("MESSAGES:")')
      DO I=1,IMESSAGE
        WRITE(NFIL,FMT='("  ",A)')TRIM(MESSAGE(I))
      ENDDO
      CALL TRACE$WRITEHISTORY(NFIL)
      WRITE(NFIL,FMT='("PLEASE ATTACH THIS FILE, THE .CNTL AND THE .STRC")')
      WRITE(NFIL,FMT='("TO AN ISSUE AT HTTPS://GITHUB.COM/M-SOTOUDEH/VESPAW")')
      CLOSE(NFIL)
      RETURN
      END
