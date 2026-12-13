!------------------------------------------------------------------------------------
!
!      FILE mod_storm.F
!
!      This file is part of the FUNWAVE-TVD program under the Simplified BSD license
!
!-------------------------------------------------------------------------------------
! 
!    Copyright (c) 2016, FUNWAVE Development Team
!
!    (See http://www.udel.edu/kirby/programs/funwave/funwave.html
!     for Development Team membership)
!
!    All rights reserved.
!
!    FUNWAVE_TVD is free software: you can redistribute it and/or modify
!    it under the terms of the Simplified BSD License as released by
!    the Berkeley Software Distribution (BSD).
!
!    Redistribution and use in source and binary forms, with or without
!    modification, are permitted provided that the following conditions are met:
!
!    1. Redistributions of source code must retain the above copyright notice, this
!       list of conditions and the following disclaimer.
!    2. Redistributions in binary form must reproduce the above copyright notice,
!    this list of conditions and the following disclaimer in the documentation
!    and/or other materials provided with the distribution.
!
!    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
!    ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
!    WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
!    DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
!    ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
!    (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
!    LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
!    ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
!    (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
!    SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
!  
!    The views and conclusions contained in the software and documentation are those
!    of the authors and should not be interpreted as representing official policies,
!    either expressed or implied, of the FreeBSD Project.
!  
!-------------------------------------------------------------------------------------
!
!  METEO is a module to model wind and pressure effects   
!  it can also provide sources for meteo tsunami and landslide 
!
!  HISTORY :
!    05/16/2017  Fengyan Shi
!
!-------------------------------------------------------------------------------------

# if defined (METEO)

MODULE METEO_MODULE
  USE PARAM
  USE GLOBAL,ONLY : Mloc,Nloc,Nghost,Ibeg,Iend,Jbeg,Jend,DX,DY, &
                    H,ETA,ETAx,ETAy,ETAt,HeightMax,MinDepthFrc,ETA0
  USE INPUT_READ
#if defined (PARALLEL)
  USE GLOBAL,ONLY : myid,ier, npx,npy,PX,PY
  USE MPI
# endif
  IMPLICIT NONE
  SAVE

       LOGICAL :: MeteoGausian = .FALSE.
       LOGICAL :: SlideModel = .FALSE.
       LOGICAL :: WindConstantField = .FALSE.
       LOGICAL :: WindForce = .FALSE.
       LOGICAL :: WindHollandModel = .FALSE.
       LOGICAL :: AirPressure = .FALSE.
       LOGICAL :: WindWaveInteraction = .FALSE.
! ---- MeteoGrid: gridded, time-varying pressure input (added) ----
       LOGICAL :: MeteoGrid = .FALSE.
       LOGICAL :: MG_UseFlow = .TRUE.
       CHARACTER(LEN=200) :: METEO_GRID_FILE
       INTEGER :: MG_NX, MG_NY, MG_NT, MG_K
       INTEGER :: MG_CI1, MG_CI2, MG_CJ1, MG_CJ2                ! coarse box used by this rank
       REAL(SP) :: MG_Lon0, MG_Lat0, MG_DLon, MG_DLat          ! pressure grid (SW node, spacing, deg)
       REAL(SP) :: MG_GLon0, MG_GLat0, MG_GDLon, MG_GDLat      ! model grid (cell 1,1 and spacing, deg)
       REAL(SP) :: MG_RhoG
       REAL(SP), DIMENSION(:), ALLOCATABLE :: MG_Times, MG_WX, MG_WY
       INTEGER, DIMENSION(:), ALLOCATABLE :: MG_I0, MG_J0
       LOGICAL, DIMENSION(:), ALLOCATABLE :: MG_InX, MG_InY
       REAL(SP), DIMENSION(:,:), ALLOCATABLE :: MG_PA, MG_PC, MG_VX, MG_VY, MG_PW
       REAL(4), DIMENSION(:,:), ALLOCATABLE :: MG_Buf
       CHARACTER(LEN=200), DIMENSION(:), ALLOCATABLE :: MG_PFiles, MG_VFiles
! ---- grid spacing usable in both CARTESIAN and SPHERICAL builds (added) ----
       REAL(SP) :: DXc, DYc
       REAL(SP), DIMENSION(:,:), ALLOCATABLE :: DXm, DYm
       CHARACTER(LEN=80) WIND_FILE
       INTEGER :: NumTimeWindData
       REAL(SP), DIMENSION(:,:),ALLOCATABLE :: WindU2D,WindV2D
       REAL(SP),DIMENSION(:),ALLOCATABLE :: TimeWind
       REAL(SP),DIMENSION(:),ALLOCATABLE :: WU,WV
       REAL(SP) :: Cdw,WindCrestPercent
       INTEGER :: icount_winddata = 1   
       INTEGER,DIMENSION(:,:),ALLOCATABLE :: MASK_WIND 

    REAL(SP) :: Xstorm1,Ystorm1,Xstorm2,Ystorm2, &
                Pn_storm1, Pc_storm1,A_storm1,B_storm1, &
                Pn_storm2, Pc_storm2,A_storm2,B_storm2, &
                TimeStorm1,TimeStorm2,ThetaStorm

!   Gausian
    REAL(SP) :: DP_storm2,SigmaX2, SigmaY2, Theta2, &
                DP_storm1,SigmaX1, SigmaY1, Theta1

    REAL(SP),DIMENSION(:,:),ALLOCATABLE :: StormPressureTotal, &
                                           StormPressureX,StormPressureY
    REAL(SP),DIMENSION(:),ALLOCATABLE ::  Xco,Yco
    LOGICAL :: OUT_METEO = .TRUE.
!    REAL(SP):: PLOT_INTV_STORM,PLOT_COUNT_STORM
! slide
    REAL(SP) :: LengthSlide,WidthSlide,AlphaSlide,BetaSlide,PSlide,epsilon
    LOGICAL :: FirstCall_Met = .TRUE.                


#if defined (PARALLEL)
    REAL(SP) :: myvar
# endif    

CONTAINS
  
! READ STORM

SUBROUTINE METEO_INITIAL
  USE GLOBAL,ONLY : itmp1,itmp2,itmp3,itmp4,SMALL,LARGE,INPUT_FILE_NAME
                    
  USE INPUT_READ
  IMPLICIT NONE
  CHARACTER(LEN=80)::FILE_NAME=' '
  CHARACTER(LEN=80)::TMP_NAME=' '
  INTEGER :: Ifile,ierr
  CHARACTER(LEN=80):: StormName
  CHARACTER(LEN=80) :: WHAT

       ALLOCATE (StormPressureTotal(Mloc,Nloc),&
                StormPressureX(Mloc,Nloc), &
                StormPressureY(Mloc,Nloc))
         StormPressureTotal=ZERO
         StormPressureX=ZERO
         StormPressureY=ZERO
       ALLOCATE(DXm(Mloc,Nloc),DYm(Mloc,Nloc))
# if defined (CARTESIAN)
       DXm=DX
       DYm=DY
       DXc=DX
       DYc=DY
# else
       DXm=DX
       DYm=DY
       DXc=DX(Ibeg,Jbeg)
       DYc=DY(Ibeg,Jbeg)
# endif

       ALLOCATE(WindU2D(Mloc,Nloc),WindV2D(Mloc,Nloc),MASK_WIND(Mloc,Nloc))
       WindU2D=ZERO
       WindV2D=ZERO
       MASK_WIND=0


! read storm from input.txt
      FILE_NAME=INPUT_FILE_NAME

# if defined (PARALLEL)
      if (myid.eq.0) WRITE(3,*)'                                         '
      if (myid.eq.0) WRITE(3,*)'-------------- METEO INFO -----------------'
# else
      WRITE(3,*)'                                         '
      WRITE(3,*)'-------------- METEO INFO -----------------'   
# endif

! type of meteo
  ! constant wind field
      CALL READ_LOGICAL(WindConstantField,FILE_NAME,'WindConstantField',ierr)
      IF(ierr==1)THEN
        WindConstantField = .FALSE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'not constant wind field'
         WRITE(3,'(A40)')'not constant wind field'
      endif
# else
         WRITE(*,'(A40)')'not constant wind field'
         WRITE(3,'(A40)')'not constant wind field'
# endif
       ENDIF

  ! holland wind field
      CALL READ_LOGICAL(WindHollandModel,FILE_NAME,'WindHollandModel',ierr)
      IF(ierr==1)THEN
        WindHollandModel = .FALSE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'not WindHollandModel'
         WRITE(3,'(A40)')'not WindHollandModel'
      endif
# else
         WRITE(*,'(A40)')'not WindHollandModel'
         WRITE(3,'(A40)')'not WindHollandModel'
# endif
       ENDIF

  ! meteo gausian 2D
      CALL READ_LOGICAL(MeteoGausian,FILE_NAME,'MeteoGausian',ierr)
      IF(ierr==1)THEN
        MeteoGausian = .FALSE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'not use MeteoGausian'
         WRITE(3,'(A40)')'not use MeteoGausian'
      endif
# else
         WRITE(*,'(A40)')'not use MeteoGausian'
         WRITE(3,'(A40)')'not use MeteoGausian'
# endif
       ENDIF

  ! slide model
      CALL READ_LOGICAL(SlideModel,FILE_NAME,'SlideModel',ierr)
      IF(ierr==1)THEN
        SlideModel = .FALSE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'not SlideModel'
         WRITE(3,'(A40)')'not SlideModel'
      endif
# else
         WRITE(*,'(A40)')'not SlideModel'
         WRITE(3,'(A40)')'not SlideModel'
# endif
       ENDIF

! ------------------ meteo gausian
      CALL READ_LOGICAL(MeteoGrid,FILE_NAME,'MeteoGrid',ierr)
      IF(ierr==1) MeteoGrid = .FALSE.

  IF(MeteoGausian.OR.MeteoGrid)THEN
         AirPressure = .TRUE.
  ENDIF

# if !defined (CARTESIAN)
  IF(MeteoGausian.OR.WindHollandModel.OR.SlideModel)THEN
#   if defined (PARALLEL)
    IF(myid==0) WRITE(*,*)'MeteoGausian/WindHollandModel/SlideModel need a CARTESIAN build; use MeteoGrid'
    CALL MPI_FINALIZE(ier)
#   else
    WRITE(*,*)'MeteoGausian/WindHollandModel/SlideModel need a CARTESIAN build; use MeteoGrid'
#   endif
    STOP
  ENDIF
# endif

! -------------------wind and pressure---------------
  IF(WindHollandModel.OR.WindConstantField)THEN

    CALL READ_LOGICAL(WindWaveInteraction,  &
     FILE_NAME,'WindWaveInteraction',ierr)
      IF(ierr==1)THEN
        WindWaveInteraction = .FALSE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'no WindWaveInteraction'
         WRITE(3,'(A40)')'no WindWaveInteraction'
      endif
# else
         WRITE(*,'(A40)')'no WindWaveInteraction'
         WRITE(3,'(A40)')'no WindWaveInteraction'
# endif
       ENDIF

! air pressure
      CALL READ_LOGICAL(AirPressure,FILE_NAME,'AirPressure',ierr)

      IF(ierr==1)THEN
        AirPressure = .FALSE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'NO air pressure effect'
         WRITE(3,'(A40)')'NO air pressure effect'
      endif
# else
         WRITE(*,'(A40)')'NO air pressure effect'
         WRITE(3,'(A40)')'NO air pressure effect'
# endif
       ENDIF

! wind
      CALL READ_LOGICAL(WindForce,FILE_NAME,'WindForce',ierr)

      IF(ierr==1)THEN
       IF(WindConstantField)THEN
        WindForce = .TRUE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A80)')'force set windforce=true because use windconstantfield'
         WRITE(3,'(A80)')'force set windforce=true because use windconstantfield'
      endif
# else
         WRITE(*,'(A80)')'force set windforce=true because use windconstantfield'
         WRITE(3,'(A80)')'force set windforce=true because use windconstantfield'
# endif
       ELSE
        WindForce = .FALSE.
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'NO wind effect'
         WRITE(3,'(A40)')'NO wind effect'
      endif
# else
         WRITE(*,'(A40)')'NO wind effect'
         WRITE(3,'(A40)')'NO wind effect'
# endif
        ENDIF ! end windconstantfield
      ENDIF ! end ierr


      IF(WindForce)THEN

      CALL READ_FLOAT(Cdw,FILE_NAME,'Cdw',ierr)
      IF(ierr==1)THEN
        Cdw=0.002_SP
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'Cdw Default:  Cdw=0.002'
         WRITE(3,'(A40)')'Cdw Default:  Cdw=0.002'
      endif
# else
         WRITE(*,'(A40)')'Cdw Default:  Cdw=0.002'
         WRITE(3,'(A40)')'Cdw Default:  Cdw=0.002'
# endif
       ENDIF  ! end ierr default

        CALL READ_FLOAT(WindCrestPercent,FILE_NAME,'WindCrestPercent',ierr)

      IF(ierr==1)THEN
        WindCrestPercent=LARGE
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40)')'WindCrestPercent Default:  LARGE'
         WRITE(3,'(A40)')'WindCrestPercent Default:  LARGE'
      endif
# else
         WRITE(*,'(A40)')'WindCrestPercent Default:  LARGE'
         WRITE(3,'(A40)')'WindCrestPercent Default:  LARGE'
# endif
       ELSE
         IF(.NOT.WindWaveInteraction)THEN
            WindCrestPercent=LARGE
         ENDIF

       ENDIF ! end ierr windcrestpercent default

# if defined (PARALLEL)
      if (myid.eq.0) WRITE(3,'(A7,F12.5)')'Cdw = ', Cdw
      if (myid.eq.0) WRITE(3,'(A21,F12.5)')'WindCrestPercent = ', WindCrestPercent
# else
      WRITE(3,'(A7,F12.5)')'Cdw = ', Cdw
      WRITE(3,'(A21,F12.5)')'WindCrestPercent = ', WindCrestPercent
# endif 

      ENDIF ! end windforce

  ENDIF ! end wind and pressure
! ----------------------------------------------------

  IF(WindHollandModel) THEN

     CALL Holland_Model_Setup

  ENDIF ! end holland model

  IF(MeteoGausian) THEN

     CALL MeteoGausian_Setup

  ENDIF ! end meteogausian

  IF(MeteoGrid) THEN
     CALL MeteoGrid_Setup
  ENDIF


  IF (WindConstantField) THEN

     CALL Contant_Wind_Field_Setup

  ENDIF ! end constant wind field

     IF (SlideModel) THEN
       CALL Slide_Model_Setup
     ENDIF

  CALL READ_LOGICAL(OUT_METEO,FILE_NAME,'OUT_METEO',ierr)

End SUBROUTINE METEO_INITIAL

SUBROUTINE METEO_FORCING
  USE GLOBAL,ONLY : Mloc,Nloc,tmp1,tmp2,SMALL,TIME,ZERO
  USE INPUT_READ
  IMPLICIT NONE
  INTEGER :: Ifile,ierr,I,J

  IF (WindHollandModel) THEN

    CALL Holland_Model_Forcing

  ENDIF ! end holland model

  IF (MeteoGausian) THEN

    CALL MeteoGausian_Forcing

  ENDIF ! end meteogausian

  IF (MeteoGrid) THEN
    CALL MeteoGrid_Forcing
  ENDIF

  IF(WindConstantField)THEN

    CALL Constant_Wind_Forcing

  ENDIF ! end constand wind field

  IF(SlideModel)THEN
    CALL Slide_Model_Forcing
  ENDIF

END SUBROUTINE METEO_FORCING

SUBROUTINE Holland_Model_Setup
  USE GLOBAL,ONLY : itmp1,itmp2,itmp3,itmp4,SMALL,LARGE, INPUT_FILE_NAME
# if defined (PARALLEL)
  USE GLOBAL,ONLY :   iista,jjsta  !ykchoi Jan/23/2018
# endif
  USE INPUT_READ
  IMPLICIT NONE
  CHARACTER(LEN=80)::FILE_NAME=' '
  CHARACTER(LEN=80)::STORM_FILE =' '
  CHARACTER(LEN=80)::TMP_NAME=' '
  INTEGER :: Ifile,ierr
  CHARACTER(LEN=80):: StormName

! read storm from input.txt
      FILE_NAME=INPUT_FILE_NAME

! storm file
      CALL READ_STRING(STORM_FILE,FILE_NAME,'STORM_FILE',ierr)
# if defined (PARALLEL)
      if (myid.eq.0) WRITE(3,'(A15,A50)')'STORM_FILE:', STORM_FILE
# else
      WRITE(3,'(A15,A50)')'STORM_FILE:', STORM_FILE
# endif


      ALLOCATE (Xco(Mloc),Yco(Nloc))

      
! Xco, and Yco

# if defined (PARALLEL)
![---ykchoi Jan/23/2018
!      Xco(Ibeg) = npx*(Mloc-2*Nghost)*DX
	Xco(Ibeg) = (iista-1)*DXc
!---ykchoi Jan/23/2018]

# else
     Xco(Ibeg) = ZERO
# endif
     DO I = Ibeg+1,Mloc
       Xco(I) = Xco(I-1)+DXc
     ENDDO
     DO I = Ibeg-1,Ibeg-Nghost,-1
       Xco(I) = Xco(I+1)-DXc
     ENDDO

# if defined (PARALLEL)
![---ykchoi Jan/23/2018
!     Yco(Jbeg) = npy*(Nloc-2*Nghost)*DY
      Yco(Jbeg) = (jjsta-1)*DYc
!---ykchoi Jan/23/2018]
# else
     Yco(Jbeg) = ZERO
# endif
     DO J = Jbeg+1,Nloc
       Yco(J) = Yco(J-1)+DYc
     ENDDO
     DO J = Jbeg-1,Jbeg-Nghost,-1
       Yco(J) = Yco(J+1)-DYc
     ENDDO

    TMP_NAME = TRIM(STORM_FILE)

! check existing

 INQUIRE(FILE=TRIM(TMP_NAME),EXIST=FILE_EXIST)
  IF(.NOT.FILE_EXIST)THEN
# if defined (PARALLEL)
   IF(MYID==0)  &
   WRITE(*,*) TRIM(TMP_NAME), 'CANNOT BE FOUND. STOP'
   CALL MPI_FINALIZE (ier)
   STOP
# else
    WRITE(*,*) TRIM(TMP_NAME), 'CANNOT BE FOUND. STOP'
    STOP
# endif
  ENDIF

! open file
  Ifile=300
  OPEN(Ifile,FILE=TRIM(TMP_NAME))

! read file
         READ(Ifile,*)  ! title
         READ(Ifile,*)  StormName  !  name
         READ(Ifile,*)  ! t,x,y, Pn, Pc, A and B
         READ(Ifile,*)  TimeStorm2,Xstorm2,Ystorm2,  &
                        Pn_storm2,Pc_storm2, A_storm2, B_storm2

         TimeStorm1 = TimeStorm2
         Xstorm1 = Xstorm2
         Ystorm1 = Ystorm2
         Pn_storm1 = Pn_storm2
         Pc_storm1 = Pc_storm2
         A_storm1 = A_storm2
         B_storm1 = B_storm2

# if defined (PARALLEL)
   IF(MYID==0)THEN
   WRITE(3,*) 'Storm Name: ',  TRIM(StormName)
   WRITE(3,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'Storm Pn,Pc,A, B: ',Pn_storm2,Pc_storm2, A_storm2, B_storm2
   ENDIF
# else
   WRITE(*,*) 'Storm Name: ',  TRIM(StormName)
   WRITE(*,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(*,*) 'Storm Pn,Pc,A, B: ',Pn_storm2,Pc_storm2, A_storm2, B_storm2
   WRITE(3,*) 'Storm Name: ',  TRIM(StormName)
   WRITE(3,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'Storm Pn,Pc,A, B: ',Pn_storm2,Pc_storm2, A_storm2, B_storm2
# endif

END SUBROUTINE Holland_Model_Setup

SUBROUTINE Contant_Wind_Field_Setup
  USE GLOBAL,ONLY : itmp1,itmp2,itmp3,itmp4,SMALL,LARGE,INPUT_FILE_NAME
  USE INPUT_READ
  IMPLICIT NONE
  CHARACTER(LEN=80)::FILE_NAME=' '
  CHARACTER(LEN=80)::STORM_FILE =' '
  CHARACTER(LEN=80)::TMP_NAME=' '
  INTEGER :: Ifile,ierr
  CHARACTER(LEN=80):: StormName
  CHARACTER(LEN=80) :: WHAT

! read storm from input.txt
      FILE_NAME=INPUT_FILE_NAME

  CALL READ_STRING(WIND_FILE,FILE_NAME,'CONSTANT_WIND_FILE',ierr)

  INQUIRE(FILE=TRIM(WIND_FILE),EXIST=FILE_EXIST)
    IF(.NOT.FILE_EXIST)THEN
# if defined (PARALLEL)
     IF(MYID==0) &
      WRITE(*,*) TRIM(WIND_FILE), ' specified in input.txt but does not exist,stop'
     CALL MPI_FINALIZE (ier)
     STOP
# else
      WRITE(*,*) TRIM(WIND_FILE), ' specified in input.txt but does not exist,stop'
      STOP
# endif
    ENDIF

       OPEN(2,FILE=TRIM(WIND_FILE))
         READ(2,*)WHAT
         READ(2,*)NumTimeWindData
         ALLOCATE (TimeWind(NumTimeWindData),WU(NumTimeWindData),&
                WV(NumTimeWindData))
         DO I=1,NumTimeWindData
           READ(2,*,END=111)TimeWind(I),WU(I),WV(I)
         ENDDO
111    CONTINUE
       CLOSE(2)

END SUBROUTINE Contant_Wind_Field_Setup

SUBROUTINE Holland_Model_Forcing
  USE GLOBAL,ONLY : Mloc,Nloc,tmp1,tmp2,SMALL,TIME,ZERO,ETAmean
  USE INPUT_READ
  IMPLICIT NONE
  INTEGER :: Ifile,ierr,I,J
  REAL(SP) :: Pn_storm, Pc_storm,A_storm,B_storm,Pw,Vw,Rdis,AngleLocal
  REAL(SP) :: Xstorm, Ystorm
  REAL(SP) :: Celerity,WaveAngle

    StormPressureTotal = ZERO

    IF(TIME>TimeStorm1.AND.TIME>TimeStorm2) THEN

         TimeStorm1=TimeStorm2
         Xstorm1 = Xstorm2
         Ystorm1 = Ystorm2

    Ifile = 300

    READ(Ifile,*,END=120)  TimeStorm2,Xstorm2,Ystorm2,  &
                        Pn_storm2,Pc_storm2, A_storm2, B_storm2

# if defined (PARALLEL)
   IF(MYID==0)THEN
     WRITE(3,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
     WRITE(*,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'Storm Pn,Pc,A, B: ',Pn_storm2,Pc_storm2, A_storm2, B_storm2
   WRITE(*,*) 'Storm Pn,Pc,A, B: ',Pn_storm2,Pc_storm2, A_storm2, B_storm2
   ENDIF
# else
   WRITE(*,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   WRITE(*,*) 'Storm Pn,Pc,A, B: ',Pn_storm2,Pc_storm2, A_storm2, B_storm2
   WRITE(3,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'Storm Pn,Pc,A, B: ',Pn_storm2,Pc_storm2, A_storm2, B_storm2
# endif

    ThetaStorm = ATAN2(Ystorm2-Ystorm1,  &
                              Xstorm2-Xstorm1)


    ENDIF ! end time > timestorm2

! calculate force
    tmp2=ZERO
    tmp1=ZERO

    IF(TIME>TimeStorm1)THEN
      IF(TimeStorm1.EQ.TimeStorm2)THEN
        ! no more data
        tmp2=ZERO
        tmp1=ZERO
      ELSE
      tmp2=(TimeStorm2-TIME) &
            /MAX(SMALL, ABS(TimeStorm2-TimeStorm1))
      tmp1=1.0_SP - tmp2;
      ENDIF  ! no more data?
    ENDIF ! time>time_1

    Xstorm = Xstorm2*tmp1 +Xstorm1*tmp2
    Ystorm = Ystorm2*tmp1 +Ystorm1*tmp2
    Pn_storm = Pn_storm2*tmp1 + Pn_storm1*tmp2
    Pc_storm = Pc_storm2*tmp1 + Pc_storm1*tmp2
    A_storm = A_storm2*tmp1 + A_storm1*tmp2
    B_storm = B_storm2*tmp1 + B_storm1*tmp2

120 CONTINUE  ! no more data for vessel Kves

! sourceX and sourceY

    DO J=1,Nloc
    DO I=1,Mloc
       Rdis=SQRT((Xco(I)-Xstorm)**2+(Yco(J)-Ystorm)**2)/1000.0_SP
       Rdis=MAX(SMALL,Rdis)
          ! Rdis is in km, Pw is in mb
       Pw=Pc_storm +(Pn_storm-Pc_storm)*EXP(-A_storm/Rdis**B_storm)

      IF(AirPressure)THEN
       StormPressureTotal(I,J) = Pw/100.0_SP  ! convert from cm to meter
      ENDIF

       Vw=SQRT(A_storm*B_storm*100.0_SP*ABS(Pn_storm-Pc_storm)  &
           *EXP(-A_storm/Rdis**B_storm) / Rho_air/Rdis**B_storm)

       AngleLocal = ATAN2((Xco(I)-Xstorm),(Yco(J)-Ystorm))

    IF(WindForce)THEN
     IF(WindWaveInteraction)THEN
       tmp3=SQRT(GRAV*MAX(MinDepthFrc,H(I,J)))
       tmp1=MAX(SQRT(ETAx(I,J)*ETAx(I,J)+ETAy(I,J)*ETAy(I,J)),SMALL)
       Celerity=MIN(ABS(ETAt(I,J))/tmp1,SQRT(GRAV*ABS(H(I,J))))
       WaveAngle=ATAN2(ETAy(I,J),ETAx(I,J))

       WindU2D(I,J)=-Vw*COS(AngleLocal)-Celerity*COS(WaveAngle)
       WindV2D(I,J)=Vw*SIN(AngleLocal)-Celerity*SIN(WaveAngle)
     ELSE       
       WindU2D(I,J)=-Vw*COS(AngleLocal)
       WindV2D(I,J)=Vw*SIN(AngleLocal)
     ENDIF

    ENDIF ! end windforce

    ENDDO
    ENDDO


   IF(WindForce)THEN
    MASK_WIND=1
     DO J=1,Nloc
     DO I=1,Mloc
      IF(WindCrestPercent==LARGE)THEN
        ! keep mask_wind = 1
      ELSE
        IF(ETA(I,J)<HeightMax(I,J)*(1-WindCrestPercent)+ETAmean(I,J)) MASK_WIND(I,J)=0
      ENDIF
     ENDDO
     ENDDO
   ENDIF

   IF(AirPressure)THEN
    DO J=Jbeg,Jend
    DO I=Ibeg,Iend
       StormPressureX(I,J) = -Grav*H(I,J)*  &
               (StormPressureTotal(I+1,J)-StormPressureTotal(I-1,J))/2.0_SP  &
               /DXm(I,J)
       StormPressureY(I,J) = -Grav*H(I,J)*  &
               (StormPressureTotal(I,J+1)-StormPressureTotal(I,J-1))/2.0_SP  &
               /DYm(I,J)
    ENDDO
    ENDDO
   ENDIF


END SUBROUTINE Holland_Model_Forcing

SUBROUTINE Constant_Wind_Forcing
  USE GLOBAL,ONLY : Mloc,Nloc,tmp1,tmp2,SMALL,TIME,ZERO,ETAmean
  USE INPUT_READ
  IMPLICIT NONE
  INTEGER :: Ifile,ierr,I,J
  REAL(SP) :: AngleLocal
  REAL(SP) :: Celerity,WaveAngle

    IF(WindForce)THEN
! time series wind
      IF(TIME>TimeWind(icount_winddata).AND. &
               icount_winddata<NumTimeWindData)THEN
        icount_winddata=icount_winddata+1
      ENDIF
      IF(icount_winddata>1)THEN  ! wind start
       IF(TIME>TimeWind(icount_winddata))THEN
        tmp2=ZERO
       ELSE
        tmp2=(TimeWind(icount_winddata)-TIME) &
           /(TimeWind(icount_winddata)-TimeWind(icount_winddata-1))
       ENDIF
       WindU2D=WU(icount_winddata)*(1.0_SP-tmp2)&
                       +WU(icount_winddata-1)*tmp2
       WindV2D=WV(icount_winddata)*(1.0_SP-tmp2)&
                       +WV(icount_winddata-1)*tmp2
      ENDIF

! adjusted by wave celerity based on Chen et al. 2004


    IF(WindWaveInteraction)THEN
     DO J=1,Nloc
     DO I=1,Mloc
       tmp3=SQRT(GRAV*MAX(MinDepthFrc,H(I,J)))
       tmp1=MAX(SQRT(ETAx(I,J)*ETAx(I,J)+ETAy(I,J)*ETAy(I,J)),SMALL)
       Celerity=MIN(ABS(ETAt(I,J))/tmp1,SQRT(GRAV*ABS(H(I,J))))
       AngleLocal=ATAN2(ETAy(I,J),ETAx(I,J))

       WindU2D(I,J)=WindU2D(I,J)-Celerity*COS(AngleLocal)
       WindV2D(I,J)=WindV2D(I,J)-Celerity*SIN(AngleLocal)
     ENDDO
     ENDDO
    ENDIF

     MASK_WIND=1
     DO J=1,Nloc
     DO I=1,Mloc
      IF(WindCrestPercent==LARGE)THEN
        ! keep mask_wind = 1
      ELSE
        IF(ETA(I,J)<HeightMax(I,J)*(1-WindCrestPercent)+ETAmean(I,J))MASK_WIND(I,J)=0
      ENDIF
     ENDDO
     ENDDO

   ENDIF ! end windforce

END SUBROUTINE Constant_Wind_Forcing

SUBROUTINE Slide_Model_Setup
  USE GLOBAL,ONLY : itmp1,itmp2,itmp3,itmp4,SMALL,LARGE,INPUT_FILE_NAME
# if defined (PARALLEL)
  USE GLOBAL,ONLY : iista,jjsta    !ykchoi Jan/23/2018
# endif
  USE INPUT_READ
  IMPLICIT NONE
  CHARACTER(LEN=80)::FILE_NAME=' '
  CHARACTER(LEN=80)::SLIDE_FILE =' '
  CHARACTER(LEN=80)::TMP_NAME=' '
  INTEGER :: Ifile,ierr
  CHARACTER(LEN=80):: SlideName

    epsilon = 0.717
    AirPressure = .TRUE.
    WindForce = .FALSE.

! read slide from input.txt
      FILE_NAME=INPUT_FILE_NAME

! storm file
      CALL READ_STRING(SLIDE_FILE,FILE_NAME,'SLIDE_FILE',ierr)
# if defined (PARALLEL)
      if (myid.eq.0) WRITE(3,'(A15,A50)')'SLIDE_FILE:', SLIDE_FILE
# else
      WRITE(3,'(A15,A50)')'SLIDE_FILE:', SLIDE_FILE
# endif

      ALLOCATE (Xco(Mloc),Yco(Nloc))
      
! Xco, and Yco

# if defined (PARALLEL)
![---ykchoi Jan/23/2018
!     Xco(Ibeg) = npx*(Mloc-2*Nghost)*DX
      Xco(Ibeg) = (iista-1)*DXc
!---ykchoi Jan/23/2018]
# else
     Xco(Ibeg) = ZERO
# endif
     DO I = Ibeg+1,Mloc
       Xco(I) = Xco(I-1)+DXc
     ENDDO
     DO I = Ibeg-1,Ibeg-Nghost,-1
       Xco(I) = Xco(I+1)-DXc
     ENDDO

# if defined (PARALLEL)
![---ykchoi Jan/23/2018
!     Yco(Jbeg) = npy*(Nloc-2*Nghost)*DY
      Yco(Jbeg) = (jjsta-1)*DYc
!---ykchoi Jan/23/2018]
# else
     Yco(Jbeg) = ZERO
# endif
     DO J = Jbeg+1,Nloc
       Yco(J) = Yco(J-1)+DYc
     ENDDO
     DO J = Jbeg-1,Jbeg-Nghost,-1
       Yco(J) = Yco(J+1)-DYc
     ENDDO

    TMP_NAME = TRIM(SLIDE_FILE)

! check existing

 INQUIRE(FILE=TRIM(TMP_NAME),EXIST=FILE_EXIST)
  IF(.NOT.FILE_EXIST)THEN
# if defined (PARALLEL)
   IF(MYID==0)  &
   WRITE(*,*) TRIM(TMP_NAME), 'SLIDE FILE CANNOT BE FOUND. STOP'
   CALL MPI_FINALIZE (ier)
   STOP
# else
    WRITE(*,*) TRIM(TMP_NAME), 'SLIDE FILE CANNOT BE FOUND. STOP'
    STOP
# endif
  ENDIF

! open file
  Ifile=300
  OPEN(Ifile,FILE=TRIM(TMP_NAME))

! read file
         READ(Ifile,*)  ! title
         READ(Ifile,*)  SlideName  !  name
         READ(Ifile,*)  ! info
         READ(Ifile,*) LengthSlide,WidthSlide,&
                       AlphaSlide,BetaSlide,PSlide
         READ(Ifile,*)  ! t,x,y
         READ(Ifile,*)  TimeStorm2,Xstorm2,Ystorm2
                        
         TimeStorm1 = TimeStorm2
         Xstorm1 = Xstorm2
         Ystorm1 = Ystorm2

# if defined (PARALLEL)
   IF(MYID==0)THEN
   WRITE(3,*) 'Slide Name: ',  TRIM(SlideName)
   WRITE(3,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'Slide L W A B P = ', LengthSlide,WidthSlide,&
                       AlphaSlide,BetaSlide,PSlide
   ENDIF
# else
   WRITE(*,*) 'Slide Name: ',  TRIM(SlideName)
   WRITE(*,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(*,*) 'Slide L W A B P = ', LengthSlide,WidthSlide,&
                       AlphaSlide,BetaSlide,PSlide
   WRITE(3,*) 'Slide Name: ',  TRIM(SlideName)
   WRITE(3,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'Slide L W A B P = ', LengthSlide,WidthSlide,&
                       AlphaSlide,BetaSlide,PSlide
# endif

END SUBROUTINE Slide_Model_Setup

SUBROUTINE Slide_Model_Forcing
  USE GLOBAL,ONLY : Mloc,Nloc,tmp1,tmp2,SMALL,TIME,ZERO
  USE INPUT_READ
  IMPLICIT NONE
  INTEGER :: Ifile,ierr,I,J
  REAL(SP) :: Xstorm, Ystorm, C,kb,kw,sech1,sech2


    StormPressureTotal = ZERO

    IF(TIME>TimeStorm1.AND.TIME>TimeStorm2) THEN

         TimeStorm1=TimeStorm2
         Xstorm1 = Xstorm2
         Ystorm1 = Ystorm2

    Ifile = 300

    READ(Ifile,*,END=120)  TimeStorm2,Xstorm2,Ystorm2

# if defined (PARALLEL)
   IF(MYID==0)THEN
     WRITE(3,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
     WRITE(*,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   ENDIF
# else
   WRITE(*,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
# endif

    ThetaStorm = ATAN2(Ystorm2-Ystorm1,  &
                              Xstorm2-Xstorm1)

    ENDIF ! end time > timestorm2

! calculate force
    tmp2=ZERO
    tmp1=ZERO

    IF(TIME>TimeStorm1)THEN
      IF(TimeStorm1.EQ.TimeStorm2)THEN
        ! no more data
        tmp2=ZERO
        tmp1=ZERO
      ELSE
      tmp2=(TimeStorm2-TIME) &
            /MAX(SMALL, ABS(TimeStorm2-TimeStorm1))
      tmp1=1.0_SP - tmp2;
      ENDIF  ! no more data?
    ENDIF ! time>time_1

    Xstorm = Xstorm2*tmp1 +Xstorm1*tmp2
    Ystorm = Ystorm2*tmp1 +Ystorm1*tmp2

120 CONTINUE  ! no more data for vessel Kves

! sourceX and sourceY

    C = acosh(1.0_SP/epsilon)
    Kb = 2.0_SP*C/MAX(SMALL,WidthSlide)
    kw = 2.0_SP*C/MAX(SMALL,LengthSlide)

    DO I=1,Mloc
      sech1 = Kw*(Xco(I)-Xstorm)
    DO J=1,Nloc
      sech2=Kb*(Yco(J)-Ystorm)

       StormPressureTotal(I,J)= &
         (Pslide/(1.0_SP-epsilon))*(((1.0_SP/cosh(sech1)) &
           *(1.0_SP/cosh(sech2))) - epsilon)                 
         IF (StormPressureTotal(I,J)<0.0) THEN
                 StormPressureTotal(I,J)=0.0   
         ENDIF
    ENDDO
    ENDDO

    IF(FirstCall_Met)THEN
      Eta = -StormPressureTotal
      Eta0 = -StormPressureTotal
      FirstCall_Met = .FALSE.
!open(10,file='tmp.txt')
!  do j=1,nloc
!     write(10,100)(Eta(I,J),I=1,mloc)
!  enddo
!100 format(500f16.6)
!close(10)
    ENDIF

    DO J=Jbeg,Jend
    DO I=Ibeg,Iend
       StormPressureX(I,J) = -Grav*H(I,J)*  &
               (StormPressureTotal(I+1,J)-StormPressureTotal(I-1,J))/2.0_SP  &
               /DXm(I,J)
       StormPressureY(I,J) = -Grav*H(I,J)*  &
               (StormPressureTotal(I,J+1)-StormPressureTotal(I,J-1))/2.0_SP  &
               /DYm(I,J)
    ENDDO
    ENDDO

END SUBROUTINE Slide_Model_Forcing

SUBROUTINE MeteoGausian_Setup
  USE GLOBAL,ONLY : itmp1,itmp2,itmp3,itmp4,SMALL,LARGE,INPUT_FILE_NAME
# if defined (PARALLEL)
  USE GLOBAL,ONLY : iista,jjsta   !ykchoi Jan/23/2018
# endif
  USE INPUT_READ
  IMPLICIT NONE
  CHARACTER(LEN=80)::FILE_NAME=' '
  CHARACTER(LEN=80)::STORM_FILE =' '
  CHARACTER(LEN=80)::TMP_NAME=' '
  INTEGER :: Ifile,ierr
  CHARACTER(LEN=80):: StormName

! read storm from input.txt
      FILE_NAME=INPUT_FILE_NAME

! storm file
      CALL READ_STRING(STORM_FILE,FILE_NAME,'METEO_GAUSIAN_FILE',ierr)
# if defined (PARALLEL)
      if (myid.eq.0) WRITE(3,'(A15,A50)')'STORM_FILE:', STORM_FILE
# else
      WRITE(3,'(A15,A50)')'STORM_FILE:', STORM_FILE
# endif


      ALLOCATE (Xco(Mloc),Yco(Nloc))

      
! Xco, and Yco

# if defined (PARALLEL)
![---ykchoi Jan/23/2018
!     Xco(Ibeg) = npx*(Mloc-2*Nghost)*DX
     Xco(Ibeg) = (iista-1)*DXc
!---ykchoi Jan/23/2018]
# else
     Xco(Ibeg) = ZERO
# endif
     DO I = Ibeg+1,Mloc
       Xco(I) = Xco(I-1)+DXc
     ENDDO
     DO I = Ibeg-1,Ibeg-Nghost,-1
       Xco(I) = Xco(I+1)-DXc
     ENDDO

# if defined (PARALLEL)
![---ykchoi Jan/23/2018
!     Yco(Jbeg) = npy*(Nloc-2*Nghost)*DY
     Yco(Jbeg) = (jjsta-1)*DYc
!---ykchoi Jan/23/2018]
# else
     Yco(Jbeg) = ZERO
# endif
     DO J = Jbeg+1,Nloc
       Yco(J) = Yco(J-1)+DYc
     ENDDO
     DO J = Jbeg-1,Jbeg-Nghost,-1
       Yco(J) = Yco(J+1)-DYc
     ENDDO

    TMP_NAME = TRIM(STORM_FILE)

! check existing

 INQUIRE(FILE=TRIM(TMP_NAME),EXIST=FILE_EXIST)
  IF(.NOT.FILE_EXIST)THEN
# if defined (PARALLEL)
   IF(MYID==0)  &
   WRITE(*,*) TRIM(TMP_NAME), 'CANNOT BE FOUND. STOP'
   CALL MPI_FINALIZE (ier)
   STOP
# else
    WRITE(*,*) TRIM(TMP_NAME), 'CANNOT BE FOUND. STOP'
    STOP
# endif
  ENDIF

! open file
  Ifile=300
  OPEN(Ifile,FILE=TRIM(TMP_NAME))

! read file
         READ(Ifile,*)  ! title
         READ(Ifile,*)  StormName  !  name
         READ(Ifile,*)  ! t,x,y, Pn, Pc, A and B
         READ(Ifile,*)  TimeStorm2,Xstorm2,Ystorm2,  &
                        DP_storm2,SigmaX2, SigmaY2, Theta2

         TimeStorm1 = TimeStorm2
         Xstorm1 = Xstorm2
         Ystorm1 = Ystorm2
         DP_storm1 = DP_storm2
         SigmaX1 = SigmaX2
         SigmaY1 = SigmaY2
         Theta1 = Theta2

# if defined (PARALLEL)
   IF(MYID==0)THEN
   WRITE(3,*) 'Storm Name: ',  TRIM(StormName)
   WRITE(3,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'dP,SigmaX,SigmaY, Theta: ', DP_storm2,SigmaX2, SigmaY2, Theta2
   ENDIF
# else
   WRITE(*,*) 'Storm Name: ',  TRIM(StormName)
   WRITE(*,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(*,*) 'dP,SigmaX,SigmaY, Theta: ', DP_storm2,SigmaX2, SigmaY2, Theta2
   WRITE(3,*) 'Storm Name: ',  TRIM(StormName)
   WRITE(3,*) 'Initial Time, X, Y', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'dP,SigmaX,SigmaY, Theta: ', DP_storm2,SigmaX2, SigmaY2, Theta2
# endif

END SUBROUTINE MeteoGausian_Setup

SUBROUTINE MeteoGausian_Forcing
  USE GLOBAL,ONLY : Mloc,Nloc,tmp1,tmp2,SMALL,TIME,ZERO
  USE INPUT_READ
  IMPLICIT NONE
  INTEGER :: Ifile,ierr,I,J
  REAL(SP) :: DP_storm,SigmaX, SigmaY, Theta
  REAL(SP) :: Xstorm, Ystorm
  REAL(SP) :: a,b,c

    StormPressureTotal = ZERO

    IF(TIME>TimeStorm1.AND.TIME>TimeStorm2) THEN

         TimeStorm1=TimeStorm2
         Xstorm1 = Xstorm2
         Ystorm1 = Ystorm2

    Ifile = 300

    READ(Ifile,*,END=120)  TimeStorm2,Xstorm2,Ystorm2,  &
                        DP_storm2,SigmaX2, SigmaY2, Theta2

# if defined (PARALLEL)
   IF(MYID==0)THEN
     WRITE(3,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
     WRITE(*,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'dP,SigmaX,SigmaY, Theta: ', DP_storm2,SigmaX2, SigmaY2, Theta2
   WRITE(*,*) 'dP,SigmaX,SigmaY, Theta: ', DP_storm2,SigmaX2, SigmaY2, Theta2
   ENDIF
# else
   WRITE(*,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   WRITE(*,*) 'dP,SigmaX,SigmaY, Theta: ', DP_storm2,SigmaX2, SigmaY2, Theta2
   WRITE(3,*)'T,X,Y = ', TimeStorm2,Xstorm2,Ystorm2
   WRITE(3,*) 'dP,SigmaX,SigmaY, Theta: ', DP_storm2,SigmaX2, SigmaY2, Theta2
# endif

    ENDIF ! end time > timestorm2

! calculate force
    tmp2=ZERO
    tmp1=ZERO

    IF(TIME>TimeStorm1)THEN
      IF(TimeStorm1.EQ.TimeStorm2)THEN
        ! no more data
        tmp2=ZERO
        tmp1=ZERO
      ELSE
      tmp2=(TimeStorm2-TIME) &
            /MAX(SMALL, ABS(TimeStorm2-TimeStorm1))
      tmp1=1.0_SP - tmp2;
      ENDIF  ! no more data?
    ENDIF ! time>time_1

    Xstorm = Xstorm2*tmp1 +Xstorm1*tmp2
    Ystorm = Ystorm2*tmp1 +Ystorm1*tmp2
    dP_storm = Dp_storm2*tmp1 + dP_storm1*tmp2
    SigmaX = SigmaX2*tmp1 + SigmaX1*tmp2 
    SigmaY= SigmaY2*tmp1 + SigmaY1*tmp2
    Theta = (Theta2*tmp1 + Theta1*tmp2)*PI/180.0_SP

120 CONTINUE  ! no more data for vessel Kves

# if defined (LINEAR_JUMP)

    DO J=1,Nloc
    DO I=1,Mloc

       a = ATAN2(Yco(J)-Ystorm,Xco(I)-Xstorm)
       b = Theta + PI*0.5_SP  ! angle above (Xstorm,Ystorm)
       c = Theta - PI*0.5_SP  ! angle below (Xstorm,Ystorm)

       IF(a > b .OR. a < c)THEN
         StormPressureTotal(I,J) = dP_Storm*0.01_SP ! convert from cm to meter
       ELSE
         StormPressureTotal(I,J) = 0.0_SP
       ENDIF
    ENDDO
    ENDDO

# else
! sourceX and sourceY

    IF(SigmaX .eq. ZERO .OR. SigmaY .eq. ZERO)THEN
# if defined (PARALLEL)
      if (myid.eq.0) THEN
         WRITE(*,'(A40,A40)')'SigmaX or SigmaY:', 'ZERO, STOP'
         WRITE(3,'(A40,A40)')'SigmaX or SigmaY:', 'ZERO, STOP'
      endif
       call MPI_FINALIZE ( ier )
# else
         WRITE(*,'(A40,A40)')'SigmaX or SigmaY:', 'ZERO, STOP'
         WRITE(3,'(A40,A40)')'SigmaX or SigmaY:', 'ZERO, STOP'
# endif
        STOP
     
    ENDIF

    a = (COS(Theta))**2/2.0_SP/SigmaX**2  &
              + (SIN(Theta))**2/2.0_SP/SigmaY**2
    b =-SIN(2.0_SP*Theta)/4.0_SP/SigmaX**2   &
              + SIN(2.0_SP*Theta)/4.0_SP/SigmaY**2
    c = (SIN(Theta))**2/2.0_SP/SigmaX**2  &
              + (COS(Theta))**2/2.0_SP/SigmaY**2

    DO J=1,Nloc
    DO I=1,Mloc

       StormPressureTotal(I,J)=dP_Storm*EXP(-(a*(Xco(I)-Xstorm)**2 &
                         +2.0_SP*b*(Xco(I)-Xstorm)*(Yco(J)-Ystorm)  &
                         +c*(Yco(J)-Ystorm)**2))/100.0_SP

       !   /100.0_SP  ! convert from cm to meter


    ENDDO
    ENDDO

# endif
  ! linear jump

    DO J=Jbeg,Jend
    DO I=Ibeg,Iend
       StormPressureX(I,J) = -Grav*H(I,J)*  &
               (StormPressureTotal(I+1,J)-StormPressureTotal(I-1,J))/2.0_SP  &
               /DXm(I,J)
       StormPressureY(I,J) = -Grav*H(I,J)*  &
               (StormPressureTotal(I,J+1)-StormPressureTotal(I,J-1))/2.0_SP  &
               /DYm(I,J)
    ENDDO
    ENDDO

END SUBROUTINE MeteoGausian_Forcing



!-------------------------------------------------------------------------------------
!  MeteoGrid: atmospheric pressure perturbation from gridded snapshots, with
!  optical-flow (advection-corrected) time interpolation at every time step (added)
!
!  input.txt
!     MeteoGrid = T
!     METEO_GRID_FILE = ../meteo_flow/pprime_20200412.00Z/meteo_flow_control.txt
!     MeteoGrid_Flow = T                   (optional, default T; F = plain linear in time)
!     MeteoGrid_RhoWater = 1025.0          (optional; Pa -> m of water: p/(rho*g))
!   CARTESIAN builds only (lon/lat of the model grid; SPHERICAL uses Lon_West etc.):
!     MeteoGrid_Lon0 = -77.0   MeteoGrid_Lat0 = 35.0       lon/lat of global cell (1,1)
!     MeteoGrid_DLon = 0.0041666667   MeteoGrid_DLat = 0.0041666667   spacing in degrees
!
!  METEO_GRID_FILE (text, written by prep_meteo_flow.py):
!     line 1   NX NY
!     line 2   LON0 LAT0 DLON DLAT        SW node and spacing (deg) of the pressure grid
!     line 3   NT                         number of snapshots
!     NT lines TIME PFILE VFILE           model time (s), snapshot, flow to next snapshot
!                                         ("none" on the last line); relative to this file
!  PFILE: float32 little-endian, NX*NY values, x (west->east) fastest, p' in Pa
!  VFILE: two such blocks, vx then vy, displacement from this snapshot to the next,
!         in pressure-grid cells
!
!  At model time t between snapshots k and k+1, a = (t-t_k)/(t_k+1 - t_k):
!     p(x,t) = (1-a) P_k(x - a v) + a P_k+1(x + (1-a) v)          (on the pressure grid)
!  then bilinear interpolation to the model grid. Outside the pressure grid p' = 0.
!  Before the first / after the last snapshot that snapshot is held.
!-------------------------------------------------------------------------------------
SUBROUTINE MeteoGrid_Setup
  USE GLOBAL,ONLY : INPUT_FILE_NAME
# if defined (PARALLEL)
  USE GLOBAL,ONLY : iista,jjsta
# endif
# if !defined (CARTESIAN)
  USE GLOBAL,ONLY : Lon_West,Lat_South,Dphi,Dtheta
# endif
  USE INPUT_READ
  IMPLICIT NONE
  CHARACTER(LEN=200) :: FILE_NAME, DIR, pf, vf
  INTEGER :: ierr, I, J, n, k, ig, jg
  REAL(SP) :: x, rho
  INTEGER :: ibuf(3)
  REAL(SP) :: rbuf(4)

  FILE_NAME = INPUT_FILE_NAME
  CALL READ_STRING(METEO_GRID_FILE,FILE_NAME,'METEO_GRID_FILE',ierr)
  IF(ierr==1) CALL MeteoGrid_Stop('METEO_GRID_FILE missing in input.txt')
  CALL READ_LOGICAL(MG_UseFlow,FILE_NAME,'MeteoGrid_Flow',ierr)
  IF(ierr==1) MG_UseFlow = .TRUE.
  CALL READ_FLOAT(rho,FILE_NAME,'MeteoGrid_RhoWater',ierr)
  IF(ierr==1) rho = 1025.0_SP
  MG_RhoG = rho*Grav

# if defined (CARTESIAN)
  CALL READ_FLOAT(MG_GLon0,FILE_NAME,'MeteoGrid_Lon0',ierr)
  IF(ierr==1) CALL MeteoGrid_Stop('MeteoGrid_Lon0 missing (needed in CARTESIAN builds)')
  CALL READ_FLOAT(MG_GLat0,FILE_NAME,'MeteoGrid_Lat0',ierr)
  IF(ierr==1) CALL MeteoGrid_Stop('MeteoGrid_Lat0 missing (needed in CARTESIAN builds)')
  CALL READ_FLOAT(MG_GDLon,FILE_NAME,'MeteoGrid_DLon',ierr)
  IF(ierr==1) CALL MeteoGrid_Stop('MeteoGrid_DLon missing (needed in CARTESIAN builds)')
  CALL READ_FLOAT(MG_GDLat,FILE_NAME,'MeteoGrid_DLat',ierr)
  IF(ierr==1) CALL MeteoGrid_Stop('MeteoGrid_DLat missing (needed in CARTESIAN builds)')
# else
  MG_GLon0 = Lon_West
  MG_GLat0 = Lat_South
  MG_GDLon = Dphi
  MG_GDLat = Dtheta
# endif

! folder of the control file (data file names are relative to it)
  k = INDEX(METEO_GRID_FILE,'/',BACK=.TRUE.)
  DIR = ' '
  IF(k>0) DIR = METEO_GRID_FILE(1:k)

# if defined (PARALLEL)
  IF(myid==0)THEN
# endif
    OPEN(301,FILE=TRIM(METEO_GRID_FILE),STATUS='OLD',IOSTAT=ierr)
    IF(ierr/=0) CALL MeteoGrid_Stop('cannot open '//TRIM(METEO_GRID_FILE))
    READ(301,*) MG_NX, MG_NY
    READ(301,*) MG_Lon0, MG_Lat0, MG_DLon, MG_DLat
    READ(301,*) MG_NT
# if defined (PARALLEL)
  ENDIF
  ibuf = (/MG_NX, MG_NY, MG_NT/)
  rbuf = (/MG_Lon0, MG_Lat0, MG_DLon, MG_DLat/)
  CALL MPI_BCAST(ibuf,3,MPI_INTEGER,0,MPI_COMM_WORLD,ier)
  CALL MPI_BCAST(rbuf,4,MPI_SP,0,MPI_COMM_WORLD,ier)
  MG_NX = ibuf(1); MG_NY = ibuf(2); MG_NT = ibuf(3)
  MG_Lon0 = rbuf(1); MG_Lat0 = rbuf(2); MG_DLon = rbuf(3); MG_DLat = rbuf(4)
# endif

  ALLOCATE(MG_Times(MG_NT), MG_PFiles(MG_NT), MG_VFiles(MG_NT), &
           MG_PA(MG_NX,MG_NY), MG_PC(MG_NX,MG_NY), MG_VX(MG_NX,MG_NY), MG_VY(MG_NX,MG_NY), &
           MG_PW(MG_NX,MG_NY), MG_Buf(MG_NX,MG_NY), &
           MG_I0(Mloc), MG_WX(Mloc), MG_InX(Mloc), MG_J0(Nloc), MG_WY(Nloc), MG_InY(Nloc))
  MG_VX = 0.0_SP
  MG_VY = 0.0_SP
  MG_PW = 0.0_SP

# if defined (PARALLEL)
  IF(myid==0)THEN
# endif
    DO n = 1, MG_NT
      READ(301,*) MG_Times(n), pf, vf
      MG_PFiles(n) = TRIM(DIR)//TRIM(pf)
      MG_VFiles(n) = TRIM(DIR)//TRIM(vf)
    ENDDO
    CLOSE(301)
# if defined (PARALLEL)
  ENDIF
  CALL MPI_BCAST(MG_Times,MG_NT,MPI_SP,0,MPI_COMM_WORLD,ier)
# endif

! model grid -> pressure grid indices/weights (both regular in lon/lat -> separable)
  DO I = 1, Mloc
# if defined (PARALLEL)
    ig = (iista-1) + I - Nghost
# else
    ig = I - Nghost
# endif
    x = (MG_GLon0 + (ig-1)*MG_GDLon - MG_Lon0)/MG_DLon
    MG_InX(I) = (x >= 0.0_SP .AND. x <= REAL(MG_NX-1,SP))
    MG_I0(I) = MIN(MAX(INT(FLOOR(x))+1,1),MG_NX-1)
    MG_WX(I) = MIN(MAX(x - REAL(MG_I0(I)-1,SP),0.0_SP),1.0_SP)
  ENDDO
  DO J = 1, Nloc
# if defined (PARALLEL)
    jg = (jjsta-1) + J - Nghost
# else
    jg = J - Nghost
# endif
    x = (MG_GLat0 + (jg-1)*MG_GDLat - MG_Lat0)/MG_DLat
    MG_InY(J) = (x >= 0.0_SP .AND. x <= REAL(MG_NY-1,SP))
    MG_J0(J) = MIN(MAX(INT(FLOOR(x))+1,1),MG_NY-1)
    MG_WY(J) = MIN(MAX(x - REAL(MG_J0(J)-1,SP),0.0_SP),1.0_SP)
  ENDDO

! the part of the pressure grid this rank needs (only that part is advected each step)
  MG_CI1 = MG_NX; MG_CI2 = 1; MG_CJ1 = MG_NY; MG_CJ2 = 1
  DO I = 1, Mloc
    IF(MG_InX(I))THEN
      MG_CI1 = MIN(MG_CI1, MG_I0(I)); MG_CI2 = MAX(MG_CI2, MG_I0(I)+1)
    ENDIF
  ENDDO
  DO J = 1, Nloc
    IF(MG_InY(J))THEN
      MG_CJ1 = MIN(MG_CJ1, MG_J0(J)); MG_CJ2 = MAX(MG_CJ2, MG_J0(J)+1)
    ENDIF
  ENDDO

! first pair
  MG_K = 1
  CALL MeteoGrid_ReadBin(MG_PFiles(1), MG_PA)
  IF(MG_NT >= 2)THEN
    CALL MeteoGrid_ReadBin(MG_PFiles(2), MG_PC)
    IF(MG_UseFlow) CALL MeteoGrid_ReadBin(MG_VFiles(1), MG_VX, MG_VY)
  ELSE
    MG_PC = MG_PA
  ENDIF

# if defined (PARALLEL)
  IF(myid==0)THEN
# endif
    WRITE(*,'(A,I6,A,I5,A,I5,A,L2)')'MeteoGrid: ',MG_NT,' snapshots, grid ',MG_NX,' x ',MG_NY, &
          ', optical flow:',MG_UseFlow
    WRITE(3,'(A,I6,A,I5,A,I5,A,L2)')'MeteoGrid: ',MG_NT,' snapshots, grid ',MG_NX,' x ',MG_NY, &
          ', optical flow:',MG_UseFlow
    WRITE(3,'(A,4F14.8)')'  pressure grid lon0 lat0 dlon dlat: ',MG_Lon0,MG_Lat0,MG_DLon,MG_DLat
    WRITE(3,'(A,4F14.8)')'  model grid    lon0 lat0 dlon dlat: ',MG_GLon0,MG_GLat0,MG_GDLon,MG_GDLat
    WRITE(3,'(A,2F14.2)')'  first / last snapshot time (s): ',MG_Times(1),MG_Times(MG_NT)
# if defined (PARALLEL)
  ENDIF
# endif
END SUBROUTINE MeteoGrid_Setup


SUBROUTINE MeteoGrid_ReadBin(fname, A, B)
! rank 0 reads one (A) or two (A, B) float32 blocks of NX*NY values, then broadcast
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: fname
  REAL(SP), DIMENSION(MG_NX,MG_NY), INTENT(OUT) :: A
  REAL(SP), DIMENSION(MG_NX,MG_NY), INTENT(OUT), OPTIONAL :: B
  INTEGER :: ierr

# if defined (PARALLEL)
  IF(myid==0)THEN
# endif
    OPEN(302,FILE=TRIM(fname),STATUS='OLD',FORM='UNFORMATTED',ACCESS='STREAM', &
         CONVERT='LITTLE_ENDIAN',IOSTAT=ierr)
    IF(ierr/=0) CALL MeteoGrid_Stop('cannot open '//TRIM(fname))
    READ(302,IOSTAT=ierr) MG_Buf
    IF(ierr/=0) CALL MeteoGrid_Stop('file too short: '//TRIM(fname))
    A = REAL(MG_Buf,SP)
    IF(PRESENT(B))THEN
      READ(302,IOSTAT=ierr) MG_Buf
      IF(ierr/=0) CALL MeteoGrid_Stop('file too short: '//TRIM(fname))
      B = REAL(MG_Buf,SP)
    ENDIF
    CLOSE(302)
# if defined (PARALLEL)
  ENDIF
  CALL MPI_BCAST(A,MG_NX*MG_NY,MPI_SP,0,MPI_COMM_WORLD,ier)
  IF(PRESENT(B)) CALL MPI_BCAST(B,MG_NX*MG_NY,MPI_SP,0,MPI_COMM_WORLD,ier)
# endif
END SUBROUTINE MeteoGrid_ReadBin


REAL(SP) FUNCTION MeteoGrid_Bil(F, x, y)
! bilinear value of F at fractional (1-based) grid position (x, y), clamped to the grid
  IMPLICIT NONE
  REAL(SP), DIMENSION(MG_NX,MG_NY), INTENT(IN) :: F
  REAL(SP), INTENT(IN) :: x, y
  REAL(SP) :: xc, yc, wx, wy
  INTEGER :: i0, j0
  xc = MIN(MAX(x, 1.0_SP), REAL(MG_NX,SP))
  yc = MIN(MAX(y, 1.0_SP), REAL(MG_NY,SP))
  i0 = MIN(INT(xc), MG_NX-1)
  j0 = MIN(INT(yc), MG_NY-1)
  wx = xc - REAL(i0,SP)
  wy = yc - REAL(j0,SP)
  MeteoGrid_Bil = (1.0_SP-wx)*(1.0_SP-wy)*F(i0,j0)   + wx*(1.0_SP-wy)*F(i0+1,j0) &
                + (1.0_SP-wx)*wy*F(i0,j0+1)          + wx*wy*F(i0+1,j0+1)
END FUNCTION MeteoGrid_Bil


SUBROUTINE MeteoGrid_Forcing
  USE GLOBAL,ONLY : TIME
  IMPLICIT NONE
  INTEGER :: I, J, i0, j0
  REAL(SP) :: a, wx, wy, vx, vy

! move to the snapshot pair (K, K+1) that brackets TIME
  DO WHILE (MG_K+1 < MG_NT)
    IF(TIME <= MG_Times(MG_K+1)) EXIT
    MG_K = MG_K + 1
    MG_PA = MG_PC
    CALL MeteoGrid_ReadBin(MG_PFiles(MG_K+1), MG_PC)
    IF(MG_UseFlow) CALL MeteoGrid_ReadBin(MG_VFiles(MG_K), MG_VX, MG_VY)
  ENDDO

  IF(MG_NT < 2)THEN
    a = 0.0_SP
  ELSE
    a = (TIME - MG_Times(MG_K))/(MG_Times(MG_K+1) - MG_Times(MG_K))
    a = MIN(MAX(a, 0.0_SP), 1.0_SP)
  ENDIF

! p' at time TIME on the part of the pressure grid this rank needs
  DO j0 = MG_CJ1, MG_CJ2
  DO i0 = MG_CI1, MG_CI2
    IF(a <= 0.0_SP)THEN
      MG_PW(i0,j0) = MG_PA(i0,j0)
    ELSEIF(a >= 1.0_SP)THEN
      MG_PW(i0,j0) = MG_PC(i0,j0)
    ELSE
      vx = MG_VX(i0,j0); vy = MG_VY(i0,j0)
      MG_PW(i0,j0) = (1.0_SP-a)*MeteoGrid_Bil(MG_PA, REAL(i0,SP)-a*vx, REAL(j0,SP)-a*vy) &
                   + a*MeteoGrid_Bil(MG_PC, REAL(i0,SP)+(1.0_SP-a)*vx, REAL(j0,SP)+(1.0_SP-a)*vy)
    ENDIF
  ENDDO
  ENDDO

! pressure grid -> model grid, Pa -> m of water
  DO J = 1, Nloc
  DO I = 1, Mloc
    IF(MG_InX(I).AND.MG_InY(J))THEN
      i0 = MG_I0(I); j0 = MG_J0(J); wx = MG_WX(I); wy = MG_WY(J)
      StormPressureTotal(I,J) = ((1.0_SP-wx)*(1.0_SP-wy)*MG_PW(i0,j0) + wx*(1.0_SP-wy)*MG_PW(i0+1,j0) &
                               + (1.0_SP-wx)*wy*MG_PW(i0,j0+1)        + wx*wy*MG_PW(i0+1,j0+1)) / MG_RhoG
    ELSE
      StormPressureTotal(I,J) = 0.0_SP
    ENDIF
  ENDDO
  ENDDO

  DO J=Jbeg,Jend
  DO I=Ibeg,Iend
     StormPressureX(I,J) = -Grav*H(I,J)*  &
             (StormPressureTotal(I+1,J)-StormPressureTotal(I-1,J))/2.0_SP/DXm(I,J)
     StormPressureY(I,J) = -Grav*H(I,J)*  &
             (StormPressureTotal(I,J+1)-StormPressureTotal(I,J-1))/2.0_SP/DYm(I,J)
  ENDDO
  ENDDO
END SUBROUTINE MeteoGrid_Forcing


SUBROUTINE MeteoGrid_Stop(msg)
  IMPLICIT NONE
  CHARACTER(LEN=*), INTENT(IN) :: msg
# if defined (PARALLEL)
  WRITE(*,*) 'MeteoGrid ERROR: ', TRIM(msg)
  CALL MPI_ABORT(MPI_COMM_WORLD, 1, ier)
# else
  WRITE(*,*) 'MeteoGrid ERROR: ', TRIM(msg)
# endif
  STOP
END SUBROUTINE MeteoGrid_Stop

END MODULE METEO_MODULE

# endif 
! end meteo
