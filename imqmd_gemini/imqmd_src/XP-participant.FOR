	program fragment

	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'ETABLE.FOR'
C	INCLUDE 'POTEGY.FOR'

      CHARACTER*3 FLAG
      CHARACTER*77 INPUTSTR
	INTEGER INITI,NEV,PARANO,IFLAG1,IFLAG4,
     &	   ICOLL,FLAG0,KEY
	INTEGER LINE,PROFLG,TARFLG,IMPFLG,TIMFLG,INIFLG,EPPFLG,NEVFLG,
     &       PSLFLG,FLGFLG
	CHARACTER*8 SKYVER


	INTEGER I,J,NEV0,NEV1,I0
	REAL*8 BIMP
	REAL*8 BETAP,BETAT,E1,PZ1

	INTEGER M,MM,MMM,M1,K,KK,IC,NUMP,NUMP0
	INTEGER :: II(500,500),IT(500),ITT(500)
	REAL*8 DR,DP
	INTEGER :: MC(500),MZ(500)

	REAL*8 STR
	DIMENSION STR(10)
	REAL*8 XTMP1(500),YTMP1(500),ZTMP1(500),
     +	PXTMP1(500),PYTMP1(500),PZTMP1(500)
	REAL*8 XTMP2(500),YTMP2(500),ZTMP2(500),
     +	PXTMP2(500),PYTMP2(500),PZTMP2(500)
	REAL*8 XTMP3(500),YTMP3(500),ZTMP3(500),
     +	PXTMP3(500),PYTMP3(500),PZTMP3(500)
	REAL*8 XTMP4(500),YTMP4(500),ZTMP4(500),
     +	PXTMP4(500),PYTMP4(500),PZTMP4(500)
               
       INTEGER  EMTMP1(500),EMTMP2(500),EMTMP3(500),EMTMP4(500)
       INTEGER  ISOTMP1(500),ISOTMP2(500),ISOTMP3(500),ISOTMP4(500)
       INTEGER  IDTMP1(500),IDTMP2(500),IDTMP3(500),IDTMP4(500)
      INTEGER Ind(500)
      real*8 rn,ND1,ND2

      INTEGER K1,K2,K3,K4,k1max,k2max,k3max,k4max
      INTEGER K1last,K2last,K3last,K4last
	REAL*8 EX,DR2,COU(500),AL,SAL,dp2
	INTEGER IDR,IMIN,IMAX

	integer tagcol
	REAL*8 NCOL_P,NCOL,NCOLa
	REAL*8 BCM,GAMCM,GG,PB,ECL
	REAL*8 BX1,BY1,BZ1,PCX,PCY,PCZ
	REAL*8 RX,RY,RZ,RXLAB,RYLAB,RZLAB
	REAL*8 PXLAB,PYLAB,PZLAB,ECLAB
	REAL*8 UX,UY,UZ
	REAL*8 BXL,BYL,BZL
	REAL*8 ALPHA0,BETA0,EPOT,ESURF_ASY,EKIN,EKIN0
	real*8 syma1,syma2,syma3,ESYM,SYMT
	real*8 ealpha,ebeta,esurf,ecou,efmass
	real*8 emd0,emd
	REAL*8 RAN2,RANTMP

	REAL*8 THETA_MC,THETA_LAB,PMOD,PMODLAB

	REAL*8 BEAZ
	COMMON/BINDENG/ BEAZ(0:500,0:500)
      
      INTEGER,PARAMETER ::  MCLAB=2  ! 1 for MC; 2 for LAB
c      REAL*8,PARAMETER ::  TCM=300.0
      REAL*8 TCM

	REAL*8 TOTMASS,TOTMASSP,TOTMASST
      real*8 xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT

	OPEN(1,FILE='QMDRP.DAT',FORM='UNFORMATTED',
     +	ACCESS='DIRECT',RECL=4,STATUS='OLD')
	OPEN(5,FILE='INPUT.DAT',STATUS='OLD')
	OPEN(UNIT=71,FILE='SKYPARA.DAT',STATUS='OLD')
	OPEN(UNIT=7,FILE='PARA.DAT',STATUS='OLD')
	OPEN(2,FILE='np-participant.dat')

	TCM=300.0

CCC-------------- READ INPUT FILE ---
CCC*************************************************CCC
C	THE INPUT FILE AS FOLLOWS                       C
CCC*************************************************CCC
      LINE=0
	PROFLG=0
	TARFLG=0
	IMPFLG=0
	TIMFLG=0
	INIFLG=0
	EPPFLG=0
	NEVFLG=0
	PSLFLG=0
	FLGFLG=0
C	READ INPUT LINES
1     CONTINUE
      LINE=LINE+1
      READ(5,100) FLAG,INPUTSTR
100   FORMAT(1A3,1A77)

      IF(FLAG.EQ.'###'.OR.FLAG.EQ.'   ') GOTO 1
C	XXX OR END: TREAT LINE AS END OF INPUT MARKER
      IF(FLAG.EQ.'xxx'.OR.FLAG.EQ.'end') THEN
	GOTO 2
      
C PRO: DEFINE PROJECTILE
      ELSEIF(FLAG.EQ.'pro'.OR.FLAG.EQ.'PRO') THEN
         READ(INPUTSTR,FMT=*,ERR=111,END=111) NPR,NZPR
         WRITE(*,*)'-----> PROJECTILE IS OK <-----', NPR,NZPR,CPRO

C TAR: DEFINE TARGET
      ELSEIF(FLAG.EQ.'tar'.OR.FLAG.EQ.'TAR') THEN
         READ(INPUTSTR,FMT=*,ERR=22,END=22) NTA,NZTA
         WRITE(*,*)'-----> TARGET IS OK <-----', NTA,NZTA,CTAR

C IMP: IMPACT PARAMETERS
      ELSEIF(FLAG.EQ.'imp'.OR.FLAG.EQ.'IMP') THEN
         READ(INPUTSTR,FMT=*,ERR=33,END=33) BMIN,BMAX,DB
         WRITE(*,*)'-----> IMPACT PARAMETERS ARE OK <-----', 
     &		  BMIN,BMAX,DB
C DIS: DISTANCE BETWEEN THE PROJECTILE AND TARGET
      ELSEIF(FLAG.EQ.'dis'.OR.FLAG.EQ.'DIS') THEN
         READ(INPUTSTR,FMT=*,ERR=33,END=33) D00
         WRITE(*,*)'-----> DISTANCE: PROJECTILE & TARGET<-----', 
     &		  D00
C TIM: TIME STEP, NUMBER AND THE OUTPUT TIME INTERVAL
      ELSEIF(FLAG.EQ.'tim'.OR.FLAG.EQ.'TIM') THEN
         READ(INPUTSTR,FMT=*,ERR=44,END=44) DT,NT,DOUT
         WRITE(*,*)'-----> TIME CONTROL IS OK <-----', DT,NT,DOUT

C TIM: TIME TO RECORD DATA							!! BY ONLY 2005.9.5
      ELSEIF(FLAG.EQ.'trc'.OR.FLAG.EQ.'TRC') THEN
         READ(INPUTSTR,FMT=*,ERR=444,END=444) TRC1,TRC2,TRC3,TRC4,TRC5,
     &    TRC6,TRC7,TRC8,TRC9,TRC10
         WRITE(*,*)'-----> TIME CONTROL IS OK <-----', TRC1,TRC2,TRC3,
     &   TRC4,TRC5,TRC6,TRC7,TRC8,TRC9,TRC10

C INI: INITIAL FLAG
      ELSEIF(FLAG.EQ.'ini'.OR.FLAG.EQ.'INI') THEN
         READ(INPUTSTR,FMT=*,ERR=55,END=55) INITI
         WRITE(*,*)'-----> RANDOMUMBER GENERATOR IS OK <-----', INITI

C EPP: LAB ENERGY MEV/N
      ELSEIF(FLAG.EQ.'epl'.OR.FLAG.EQ.'EPL') THEN
         READ(INPUTSTR,FMT=*,ERR=66,END=66) EPP
         WRITE(*,*)'-----> LAB ENERGY IS OK <-----', EPP
C ECM: C.M. ENERGY MEV
      ELSEIF(FLAG.EQ.'emc'.OR.FLAG.EQ.'EMC') THEN
         READ(INPUTSTR,FMT=*,ERR=66,END=66) ECM
         WRITE(*,*)'-----> LAB ENERGY IS OK <-----', ECM

C NEV: NUMBER OF EVENTS
      ELSEIF(FLAG.EQ.'nev') THEN
         READ(INPUTSTR,FMT=*,ERR=77,END=77) NRUNS
         WRITE(*,*)'-----> NUMBER OF EVENTS IS OK <-----', NRUNS
C RH0: THE NORMAL DENSITY
      ELSEIF(FLAG.EQ.'RH0') THEN
         READ(INPUTSTR,FMT=*,ERR=77,END=77) RHP0
         WRITE(*,*)'-----> RHO0 IS OK <-----', RHP0

C PSL: SELECT COMMON PARAMETERS 
      ELSEIF(FLAG.EQ.'psl') THEN
         READ(INPUTSTR,FMT=*,ERR=88,END=88) PARANO
         WRITE(*,*)'-----> PARAMETERS SELECT IS OK <-----', PARANO

C FLG: FLAGS CONTROL
      ELSEIF(FLAG.EQ.'flg') THEN
         READ(INPUTSTR,FMT=*,ERR=99,END=99) COL,INITFLAG,FLAGPC
         WRITE(*,*)'-----> FLAGS CONTROL IS OK <-----',COL,INITFLAG,
     +	   FLAGPC
C eos: FLAGS CONTROL DIFFERENT EOS
      ELSEIF(FLAG.EQ.'eos') THEN
         READ(INPUTSTR,FMT=*,ERR=99,END=99) EOS

C IOF: FLAGS CONTROL OUTPUT FILE
      ELSEIF(FLAG.EQ.'IOF'.OR.FLAG.EQ.'iof') THEN
	   READ(INPUTSTR,FMT=*,ERR=99,END=99) IOFILE

C IOF: FLAGS CONTROL SAMPLE OR QMD SIMULATION
      ELSEIF(FLAG.EQ.'SOQ'.OR.FLAG.EQ.'soq') THEN
	   READ(INPUTSTR,FMT=*,ERR=99,END=99) SOQ
C IOF: FLAGS CONTROL skyrme parameter select
      ELSEIF(FLAG.EQ.'SKS'.OR.FLAG.EQ.'sks') THEN
	   READ(INPUTSTR,FMT=*,ERR=99,END=99) SKYSEL
C ges: FLAGS gamma for nolinear symmetrical energy
      ELSEIF(FLAG.EQ.'ges') THEN
         READ(INPUTSTR,FMT=*,ERR=99,END=99) GAMMAES

C IOF: FLAGS CONTROL WIDTH OF WAVE PACKAGE SELECT
      ELSEIF(FLAG.EQ.'WWP'.OR.FLAG.EQ.'wwp') THEN
	   READ(INPUTSTR,FMT=*,ERR=99,END=99) WDFLAG

C IOF: FLAGS CONTROL MDI
      ELSEIF(FLAG.EQ.'MDI'.OR.FLAG.EQ.'mdi') THEN
	   READ(INPUTSTR,FMT=*,ERR=99,END=99) MDIFLAG

C IOF: FLAGS CONTROL LCP
      ELSEIF(FLAG.EQ.'LCP'.OR.FLAG.EQ.'lcp') THEN
	   READ(INPUTSTR,FMT=*,ERR=99,END=99) LCPFLAG,HC0,RC0,DC0
	END IF
	GOTO 1

2     CONTINUE
	GOTO 38

111	WRITE(*,*)'PROJECTILE DATA ERRO',LINE,FLAG
	STOP
22	WRITE(*,*)'TARGET DATA ERRO',LINE,FLAG
	STOP
33	WRITE(*,*)'IMPACT PARAMETERS ERRO',LINE,FLAG
	STOP
44	WRITE(*,*)'TIME CONTROL ERRO',LINE,FLAG
	STOP
444	WRITE(*,*)'TIME TO RECORD CONTROL ERRO',LINE,FLAG
	STOP
55	WRITE(*,*)'RANDOMUMBER GENERATOR ERRO',LINE,FLAG
	STOP
66	WRITE(*,*)'LAB ENERGY ERRO',LINE,FLAG
	STOP
77	WRITE(*,*)'NUMBER OF EVENTS ERRO',LINE,FLAG
	STOP
88	WRITE(*,*)'PARAMETERS SELECT ERRO',LINE,FLAG
	STOP
99	WRITE(*,*)'FLAGS CONTROL ERRO',LINE,FLAG
	STOP
38	CONTINUE
CCC*************************************************CCC
C	READ THE INTERACTION PARAMETERS FROM FILE $7$   C
CCC*************************************************CCC

	NP=NPR+NTA

	IB0=0
	DO BIMP=BMIN,REAL(BMAX+0.1),DB
	IB0=IB0+1

	DO NEV0=1,NRUNS
	NEV1=1000
	NEV1=NEV1*NEV0
	k1=0
	k1max=0
	k2=0
	k2max=0
	k3=0
	k3max=0
	k4=0
	k4max=0
	IF(MOD(NEV0,100).EQ.0) PRINT*," BIMP ,NEV0",BIMP,NEV0
	  DO J=1,24
	  	call random_number(rn)
	  	IF(J.LE.5) then  ! PROTON FROM PROJ
		ND1=1
		ND2=NZPR
	      ENDIF
	      IF(J.GT.5 .AND. J.LE.12) then  ! NEUTRON FROM PROJ
		ND1=NZPR+1
		ND2=NPR
	      ENDIF
	  	IF(J.GT.12 .AND. J.LE.17) then  ! PROTON FROM TARG
		ND1=NPR+1
		ND2=NPR+NZTA
	      ENDIF
	      IF(J.GT.17 .AND. J.LE.24) then  ! NEUTRON FROM PROJ
		ND1=NPR+NZTA+1
		ND2=NP
	      ENDIF	     
	      Ind(J)  = ND1 + floor((ND2 + 1 - ND1) * RN)
	  ENDDO

		DO I=1,NP
			DO J=1,9
			READ(1,REC=(J+(I-1)*9)+(NEV0-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9	) STR(J)
			ENDDO

			X(I)  =STR(1)
			Y(I)  =STR(2)
			Z(I)  =STR(3)
			PX(I) =STR(4)
			PY(I) =STR(5)
			PZ(I) =STR(6)
			EM(I) =STR(7)
			ISO(I)=STR(8)
			ID(I) =STR(9)
			IF(ID(I).ne.1 .and. ID(I).lt.5000) THEN  !from proj.
				if(iso(i).eq.1) then ! proj. proton
				k1=k1+1
				if(k1.gt.k1max) k1max=k1
				XTMP1(K1) =X(I)
				YTMP1(K1) =Y(I)
				ZTMP1(K1) =Z(I)
				PXTMP1(K1)=PX(I)
				PYTMP1(K1)=PY(I)
				PZTMP1(K1)=PZ(I)
				EMTMP1(K1)=I
				ISOTMP1(K1)=ISO(I)
				IDTMP1(K1)=ID(I)-1
				endif
				if(iso(i).eq.-1) then ! proj. neutron
				K2=K2+1
				if(K2.gt.K2max) K2max=K2
				XTMP2(K2) =X(I)
				YTMP2(K2) =Y(I)
				ZTMP2(K2) =Z(I)
				PXTMP2(K2)=PX(I)
				PYTMP2(K2)=PY(I)
				PZTMP2(K2)=PZ(I)
				EMTMP2(K2)=I
				ISOTMP2(K2)=ISO(I)
				IDTMP2(K2)=ID(I)-1
				endif
			ENDIF

			IF(ID(I).ne.5001 .and. ID(I).gt.5000) THEN  !from targ.
				if(iso(i).eq.1) then ! targ. proton
				K3=K3+1
				if(K3.gt.K3max) K3max=K3
				XTMP3(K3) =X(I)
				YTMP3(K3) =Y(I)
				ZTMP3(K3) =Z(I)
				PXTMP3(K3)=PX(I)
				PYTMP3(K3)=PY(I)
				PZTMP3(K3)=PZ(I)
				EMTMP3(K3)=I
				ISOTMP3(K3)=ISO(I)
				IDTMP3(K3)=ID(I)-5000
				endif
				if(iso(i).eq.-1) then ! targ. neutron
				K4=K4+1
				if(K4.gt.K4max) K4max=K4
				XTMP4(K4) =X(I)
				YTMP4(K4) =Y(I)
				ZTMP4(K4) =Z(I)
				PXTMP4(K4)=PX(I)
				PYTMP4(K4)=PY(I)
				PZTMP4(K4)=PZ(I)
				EMTMP4(K4)=I
				ISOTMP4(K4)=ISO(I)
				IDTMP4(K4)=ID(I)-5000
				endif
			ENDIF

C 		if(k1max.ge.5 .and. k3max.ge.5) then
C 	DO i=1,5
C      	  WRITE(2,'(6F12.6,2I6)') XTMP1(I),YTMP1(I),ZTMP1(I),
C      +     	  PXTMP1(I),PYTMP1(I),PZTMP1(I),ISOTMP1(I),EMTMP1(I)
C       enddo
C 	DO i=1,5
C      	  WRITE(2,'(6F12.6,2I6)') XTMP3(I),YTMP3(I),ZTMP3(I),
C      +     	  PXTMP3(I),PYTMP3(I),PZTMP3(I),ISOTMP3(I),EMTMP3(I)
C       enddo

C 		if(k1max.gt.5 .and. k3max.lt.5) then
C 	DO i=1,5
C       WRITE(2,'(6F12.6,2I6)') XTMP1(I),YTMP1(I),ZTMP1(I),
C      +     	  PXTMP1(I),PYTMP1(I),PZTMP1(I),ISOTMP1(I),EMTMP1(I)
C       enddo
C 	DO i=1,k3max
C      	  WRITE(2,'(6F12.6,2I6)') XTMP3(I),YTMP3(I),ZTMP3(I),
C      +     	  PXTMP3(I),PYTMP3(I),PZTMP3(I),ISOTMP3(I),EMTMP3(I)
C       enddo
C 	DO i=6,(10-k3max)
C      	  WRITE(2,'(6F12.6,2I6)') XTMP1(I),YTMP1(I),ZTMP1(I),
C      +     	  PXTMP1(I),PYTMP1(I),PZTMP1(I),ISOTMP1(I),EMTMP1(I)
C       enddo

C 		if(k1max.lt.5 .and. k3max.gt.5) then
C 	DO i=1,k1max
C       WRITE(2,'(6F12.6,2I6)') XTMP1(I),YTMP1(I),ZTMP1(I),
C      +     	  PXTMP1(I),PYTMP1(I),PZTMP1(I),ISOTMP1(I),EMTMP1(I)
C       enddo
C       DO i=k1max+1,5

C       WRITE(2,'(6F12.6,2I6)') XTMP3(I),YTMP3(I),ZTMP3(I),
C      +     	  PXTMP3(I),PYTMP3(I),PZTMP3(I),ISOTMP3(I),EMTMP3(I)
C       enddo
C 	DO i=1,5
C      	  WRITE(2,'(6F12.6,2I6)') XTMP3(I),YTMP3(I),ZTMP3(I),
C      +     	  PXTMP3(I),PYTMP3(I),PZTMP3(I),ISOTMP3(I),EMTMP3(I)
C       enddo




C 		if(k1max.lt.5 .and. k3max.lt.5) then
C 	DO Kk=1,k1max
C      	  WRITE(2,'(6F12.6,2I6)') XTMP1(I),YTMP1(I),ZTMP1(I),
C      +     	  PXTMP1(I),PYTMP1(I),PZTMP1(I),ISOTMP1(I),EMTMP1(I)
C       enddo
C 	DO Kk=1,k3max
C      	  WRITE(2,'(6F12.6,2I6)') XTMP3(I),YTMP3(I),ZTMP3(I),
C      +     	  PXTMP3(I),PYTMP3(I),PZTMP3(I),ISOTMP3(I),EMTMP3(I)
C       enddo

C       endif


c      PRINT*, I,X(I),EM(I),ISO(I),NEV0
c      ENDIF
      ENDDO



	    xcPT=0.
		ycPT=0.
		zcPT=0.

	    xcP=0.
		ycP=0.
		zcP=0.

	    xcT=0.
		ycT=0.
		zcT=0.

	TOTMASS=DBLE((NZPR+NZTA)*EM(NZPR)+
     +	(NP-NZPR-NZTA)*EM(NZPR+1))
	TOTMASSP=DBLE((NZPR)*EM(NZPR)+
     +	(NPR-NZPR)*EM(NZPR+1))
	TOTMASST=DBLE((NZTA)*EM(NZPR)+
     +	(NTA-NZTA)*EM(NZPR+1))


	Do 817 I0=1,NP
		IF(I0.LE.NPR) THEN
		xcP=xcP+EM(I0)*x(i0)/TOTMASSP
		ycP=ycP+EM(I0)*y(i0)/TOTMASSP
		zcP=zcP+EM(I0)*z(i0)/TOTMASSP
		ELSE
		xcT=xcT+EM(I0)*x(i0)/TOTMASST
		ycT=ycT+EM(I0)*y(i0)/TOTMASST
		zcT=zcT+EM(I0)*z(i0)/TOTMASST
		ENDIF
		xcPT=xcPT+EM(I0)*x(i0)/TOTMASS
		ycPT=ycPT+EM(I0)*y(i0)/TOTMASS
		zcPT=zcPT+EM(I0)*z(i0)/TOTMASS
817	continue

       WRITE(2,'(5I6,9f12.6)') NEV0,K1max,k3max,k2max,k4max
     &   ,xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT

     	  do k1=1,k1max
     	       WRITE(2,'(6F12.6,2I6)') XTMP1(k1),YTMP1(k1),ZTMP1(k1),
     +       PXTMP1(k1),PYTMP1(k1),PZTMP1(k1),ISOTMP1(k1),IDTMP1(k1)
c      print*, 'k1:',k1,NEV0
      k1last=k1
     	  if(k1.ge.5) exit
     	enddo
     	do k3=1,k3max
     	    WRITE(2,'(6F12.6,2I6)') XTMP3(k3),YTMP3(k3),ZTMP3(k3),
     +       PXTMP3(k3),PYTMP3(k3),PZTMP3(k3),ISOTMP3(k3),IDTMP3(k3)
c      print*, 'k3,k1,k1+k3:',k3,k1last,k1last+k3,NEV0
      k3last=k3
     	  if(k1last+k3last.ge.10)  exit
     	enddo
     	if(k1last+k3last.lt.10 .and. k1last.lt.k1max) then
     	 do k1=6,k1max
     	 	WRITE(2,'(6F12.6,2I6)') XTMP1(k1),YTMP1(k1),ZTMP1(k1),
     +       PXTMP1(k1),PYTMP1(k1),PZTMP1(k1),ISOTMP1(k1),IDTMP1(k1)
        if(k1+k1last+k3last.ge.10)  exit
     	 enddo
      endif

     	  do k2=1,k2max
     	       WRITE(2,'(6F12.6,2I6)') XTMP2(k2),YTMP2(k2),ZTMP2(k2),
     +       PXTMP2(k2),PYTMP2(k2),PZTMP2(k2),ISOTMP2(k2),IDTMP2(k2)
c      print*, 'k2:',k2,NEV0
      k2last=k2
     	  if(k2.ge.7) exit
     	enddo
     	do k4=1,k4max
     	    WRITE(2,'(6F12.6,2I6)') XTMP4(k4),YTMP4(k4),ZTMP4(k4),
     +       PXTMP4(k4),PYTMP4(k4),PZTMP4(k4),ISOTMP4(k4),IDTMP4(k4)
c      print*, 'k4,k2,k2+k4:',k4,k2last,k2last+k4,NEV0
      k4last=k4
     	  if(k2last+k4last.ge.14)  exit
     	enddo
     	if(k2last+k4last.lt.14 .and. k2last.lt.k2max) then
     	 do k2=8,k2max
     	 	WRITE(2,'(6F12.6,2I6)') XTMP2(k2),YTMP2(k2),ZTMP2(k2),
     +       PXTMP2(k2),PYTMP2(k2),PZTMP2(k2),ISOTMP2(k2),IDTMP2(k2)
        if(k2+k2last+k4last.ge.14)  exit
     	 enddo
      endif
CCC------------------------------------2005.11.5
1116	ENDDO		! ENDDO NEVENT

	ENDDO ! BIMP

	END