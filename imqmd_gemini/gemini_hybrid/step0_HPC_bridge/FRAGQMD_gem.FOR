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


	INTEGER I,J,NEV0,NEV1
	REAL*8 BIMP
	REAL*8 BETAP,BETAT,E1,PZ1

	INTEGER M,MM,MMM,M1,K,KK,IC,NUMP,NUMP0
	INTEGER :: II(500,500),IT(500),ITT(500)
	REAL*8 DR,DP
	INTEGER :: MC(500),MZ(500)

	REAL*8 STR
	DIMENSION STR(10)
	REAL*8 XTMP(500),YTMP(500),ZTMP(500),
     +	PXTMP,PYTMP,PZTMP,EMTMP(500),
     +	ISOTMP(500),IDTMP(500),SLTMP(500),ETMP

	COMMON/TRAN/ PXTMP(500),PYTMP(500),PZTMP(500),ETMP(500)
	REAL*8 EX,DR2,COU(500),AL,SAL,dp2
	INTEGER IDR,IMIN,IMAX

	integer tagcol
	REAL*8 NCOL_P,NCOL,NCOLa
	REAL*8 BCM,GAMCM,GG,PB,ECL
	REAL*8 BX1,BY1,BZ1,PCX,PCY,PCZ
	REAL*8 RX,RY,RZ,RXLAB,RYLAB,RZLAB
	REAL*8 PXLAB,PYLAB,PZLAB,ECLAB
C********** gemini bridge additions (2026.11) **********
	REAL*8 xcPT,ycPT,zcPT,xcP,ycP,zcP,xcT,ycT,zcT
	REAL*8 TOTMASS,TOTMASSP,TOTMASST
	REAL*8 BREAL(0:20000)
	REAL*8 BX
	INTEGER IOS,IOSB,IVDUM,IVDUM2
	LOGICAL BEX
C*******************************************************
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

	OPEN(1,FILE='QMDRP.DAT',FORM='UNFORMATTED',
     +	ACCESS='DIRECT',RECL=4,STATUS='OLD')
	OPEN(5,FILE='INPUT.DAT',STATUS='OLD')
	OPEN(6,FILE='MC-DIS.DAT')
	OPEN(UNIT=71,FILE='SKYPARA.DAT',STATUS='OLD')
	OPEN(UNIT=7,FILE='PARA.DAT',STATUS='OLD')
c	OPEN(8,FILE='gem2in.dat',STATUS='UNKNOWN')
	OPEN(88,FILE='geminiin.dat',STATUS='UNKNOWN')
	OPEN(9,FILE='PN-EKIN.DAT')
c	OPEN(15,FILE='LPAR.DAT',STATUS='UNKNOWN')
	OPEN(11,FILE='NCOL_PRO.DAT')
	OPEN(12,FILE='np-correlation.dat')

	TCM=300.0

C********** gemini bridge: load true per-event impact parameters ******
C QMD-R samples b randomly in [bmin,bmax] (b^2-weighted) per event and
C records the true value in bvalue.DAT; the OUTTRC binary does NOT carry
C per-event b, so we load it here and write it into geminiin (BX below).
	DO I=0,20000
	  BREAL(I)=0.D0
	ENDDO
	INQUIRE(FILE='bvalue.DAT',EXIST=BEX)
	IF(BEX) THEN
	  OPEN(14,FILE='bvalue.DAT',STATUS='OLD',IOSTAT=IOSB)
	  IF(IOSB.EQ.0) THEN
	    DO I=1,20000
	      READ(14,*,IOSTAT=IOSB) IVDUM,BREAL(I),IVDUM2
	      IF(IOSB.NE.0) GOTO 1901
	    ENDDO
1901	    CONTINUE
	    CLOSE(14)
	    WRITE(*,'(A,I8,A)') 'gemini bridge: bvalue.DAT loaded,',
     &		I-1,' events'
	  ENDIF
	ENDIF
C**********************************************************************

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

	IF(EOS.EQ.-1) THEN
	READ(7,*) ALPHA,BETA,GAMMA,GSUR,CS,GAMMAES,GSURASY,GTAU,ETA
	ELSEIF(EOS.EQ.2.or.EOS.EQ.1.or.EOS.EQ.0) THEN
824	READ(71,*) SKYVER
	IF(SKYVER.EQ.'END') THEN
	PRINT*, 'There is no corresponding SKYRME parameter!!!'
	stop
	ENDIF
	READ(71,*) TT0,TT1,TT2,TT3			
	READ(71,*) SKX0,SKX1,SKX2,SKX3
	READ(71,*) GAMMA0,PAIR,RHP0
	IF(SKYVER.NE.SKYSEL) GOTO 824

	GAMMA=GAMMA0+1
	ALPHA=3/8.*TT0*RHP0*2*0.001
	BETA=1/16.*TT3*RHP0**GAMMA*(GAMMA+1)*0.001
	GSUR=1/32.*(9.*TT1-5.*TT2-4.*SKX2*TT2)*RHP0*0.001
	GSURASY=-1/32.*(6.*TT1*SKX1+3.*TT1+2.*TT2*SKX2+TT2)*RHP0*0.001
c	GTAU=1/8.*(TT1*2+TT1*SKX1+2.*TT2+TT2*SKX2)*(1.5*PI*PI)**0.66667*
c     +	RHP0**1.66667*0.001*0.6
C	PRINT*, GSURASY,RHP0,6.*TT1*SKX1+3.*TT1+2.*TT2*SKX2+TT2
C	PAUSE
	GTAU=3/80.*(4*TT2*SKX2+5.*TT2+3*TT1)*(1.5*PI*PI)**0.66667*
     +	RHP0**1.66667*0.001
	ETA=1.6667
	CS=-TT0/2.*(SKX0+0.5)*RHP0*0.001
     +	-TT3/12.*(SKX3+0.5)*RHP0**GAMMA*0.001
     +	+3/20.*(3.*PI**2/2.0)**0.66667*( 
     +	(TT1*SKX1+2*TT1+TT2*SKX2+2*TT2)*5/9.
     +  +(2.*TT2*SKX2+TT2-2.*TT1*SKX1-TT1)*10/9.)*RHP0**1.66667*0.001
	SYMT=CS*0.5
	SYMA1=-TT0/4.*(SKX0+0.5)*0.001*RHP0
	SYMA2=-TT3/24.*(SKX3+0.5)*0.001*RHP0**GAMMA
	SYMA3=3/40.*(3.*PI**2/2.)**0.66667*RHP0**1.66667*
     +	( 5/9.*(TT1*SKX1+2.*TT1+TT2*SKX2+2.*TT2)
     +	+10./9*(2.*TT2*SKX2+TT2-2.*TT1*SKX1-TT1) )*0.001
	ENDIF



CCC--------------
	BEAZ=0.D0

	CALL WIDTH
	CALL COULGN
	CALL BINDEN


	NP=NTA+NPR
CCC************************************************CCC

        E1=0.938+0.001*EPP

        IF(EPP.GT.0.) PZ1=SQRT(E1*E1-0.938**2) !THE MODULE OF MOMENTUM FOR PR

          BCM=PZ1/(E1+FLOAT(NTA)/FLOAT(NPR)*0.938)	
	    GAMCM=1./SQRT(1-BCM**2)
	    PB=BCM*PZ1
	    GG=(GAMCM-1)*PB/BCM/BCM-GAMCM*E1
	    PPO=GG*BCM+PZ1       !! for the project in the cm system
	    TPO=FLOAT(NPR)/FLOAT(NTA)*PPO

		BETAP=PPO/SQRT(0.938**2+PPO**2)
		BETAT=-TPO/SQRT(0.938**2+TPO**2)
C	WRITE(8,'(4x,"b",10x,"nth",5x,"A",6x,"Z",6x,
C     +	" E(GeV)",6X,"E*(GeV)",2X,"PX(GeV/c)",2X,"PY(GeV/c)"
C     +		,2X,"PZ(GeV/c)")')
c	WRITE(8,'(4I,X,F12.6)') NTA,NZTA,NPR,NZPR,EPP
c	WRITE(8,'(11x,"Z",10x,"N",9x,"EX",13x,"JJ",5X,
c     +		"BETAX",6X,"BETAY",8X,"BETAZ",8X"BIMP")') 
	WRITE(9,'("b",10x,"nth"A",6x,Z",
     +	" EK_MC(GeV)",2X,"PX(GeV/c)",2X,"PY(GeV/c)"
     +		,2X,"PZ(GeV/c)")')
	IB0=0
	DO BIMP=BMIN,REAL(BMAX),DB
	IB0=IB0+1

	
		do i=1,np
			MC(I)=0
			MZ(I)=0
		enddo


	DO NEV0=1,NRUNS
	NEV1=1000
	NEV1=NEV1*NEV0
	IF(MOD(NEV0,100).EQ.0) PRINT*," BIMP ,NEV0",BIMP,NEV0

		DO I=1,NP
			DO J=1,9
			READ(1,REC=(J+(I-1)*9)+(NEV0-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9,IOSTAT=IOS) STR(J)
			IF(IOS.NE.0) GOTO 1850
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
C		WRITE(2,'(7F25.16,2I6)') X(I),Y(I),Z(I),PX(I),PY(I),PZ(I),
C     +	     			EM(I),ISO(I),ID(I)
			IF(ID(I).LT.5000) THEN 
			  NCOLa=NCOLa+ID(I)-1
					if(id(i).eq.1) then
						tagcol=0
					else
						tagcol=1
					endif
			ELSE
			  NCOLa=NCOLa+ID(I)-5001
			ENDIF
		ENDDO

C********** gemini bridge: event header (system/proj/targ COM) *********
	xcPT=0.D0
	ycPT=0.D0
	zcPT=0.D0
	xcP=0.D0
	ycP=0.D0
	zcP=0.D0
	xcT=0.D0
	ycT=0.D0
	zcT=0.D0
	TOTMASS=0.D0
	TOTMASSP=0.D0
	TOTMASST=0.D0
	DO I=1,NP
	  IF(ID(I).LT.5000) THEN
	    TOTMASSP=TOTMASSP+EM(I)
	  ELSE
	    TOTMASST=TOTMASST+EM(I)
	  ENDIF
	  TOTMASS=TOTMASS+EM(I)
	ENDDO
	DO I=1,NP
	  IF(ID(I).LT.5000) THEN
	    xcP=xcP+EM(I)*X(I)/TOTMASSP
	    ycP=ycP+EM(I)*Y(I)/TOTMASSP
	    zcP=zcP+EM(I)*Z(I)/TOTMASSP
	  ELSE
	    xcT=xcT+EM(I)*X(I)/TOTMASST
	    ycT=ycT+EM(I)*Y(I)/TOTMASST
	    zcT=zcT+EM(I)*Z(I)/TOTMASST
	  ENDIF
	  xcPT=xcPT+EM(I)*X(I)/TOTMASS
	  ycPT=ycPT+EM(I)*Y(I)/TOTMASS
	  zcPT=zcPT+EM(I)*Z(I)/TOTMASS
	ENDDO
	WRITE(88,'(5I6,9f12.6)') NEV0,0,0,0,0,
     +	xcPT,ycPT,zcPT,xcP,ycP,zcP,xcT,ycT,zcT
C*************** end gemini bridge event header ************************
C true per-event b (block1: from bvalue.DAT; other blocks: loop label)
	IF(IB0.EQ.1.AND.BEX) THEN
	  BX=BREAL(NEV0)
	ELSE
	  BX=BIMP
	ENDIF

C****************************************************CCC
	II=0
	IT=0
	ITT=0

        DO 6 M=1,NP
         MMM=0
         DO 7 MM=1,NP
          IF(M.EQ.MM) GOTO 7
		DR=SQRT((X(M)-X(MM))**2+
     +		(Y(M)-Y(MM))**2+(Z(M)-Z(MM))**2)
	    DP=SQRT((PX(M)-PX(MM))**2+
     +		(PY(M)-PY(MM))**2+(PZ(M)-PZ(MM))**2)
c	    IF(DR.LE.4.5.AND.DP.LE.0.001*300) THEN         
		IF(ISO(M).EQ.ISO(MM) .AND. ISO(M).EQ.1) THEN
			IF(DR.LE.3 .AND. DP.LE.0.001*250) THEN
				 MMM=MMM+1
				II(M,MMM)=MM
				IT(M)=MMM
			ENDIF
		ELSE
			IF(DR.LE.6 .AND. DP.LE.0.001*250) THEN
				 MMM=MMM+1
				II(M,MMM)=MM
				IT(M)=MMM
			ENDIF
          END IF
7        CONTINUE
6	 continue

C=============  SEARCH FOR SINGLE PARTICLE=================C
	  DO 3,I=1,NP
	  IF(IT(I).EQ.0) ITT(I)=1
3	  CONTINUE	  
C=============  SEARCH FOR CLUSTERS========================C

        DO 9 K=1,NP

         IF(IT(K).EQ.0)  CYCLE 

         M1=0
10       M1=M1+1

cc========NOTE DOWN THE M1'TH PARTICLE AROUND THE K'TH =====C
CC========WITH THE DIMENDION XCLUS(K,M1)               =====C

         IF(II(K,M1).EQ.0) GOTO 11	!!!?
ccc----------------------------------

         DO 12 MM=1,IT(II(K,M1))
          IC=0
         
          DO 13 M=1,IT(K)
           IF(II(II(K,M1),MM).EQ.II(K,M).OR.II(II(K,M1),MM).EQ.K) IC=1
13        CONTINUE
CCC==========================
ccc    loop 13 is for get rid of the same particles
ccc==========================
          IF(IC.EQ.0) THEN
          IT(K)=IT(K)+1
          II(K,IT(K))=II(II(K,M1),MM)
          END IF

          II(II(K,M1),MM)=0
          IT(II(K,M1))=0
cccc-----------------------------------------

12       CONTINUE
      GOTO 10

11     ITT(K)=IT(K)+1     !! add itself

9     CONTINUE


CCC********************************************************CCC
c	WRITE(8,'(2I,F12.6,I,5F12.6)')
c     +		0,0,0,0,0,0,0,0,BIMP
		DO K=1,NP
			E1=0
			IF(ITT(K).EQ.0) CYCLE
			NUMP=0

			IF(IT(K).EQ.0.AND.ISO(K).EQ.1) MZ(1)=MZ(1)+1

			DO I=1,NP
				XTMP(I)=0.D0
				YTMP(I)=0.D0
				ZTMP(I)=0.D0
				PXTMP(I)=0.D0
				PYTMP(I)=0.D0
				PZTMP(I)=0.D0
				EMTMP(I)=0.D0
				ISOTMP(I)=0
				SLTMP(I)=0.D0
				ETMP(I)=0.D0
				IDTMP(I)=0.D0
			ENDDO
	! FOR THE POTENTIAL ENERGY OF THE CLUSTERS ! ZHANGYX 2005.12.6
			IMIN=1
			IMAX=ITT(K)
			DO I=1,NP
				RHO(I)=0.D0
				RHOP(I)=0.D0
				RHON(I)=0.D0
				RHONP(I)=0.D0
				RHON_P(I)=0.D0
				GRA(I)=0.D0
				COU(I)=0.D0
			ENDDO

			RX=0.D0
			RY=0.D0
			RZ=0.D0

			BX1=0.D0
			BY1=0.D0
			BZ1=0.D0
			PCX=0.D0
			PCY=0.D0
			PCZ=0.D0
			PMOD=0.D0
			ECL=0.D0
			NCOL=0.D0
			DO M1=1,IT(K)
				IF(ISO(II(K,M1)).EQ.1) NUMP=NUMP+1
				XTMP(M1) =X(II(K,M1))
				YTMP(M1) =Y(II(K,M1))
				ZTMP(M1) =Z(II(K,M1))
				PXTMP(M1)=PX(II(K,M1))
				PYTMP(M1)=PY(II(K,M1))
				PZTMP(M1)=PZ(II(K,M1))
				EMTMP(M1)=EM(II(K,M1))
				ISOTMP(M1)=ISO(II(K,M1))
				SLTMP(M1)=SL(II(K,M1))
				IDTMP(M1)=ID(II(K,M1))
				ETMP(M1)=SQRT(0.938*0.938+PXTMP(M1)**2+
     +				PYTMP(M1)**2+PZTMP(M1)**2)
				PCX=PCX+PXTMP(M1)
				PCY=PCY+PYTMP(M1)
				PCZ=PCZ+PZTMP(M1)
				RX=RX+XTMP(M1)
				RY=RY+YTMP(M1)
				RZ=RZ+ZTMP(M1)
				IF(IDTMP(M1).LT.5000) THEN
					NCOL_P=NCOL_P+IDTMP(M1)-1  ! SPECIAL FOR SPALLATION REACTION PROJECTIAL
					NCOL=NCOL+IDTMP(M1)-1
					ELSE
					NCOL=NCOL+IDTMP(M1)-5001
				ENDIF
			ENDDO

				XTMP(ITT(K)) =X(K)
				YTMP(ITT(K)) =Y(K)
				ZTMP(ITT(K)) =Z(K)
				PXTMP(ITT(K))=PX(K)
				PYTMP(ITT(K))=PY(K)
				PZTMP(ITT(K))=PZ(K)
				EMTMP(ITT(K))=EM(K)
				ISOTMP(ITT(K))=ISO(K)
				SLTMP(ITT(K))=SL(K)
				IDTMP(ITT(K))=ID(K)
				ETMP(ITT(K))=SQRT(0.938*0.938+PX(K)**2
     +				+PY(K)*PY(K)+PZ(K)*PZ(K))

			IF(IT(K).NE.0.and.ISO(K).eq.1) NUMP=NUMP+1

				PCX=PCX+PX(K)
				PCY=PCY+PY(K)
				PCZ=PCZ+PZ(K)
				RX=RX+X(K)
				RY=RY+Y(K)
				RZ=RZ+Z(K)

				PMOD=SQRT(PCX*PCX+PCY*PCY+PCZ*PCZ)

				ECL=SQRT((0.938*ITT(K))**2+PMOD*PMOD)
				IF(ID(K).LT.5000) THEN
					NCOL_P=NCOL_P+ID(K)-1  ! SPECIAL FOR SPALLATION REACTION PROJECTIAL
					NCOL=NCOL+ID(K)-1
					ELSE
					NCOL=NCOL+ID(K)-5001
				ENDIF
				BX1=PCX/ECL
				BY1=PCY/ECL
				BZ1=PCZ/ECL
				
				
				if (MCLAB.eq.1) then
				PXLAB=PCX
				PYLAB=PCY
				PZLAB=PCZ
				RXLAB=RX
				RYLAB=RY
				RZLAB=RZ
				ECLAB=ECL
				else		
				ECLAB=BCM*GAMCM*PCZ+GAMCM*ECL
				PXLAB=PCX
				PYLAB=PCY
				PZLAB=GAMCM*PCZ+BCM*GAMCM*ECL
				RXLAB=RX
				RYLAB=RY
				RZLAB=GAMCM*RZ+BCM*GAMCM*TCM
				endif		

C				BzL=Bz1+BCM
C				BYL=BY1
C				BxL=Bx1

			PMODLAB=SQRT(PXLAB*PXLAB+PYLAB*PYLAB+PZLAB*PZLAB)
			UX=PXLAB/PMODLAB
			UY=PYLAB/PMODLAB
			UZ=PZLAB/PMODLAB
C				PXLAB=(PCX+BCM*GAMCM*ECLAB)
C				PYLAB=(PCY+BCM*GAMCM*ECLAB)
C				PZLAB=(PCZ+BCM*GAMCM*ECLAB)/GAMCM
				BXL=PXLAB/ECLAB
				BYL=PYLAB/ECLAB
				BZL=PZLAB/ECLAB

C	PRINT*, ECL,ECLAB
C	PRINT*, BX1,BY1,BZ1
C	PRINT*, BXL,BYL,BZL
C	PRINT*, NCOL_P
C	PAUSE

	EKIN=SQRT(PMODLAB*PMODLAB+(0.938D0*ITT(K))**2)
     +	-0.938D0*ITT(K)
C	WRITE(*,'(2I3,5F12.6)') NUMP,ITT(K),PXLAB,PYLAB,PZLAB,EKIN,
C     +	ACOS(UZ/SQRT(UX*UX+UY*UY+UZ*UZ))
C	PAUSE
	IF(ITT(K).EQ.1.AND.ISO(K).EQ.1) THEN

	WRITE(9,'(F12.6,X,3I6,X,4F12.6)') BIMP,NEV0,ITT(K),1,EKIN*1000.,
     +	Pxlab,Pylab,Pzlab
		NEV1=NEV1+1
c		WRITE(8,'(2I6,X,5E20.6,F12.6,I12)') 1,1,0,EKIN*1000.,
c     +		UX,UY,UZ,NCOL,NEV1
		WRITE(88,'(2I6,X,4f16.4,3f12.6,5f8.2,I12)') 1,0,
     +	pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
     +    0.,RX*1./ITT(K),RY*1./ITT(K),RZ*1./ITT(K),
     +    0.,0.,0.,0.,BX,nev0

		WRITE(12,'(2I6,X,7f16.4,f8.3,I12)') 1,0,
     +	pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
     +    ECLAB*1000/ITT(K),RXLAB*1./ITT(K),RYLAB*1./ITT(K),
     +         RZLAB*1./ITT(K),bimp,nev0

	ENDIF
	IF(ITT(K).EQ.1.AND.ISO(K).EQ.-1) THEN
C	EKIN=SQRT(PX(K)*PX(K)+PY(K)*PY(K)+PZ(K)*PZ(K)+0.938D0*0.938)
C     +	-0.938D0
	WRITE(9,'(F12.6,X,3I6,X,4F12.6)') BIMP,NEV0,ITT(K),0,EKIN*1000.,
     +	Pxlab,Pylab,Pzlab
		NEV1=NEV1+1
c		WRITE(8,'(2I6,X,5E20.6,F12.6,I12)') 1,0,0,EKIN*1000,
c     +		UX,UY,UZ,NCOL,NEV1
		WRITE(88,'(2I6,X,4f16.4,3f12.6,5f8.2,I12)') 0,1,
     +	pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
     +    0.,RX*1./ITT(K),RY*1./ITT(K),RZ*1./ITT(K),
     +    0.,0.,0.,0.,BX,nev0

		WRITE(12,'(2I6,X,7f16.4,f8.3,I12)') 0,1,
     +	pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
     +    ECLAB*1000/ITT(K),RXLAB*1./ITT(K),RYLAB*1./ITT(K),
     +         RZLAB*1./ITT(K),bimp,nev0 

	ENDIF

c....  for some unreal light particles.

c	IF(ITT(K).LE.5.AND.ITT(K).GT.1.AND.BEAZ(ITT(K),NUMP).EQ.0) THEN
c	  DO KK=1,ITT(K)
c		EKIN=SQRT(PX(KK)*PX(KK)+PY(KK)*PY(KK)+PZ(KK)*PZ(KK)
c     +	+0.938D0*0.938D0)-0.938D0
c		WRITE(9,'(F12.6,X,3I6,X,4F12.6)') BIMP,NEV0,ITT(KK),ISOTMP(KK)
c     +	,EKIN*1000.,Pxlab,Pylab,Pzlab
c		NEV1=NEV1+1
c		WRITE(8,'(2I6,X,5E20.6,F12.6,I12)') 
c     +		INT(0.5*(-ISOTMP(KK))+1)+INT(0.5*(ISOTMP(KK))+1),
c     +		INT(0.5*(ISOTMP(KK))+1),0,EKIN*1000.,UX,UY,UZ,NCOL,NEV1
c	  ENDDO
c	GOTO 1102
c	ENDIF
C	IF(ITT(K).GE.2.AND.ITT(K).LE.4.AND.NUMP.EQ.ITT(K)) GOTO 1101

C	IF (ITT(K).GE.2.AND.ITT(K).LE.4.AND.NUMP.EQ.0) GOTO 1101

C	IF (ITT(K).EQ.4.AND.NUMP.EQ.3) GOTO 1101

C	IF (ITT(K).EQ.5.AND.NUMP.EQ.4) GOTO 1101

c....  end of unreal light particles.

cc*************** calculate the potential energy of this cluster ***
	IF(ITT(K).NE.1) THEN
C	PRINT*, BX1,BY1,BZ1
C	PRINT*, PXTMP(1),PYTMP(1),PZTMP(1)

			CALL MC1_MC2(BX1,BY1,BZ1,ITT(K))
C	PRINT*, PXTMP(1),PYTMP(1),PZTMP(1)
      ESURF_ASY=0.0D0 
      DO 21  I = IMIN, IMAX
		DO 31  J = I+1,IMAX

		AL=2*(SLTMP(I)+SLTMP(J))
		SAL=(PI*AL)**1.5*RHP0

		DR2=(XTMP(I)-XTMP(J))*(XTMP(I)-XTMP(J))
     +		+(YTMP(I)-YTMP(J))*(YTMP(I)-YTMP(J))+
     *      (ZTMP(I)-ZTMP(J))*(ZTMP(I)-ZTMP(J))
		! FOR COULOMB
	    IDR=DNINT((DSQRT(DR2))*1000.)		      ! FOR COULOMB
	    IF(DSQRT(DR2).GE.60)IDR=60000
	    IF(DSQRT(DR2).LT.0.001)IDR=2

          IF(ISOTMP(I).EQ.ISOTMP(J).AND.ISOTMP(I).EQ.1)THEN
          COU(I)=COU(I)+COULPOT(IDR)
          COU(J)=COU(J)+COULPOT(IDR)
          ELSE 
          COU(I)=COU(I)
          COU(J)=COU(J)
          ENDIF
	!*************************************!

          EX = DEXP(-DR2/AL)/SAL
          RHO(I) = RHO(I) + EX
          RHO(J) = RHO(J) + EX
          GG=EX*(6./AL-4.*DR2/(AL**2) )
          GRA(I)=GRA(I)+GG
          GRA(J)=GRA(J)+GG

         
		IF(ISO(I).EQ.ISOTMP(J).AND.ISOTMP(I).EQ.1)THEN
	    RHOP(I)=RHOP(I)+EX
          RHOP(J)=RHOP(J)+EX
		ENDIF                         	 

		IF(ISO(I).EQ.ISOTMP(J).AND.ISOTMP(I).EQ.-1)THEN
	    RHON(I)=RHON(I)+EX
          RHON(J)=RHON(J)+EX
		ENDIF
	 
	    RHONP(I)=RHONP(I)+ISOTMP(I)*ISOTMP(J)*EX
          RHONP(J)=RHONP(J)+ISOTMP(J)*ISOTMP(I)*EX

	    RHON_P(I)=RHON_P(I)-ISOTMP(J)*EX
          RHON_P(J)=RHON_P(J)-ISOTMP(I)*EX

		ESURF_ASY=ESURF_ASY+0.5*GSURASY*ISOTMP(I)*ISOTMP(J)*EX*GG
                         	 
31		CONTINUE
21	CONTINUE
c	-------------------------------
c	bug fixed by Only 2013.1.4
c	add 4 line to calculate \delta which absented in original code by Yingxun Zhang
	DO I=IMIN,IMAX
	if(rho(i).eq.0.) cycle
	RHON_P(I)=RHON_P(I)/RHO(I)
	ENDDO
c	----------------------- by Only	
	EPOT=0.D0
	EKIN0=0.D0
      ALPHA0 =0.5D0* ALPHA
      BETA0 =  BETA/(GAMMA+1.)

	IF(EOS.EQ.1.AND.GAMMAES.EQ.0) GOTO 299	! without symmetry energy
	IF(EOS.EQ.0.OR.EOS.EQ.-1) THEN	! linear symmetry nenergy
c	  SYMT=CS*0.5
	  ESYM=0.0D0 
		DO 287  I = IMIN, IMAX
			ESYM=ESYM+SYMT*RHONP(I)
287		CONTINUE
	ELSEIF(EOS.EQ.1) THEN		! nonlinear symmetery energy
		ESYM=0.0D0
c		SYMT=CS*0.5
		DO 288  I = IMIN, IMAX
			ESYM=ESYM+SYMT*RHO(I)**GAMMAES*RHON_P(I)**2
288		CONTINUE  
	ELSEIF(EOS.EQ.2) THEN		! Skyrme type symmetery energy
		ESYM=0.0D0
		DO 289  I = IMIN, IMAX
			ESYM=ESYM+(SYMA1*RHO(I)+SYMA2*RHO(I)**GAMMA
     +			+SYMA3*RHO(I)**1.6667)*RHON_P(I)**2
289     CONTINUE     
	ENDIF

	ealpha=0.
	ebeta=0.
	esurf=0.
	ecou=0.
	efmass=0.0
299	DO I=IMIN,IMAX
	EKIN0=EKIN0+sqrt(PXTMP(I)*PXTMP(I)+PYTMP(I)*PYTMP(I)
     +	+PZTMP(I)*PZTMP(I)+0.938*0.938)-0.938
	ealpha=ealpha+ALPHA0*RHO(I)
	ebeta=ebeta+BETA0*RHO(I)**GAMMA
	esurf=esurf+0.5*GSUR*GRA(I)
	ecou=ecou+0.5*COU(I)
	EFMASS=EFMASS+GTAU*RHO(I)**ETA
	ENDDO



	EMD=0
	if(MDIflag.eq.1) then
	EMD0=0.00157
	DO I=IMIN,IMAX
		DO J=I+1,IMAX
C BUGFIX(gemini bridge): use fragment member arrays XTMP/PXTMP/SLTMP;
C original code mistakenly used the event's first ITT(K) nucleons X/PX/SL
		AL=2.*(SLTMP(I)+SLTMP(J))
		SAL=(PI*AL)**1.5D0*RHP0
		DR2=(XTMP(I)-XTMP(J))*(XTMP(I)-XTMP(J))
     +		+(YTMP(I)-YTMP(J))*(YTMP(I)-YTMP(J))
     +		+(ZTMP(I)-ZTMP(J))*(ZTMP(I)-ZTMP(J))
		DP2=(PXTMP(I)-PXTMP(J))*(PXTMP(I)-PXTMP(J))
     +		+(PYTMP(I)-PYTMP(J))*(PYTMP(I)-PYTMP(J))
     +		+(PZTMP(I)-PZTMP(J))*(PZTMP(I)-PZTMP(J))
		EX=DEXP(-DR2/AL)/SAL
		EMD=EMD+EMD0*(LOG(1.0+500*DP2))**2*EX

		ENDDO
	ENDDO
	endif

	ePOT =EALPHA+EBETA+ESURF+ESURF_ASY+
     +	ECOU+EFMASS+ESYM+EMD
	ePot=epot+ekin0
c	print*, itt(k)
c	print*, EALPHA*1000/itt(k),EBETA*1000/itt(k),ESURF*1000/itt(k)
c      print*, ESURF_ASY*1000/itt(k),	ECOU*1000/itt(k),EFMASS*1000/itt(k)
c      print*, 	ESYM *1000/itt(k),ekin0*1000/itt(k),emd*1000/itt(k)
c	print*, EPOT*1000/itt(k)

c		IF(tagcol.EQ.0) THEN		! set a lager minus value for Etot  to mark a unexcited nuclei
c			WRITE(88,'(2I6,X,4f16.4,5f8.2,I12)') NUMP,ITT(K)-nump,
c     +		pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
c     +     -999999,0.,0.,0.,0.,BX,nev0
c		ELSE
c			WRITE(88,'(2I6,X,4f16.4,5f8.2,I12)') NUMP,ITT(K)-nump,
c     +		pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
c     +     ePot*1000,0.,0.,0.,0.,BX,nev0
c		ENDIF
	IF(BEAZ(ITT(K),NUMP).EQ.0) THEN
		BEAZ(ITT(K),NUMP)=(15.56*ITT(K)
     &         -17.23*ITT(K)**(2./3.)
     &         -46.57/2.*(ITT(K)-2*NUMP)*(ITT(K)-2*NUMP)/ITT(K)
     &         -3./5.*NUMP*1.2*NUMP*1.2/(1.2*ITT(K)**(1./3.)))
		BEAZ(ITT(K),NUMP)=BEAZ(ITT(K),NUMP)/FLOAT(ITT(K))
	END IF
	goto 1101  ! do not output for GEM2 (moved after BEAZ calc so BEAZ is ready)

c	IF(ITT(K).GE.10) THEN
	IF(EPOT/FLOAT(ITT(K))*1000.+BEAZ(ITT(K),NUMP).LT.0) THEN
		NEV1=NEV1+1
		WRITE(8,'(2I6,X,5E20.6,F12.6,I12)') ITT(K),NUMP,0,
     &		EKIN*1000.,UX,UY,UZ,NCOL,NEV1
		ELSE
		NEV1=NEV1+1
		IF(tagcol.EQ.0) THEN
			WRITE(8,'(2I6,X,5E20.6,F12.6,I12)') ITT(K),NUMP,
     &			0.0,EKIN*1000,UX,UY,UZ,NCOL,NEV1
		ELSE
			WRITE(8,'(2I6,X,5E20.6,F12.6,I12)') ITT(K),NUMP,
     &			EPOT*1000./FLOAT(ITT(K))+BEAZ(ITT(K),NUMP),
     &			EKIN*1000.,UX,UY,UZ,NCOL,NEV1
		ENDIF
	ENDIF
1101    continue	
		WRITE(88,'(2I6,X,4f16.4,3f12.6,5f8.2,I12)') NUMP,ITT(K)-nump,
     +	pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
c     +     ePot*1000,
c  bridge: E* referenced to ground state = internal energy + binding energy
     +     ePot*1000+BEAZ(ITT(K),NUMP)*FLOAT(ITT(K)),
     +     RX*1./ITT(K),RY*1./ITT(K),RZ*1./ITT(K),
     +     0.,0.,0.,0.,BX,nev0


		WRITE(12,'(2I6,X,7f16.4,f8.3,I12)') NUMP,ITT(K)-nump,
     +	pxlab*1000./ITT(K),pylab*1000./ITT(K),pzlab*1000./ITT(K),
     +    ECLAB*1000/ITT(K),RXLAB*1./ITT(K),RYLAB*1./ITT(K),
     +         RZLAB*1./ITT(K),bimp,nev0  
	ENDIF
c	ENDIF
cc******************************************************************



CCC*******************************************************CCC

C1101	DO J=1,ITT(K)
C	IF(ISO(II(K,J)).EQ.1) 
C     +	WRITE(8,'(2I,F12.6,I,4F12.6)') 1,0,0,0,BXL,BYL,BZL,BIMP
C	IF(ISO(II(K,J)).EQ.-1) 
C     +	WRITE(8,'(2I,F12.6,I,4F12.6)') 0,1,0,0,BXL,BYL,BZL,BIMP	
C	END DO

1102			MC(ITT(K))=MC(ITT(K))+1
			MZ(NUMP)=MZ(NUMP)+1
		ENDDO

CC------------------------------------2005.11.5
1116	ENDDO		! ENDDO NEVENT

	DO I=1,NP
	WRITE(6,'(F12.6,X,I6,2F12.6)') 
     +	BIMP,I,MC(I)/FLOAT(NRUNS),MZ(I)/FLOAT(NRUNS)
	ENDDO

	WRITE(11,'(3F12.6)') BIMP,NCOL_P/FLOAT(NRUNS),
     +		NCOLa/FLOAT(NRUNS)/2.
	
	ENDDO		! ENDDO IMPACT PARAMETERS
1850	CONTINUE	! gemini bridge: graceful exit when binary is exhausted

	WRITE(88,'(12I3)') 0,0,
     +		0,0,0,0,0,0,0,0,
     +     0,0
	END
C*********************************************************************
      function ran2(idum)
c
c Long period (>2E18) random number generator of L'Ecuyer with
c Bays-Durham shuffle and added safeguards. Returns a uniform random
c deviate between 0.0 and 1.0 (exclusive of the endpoint values).
c Call with idum a negative integer to initialize; thereafter, do
c not alter idum between successive deviates in a sequence. RNMX
c should approximate the largest floating value that is less than 1.
c
C  (C) Copr. 1986-92 Numerical Recipes Software.
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      implicit none

      integer idum,IM1,IM2,IMM1,IA1,IA2,IQ1,IQ2,IR1,IR2,NTAB,NDIV
      real*8 ran2,AM,EPS,RNMX

      parameter (IM1=2147483563,IM2=2147483399,AM=1.0D0/IM1,IMM1=IM1-1,
     $     IA1=40014,IA2=40692,IQ1=53668,IQ2=52774,IR1=12211,IR2=3791,
     $     NTAB=32,NDIV=1+IMM1/NTAB,EPS=1.0D0-16,RNMX=1.0D0-EPS)
      integer idum2, j, k, iv(NTAB), iy
      save iv, iy, idum2
      data idum2/123456789/, iv/NTAB*0/, iy/0/
      
      if (idum.le.0) then
         idum=max(-idum,1)
         idum2=idum
         do 11 j=NTAB+8,1,-1
            k=idum/IQ1
            idum=IA1*(idum-k*IQ1)-k*IR1
            if (idum.lt.0) idum=idum+IM1
            if (j.le.NTAB) iv(j)=idum
 11      continue
         iy=iv(1)
      endif
      k=idum/IQ1
      idum=IA1*(idum-k*IQ1)-k*IR1
      if (idum.lt.0) idum=idum+IM1
      k=idum2/IQ2
      idum2=IA2*(idum2-k*IQ2)-k*IR2
      if (idum2.lt.0) idum2=idum2+IM2
      j=1+iy/NDIV
      iy=iv(j)-idum2
      iv(j)=idum
      if (iy.lt.1) iy=iy+IMM1
      ran2=min(AM*iy,RNMX)

      return
      end

C  (C) Copr. 1986-92 Numerical Recipes Software 5&40.
C*******************************************************C
	SUBROUTINE MC1_MC2(BX,BY,BZ,NCL)
	IMPLICIT NONE

	INTEGER NCL,I
	REAL*8 BX,BY,BZ,BETA2,GAMMAC
	REAL*8 A11,A12,A13,A14,A21,A22,A23,A24,
     +		A31,A32,A33,A34,A41,A42,A43,A44
	REAL*8 PXNEW,PYNEW,PZNEW,PXOLD,PYOLD,PZOLD,EOLD
	REAL*8 PXTMP,PYTMP,PZTMP,ETMP
	COMMON/TRAN/ PXTMP(500),PYTMP(500),PZTMP(500),ETMP(500)

	PXNEW=0.D0
	PYNEW=0.D0
	PZNEW=0.D0
	PXOLD=0.D0
	PYOLD=0.D0
	PZOLD=0.D0
	EOLD=0.D0


	DO I=1,NCL
	PXOLD=PXTMP(I)
	PYOLD=PYTMP(I)
	PZOLD=PZTMP(I)
	EOLD=ETMP(I)

	BETA2=BX*BX+BY*BY+BZ*BZ
	GAMMAC=1/SQRT(1-BX*BX-BY*BY-BZ*BZ)

	A11=1.+BX*BX/BETA2*(GAMMAC-1.)
	A12=BX*BY/BETA2*(GAMMAC-1.0)
	A13=BX*BZ/BETA2*(GAMMAC-1.0)
	A14=-BX*GAMMAC		!IMAG(A14)

	A21=BY*BX/BETA2*(GAMMAC-1.0)
	A22=1.+BY*BY/BETA2*(GAMMAC-1.)
	A23=BY*BZ/BETA2*(GAMMAC-1.0)
	A24=-BY*GAMMAC		!IMAG(A24)

	A31=BZ*BX/BETA2*(GAMMAC-1.0)
	A32=BZ*BY/BETA2*(GAMMAC-1.0)
	A33=1.+BZ*BZ/BETA2*(GAMMAC-1.)
	A34=-BZ*GAMMAC		!IMAG(A34)

	A41=BX*GAMMAC		!IMAG(A41,A42,A43,A44)
	A42=BY*GAMMAC
	A43=BZ*GAMMAC
	A44=GAMMAC

	PXNEW=PXOLD*A11+PYOLD*A12+PZOLD*A13+A14*EOLD
	PYNEW=PXOLD*A21+PYOLD*A22+PZOLD*A23+A24*EOLD
	PZNEW=PXOLD*A31+PYOLD*A32+PZOLD*A33+A34*EOLD

	PXTMP(I)=PXNEW
	PYTMP(I)=PYNEW
	PZTMP(I)=PZNEW
	ENDDO

	END
C   (C) ZHANGYINGXUN, 2005.12.5
CC********************************************CC
      SUBROUTINE COULGN		   

	implicit none

	INCLUDE 'ETABLE.FOR'

	REAL*8 GCOUL,CCOUL,GYUK,CYUK
C	REAL*8 DERI_ENR,POTINIT
	REAL*8 POTINIT
	INTEGER J

	 gcoul=0.00144  	! coul pot e^2=0.00144
	 ccoul=0.0d0
	
	 gyuk=-0.007
	 cyuk=0.675			! 135/200


      DO 1 J=2,59999
C         Dcoul(j)=DERI_ENR(gcoul,ccoul,J)	
         coulpot(j)=potinit(gcoul,ccoul,J)
1       CONTINUE
	
	DO J=1,5999
C         Dyuk(j)=DERI_ENR(gyuk,cyuk,J)      
         yukpot(j)=potinit(gyuk,cyuk,J)
	ENDDO

      Dcoul(1)=0.		   
	Dcoul(60000)=0.
      coulPOT(1)=0.		   
	coulPOT(60000)=0.

	Dyuk(1)=0.					   
	Dyuk(6000)=0.						
	yukPOT(1)=0.					   
	yukPOT(6000)=0.						


								
        RETURN
        END
CC****************************************************CC
	function potinit(gv, cmv,j)

	implicit none

	integer j
	REAL*8 POTINIT
      REAL*8 XDBLE,ARGUP,ARGUM,YPOT
	REAL*8 AL,GGAMMA,CMV,VY,GV,ALPHA,EXPM,EXPP
	REAL*8	EY2,ARGU1,ARGU2,RIJ,ERFCM,ERFCP
	DOUBLE PRECISION ERFC

       

	al=4*1.44D0	   !    4L
	VY=GV
      gGAMMA  = CMV
	

      ALPHA  = 2.D0 / AL
      EXPM   =dEXP(-gGAMMA)
      EXPP   =dEXP(+gGAMMA)
      EY2    = .5D0*VY * dEXP(gGAMMA**2/(2.D0*ALPHA))
      ARGU1  = gGAMMA / dSQRT(2.*ALPHA)
      ARGU2  = dSQRT (.5*ALPHA)

      RIJ=FLOAT(J)/1000.D0
	if(cmv.eq.0)RIJ=FLOAT(J)/1000.D0	! for coulomb	

      ARGUM = ARGU1 - ARGU2 * RIJ
      ARGUP = ARGU1 + ARGU2 * RIJ

      XDBLE =DBLE(ARGUM)
      ERFCM =ERFC ( XDBLE )
      XDBLE =DBLE (ARGUP)
      ERFCP = ERFC ( XDBLE )
      YPOT = EY2/RIJ * ( EXPM**RIJ * ERFCM - EXPP**RIJ * ERFCP )
C-------------------------------------------------------------C
C	POTENTIAL ENERGY IS :									C
C	YUKAWA=0.5*V_{y}*EXP(SR^2*RIJ^2)/RIJ*					C
C    +	( EXP(-GGAMMA*RIJ)*ERFC(SR*GGAMMA-RIJ/(2.*SR))		C
C    +		-EXP(GGAMMA*RIJ)*ERFC(SR*GGAMMA+RIJ/(2.*SR)) )	C
C	COULOMB=0.5*e^2*( EFFC(-RIJ/(2.*SR)-EFFC(RIJ/(2.*SR) )	C
C-------------------------------------------------------------C

	POTINIT=YPOT
	 return
	end
CCC****************************************CCC
CCCC-- IS THE ERFC FUNCTION AS THE IN THE OLD QMD --CCC
      DOUBLE PRECISION FUNCTION ERFC (X)
      implicit none

      DOUBLE PRECISION S15ADF
      DOUBLE PRECISION                 X
      INTEGER                          IFAIL
      DOUBLE PRECISION       T,XHI,XLO,Y

	REAL*8 AY,BY

      INTRINSIC                        ABS, EXP
      DATA XLO/-6.50D0/
      DATA XHI/9.5D0/
      IFAIL = 0
      IF (X.GE.XHI) GOTO 20
      IF (X.LE.XLO) GOTO 40
      T = 1.0D0 - 7.5D0/(DABS(X)+3.75D0)
      AY = ((((((+3.328130055126039D-10
     *    *T-5.718639670776992D-10)*T-4.066088879757269D-9)
     *    *T+7.532536116142436D-9)*T+3.026547320064576D-8)
     *    *T-7.043998994397452D-8)*T-1.822565715362025D-7)
      BY=((((((AY*T+6.575825478226343D-7)*T+7.478317101785790D-7)
     *    *T-6.182369348098529D-6)*T+3.584014089915968D-6)
     *    *T+4.789838226695987D-5)*T-1.524627476123466D-4)
      Y=(((BY*T-2.553523453642242D-5)*T+1.802962431316418D-3)
     *    *T-8.220621168415435D-3)*T+2.414322397093253D-2
      Y = (((((Y*T-5.480232669380236D-2)*T+1.026043120322792D-1)
     *    *T-1.635718955239687D-1)*T+2.260080669166197D-1)
     *    *T-2.734219314954260D-1)*T + 1.455897212750385D-1

      S15ADF =EXP(-X*X)*Y
      IF (X.LT.0.0D0) S15ADF = 2.0D0 - S15ADF
      ERFC = S15ADF
      RETURN
   20 S15ADF = 0.0D0
      ERFC = S15ADF
      RETURN
   40 S15ADF = 2.0D0
      ERFC = S15ADF
      RETURN
      END
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	SUBROUTINE WIDTH
	IMPLICIT NONE
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMSTAND.FOR'
	INTEGER I

	NP=NPR+NTA
	DO 1 I=1,NP
		IF(I.LE.NPR) THEN
		IF(WDFLAG.EQ.0) SL(I)=2.0
	IF(WDFLAG.EQ.1)SL(I)=(0.16D0*FLOAT(NPR)**0.3333D0+0.49D0)**2  !! old
C	PRINT*, wdflag,I,NPR,SL(I)
	IF(WDFLAG.EQ.2) SL(I)=(0.09D0*FLOAT(NPR)**0.3333D0+0.88D0)**2  !! new 
		ELSE
	IF(WDFLAG.EQ.0) SL(I)=2.0
	IF(WDFLAG.EQ.1)SL(I)=(0.16D0*FLOAT(NTA)**0.3333D0+0.49D0)**2  !! old
C	PRINT*, NPR,SL(I)
	IF(WDFLAG.EQ.2) SL(I)=(0.09D0*FLOAT(NTA)**0.3333D0+0.88D0)**2  !! new 
C	PRINT*, I,NTA,SL(I)
C	PAUSE
		ENDIF
1	CONTINUE		
      END
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	SUBROUTINE BINDENold
	IMPLICIT NONE

	INCLUDE 'INPUTS.FOR'
	CHARACTER*8 HEADC
	CHARACTER*124 INPUTSTR

	INTEGER NZ, N, Z, A,AU
	CHARACTER*12 CC,EL,O,B,STAR,CROSS
	REAL*8		MASS,UNC_M,BINDE,UNC_B,BETAD,UNC_BETA,
     +			AM,UNC_AM
	INTEGER MASS_EV,BIND_EV,BETA_EV,AM_EV,UNCM_EV,UNCB_EV,
     +		UNCBETA_EV,UNCAM_EV
	CHARACTER*8 CMASS,CBIND,CBETA,CAM,CUN_M,CUN_B,CUN_BETA,
     +		CUN_AM
	INTEGER KFLAG,KFLAG0,KFLAG1,KFLAG2,KFLAG3,KFLAG4

	INTEGER LINES
	REAL*8 BEAZ
	COMMON/BINDENG/ BEAZ(0:500,0:500)

	OPEN(10,FILE='mass_mas03_table.txt',STATUS='OLD',FORM='FORMATTED')
100	FORMAT(1A123)
101	FORMAT(I5,2I5,9F10.3,3F10.2,F10.3,2F10.2)
102	FORMAT(a1,i3,i5,i5,i5,1x,a3,a4,1x,f13.5,f11.5,f11.3,f9.3,1x,a2,
     +		f11.3,f9.3,1x,i3,1x,f12.5,f11.5)
103	FORMAT(a1,i3,i5,i5,i5,1x,a3,a4,1x,f13.5,f11.5,f11.3,f9.3,1x,a2,
     +		A11,f9.3,1x,i3,1x,f12.5,f11.5)
104	FORMAT(a1,i3,i5,i5,i5,1x,a3,a4,1x,f13.5,f11.5,f11.3,f9.3,1x,a2,
     +		I7,A4,i5,a4,1x,i3,1x,f12.5,f11.5)
105	FORMAT(a1,i3,i5,i5,i5,1x,a3,a4,1x,I7,A6,I5,A6,I7,A4,I5,A4,1x,a2,
     +		I7,A4,f9.3,1x,i3,1x,I6,A6,I6,A5)
106	FORMAT(a1,i3,i5,i5,i5,1x,a3,a4,1x,I7,A6,I5,A6,I7,A4,I5,A4,1x,a2,
     +		I7,A4,I5,A4,1x,i3,1x,I6,A6,I6,A5)

	
	LINES=0

1	LINES=LINES+1
	READ(10,FMT=100,END=2) INPUTSTR

C	WRITE(*,'(A123)') INPUTSTR(1:123)

	IF(INPUTSTR(1:5).EQ.'1N-Z') GOTO 1
	IF(INPUTSTR(1:5).EQ.'    ') GOTO 1
C*********************************************************C
C	READ THE BINDING ENERGY FROM THE AME03,DATA			C
C	CITE :       "The Ame2003 atomic mass evaluation 
C	(II)"  by G.Audi, A.H.Wapstra and C.Thibault
C           Nuclear Physics A729 p. 337-676, December
C	 22, 2003.
C*********************************************************C
	KFLAG=0
	KFLAG0=0
	KFLAG1=0
	KFLAG2=0
	KFLAG3=0
	KFLAG4=0



	IF(INPUTSTR(36:36).EQ.'#') THEN
	KFLAG0=36
	ENDIF
	IF(INPUTSTR(60:60).EQ.'#') THEN
	KFLAG1=60
	ENDIF
	IF(INPUTSTR(82:82).EQ.'*') THEN
	KFLAG=82
	ENDIF
	IF(INPUTSTR(83:83).EQ.'#') THEN
	KFLAG2=83
	ENDIF
	IF(INPUTSTR(107:107).EQ.'#') THEN
	KFLAG3=107
	ENDIF
	IF(INPUTSTR(118:118).EQ.'#') THEN
	KFLAG4=118
	ENDIF

	IF(KFLAG.EQ.0.AND.KFLAG0.EQ.0.AND.KFLAG1.EQ.0.AND.
     +	KFLAG2.EQ.0.AND.KFLAG3.EQ.0.AND.KFLAG4.EQ.0) THEN
			READ(INPUTSTR,FMT=102,ERR=11,END=10)
     +		CC,NZ,N,Z,A,EL,O,MASS,UNC_M,BINDE,UNC_B,B,
     +		BETAD,UNC_BETA,AU,AM,UNC_AM		
	ENDIF

	IF(KFLAG.EQ.82.AND.KFLAG0.EQ.0.AND.KFLAG1.EQ.0.AND.
     +	KFLAG2.EQ.0.AND.KFLAG3.EQ.0.AND.KFLAG4.EQ.0) THEN
			READ(INPUTSTR,FMT=103,ERR=11,END=10)
     +		CC,NZ,N,Z,A,EL,O,MASS,UNC_M,BINDE,UNC_B,B,
     +		STAR,UNC_BETA,AU,AM,UNC_AM	
	ENDIF

	IF(KFLAG.EQ.0.AND.KFLAG0.EQ.0.AND.KFLAG1.EQ.0.AND.
     +	KFLAG2.EQ.83.AND.KFLAG3.EQ.0.AND.KFLAG4.EQ.0) THEN
			READ(INPUTSTR,FMT=104,ERR=11,END=10)
     +		CC,NZ,N,Z,A,EL,O,MASS,UNC_M,BINDE,UNC_B,B,
     +		BETA_EV,CBETA,UNCBETA_EV,CUN_BETA,AU,AM,UNC_AM
	ENDIF

	IF(KFLAG0.EQ.36.AND.KFLAG1.EQ.60.AND.KFLAG.EQ.82.AND.
     +	KFLAG2.EQ.0.AND.KFLAG3.EQ.107.AND.KFLAG4.EQ.118) THEN
			READ(INPUTSTR,FMT=105,ERR=11,END=10)
     +		CC,NZ,N,Z,A,EL,O,MASS_EV,CMASS,UNCM_EV,CUN_M,
     +		BIND_EV !,CBIND,UNCB_EV,CUN_B,B,
c     +		STAR !,UNC_BETA,AU,AM_EV,CAM,UNCAM_EV,CUN_AM
	ENDIF

	IF(KFLAG.EQ.0.AND.KFLAG0.EQ.36.AND.KFLAG1.EQ.60.AND.
     +	KFLAG2.EQ.83.AND.KFLAG3.EQ.107.AND.KFLAG4.EQ.118) THEN
			READ(INPUTSTR,FMT=106,ERR=11,END=10)
     +		CC,NZ,N,Z,A,EL,O,MASS_EV,CMASS,UNCM_EV,CUN_M,
     +		BIND_EV !,CBIND,UNCB_EV,CUN_B,B,
c     +		BETA_EV,CBETA,UNCBETA_EV,CUN_BETA,AU,AM_EV,CAM,
c     +		UNCAM_EV,CUN_AM
	ENDIF


	IF(KFLAG1.EQ.60) 	BEAZ(A,Z)=BIND_EV*0.001D0
	IF(KFLAG1.EQ.0) 	BEAZ(A,Z)=BINDE*0.001D0
C	write(*,'(3I6,X,F12.6)') N,Z,A,BEAZ(A,Z)
C	PAUSE

	
	GOTO 1

11	PRINT*," HAVE SOME ERROR !!!!"
10	PRINT*," END !!!!"
	STOP

2	CONTINUE
	END


CCC********************************************CCC
C	THE BINDING ENERGY OF THE NUCLEI WITH THE  C
C	MASS NUMBER $A$, CHARGE NUMBER $Z$.		   C
C		------YINGXUN ZHANG, CIAE,DNP.   04.9  C
CCC********************************************CCC
	SUBROUTINE BINDEN
	IMPLICIT NONE

	CHARACTER*2 HEADC
	CHARACTER*166 INPUTSTR

	INTEGER     Z, N, A,ZPR,APR,ZTR,ATR
   	REAL*8		e2, e3, e4, e6, e6sym,
     +            b2, b3, b4, b6, Emic, Mth, Mexp,
     +            sig_exp, Emic_FL, Mth_FL
	REAL*8		BINDE
	INTEGER LINES

	REAL*8 BEAZ
	COMMON/BINDENG/ BEAZ(0:500,0:500)


	OPEN(10,FILE='MASS.DAT',STATUS='OLD',FORM='FORMATTED')
100	FORMAT(1A2,1A164)
101	FORMAT(I5,2I5,9F10.3,3F10.2,F10.3,2F10.2)
	LINES=0

1	LINES=LINES+1
	READ(10,100) HEADC,INPUTSTR

	IF(HEADC(1:1).EQ.'#') GOTO 1
	IF(HEADC(1:1).EQ.'X') GOTO 2

	IF(HEADC.EQ.' ') THEN
		READ(INPUTSTR,FMT=101,ERR=10,END=10) 
     +			Z, N, A, e2, e3, e4, e6, e6sym,
     +            b2, b3, b4, b6, Emic, Mth, Mexp,
     +            sig_exp, Emic_FL, Mth_FL
	
		IF(MEXP.NE.0) THEN
		BINDE=A*0.8665D-2*931.4943D0-Z*0.840D-3*931.4949-MEXP
		ELSE
		BINDE=A*0.8665D-2*931.4943D0-Z*0.840D-3*931.4949-MTH
		ENDIF
	
	BEAZ(A,Z)=BINDE/float(a)

	ENDIF
	GOTO 1

10	PRINT*," HAVE SOME ERROR !!!!"
	STOP

2	CONTINUE
	END