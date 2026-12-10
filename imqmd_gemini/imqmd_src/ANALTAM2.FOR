	subroutine fragment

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


	INTEGER I,J,NEV0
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
	REAL*8 EX,DR2,COU(500),AL,SAL
	INTEGER IDR,IMIN,IMAX

	integer NCOL_P,NCOL,NCOLa
	REAL*8 BCM,GAMCM,GG,PB,ECL
	REAL*8 BX1,BY1,BZ1,PCX,PCY,PCZ
	REAL*8 PXLAB,PYLAB,PZLAB,ECLAB
	REAL*8 BXL,BYL,BZL
	REAL*8 ALPHA0,BETA0,EPOT,ESURF_ASY,EKIN,EKIN0

	REAL*8 RAN2,RANTMP

	REAL*8 THETA_MC,THETA_LAB,PMOD,PLAB

	REAL*8 BEAZ
	COMMON/BINDENG/ BEAZ(0:500,0:500)
	integer ddeg10,ddeg1,ddeg5
	integer de10,de1,de5
	parameter(ddeg10=10)
	parameter(ddeg1=1)
	parameter(ddeg5=5)
	parameter(dE10=10)
	parameter(dE1=1)
	parameter(dE5=5)

	real*8 dpdx,dpdy,dpdz,dpd
	real*8 pxp,pyp,pzp,pxn,pyn,pzn,dpbreak
	real*8 pxp0,pyp0,pzp0,pxn0,pyn0,pzn0,dpbreak0
	real*8 pxpc,pypc,pzpc,pxnc,pync,pznc,dpbreaktot
	real*8 ppbreak,pnbreak,pangle,nangle
	real*8 ppbreak0,pnbreak0,pangle0,nangle0
	integer pdbreakm(-180:180),ndbreakm(-180:180),dpnbreakm(-180:180)
	integer pdbreak0(-180:180),ndbreak0(-180:180),dpnbreak0(-180:180)
	integer pdbreakL(-180:180),ndbreakL(-180:180),dpnbreakL(-180:180)
	integer polad(0:180),polbreak(0:180),polbreaktot(0:180)
	integer polad0(0:180),polbreak0(0:180),polbreaktot0(0:180)
	integer ned,degmax,nbreak,tagp,tagn,nbreaktot,tagpc,tagnc
	integer nbreak0,tagp0,tagn0

	integer polcos(-10:10),icos
	integer polcos0(-10:10),icos0

	integer dl,tag
	real*8 xcp,ycp,zcp,totmass,Lx,Ly,Lz,Ltot
	integer LxSum(-100:100),LySum(-100:100),LzSum(-100:100),Ltotsum(0:100)
	parameter(dL=5)

	integer Ekilabp(0:200),Ekilabn(0:200),Ekilabp0(0:200),Ekilabn0(0:200)
	real*8 Ekilab,Ekilabp1,Ekilabn1

	integer CR(0:180,0:200),CRp(0:180,0:200),CRn(0:180,0:200)
	real*8 angleL,pangleL,nangleL
	real*8 anglelc,panglelc,nanglelc
	real*8 anglel0,panglel0,nanglel0

	integer IangleL,IEkilab,tagea,tagep,tagen
	integer ma,mp,mn,ma0,mp0,mn0
	integer dma(500),dmp(500),dmn(500),dma0(500),dmp0(500),dmn0(500)

	real*8 Edp,Edn,angdpmin,angdpmax,angdnmin,angdnmax
	real*8 f1,f2,f3,f4,f5,f6
	real*8 ferr1,ferr2,ferr3,ferr4,ferr5,ferr6
	integer fileno
	write(*,*) "enter fileno"
c	read(*,*) fileno
	fileno=3
	if(fileno.eq.1) 
     +	OPEN(1,FILE='OUTTRC1.DAT',FORM='UNFORMATTED',
     +	ACCESS='DIRECT',RECL=4,STATUS='OLD')
	if(fileno.eq.2) 
     +	OPEN(1,FILE='OUTTRC2.DAT',FORM='UNFORMATTED',
     +	ACCESS='DIRECT',RECL=4,STATUS='OLD')
	if(fileno.eq.3) 
     +	OPEN(1,FILE='OUTTRC3.DAT',FORM='UNFORMATTED',
     +	ACCESS='DIRECT',RECL=4,STATUS='OLD')
	if(fileno.eq.4) 
     +	OPEN(1,FILE='OUTTRC4.DAT',FORM='UNFORMATTED',
     +	ACCESS='DIRECT',RECL=4,STATUS='OLD')
	if(fileno.eq.5) 
     +	OPEN(1,FILE='OUTTRC5.DAT',FORM='UNFORMATTED',
     +	ACCESS='DIRECT',RECL=4,STATUS='OLD')



	OPEN(5,FILE='INPUT.DAT',STATUS='OLD')
	OPEN(6,FILE='MC-DIS.DAT')
	OPEN(UNIT=71,FILE='SKYPARA.DAT',STATUS='OLD')
	OPEN(UNIT=7,FILE='PARA.DAT',STATUS='OLD')
	OPEN(8,FILE='QMDOUT.DAT')
	OPEN(9,FILE='psinfo.DAT')
	OPEN(11,FILE='NCOL_PRO.DAT')
	OPEN(12,FILE='polad.DAT')
	OPEN(13,FILE='Ld.DAT')
	OPEN(14,FILE='polbreak.DAT')
	OPEN(15,FILE='pnbreak.DAT')
	OPEN(16,FILE='pnEki.DAT')
	OPEN(17,FILE='CR.DAT')
	OPEN(18,FILE='multi.DAT')
	OPEN(19,FILE='polcos.DAT')
	OPEN(21,FILE='polcos0.DAT')
	OPEN(20,FILE='pola.DAT')
CCC-------------- READ INPUT FILE ---
CCC*************************************************CCC
C	THE INPUT FILE AS FOLLOWS                       C
CCC*************************************************CCC
c	write(*,*) "enter Edp,angdpmin,angdpmax"
c	read(*,*) Edp,angdpmin,angdpmax
c	write(*,*) "enter Edn,angdnmin,angdnmax"
c	read(*,*) Edn,angdnmin,angdnmax
	Edp=Edp*0.001
	Edn=Edn*0.001
	degmax=180/ddeg10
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
         READ(INPUTSTR,FMT=*,ERR=444,END=444) TRC1,TRC2,TRC3,TRC4,TRC5
         WRITE(*,*)'-----> TIME CONTROL IS OK <-----', TRC1,TRC2,TRC3
     &		,TRC4,TRC5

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

	IF(EOS.EQ.0) THEN
	READ(7,*) ALPHA,BETA,GAMMA,GSUR,CS,GAMMAES,GSURASY,GTAU,ETA
	ELSEIF(EOS.EQ.2) THEN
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
     +	+(2.*TT2*SKX2+TT2-2.*TT1*SKX1-TT1)*10/9.)*RHP0**1.66667*0.001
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
C     +	" E(GeV)",6X,"E*(GeV)",2X,"PCX(GeV/c)",2X,"PCY(GeV/c)"
C     +		,2X,"PCZ(GeV/c)")')
	WRITE(8,'(4I,X,F12.6)') NTA,NZTA,NPR,NZPR,EPP
	WRITE(8,'(11x,"Z",10x,"N",9x,"EX",13x,"JJ",5X,
     +		"BETAX",6X,"BETAY",8X,"BETAZ",8X"BIMP")') 
	WRITE(9,'(5A10,X,4A12)') 'NEV','tag','ncol','a','z','EKIN(GeV)',
     +	'PCX(GeV/c)','PCY(GeV/c)','PCZ(GeV/c)'
c	WRITE(9,'("b",10x,"nth",6x,"A",6x,Z",
c     +	"EK_MC(GeV)",2X,"PCX(GeV/c)",2X,"PCY(GeV/c)"
c     +		,2X,"PCZ(GeV/c)")')
	IB0=0
	DO BIMP=BMIN,REAL(BMAX),DB
	IB0=IB0+1

	ned=0
	polad=0	
	nbreak=0
	polbreak=0	
	nbreaktot=0
	polbreaktot=0
	pdbreakm=0
	ndbreakm=0
	dpnbreakm=0	

	Ltotsum=0
	LxSum=0
	LySum=0
	LzSum=0

		do i=1,np
			MC(I)=0
			MZ(I)=0
		enddo


	DO NEV0=1,NRUNS
	tag=1
	tagp=0
	tagn=0
	tagpc=0
	tagnc=0
	tagp0=0
	tagn0=0
	ma=0
	mp=0
	mn=0
	ma0=0
	mp0=0
	mn0=0
	tagea=1
	tagep=1
	tagen=1
c	print*, nev0-1,ned
	IF(MOD(NEV0,100).EQ.0) PRINT*," BIMP ,NEV0",BIMP,NEV0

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
C		WRITE(2,'(7F25.16,2I6)') X(I),Y(I),Z(I),PX(I),PY(I),PZ(I),
C     +	     			EM(I),ISO(I),ID(I)
			IF(ID(I).LT.5000) THEN 
			  NCOLa=NCOLa+ID(I)-1
			ELSE
			  NCOLa=NCOLa+ID(I)-5001
			ENDIF
		ENDDO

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
c	-----------------------------------------------------------
c	referenced PRC 85, 051602(R) (2012) Yingxun Zhang
c	by Li Ou 2012.12.12
c	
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
	WRITE(8,'(2I,F12.6,I,5F12.6)')
     +		0,0,0,0,0,0,0,0,BIMP
		DO K=1,NP
			E1=0
			IF(ITT(K).EQ.0) CYCLE
c			if(itt(k).ne.2) cycle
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
				IF(IDTMP(M1).LT.5000) THEN
					NCOL_P=NCOL_P+IDTMP(M1)-1  ! SPECIAL FOR SPALLATION REACTION PROJECTIAL
					NCOL=NCOL+IDTMP(M1)-1
					ELSE
					NCOL=NCOL+IDTMP(M1)-5000
					tag=0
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
				
				PMOD=SQRT(PCX*PCX+PCY*PCY+PCZ*PCZ)

				ECL=SQRT((0.938*ITT(K))**2+PMOD*PMOD)
				IF(ID(K).LT.5000) THEN
					NCOL_P=NCOL_P+ID(K)-1  ! SPECIAL FOR SPALLATION REACTION PROJECTIAL
					NCOL=NCOL+ID(K)-1
					ELSE
					NCOL=NCOL+ID(K)-5000
				ENDIF
				BX1=PCX/ECL
				BY1=PCY/ECL
				BZ1=PCZ/ECL

C				BzL=Bz1+BCM
C				BYL=BY1
C				BxL=Bx1
				ECLAB=BCM*GAMCM*PCZ+GAMCM*ECL
				PXLAB=PCX
				PYLAB=PCY
				PZLAB=GAMCM*PCZ+BCM*GAMCM*ECL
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

	EKIN=0.D0
	ekilab=0.
	IF(ITT(K).EQ.1) THEN
	EKIN=SQRT(PX(K)*PX(K)+PY(K)*PY(K)+PZ(K)*PZ(K)+0.938D0*0.938)
     +	-0.938D0
	EKIlab=SQRT(PXlab*PXlab+PYlab*PYlab+PZlab*PZlab+0.938D0*0.938)
     +	-0.938D0
	IEKIlab=int(EKIlab*1000/de5)
	ppbreak=sqrt(pxlab**2+pylab**2+pzlab**2)
	angleL=acos(pzlab/ppbreak)/3.1415926*180
	IangleL=nint(angleL/ddeg5)
	CR(IangleL,Iekilab)=CR(IangleL,Iekilab)+1
	ma=ma+1
	if(ekilab.ge.0.05) ma0=ma0+1
	if(ekilab.lt.0.05) tagea=0
c	print*, ekilab
	IF(ISO(K).EQ.1) THEN
c	if(angleL.le.angdpmax .and. angleL.ge.angdpmin)  
	Ekilabp(iekilab)=Ekilabp(iekilab)+1
	CRp(iangleL,iekilab)=CRp(iangleL,iekilab)+1
	mp=mp+1
	ekilabp1=ekilab
	if(ekilab.ge.0.05) mp0=mp0+1
	if(ekilab.lt.0.05) tagep=0
	WRITE(9,'(5I10,X,4F12.6)') NEV0,tag,ncol,ITT(K),1,EKIN,
     +	PCX,PCY,PCZ
		WRITE(8,'(2I,F12.6,I,5F12.6)') 1,0,0,0,BXL,BYL,BZL,NCOL,BIMP
c	WRITE(*,*) BIMP,NEV0,ITT(K),1
	ENDIF

	IF(ISO(K).EQ.-1) THEN
c	if(angleL.le.angdnmax .and. angleL.ge.angdnmin) 
     	Ekilabn(iekilab)=Ekilabn(iekilab)+1
	CRn(IangleL,Iekilab)=CRn(IangleL,Iekilab)+1
	mn=mn+1
	ekilabn1=ekilab
	if(ekilab.ge.0.05) mn0=mn0+1
	if(ekilab.lt.0.05) tagen=0
	WRITE(9,'(5I10,X,4F12.6)') NEV0,tag,ncol,ITT(K),0,EKIN,
     +	PCX,PCY,PCZ
c	WRITE(*,*)  NEV0,tag,ncol,ITT(K),0
		WRITE(8,'(2I,F12.6,I,5F12.6)') 0,1,0,0,BXL,BYL,BZL,NCOL,BIMP
	ENDIF

	ENDIF


	IF(ITT(K).EQ.1) THEN
		if(iso(k).eq.1) then
			pxp0=pcx
			pyp0=pcy
			pzp0=pcz
			pangleL0=angleL
			tagp0=1
	elseif(iso(k).eq.-1) then
			pxn0=pcx
			pyn0=pcy
			pzn0=pcz
			nangleL0=angleL
			tagn0=1
		endif
c	print*, tagp,tagn,nev0
	ENDIF

	IF(ITT(K).EQ.1. and. id(k).eq.1) THEN
		if(iso(k).eq.1) then
			pxp=pcx
			pyp=pcy
			pzp=pcz
			pangleL=angleL
			tagp=1
	Ekilabp0(Iekilab)=Ekilabp0(iekilab)+1
		elseif(iso(k).eq.-1) then
			pxn=pcx
			pyn=pcy
			pzn=pcz
			nangleL=angleL
			tagn=1
	Ekilabn0(iekilab)=Ekilabn0(iekilab)+1
		endif
c	print*, tagp,tagn,nev0
	ENDIF

	IF(ITT(K).EQ.1. .and. id(k).lt.5000) THEN
		if(iso(k).eq.1) then
			pxpc=pcx
			pypc=pcy
			pzpc=pcz
			pangleLc=angleL
			tagpc=1
		elseif(iso(k).eq.-1) then
			pxnc=pcx
			pync=pcy
			pznc=pcz
			nangleLc=angleL
			tagnc=1
		endif
c	print*, tagp,tagn,nev0
	ENDIF
	
	IF(ITT(K).EQ.2. and. idtmp(imin)*idtmp(imax).eq.1) THEN
		dpdx=PXTMP(imax)-PXTMP(imin)
		dpdy=PyTMP(imax)-PyTMP(imin)
		dpdz=PzTMP(imax)-PzTMP(imin)
		dpd=sqrt(dpdx*dpdx+dpdy*dpdy+dpdz*dpdz)
c		WRITE(9,'(F12.6,X,3I6,X,4F12.6)') BIMP,NEV0,ITT(KK),ISOTMP(KK)
c     +	,EKIN,PCX,PCY,PCZ
c		WRITE(8,'(2I,F12.6,I,5F12.6)') INT(0.5*(ISOTMP(KK))+1),
c     +			INT(0.5*(-ISOTMP(KK))+1),0,0,BXL,BYL,BZL,NCOL,BIMP
	ned=ned+1
	polad(nint(acos(dpdz/dpd)/3.1415926*180./ddeg10))=
     +    polad(nint(acos(dpdz/dpd)/3.1415926*180./ddeg10))+1
c	print*, nev0,ned,dpdz/dpd,
c     +	int(acos(dpdz/dpd)/3.1415926*180.)
c		WRITE(12,'(f12.6, x, I6,X,4F12.6,i6)') BIMP,NEV0,
c     +	dpdX,dpdy,dpdz,dpd,int(acos(dpdz/dpd)/3.1415926*180.)
c	pause
	ENDIF
C	IF(ITT(K).GE.2.AND.ITT(K).LE.4.AND.NUMP.EQ.ITT(K)) GOTO 1101

C	IF (ITT(K).GE.2.AND.ITT(K).LE.4.AND.NUMP.EQ.0) GOTO 1101

C	IF (ITT(K).EQ.4.AND.NUMP.EQ.3) GOTO 1101

C	IF (ITT(K).EQ.5.AND.NUMP.EQ.4) GOTO 1101


cc*************** calculate the potential energy of this cluster ***
	IF(ITT(K).NE.1) THEN
C	PRINT*, BX1,BY1,BZ1
C	PRINT*, PXTMP(1),PYTMP(1),PZTMP(1)
c	IF(ITT(K).NE.2 .or. idtmp(imin)*idtmp(imax).ne.1)  cycle
		totmass=0.
		xcP=0.
		ycP=0.
		zcP=0.
			CALL MC1_MC2(BX1,BY1,BZ1,ITT(K))
C	PRINT*, PXTMP(1),PYTMP(1),PZTMP(1)
      DO I = IMIN, IMAX
		totmass=totmass+em(i)
	enddo
      ESURF_ASY=0.0D0 
      DO 21  I = IMIN, IMAX
		xcP=xcP+EMtmp(I)*xtmp(i)/TOTMASS
		ycP=ycP+EMtmp(I)*ytmp(i)/TOTMASS
		zcP=zcP+EMtmp(I)*ztmp(i)/TOTMASS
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
	Lx=0.
	Ly=0.
	Lz=0.
	
	do i=1,imax
	Lx=Lx+(ytmp(i)-ycp)*pztmp(i)-(ztmp(i)-zcp)*pytmp(i)
	Ly=Ly+(ztmp(i)-zcp)*pxtmp(i)-(xtmp(i)-xcp)*pztmp(i)
	Lz=Lz+(xtmp(i)-xcp)*pytmp(i)-(ytmp(i)-ycp)*pxtmp(i)
	enddo
c	Ltot=sqrt(Lx*Lx+Ly*Ly+Lz*Lz)
c	Ltotsum(nint(1000.*Ltot/dl))=LtotSum(nint(1000.*Ltot/dl))+1
c	LxSum(nint(1000.*Lx/dl))=LxSum(nint(1000.*Lx/dl))+1
c	LySum(nint(1000.*Ly/dl))=LySum(nint(1000.*Ly/dl))+1
c	LzSum(nint(1000.*Lz/dl))=LzSum(nint(1000.*Lz/dl))+1
c	print*, nev0,itt(k),xcp,ycp,zcp
c	WRITE(*,'(I,4F12.6)') nev0,lx,ly,lz,ltot
c	WRITE(*,'(I,4i12)') nev0,nint(1000.*Lx/dl),nint(1000.*Ly/dl),
c     + nint(1000.*Lz/dl),nint(1000.*Ltot/dl)
c	WRITE(13,'(2I,3F12.6)') nev0,itt(k),lx,ly,lz
c	pause

	EPOT=0.D0
	EKIN=0.D0
      ALPHA0 =0.5D0* ALPHA
      BETA0 =  BETA/(GAMMA+1.)
	DO I=IMIN,IMAX
	EPOT=EPOT+ALPHA0*RHO(I)+BETA0*RHO(I)**GAMMA+0.5*GSUR*GRA(I)
     +	+0.5*COU(I)+CS/2.D0*RHONP(I) !**GAMMAES*RHON_P(I)**2
     +     +GTAU*RHO(I)**ETA+ESURF_ASY
C		PRINT*, ESURF_ASY
	EKIN=EKIN+sqrt(PXTMP(I)*PXTMP(I)+PYTMP(I)*PYTMP(I)
     +	+PZTMP(I)*PZTMP(I)+0.938d0*0.938d0)-0.938d0
	ENDDO
c		print*, EPOT/FLOAT(ITT(K))*1000,EKIN/FLOAT(ITT(K))*1000
	EPOT=EPOT+EKIN   ! TOTAL ENERGY OF THE CLUSTER IN THEIR REST REFERENCE

	IF(BEAZ(ITT(K),NUMP).EQ.0) THEN
		BEAZ(ITT(K),NUMP)=(15.56*ITT(K)
     &         -17.23*ITT(K)**(2./3.)
     &         -46.57/2.*(ITT(K)-2*NUMP)*(ITT(K)-2*NUMP)/ITT(K)
     &         -3./5.*NUMP*1.2*NUMP*1.2/(1.2*ITT(K)**(1./3.)))
		BEAZ(ITT(K),NUMP)=BEAZ(ITT(K),NUMP)/FLOAT(ITT(K))
	END IF

	WRITE(8,'(2I,F12.6,I,5F12.6)')
     +		NUMP,ITT(K)-NUMP,
     +     EPOT/FLOAT(ITT(K))*1000+BEAZ(ITT(K),NUMP),
     +		0,BXL,BYL,BZL,NCOL,BIMP
	WRITE(9,'(5I10,X,4F12.6)') NEV0,tag,ncol,itt(k),nump,EKIN,
     +	PCX,PCY,PCZ
	ENDIF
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

	goto 1103
c	print*, tagp,tagn,tagp*tagn,nev0
c	if(mp*mn.eq.1 .and. ekilabp1.ge.0.05 .and. ekilabn1.ge.0.05) then !
	if(ekilabp1.ge.0.05 .and. ekilabn1.ge.0.05) then !
	nbreak0=nbreak0+1
	dpbreak0=sqrt( (pxp0-pxn0)**2+(pyp0-pyn0)**2+(pzp0-pzn0)**2)
 
	polbreak0(nint(acos((pzp0-pzn0)/dpbreak0)/3.1415926*180./ddeg10))=
     +polbreak0(nint(acos((pzp0-pzn0)/dpbreak0)/3.1415926*180./ddeg10))
     +     +1

	Icos0=nint((pzp0-pzn0)/dpbreak0*10.)
	polcos0(icos0)=polcos0(icos0)+1

	ppbreak0=sqrt(pxp0**2+pyp0**2+pzp0**2)
	pangle0=nint(acos(pzp0/ppbreak0)/3.1415926*180./ddeg1)
 	pdbreak0(pangle0)=pdbreak0(pangle0)+1


	pnbreak0=sqrt(pxn0**2+pyn0**2+pzn0**2)
	nangle0=nint(acos(pzn0/pnbreak0)/3.1415926*180./ddeg1)
 	ndbreak0(nangle0)=ndbreak0(nangle0)+1


	dpnbreak0(pangle0-nangle0)=dpnbreak0(pangle0-nangle0)+1

c	print*, nev0,nbreak,nint(acos((pzp-pzn)/dpbreak)/3.1415926*180./ddeg10)
	endif
	goto 1104
1103	continue
	if(tagp*tagn.eq.1 .and. ekilabp1.ge.0.05 .and. ekilabn1.ge.0.05) then !
c	if(ekilabp1.ge.0.05 .and. ekilabn1.ge.0.05) then
	nbreak0=nbreak0+1
	dpbreak0=sqrt( (pxp-pxn)**2+(pyp-pyn)**2+(pzp-pzn)**2)
 
	polbreak0(nint(acos((pzp-pzn)/dpbreak0)/3.1415926*180./ddeg10))=
     +polbreak0(nint(acos((pzp-pzn)/dpbreak0)/3.1415926*180./ddeg10))
     +     +1

	Icos0=nint((pzp-pzn)/dpbreak0*10.)
	polcos0(icos0)=polcos0(icos0)+1

	ppbreak0=sqrt(pxp**2+pyp**2+pzp**2)
	pangle0=nint(acos(pzp/ppbreak0)/3.1415926*180./ddeg1)
 	pdbreak0(pangle0)=pdbreak0(pangle0)+1


	pnbreak0=sqrt(pxn**2+pyn**2+pzn**2)
	nangle0=nint(acos(pzn/pnbreak0)/3.1415926*180./ddeg1)
 	ndbreak0(nangle0)=ndbreak0(nangle0)+1


	dpnbreak0(pangle0-nangle0)=dpnbreak0(pangle0-nangle0)+1

c	print*, nev0,nbreak,nint(acos((pzp-pzn)/dpbreak)/3.1415926*180./ddeg10)
	endif

1104	continue
	if(tagp*tagn.eq.1) then
	nbreak=nbreak+1
	dpbreak=sqrt( (pxp-pxn)**2+(pyp-pyn)**2+(pzp-pzn)**2)
 
	polbreak(nint(acos((pzp-pzn)/dpbreak)/3.1415926*180./ddeg10))=
     +  polbreak(nint(acos((pzp-pzn)/dpbreak)/3.1415926*180./ddeg10))+1

	Icos=nint((pzp-pzn)/dpbreak*10.)
	polcos(icos)=polcos(icos)+1

	ppbreak=sqrt(pxp**2+pyp**2+pzp**2)
	pangle=nint(acos(pzp/ppbreak)/3.1415926*180./ddeg1)
 	pdbreakm(nint(pangle))=pdbreakm(nint(pangle))+1
 	pdbreakL(nint(panglel))=pdbreakL(nint(panglel))+1

	pnbreak=sqrt(pxn**2+pyn**2+pzn**2)
	nangle=nint(acos(pzn/pnbreak)/3.1415926*180./ddeg1)
 	ndbreakm(nint(nangle))=ndbreakm(nint(nangle))+1
 	ndbreakL(nint(nangleL))=ndbreakL(nint(nangleL))+1

	dpnbreakm(nint(pangle-nangle))=dpnbreakm(nint(pangle-nangle))+1
	dpnbreakl(nint(panglel-nanglel))=dpnbreakl(nint(panglel-nanglel))+1
c	print*, nev0,nbreak,nint(acos((pzp-pzn)/dpbreak)/3.1415926*180./ddeg10)
	endif
	if(tagpc*tagnc.eq.1) then
	nbreaktot=nbreaktot+1
	dpbreaktot=sqrt( (pxpc-pxnc)**2+(pypc-pync)**2+(pzpc-pznc)**2 )
 
	polbreaktot
     + (nint(acos((pzpc-pznc)/dpbreaktot)/3.1415926*180./ddeg10))=
     +  polbreaktot
     +     (nint(acos((pzpc-pznc)/dpbreaktot)/3.1415926*180./ddeg10))+1
c	print*, nev0,nbreak,nint(acos((pzp-pzn)/dpbreak)/3.1415926*180./ddeg10)
	endif
c		print*,		SQRT((X(1)-X(2))**2+
c     +		(Y(1)-Y(2))**2+(Z(1)-Z(2))**2),SQRT((pX(1)-pX(2))**2+
c     +		(pY(1)-pY(2))**2+(pZ(1)-pZ(2))**2),nev0
CC------------------------------------2005.11.5
	dma(ma)=dma(ma)+1
	dmp(mp)=dmp(mp)+1
	dmn(mn)=dmn(mn)+1
	if(tagea.eq.1) dma0(ma)=dma0(ma)+1
	if(tagep.eq.1) dmp0(mp)=dmp0(mp)+1
	if(tagen.eq.1) dmn0(mn)=dmn0(mn)+1

1116	ENDDO		! ENDDO NEVENT



	DO I=1,NP
	WRITE(6,'(F12.6,X,I6,2F12.6)') 
     +	BIMP,I,MC(I)/FLOAT(NRUNS),MZ(I)/FLOAT(NRUNS)
	ENDDO


	DO I=1,NP
	WRITE(18,'(I6,6F12.6)') 
     +	I,dma(I)/FLOAT(NRUNS),dmp(I)/FLOAT(NRUNS),dmn(I)/FLOAT(NRUNS),
     +	dma0(I)/FLOAT(NRUNS),dmp0(I)/FLOAT(NRUNS),dmn0(I)/FLOAT(NRUNS)
	ENDDO

	DO I=0,degmax
		WRITE(12,'(I6,X,F12.6)') i*ddeg10,float(polad(i))/float(ned)/ddeg10
		WRITE(14,'(I6,X,F12.6,i8,F12.6,i8,F12.6,i8)') i*ddeg10,
     &		float(polbreak(i))/float(nbreak)/ddeg10,nbreak,
     &		float(polbreaktot(i))/float(nbreaktot)/ddeg10,nbreaktot,
     &		float(polad(i))/float(ned)/ddeg10,ned
	if(polbreak(i).ne.0) then
		f1=float(polbreak(i))/float(nbreak)/ddeg10
		ferr1=1./sqrt(float(polbreak(i)))
	else
		f1=0.
		ferr1=0.
	endif
	if(polbreak0(i).ne.0) then
		f2=float(polbreak0(i))/float(nbreak0)/ddeg10
		ferr2=1./sqrt(float(polbreak0(i)))
	else
		f2=0.
		ferr2=0.
	endif

		WRITE(20,'(I6,X,4F12.6)') i*ddeg10,
     &	f1,f1*ferr1,
     &    f2,f2*ferr2
	ENDDO

	DO I=-10,10
	if(polcos(i).ne.0) then
		f1=float(polcos(i))/float(nbreak)/0.1
		ferr1=1./sqrt(float(polcos(i)))
	else
		f1=0.
		ferr1=0.
	endif

	if(polcos0(i).ne.0) then
		f2=float(polcos0(i))/float(nbreak0)/0.1
		ferr2=1./sqrt(float(polcos0(i)))
	else
		f2=0.
		ferr2=0.
	endif

		WRITE(19,'(3F12.6)') float(i)/10.,
     &		f1,f1*ferr1
		WRITE(21,'(3F12.6)') float(i)/10.,
     &		f2,f1*ferr2

	ENDDO

	DO I=-180,180	
	if(pdbreakm(i).ne.0) then
		f1=float(pdbreakm(i))/float(nbreak)/ddeg1
		ferr1=1./sqrt(float(pdbreakm(i)))
	else
		f1=0.
		ferr1=0.
	endif
	if(ndbreakm(i).ne.0) then
		f2=float(ndbreakm(i))/float(nbreak)/ddeg1
		ferr2=1./sqrt(float(ndbreakm(i)))
	else
		f2=0.
		ferr2=0.
	endif
	if(dpnbreakm(i).ne.0) then
		f3=float(dpnbreakm(i))/float(nbreak)/ddeg1
		ferr3=1./sqrt(float(dpnbreakm(i)))
	else
		f3=0.
		ferr3=0.
	endif

	if(pdbreakl(i).ne.0) then
		f4=float(pdbreakl(i))/float(nbreak)/ddeg1
		ferr4=1./sqrt(float(pdbreakl(i)))
	else
		f4=0.
		ferr4=0.
	endif
	if(ndbreakl(i).ne.0) then
		f5=float(ndbreakl(i))/float(nbreak)/ddeg1
		ferr5=1./sqrt(float(ndbreakl(i)))
	else
		f5=0.
		ferr5=0.
	endif
	if(dpnbreakl(i).ne.0) then
		f6=float(dpnbreakl(i))/float(nbreak)/ddeg1
		ferr6=1./sqrt(float(dpnbreakl(i)))
	else
		f6=0.
		ferr6=0.
	endif

		WRITE(15,'(I6,X,12F12.6,i8)') i*ddeg1,
     &		f1,f1*ferr1,f2,f2*ferr2,f3,f3*ferr3,
     &		f4,f4*ferr4,f5,f5*ferr5,f6,f6*ferr6,
     &     nbreak
	ENDDO

	DO I=-100,100
		WRITE(13,'(I6,X,4F12.6)') i*dl,float(LxSum(i))/float(ned)/dl,
     +	float(LySum(i))/float(ned)/dl,float(LzSum(i))/float(ned)/dl,
     +	float(LtotSum(abs(i)))/float(ned)/dl
c		WRITE(13,'(I6,X,4i6)') i*dl,LxSum(i),
c     +LySum(i),LzSum(i),
c     +	LtotSum(abs(i))
	ENDDO
	DO I=0,200
		WRITE(16,'(I6,X,4F12.6)') i*de5,float(ekilabp(i))/float(nruns),
     +	float(ekilabn(i))/float(nruns),float(ekilabp0(i))/float(nruns),
     +	float(ekilabn0(i))/float(nruns)
	ENDDO

	do j=0,36
	DO I=0,30
		WRITE(17,'(2I6,X,3F12.6)') j*ddeg5,i*de5,float(CR(j,i))/float(nruns),
     +	float(CRp(j,i))/float(nruns),float(CRn(j,i))/float(nruns)
	ENDDO
	enddo

	print*, ned,nbreak,nbreaktot,nbreak0,'over'

	WRITE(11,'(3F12.6)') BIMP,NCOL_P/FLOAT(NRUNS),
     +		NCOLa/FLOAT(NRUNS)/2.
	ENDDO		! ENDDO IMPACT PARAMETERS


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
	SL(i)=2.0
C		SL(I)=(0.16D0*FLOAT(NPR)**0.3333D0+0.49D0)**2
		ELSE
	SL(i)=2.0
C		SL(I)=(0.16D0*FLOAT(NTA)**0.3333D0+0.49D0)**2
		ENDIF
1	CONTINUE
		
      END
ccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
	SUBROUTINE BINDEN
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