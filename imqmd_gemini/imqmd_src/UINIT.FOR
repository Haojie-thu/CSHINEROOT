CCC********************************************CC
C	THIS SUBROUTINE GIVES THE INITIAL CONDIT- C
C	ION FOR THE WIDTH OF WAVE PACKET, BINDING C
C	ENERGY AND THE COULOMB POTENTIAL AND POTE-C
C	NTIAL ENERGY.		ZHYX --CIAE,DNP,04.9. C
CCC*********************************************C 
	SUBROUTINE U_INIT

	IMPLICIT NONE

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'

	CALL WIDTH
	CALL BINDEN(NZPR,NPR,NZTA,NTA)
	CALL COULGN
	CALL PHASEOC

	END
CCC********************************************CCC
C	THE BINDING ENERGY OF THE NUCLEI WITH THE  C
C	MASS NUMBER $A$, CHARGE NUMBER $Z$.		   C
C		------YINGXUN ZHANG, CIAE,DNP.   04.9  C
CCC********************************************CCC
	SUBROUTINE BINDEN(ZPR,APR,ZTR,ATR)
	IMPLICIT NONE

	INCLUDE 'INPUTS.FOR'
	CHARACTER*2 HEADC
	CHARACTER*166 INPUTSTR

	INTEGER     Z, N, A,ZPR,APR,ZTR,ATR
   	REAL*8		e2, e3, e4, e6, e6sym,
     +            b2, b3, b4, b6, Emic, Mth, Mexp,
     +            sig_exp, Emic_FL, Mth_FL
	REAL*8		BINDE
	INTEGER LINES

	OPEN(1,FILE='MASS.DAT',STATUS='OLD',FORM='FORMATTED')
100	FORMAT(1A2,1A164)
101	FORMAT(I5,2I5,9F10.3,3F10.2,F10.3,2F10.2)
	LINES=0

1	LINES=LINES+1
	READ(1,100) HEADC,INPUTSTR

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
	
		IF(Z.EQ.ZPR.AND.A.EQ.APR) THEN
		PROGEB=BINDE/FLOAT(A)*0.001D0 !+0.0005    !! depress binding energy
c	print*, progeb
c	pause
		QDEFPR=B2
		ENDIF
		IF(Z.EQ.ZTR.AND.A.EQ.ATR) THEN
		TARGEB=BINDE/FLOAT(A)*0.001D0 !+0.0005
		QDEFTR=B2
		ENDIF

	ENDIF
	GOTO 1

10	PRINT*," HAVE SOME ERROR !!!!"
	STOP

2	CONTINUE
	END
CCC************************************************CCC
C	THIS IS THE POTENTIAL ENERGY AND POTENTIAL OF  C
C	$COULOMB$ AND $YUKAWA$.
C  	 subprogram is to calculate the differential of pot. *
!	 and potential coulomb              2004.9.22    tian     *
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

      SUBROUTINE COULGN		   

	implicit none

	INCLUDE 'ETABLE.FOR'

	REAL*8 GCOUL,CCOUL,GYUK,CYUK
	REAL*8 DERI_ENR,POTINIT
	INTEGER J

	 gcoul=0.00144  	! coul pot e^2=0.00144
	 ccoul=0.0d0
	
	 gyuk=-0.007
	 cyuk=0.675			! 135/200


      DO 1 J=2,59999
         Dcoul(j)=DERI_ENR(gcoul,ccoul,J)	
         coulpot(j)=potinit(gcoul,ccoul,J)
1       CONTINUE
	
	DO J=1,5999
         Dyuk(j)=DERI_ENR(gyuk,cyuk,J)      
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
CCCC***************************************************CCC
C	THIS IS THE DERIVATIVE OF THE YUKAWA AND COULOMB   C
C	POTENTIAL ENERGY.                                  C
C		--REWITE BY JL TIAN,04.9; CHECK AND NOTICED BY C
C			YX ZHANG, 04.9 ----CIAE,DNP---			   C
C********************************************************C

	function DERI_ENR(gv, cmv,j)
	implicit none

	integer j
	REAL*8 DERI_ENR
	REAL*8	GV,CMV,AL,A1,GAM,C1,C2,C3,C4
	REAL*8  T1,T2,T3,T11,T12,T15,T16,T18,T19
	REAL*8	T20,T21,T22,T23
	REAL*8 XDBLE,DR,DR2
	DOUBLE PRECISION ERFC
	REAL*8 PI



        al=4*1.44	      !4L=4*1.2^2    
     	  PI=3.1415926
        A1=AL/4.
        GAM=cmv	 
        C1 = .5
        C2=1./dSQRT(A1*PI)
        C3 = gv
        C4=dSQRT(AL)

         DR=FLOAT(J)/1000.
	   if(cmv.eq.0)DR=FLOAT(J)/1000.		

         DR2=DR*DR
         T1=DR/C4
         T2=dEXP(-T1*T1)
         XDBLE =DBLE( T1)
         T3 = 1. -ERFC ( XDBLE )
 
         T11=2.*A1*GAM-DR
         T12=2.*A1*GAM+DR
CXXX
         XDBLE =DBLE ( T11/C4 )
         T15 =ERFC( XDBLE )
         XDBLE =DBLE ( T12/C4 )
         T16 = ERFC( XDBLE )
CXXX

         T18=dEXP(-GAM*DR)
         T19=dEXP(GAM*DR)
         T20=dEXP(A1*GAM*GAM) * (T18*T15-T19*T16)

         T21=T18*( GAM*dEXP(A1*GAM*GAM)*T15 -
     &             C2*dEXP(-T11*T11/ AL+A1*GAM*GAM ))
         T22=T19*( GAM*dEXP(A1*GAM*GAM)*T16 -
     &             C2*dEXP(-T12*T12/ AL+A1*GAM*GAM ))
         T23=C3*C1/DR2 * (1./DR*T20+T21+T22)
CCC----------------------------------------------------------C
C	$dU_{yuk}/dR$=0.5*g_{y}/R^2*(1/R*e^(SR^2*GGAMMA^2)*    C
C		[ e^(-GGAMMA*R)*ERFC(SR*GGAMMA-R/(2.*DR))-		   C
C		     e^(GGAMMA*R)*ERFC(SR*GGAMMA+R/(2.*DR))]       C
C		+e^{-GGAMMA*R}*[ GGAMMA*e^(SR^2*GGAMMA^2)*         C
C			ERFC(SR*GGAMMA-R/(2.*SR))-1/(SR^2*PI)^0.5*     C
C			e^(SR^2*GGAMMA^2)*e^(-(SR*GGAMMA-R/(2.*SR))^2) C
C		+e^{GGAMMA*R}*[ GGAMMA*e^(SR^2*GGAMMA^2)*          C
C			ERFC(SR*GGAMMA+R/(2.*SR))-1/(SR^2*PI)^0.5*     C
C			e^(SR^2*GGAMMA^2)*e^(-(SR*GGAMMA+R/(2.*SR))^2)]C
C	$dU_{cou}/dR$=0.5*e^2/R^2*( 1/R*[ ERFC(-R/(2.*DR))-	   C
C		     ERFC(R/(2.*DR))]+[-2/(SR^2*PI)^0.5*           C
C			e^(-(R/(2.*SR))^2) ] )                         C
CC-----------------------------------------------------------C

	   DERI_ENR=t23

	return
	end
CCCC*****************************************************CCC
C	THIS IS POTENTIAL ENERGY FUNCTION FOR THE $COULOMB$  C
C	AND $YUKAWA$ INTERACTION.							 C
CCCC*******************************************************C
C	 WITH THE YUKAWA TERM  : V_{y}*EXP^{-GGAMMA*RIJ}/RIJ C
C		  THE COULOMB TERM : e^2/RIJ					 C
C	FOR THE YUKAWA TERM:     GV = $V_{y}$;  CMV=$GGAMMA$ C
C			COULOMB TERM:	 GV = e^2;      CMV=0		 C
CCC--------------------------------------------------------C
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


C	$ID: WIDTH.FOR, 2004/09/21  $ BY ONLY
C+++++++++++++++++++++++++++++++++++++++++++++++++++++C
C													C
C     THIS SUBROUTINE WIDTH IS FOR THE WAVE LENGTH	C 
C		DEPENDENCE ON THE SIZE OF NUCLEI			C
C													C
C+++++++++++++++++++++++++++++++++++++++++++++++++++++C

	SUBROUTINE WIDTH
	IMPLICIT NONE
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMSTAND.FOR'
	INTEGER I

	NP=NPR+NTA
	DO 1 I=1,NP
		IF(I.LE.NPR) THEN
		IF(WDFLAG.EQ.0) SL(I)=0.5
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
CCC**************************************************CC
C	THIS SUBROUTINE GIVE THE TABLE OF THE           C
C	$ERFC(-PIDAR-DXAR)-ERFC(PIDAR-DXAR)$'S VALUE    C
C								---ZHANG YINGXUN    C 
CCC**************************************************CC

	SUBROUTINE PHASEOC
	IMPLICIT NONE
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMPHASE.FOR'

	REAL*8 SSR,SSP,AAR,AAP,PIDAR
	REAL*8 ERFC,DXAR,DPAP
	INTEGER I



	PIDAR=DSQRT(PI/2.0)	

	ERFR(0)=0.D0
	DO I=1,9999
		DXAR=0.002*I-10.D0
		ERFR(I)=ERFC(-PIDAR-DXAR)-ERFC(PIDAR-DXAR)
	ENDDO
	ERFR(10000)=0.D0

	END
