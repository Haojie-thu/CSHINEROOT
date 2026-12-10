	SUBROUTINE INITXP(MIST)

	IMPLICIT NONE
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I

	REAL*8 PFMAX,PFC
      COMMON/COOL1/PFMAX,PFC
	REAL*8 PFC0,AVPOT,AVEKI,EB,EBMIN,EBMAX
	REAL*8 XTMP,RAN2


	INTEGER MIST,MISTD

	OPEN(10,FILE='PROG.DAT')
	OPEN(20,FILE='TARG.DAT')


CCCC**************************************************CCC
C	THIS SAMPLE PART IS FOR THE PROJECTILE.           C
CCC***************************************************CCC
	IF(NPR.EQ.0) GOTO 15
c	----------------------------------------------------
c	add by Only 2013.1.21 to cancle sample process when A=1
		IF(NPR.EQ.1) then
		X(1)=0.
		Y(1)=0.
		Z(1)=0.
		pX(1)=0.
		pY(1)=0.
		pZ(1)=0.
			IF(NZPR.EQ.1) THEN
				ISO(1)=1
			ELSE
				ISO(1)=-1
			ENDIF
		GOTO 25
		endif
c	----------------------------------------------------
c	
	  IDUM0=-I_SEED
	  XTMP=RAN2(IDUM0)

C	PRINT*," PROJ XTMP IS :",XTMP

	  PFC=SQRT(-2*LOG(0.5)*HB**2/4/SL(NPR))      
	  PFC0=PFC

	  MIST=0
1011	  MIST=MIST+1
	  IF (MIST.GT.50000) RETURN   ! BY ONLY 2005.1.24
	  CALL INIT_RP(PROJ,MISTD)
	  IF (MISTD.GT.50000) GOTO 1011
	  if(npr.eq.2) goto 25
	  CALL POTEGY(AVPOT,AVEKI,PROJ)
	  EB=AVPOT+AVEKI
C	PRINT*," PR0J:", AVPOT,AVEKI,EB

	  EBMIN=-PROGEB-0.0002
	  EBMAX=-PROGEB+0.0002
C	PRINT*, PROGEB
C	PAUSE

	  IF(EB.LT.EBMIN)THEN
		  PFC=PFC-0.002
		  GOTO 1011
	  ENDIF

	  IF(EB.GT.EBMAX)THEN
		  PFC=PFC+0.002
		  GOTO 1011
	  ENDIF
CCC-----------------------
22	CONTINUE
25	CONTINUE
c	if(pol.eq.'xyz')	CALL ROTATE(PROJ)
c		CALL ROTATE(PROJ)
  	DO I=1,NPR
		IF(I.LE.NZPR) EM(I)=0.93827D0    
		IF(I.GT.NZPR) EM(I)=0.93957D0    
		ID(I)=1        
		IPC(I)=0
		IL(I)=0		! added by Only 2013.1.26
		IUSED(I)=0		! added by Only 2013.4.26 for LCP emission 
		WRITE(10,2002,ERR=22)X(I),Y(I),Z(I),PX(I),PY(I),PZ(I),
     +		EM(I),ISO(I),ID(I)
	ENDDO
C	WRITE(*,'(A5,X,3F12.6)') PROJ,AVPOT,AVEKI,AVPOT+AVEKI


CCCC**************************************************CCC
C	THIS SAMPLE PART IS FOR THE TARGET.               C
CCC***************************************************CCC

15	  IF(NTA.EQ.0) GOTO 30
c	----------------------------------------------------
c	add by Only 2013.1.21 to cancle sample process when A=1
		IF(NTA.EQ.1) then
		X(NPR+1)=0.
		Y(NPR+1)=0.
		Z(NPR+1)=0.
		pX(NPR+1)=0.
		pY(NPR+1)=0.
		pZ(NPR+1)=0.
		IF(NZTA.EQ.1) THEN
			ISO(NPR+1)=1
		ELSE
			ISO(NPR+1)=-1
		ENDIF
		GOTO 35
		endif
c	----------------------------------------------------
	  PFC=SQRT(-2*LOG(0.5)*HB**2/4/SL(NPR+1))          
	  PFC0=PFC

	  IDUM0=-I_SEED
	  XTMP=RAN2(IDUM0)


	  MIST=0
2011	  MIST=MIST+1
	  IF (MIST.GT.50000) RETURN   ! BY ONLY 2005.1.24
	  CALL INIT_RP(TARG,MISTD)
	  IF (MISTD.GT.50000) GOTO 2011
		  if(nta.eq.2) goto 35
	  CALL POTEGY(AVPOT,AVEKI,TARG)
	  
	  EB=AVPOT+AVEKI
C	PRINT*," TARG:", AVPOT,AVEKI,EB

	  EBMIN=-TARGEB-0.0002
	  EBMAX=-TARGEB+0.0002
	  IF(EB.LT.EBMIN)THEN
		  PFC=PFC-0.002
		  GOTO 2011
	  ENDIF
	  IF(EB.GT.EBMAX)THEN
		  PFC=PFC+0.002
	      GOTO 2011
	  ENDIF

33	CONTINUE
35	CONTINUE
c	if(pol.eq.'xyz')	CALL ROTATE(TARG)
c		CALL ROTATE(TARG)
  	DO I=NPR+1,NP
		IF(I.LE.NZTA+NPR) EM(I)=0.93827D0    
		IF(I.GT.NZTA+NPR) EM(I)=0.93957D0    
		ID(I)=5001  
		IPC(I)=0  
		IL(I)=0		! added by Only 2013.1.26 
		IUSED(I)=0		! added by Only 2013.4.26 for LCP emission
		WRITE(20,2002,ERR=33)X(I),Y(I),Z(I),PX(I),PY(I),PZ(I),
     +		EM(I),ISO(I),ID(I)
	ENDDO
C	WRITE(*,'(A5,X,3F12.6)') TARG,AVPOT,AVEKI,AVPOT+AVEKI

30    CONTINUE

2002	FORMAT(1X,7D25.16,I3,I5)
	CLOSE(10)
	CLOSE(20)


	END
CCC******************************************************CCC
C	THIS SUBROUTINE IS THE KERNAL OF THE IINITIAL $R$    C
C	AND $P$ IN THE PHASE SPACE.                          C
CCC********************************************************C
	SUBROUTINE INIT_RP(FLAG,MISTD)

	IMPLICIT NONE

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'

	CHARACTER*(*) FLAG
	INTEGER I,J,IMIN,IMAX,IZ,MASS
	INTEGER ZNUCL,ANUCL
	REAL*8 BETA2

	REAL*8 XFSPH,XFELL,CTHET_ELL
	REAL*8 D,DR2,DP2,DMIN,DMINP,PHI,CTH,STH
	REAL*8 AUX,PR,PHMAX,R,RAN2,RANF
	REAL*8 PFL,DENSTY,DENSITNP
	INTEGER IMIST,MISTP,MISTN,MISTD

	COMMON/SAMR/XFSPH,XFELL,CTHET_ELL

	REAL*8 PFMAX,PFC
      COMMON/COOL1/PFMAX,PFC

	REAL*8 TMP
	REAL*8 ranpr,ranpr0,sampletag
      COMMON/randpr/ranpr,ranpr0,sampletag
 
      IF(FLAG.EQ.'PRO')THEN
		IMIN=1
		IMAX=NPR
		IZ=NZPR
	    MASS=NPR
		BETA2=QDEFPR
		ZNUCL=NZPR
		ANUCL=NPR
	ENDIF
      IF(FLAG.EQ.'TAR')THEN
		IMIN=NPR+1
		IMAX=NP
		IZ=NPR+NZTA
	    MASS=NTA
		BETA2=QDEFTR
		ZNUCL=NZTA
		ANUCL=NTA
      ENDIF

C	IF(IMAX.EQ.12) THEN    ! MODIFY BY ONLY 2005.1.31
C	  DMIN=1.2
C	  DMINP=1.2
C	ELSE IF(IMAX.EQ.40) THEN
C	  DMIN=1.1
C	  DMINP=1.1
C	END IF

	  DMIN=1.5
	  DMINP=1.8
	  IF(MASS.GT.30) PHMAX=0.28**2	
	  IF(MASS.LE.30) PHMAX=0.255**2
	TMP=0. !RAN2(IDUM0)*0.25
c	print*, pol
c	pause
	!!  FOR PROTON
      DO 111 I=IMIN,IZ
		EM(I)=0.93827D0   ! (GEV) GIVE THE MASS OF THE PROTON
	    MISTP=0
19		MISTP=MISTP+1
C		PRINT*,'I:',I,'MISTP:',MISTP
		IF (MISTP.GT.50000) RETURN   ! BY ONLY   ! TO AVOID INFINITE LOOP
   		IF(BETA2.EQ.0) THEN
				CALL SAMPLE_SPH(FLAG,1)
				R=XFSPH
			if(mass.ne.2) then
				CTH=1.-2.*RAN2(IDUM0)
				STH=DSQRT(1.-CTH*CTH)
				PHI=2*PI*RAN2(IDUM0)
				Z(I)=R*CTH
				X(I)=R*STH*DCOS(PHI)
				Y(I)=R*STH*DSIN(PHI)
			else
				if(pol.eq.'xyz') then
				CTH=1.-2.*RAN2(IDUM0)
				STH=DSQRT(1.-CTH*CTH)
				PHI=2*PI*RAN2(IDUM0)
				Z(I)=R*CTH
				X(I)=R*STH*DCOS(PHI)
				Y(I)=R*STH*DSIN(PHI)
				elseif(pol.eq.'xpn') then
				Z(I)=0.
				X(I)=R
				Y(I)=0.
				elseif(pol.eq.'ypn') then
				Z(I)=0.
				X(I)=0.
				Y(I)=R	
				elseif(pol.eq.'zpn') then
				Z(I)=R+tmp
				X(I)=0.
				Y(I)=0.	
				elseif(pol.eq.'xnp') then
				Z(I)=0.
				X(I)=-R
				Y(I)=0.
				elseif(pol.eq.'ynp') then
				Z(I)=0.
				X(I)=0.
				Y(I)=-R	
				elseif(pol.eq.'znp') then
				Z(I)=-R
				X(I)=0.
				Y(I)=0.	
				endif	
			endif
															
		ELSEIF(BETA2.NE.0) THEN
				CALL SAMPLE_ELL(FLAG,1)
				R=XFELL
				CTH=CTHET_ELL
				STH=DSQRT(1.-CTH*CTH)
				PHI=2*PI*RAN2(IDUM0)
				Z(I)=R*CTH
				X(I)=R*STH*DCOS(PHI)
				Y(I)=R*STH*DSIN(PHI)
		ENDIF

       
		ISO(I)=1     
		IF(FLAG.EQ.'PRO') ID(I)=1
		IF(FLAG.EQ.'TAR') ID(I)=5001

		DO 18 J=IMIN,I-1
		D=DSQRT((X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +		+(Z(I)-Z(J))*(Z(I)-Z(J)))

		IF(D.LT.DMINP) GOTO 19
   18		CONTINUE
111   CONTINUE



!!		 FOR NEUTRON

      DO 1111 I=IZ+1,IMAX
		EM(I)=0.93957D0		! (GEV) THE MASS OF THE NEUTRON

	    MISTN=0
17		MISTN=MISTN+1
		IF (MISTN.GT.50000) RETURN   ! BY ONLY   ! TO AVOID INFINITE LOOP
		IF(BETA2.EQ.0) THEN
			CALL SAMPLE_SPH(FLAG,-1)
			R=XFSPH
			if(mass.ne.2) then
				CTH=1.-2.*RAN2(IDUM0)
				STH=DSQRT(1.-CTH*CTH)
				PHI=2*PI*RAN2(IDUM0)
				Z(I)=R*CTH
				X(I)=R*STH*DCOS(PHI)
				Y(I)=R*STH*DSIN(PHI)
			else
				if(pol.eq.'xyz') then
				CTH=1.-2.*RAN2(IDUM0)
				STH=DSQRT(1.-CTH*CTH)
				PHI=2*PI*RAN2(IDUM0)
				Z(I)=R*CTH
				X(I)=R*STH*DCOS(PHI)
				Y(I)=R*STH*DSIN(PHI)
				elseif(pol.eq.'xpn') then
				Z(I)=0.
				X(I)=-R
				Y(I)=0.
				elseif(pol.eq.'ypn') then
				Z(I)=0.
				X(I)=0.
				Y(I)=-R	
				elseif(pol.eq.'zpn') then
				Z(I)=-R-tmp
				X(I)=0.
				Y(I)=0.	
				elseif(pol.eq.'xnp') then
				Z(I)=0.
				X(I)=R
				Y(I)=0.
				elseif(pol.eq.'ynp') then
				Z(I)=0.
				X(I)=0.
				Y(I)=R	
				elseif(pol.eq.'znp') then
				Z(I)=R
				X(I)=0.
				Y(I)=0.	
				endif
			endif
		ELSEIF(BETA2.NE.0) THEN
			CALL SAMPLE_ELL(FLAG,-1)
			R=XFELL

			CTH=CTHET_ELL
			STH=DSQRT(1.-CTH*CTH)
			PHI=2*PI*RAN2(IDUM0)
			Z(I)=R*CTH
			X(I)=R*STH*DCOS(PHI)
			Y(I)=R*STH*DSIN(PHI)
		ENDIF

	    ISO(I)=-1		
		IF(FLAG.EQ.'PRO') ID(I)=1
		IF(FLAG.EQ.'TAR') ID(I)=5001

          DO 16 J=IMIN,I-1	   
	        D=SQRT((X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +			+(Z(I)-Z(J))*(Z(I)-Z(J)))
	        IF(D.LT.DMIN)GOTO 17
   16    CONTINUE
1111  CONTINUE


	MISTD=MAX(MISTP,MISTN)
	tmp=RAN2(IDUM0)
CCCC======================================
C       FOR THE MOMENTUM OF PARTICLES
CCCC======================================
	  IMIST=0
	  PFMAX=0
!!       FOR PROTON
      DO 36 I=IMIN,IZ
		DENSTY=DENSITNP(FLAG,I)     
		IF(DENSTY.GT.DBLE(ZNUCL)/DBLE(ANUCL)*RHP0) 
     +			DENSTY=DBLE(ZNUCL)/DBLE(ANUCL)*RHP0
		
		AUX=(3.*DENSTY)/(8.*PI)     
		IF(AUX.LT.0) AUX=0.D0
		PFL=HC*AUX**0.3333
		IF(PFL.GT.PFMAX) PFMAX=PFL

362		PR=(PFL-PFC)*RAN2(IDUM0)**0.3333D0
		IF(PR.LT.0) PR=0.D0


			if(mass.ne.2) then
		CTH=1.D0-2.D0*RAN2(IDUM0)
		STH=SQRT(1.-CTH*CTH)
		PHI=2*PI*RAN2(IDUM0)


		PZ(I)=PR*CTH
		PX(I)=PR*STH*COS(PHI)
		PY(I)=PR*STH*SIN(PHI)
		else
c		PZ(I)=0.
c		PX(I)=0.
c		PY(I)=0. 
c		goto 36
c	print*, 'tmpp',ranpr,ranpr0

				if(pol.eq.'xyz') then
		CTH=1.D0-2.D0*RAN2(IDUM0)
		STH=SQRT(1.-CTH*CTH)
		PHI=2*PI*RAN2(IDUM0)


		PZ(I)=PR*CTH
		PX(I)=PR*STH*COS(PHI)
		PY(I)=PR*STH*SIN(PHI)
		
		else

	if(sampletag.eq.0.0) then
	pr=0.1*ranpr
c	print*, '0',ranpr,ranpr0
	elseif(sampletag.eq.1.0) then
	pr=0.1*ranpr0
c	print*, '1',ranpr,ranpr0
	endif
				if(pol.eq.'xpn') then
				pZ(I)=0.
				pX(I)=pR
				pY(I)=0.
				elseif(pol.eq.'ypn') then
				pZ(I)=0.
				pX(I)=0.
				pY(I)=pR	
				elseif(pol.eq.'zpn') then
				pZ(I)=pR
				pX(I)=0.
				pY(I)=0.	
				elseif(pol.eq.'xnp') then
				pZ(I)=0.
				pX(I)=-pR
				pY(I)=0.
				elseif(pol.eq.'ynp') then
				pZ(I)=0.
				pX(I)=0.
				pY(I)=-pR	
				elseif(pol.eq.'znp') then
				pZ(I)=-pR
				pX(I)=0.
				pY(I)=0.	
				endif
			endif
	endif
		DO 367 J=IMIN,I-1
		  DP2=(PX(I)-PX(J))*(PX(I)-PX(J))+(PY(I)-PY(J))*(PY(I)-PY(J))
     +			+(PZ(I)-PZ(J))*(PZ(I)-PZ(J))
		  DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +			+(Z(I)-Z(J))*(Z(I)-Z(J))

			IF(DP2*DR2.LT.PHMAX)IMIST=IMIST+1

			IF(IMIST.GT.700000)THEN
				RETURN	
			ENDIF
    	  IF(DP2*DR2.LT.PHMAX)GOTO 362
367     CONTINUE
36    CONTINUE


!!      FOR NEUTRON
      IMIST=0

      DO 37 I=IZ+1,IMAX
	 	DENSTY=DENSITNP(FLAG,I)
		IF(DENSTY.GT.FLOAT(ANUCL-ZNUCL)/FLOAT(ANUCL)*RHP0)
     +			DENSTY=FLOAT(ANUCL-ZNUCL)/FLOAT(ANUCL)*RHP0

		AUX=(3.*DENSTY)/(8.*PI)
		IF(AUX.LT.0)AUX=0.
		PFL=HC*AUX**0.3333D0
		IF(PFL.GT.PFMAX)  PFMAX=PFL

3622		PR=(PFL-PFC)*RAN2(IDUM0)**0.3333D0
	    IF(PR.LT.0)PR=0.
		

			if(mass.ne.2) then
		CTH=1.D0-2.D0*RAN2(IDUM0)
		STH=SQRT(1.-CTH*CTH)
		PHI=2*PI*RAN2(IDUM0)


		PZ(I)=PR*CTH
		PX(I)=PR*STH*COS(PHI)
		PY(I)=PR*STH*SIN(PHI)
		else
c		PZ(I)=0.
c		PX(I)=0.
c		PY(I)=0. 
c		goto 37
c	print*, 'tmpn',tmp


				if(pol.eq.'xyz') then
		CTH=1.D0-2.D0*RAN2(IDUM0)
		STH=SQRT(1.-CTH*CTH)
		PHI=2*PI*RAN2(IDUM0)


		PZ(I)=PR*CTH
		PX(I)=PR*STH*COS(PHI)
		PY(I)=PR*STH*SIN(PHI)
		else
	if(sampletag.eq.0.0) then
	pr=0.1*ranpr
	elseif(sampletag.eq.1.0) then
	pr=0.1*ranpr0
	endif

				if(pol.eq.'xpn') then
				pZ(I)=0.
				pX(I)=-pR
				pY(I)=0.
				elseif(pol.eq.'ypn') then
				pZ(I)=0.
				pX(I)=0.
				pY(I)=-pR	
				elseif(pol.eq.'zpn') then
				pZ(I)=-pR
				pX(I)=0.
				pY(I)=0.	
				elseif(pol.eq.'xnp') then
				pZ(I)=0.
				pX(I)=pR
				pY(I)=0.
				elseif(pol.eq.'ynp') then
				pZ(I)=0.
				pX(I)=0.
				pY(I)=pR	
				elseif(pol.eq.'znp') then
				pZ(I)=pR
				pX(I)=0.
				pY(I)=0.	
				endif
			endif
	endif
		DO 368 J=IZ+1,I-1
	       DP2=(PX(I)-PX(J))*(PX(I)-PX(J))+(PY(I)-PY(J))*(PY(I)-PY(J))
     +		   +(PZ(I)-PZ(J))*(PZ(I)-PZ(J))
			DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +			+(Z(I)-Z(J))*(Z(I)-Z(J))

	        IF(DP2*DR2.LT.PHMAX) IMIST=IMIST+1
			IF(IMIST.GT.700000)THEN
			   RETURN
		ENDIF
          IF(DP2*DR2.LT.PHMAX)GOTO 3622

368     CONTINUE
37    CONTINUE


      RETURN
        END
CCC**********************************************CCC
C	SAMPLE THE $R$ FROM THE SPHERICAL DENSITY    C
C	DISTRIBUION.                                 C
C			---YINGXUN ZHANG, CIAE,DNP.04.9      C
CCC***********************************************CC
	SUBROUTINE SAMPLE_SPH(PTOPTION,ISOPT)

	IMPLICIT NONE
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'

	REAL*8 XFSPH,XFELL,CTHET_ELL
	COMMON/SAMR/XFSPH,XFELL,CTHET_ELL

	REAL*8 R0,RRP,RRN,RAN2,RANF

	CHARACTER*(*) PTOPTION
	INTEGER ISOPT,MASS,NN,NZ
	REAL*8 DRNP,NPF

	IF(PTOPTION.EQ.'PRO') THEN
		MASS=NPR
		NN=NPR-NZPR
		NZ=NZPR
	ENDIF
	IF(PTOPTION.EQ.'TAR') THEN
		MASS=NTA
		NN=NTA-NZTA
		NZ=NZTA
	ENDIF
c	print*, mass, r0
      IF(MASS.GE.30)THEN
	  R0=1.180*FLOAT(MASS)**0.333-0.60
	ELSE IF(MASS.LT.30 .and. mass.gt.2)THEN
        R0=1.142*FLOAT(MASS)**0.333-0.60
	ELSE IF(MASS.EQ.2)THEN
        R0=1.57
      ENDIF

c	print*, mass, r0
	DRNP=-0.07+1.005*(NN-NZ)/MASS
	NPF=((-30.0+59.0*FLOAT(MASS)**0.33333)*(FLOAT(NN)/NZ)**0.3333333)
     &	/(-30.0+50.0*DRNP+59.0*FLOAT(MASS)**0.33333)
		if(mass.eq.2) then
			xfsph=r0	!*RAN2(IDUM0)**0.33333
			goto 10
		endif

	if(ISOPT.eq.1) then
		rrp=r0
		XFSPH=rrp*RAN2(IDUM0)**0.33333
	elseIF(ISOPT.EQ.-1) THEN
		rrn=r0*(float(nn)/nz)**0.33333
		rrn=rrn/1.077
		XFSPH=rrn*RAN2(IDUM0)**0.3333
	endif
c	PRINT*, R0,xfsph
C	PRINT*, RRP,(FLOAT(NN)/NZ)**0.33333 !/1.077
c	PAUSE
10	continue
	RETURN
	END
CCC**********************************************CCC
C	SAMPLE THE $R$ FROM THE DEFORMED DENSITY DI- C
C	STRIBUION. ONLY FOR THE AXIAL SYMMETRY ELLI- C
C	SIP NUCLEI.                                  C
C			---YINGXUN ZHANG, CIAE,DNP.04.9      C
CCC***********************************************CC

	SUBROUTINE SAMPLE_ELL(PTOPTION,ISOPT)

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'

	REAL*8 XFSPH,XFELL,CTHET_ELL
	COMMON/SAMR/XFSPH,XFELL,CTHET_ELL

	REAL*8 R0,RRP,RRN

	CHARACTER*(*) PTOPTION
	INTEGER ISOPT,MASS

	IF(PTOPTION.EQ.'PRO') THEN
		MASS=NPR
		NN=NPR-NZPR
		NZ=NZPR
		BETA2=QDEFPR
	ENDIF
	IF(PTOPTION.EQ.'TAR') THEN
		MASS=NTA
		NN=NTA-NZTA
		NZ=NZTA
		BETA2=QDEFTR
	ENDIF

      IF(MASS.GE.30)THEN
	  R0=1.180*FLOAT(MASS)**0.333-0.60 !-0.5
	ELSE IF(MASS.LT.30)THEN
        R0=1.142*FLOAT(MASS)**0.333-0.60
      ENDIF


	IF(ISOPT.EQ.1) THEN
		CTHET_ELL=1.0D0-2.0D0*RAN2(IDUM0)
		RRP=R0*(1+BETA2*0.3155D0*(3.D0*CTHET_ELL**2-1))
		XFELL=RRP*RAN2(IDUM0)**0.33333
	ELSEIF(ISOPT.EQ.-1) THEN
	    CTHET_ELL=1.0D0-2.0D0*RAN2(IDUM0)
		RRN=R0*(FLOAT(NN)/NZ)**0.33333/1.077*  ! 56FE  !1.077*
     +		(1+BETA2*0.3155D0*(3.D0*CTHET_ELL**2-1))
		XFELL=RRN*RAN2(IDUM0)**0.3333
	ENDIF
C	PRINT*, 'RRP',RRP,'RRN',R0*(FLOAT(NN)/NZ)**0.33333/1.077*
C     +		(1+BETA2*0.3155D0*(3.D0*CTHET_ELL**2-1))
C	PAUSE
	RETURN
	END
CCC**************************************************CCC
C	REWRITED BY ZHANG,  CIAE,DNP, 04.9               C
CCC****************************************************C
      FUNCTION DENSITNP(PTOPTION,I)

	IMPLICIT NONE

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	CHARACTER*(*) PTOPTION
	INTEGER I,J,IMIN,IMAX
	REAL*8 DENS,DD,DR,DR2,WIDTH,DENSITNP

	IF(PTOPTION.EQ.'PRO')THEN
		IMIN=1
		IMAX=NPR
	ENDIF
	IF(PTOPTION.EQ.'TAR')THEN
		IMIN=NPR+1
		IMAX=NP
	ENDIF

  	DENS=0.
      DO 30 J=IMIN,IMAX
		IF(ISO(I).EQ.ISO(J))THEN
		WIDTH=2.*SL(J)
		DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +		+(Z(I)-Z(J))*(Z(I)-Z(J))
		DD=DEXP(-DR2/WIDTH)/(PI*WIDTH)**1.5
		DENS=DENS+DD
	ENDIF
   30 CONTINUE
      DENSITNP=DENS
      RETURN
	END
	
