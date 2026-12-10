CCC********************************************CC	
C	 CALCULATE THE TOTAL ENERGY; WITH THE TE- C
C     RMS: ALPHA, BETA,SURFACE,SURFACE_ASY,SYM- C
C	METRY_VOLUME( WITH LINEAR DENSITY DEPEND- C
C	ENCE) AND COULOMB    ,2004.9.21  TIAN     C
CCC********************************************CC	
      SUBROUTINE POTEGY(AVPOT,AVEKI,NPN)

	IMPLICIT NONE
      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMINT.FOR'

	INTEGER I,J,IMIN,IMAX,NNUC
	CHARACTER*(*) NPN
	REAL*8 AVPOT,EKI,AVEKI
	REAL*8 EALPHA,EBETA,ESURF,ESURF_ASY,EFMASS,ESYM,
     +	ECOU,ECOUEX
	REAL*8 ESYMENL,ESYMESKR,EMD
	REAL*8 AL,SAL,DR2,EX,GG
	open(2,file='output000.dat')

	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      NNUC=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      NNUC=NTA
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      NNUC=NP      
      END IF 

	DO I=IMIN,IMAX
	RHO(I)=0.D0
	RHOP(I)=0.D0
	RHON(I)=0.D0
	RHONP(I)=0.D0
	RHON_P(I)=0.D0
	GRA(I)=0.D0
	ENDDO
	    

      DO 2  I = IMIN, IMAX
		DO 3  J = I+1,IMAX
       
		AL=2*(SL(I)+SL(J))
		SAL=(PI*AL)**1.5*RHP0

		DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))+
     *      (Z(I)-Z(J))*(Z(I)-Z(J))
          EX = DEXP(-DR2/AL)/SAL
          RHO(I) = RHO(I) + EX
          RHO(J) = RHO(J) + EX
          GG=EX*(6./AL-4.*DR2/(AL**2) )
          GRA(I)=GRA(I)+GG
          GRA(J)=GRA(J)+GG

         
		IF(ISO(I).EQ.ISO(J).AND.ISO(I).EQ.1)THEN
	    RHOP(I)=RHOP(I)+EX
          RHOP(J)=RHOP(J)+EX
		ENDIF

		IF(ISO(I).EQ.ISO(J).AND.ISO(I).EQ.-1)THEN
	    RHON(I)=RHON(I)+EX
          RHON(J)=RHON(J)+EX
		ENDIF
	 
	    RHONP(I)=RHONP(I)+ISO(I)*ISO(J)*EX
          RHONP(J)=RHONP(J)+ISO(J)*ISO(I)*EX

	    RHON_P(I)=RHON_P(I)-ISO(J)*EX
          RHON_P(J)=RHON_P(J)-ISO(I)*EX

                         	 
3		CONTINUE
2	CONTINUE

c	-------------------------------
c	bug fixed by Only 2013.1.4
c	add 4 line to calculate \delta which absented in original code by Yingxun Zhang
	DO I=IMIN,IMAX
	if(rho(i).eq.0.) cycle
	RHON_P(I)=RHON_P(I)/RHO(I)
	ENDDO
c	----------------------- by Only
	AVPOT=0.0D0
	EKI=0.0D0

		
	CALL ALPHA1(NPN,EALPHA)
	CALL BETA1(NPN,EBETA)
	CALL SURF(NPN,ESURF)
	CALL SURF_ASY(NPN,ESURF_ASY)
	esym=0.
	esymenl=0.
	esymeskr=0.

	IF(EOS.EQ.1.AND.GAMMAES.EQ.0) GOTO 9	! without symmetry energy
	IF(EOS.EQ.0.OR.EOS.EQ.-1) THEN	! linear symmetry nenergy
		CALL SYMV(NPN,ESYM)
	ELSEIF(EOS.EQ.1) THEN		! nonlinear symmetery energy
		CALL SYMENL(NPN,ESYMENL)
	ELSEIF(EOS.EQ.2) THEN		! Skyrme type symmetery energy
		CALL SYMESKR(NPN,ESYMESKR)
	ENDIF

9	CALL TF(NPN,EFMASS)
	IF(MDIFLAG.EQ.1) THEN
		CALL EMD1(NPN,EMD)
	ELSE
		EMD=0.0
	ENDIF
	CALL COULOMB(NPN,ECOU)
C	CALL COULEX(NPN,ECOUEX)	
	
      DO 8  I = IMIN, IMAX
c	EKI=EKI+(PX(I)*PX(I)+PY(I)*PY(I)+PZ(I)*PZ(I))/2./EM(I)
c	print*, eki
	EKI=EKI+sqrt(PX(I)*PX(I)+PY(I)*PY(I)+PZ(I)*PZ(I)
     +		+em(i)*em(i))-EM(I)
c	print*, eki
c	pause
8     CONTINUE  

	AVPOT =EALPHA+EBETA+ESURF+ESURF_ASY+
     +	ECOU+EFMASS+ESYM+ESYMESKR+esymenl+EMD  !+ECOUEX
      AVPOT =	AVPOT/FLOAT(NNUC)
	AVEKI =	EKI/FLOAT(NNUC)
c	print*, ealpha,ebeta,esurf
c	print*, esurf_asy,esym,ecou !esym
C	print*, esym*1000/FLOAT(NNUC)
c	print*
c	print*, ESYM,esymenl, ESYMESKR
c	pause
      RETURN
      END
CCC********************************************CC	
C     FOR THE ALPHA TERM IN THE ENERGY          C	
CCC********************************************CC	
	SUBROUTINE ALPHA1(NPN,EALPHA)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'


	INTEGER I,IMIN,IMAX
	CHARACTER*(*) NPN
	REAL*8 EALPHA,ALPHA0

	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      END IF 
	 
      ALPHA0 =0.5D0* ALPHA
      EALPHA=0.0D0
	DO 1  I = IMIN, IMAX
        EALPHA=EALPHA+ALPHA0*RHO(I)
1     CONTINUE      
      RETURN
	END 
CCC********************************************CCC
C     FOR THE BETA TERM IN THE ENERGY            C
CCC**********************************************C
      SUBROUTINE BETA1(NPN,EBETA)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I,IMIN,IMAX
	REAL*8 EBETA,BETA0
	CHARACTER*(*) NPN

	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      END IF 

      BETA0 =  BETA/(GAMMA+1.)
      EBETA=0.0D0
	DO 2  I = IMIN, IMAX
	EBETA=EBETA+BETA0*RHO(I)**GAMMA
2     CONTINUE      
      RETURN
	END 
CCC**********************************************CCC
C	 FOR THE SURFACE TERM IN THE ENERGY          C
CCC***********************************************CC
	SUBROUTINE SURF(NPN,ESURF)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I,IMIN,IMAX
	REAL*8 ESURF
	CHARACTER*(*) NPN

	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      END IF 
	

      ESURF=0.0D0 
	DO 3  I = IMIN, IMAX
	ESURF=ESURF+0.5*GSUR*GRA(I)
3     CONTINUE      
      RETURN
	END 
CCC**********************************************CCC
C	 FOR THE SURFACE ASY TERM IN THE ENERGY      C
CCC***********************************************CC
	SUBROUTINE SURF_ASY(NPN,ESURF_ASY)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I,J,IMIN,IMAX
	REAL*8 ESURF_ASY,DR2,EX,GG
	REAL*8 AL,SAL
	CHARACTER*(*) NPN

	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      END IF 
	
      ESURF_ASY=0.0D0 
	DO 3  I = IMIN, IMAX
		DO 4 J=I+1,IMAX
		AL=2.*(SL(I)+SL(J))
		SAL=(PI*AL)**1.5D0*RHP0
		DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +		+(Z(I)-Z(J))*(Z(I)-Z(J))
		EX=DEXP(-DR2/AL)/SAL
		GG=(6.D0/AL-4.*DR2/(AL**2) )
		ESURF_ASY=ESURF_ASY+0.5*GSURASY*ISO(I)*ISO(J)*EX*GG
   4		CONTINUE
3     CONTINUE      
      RETURN
	END 

CCC********************************************C
C     FOR THE VOLUME SYMMETERY ENERGY TERM   **C
C	 WITH THE LINEAR DENSITY DEPENDENT     **C
CCC********************************************C
      SUBROUTINE SYMV(NPN,ESYM)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I,J,IMIN,IMAX
	REAL*8 ESYM,SYMT,FSYM
	CHARACTER*(*) NPN

	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      END IF 

      SYMT=CS*0.5
      ESYM=0.0D0 

      DO 21  I = IMIN, IMAX
			ESYM=ESYM+SYMT*RHONP(I)
21	CONTINUE

      RETURN
	END 
CCC***********************************************CCC
	
	SUBROUTINE COULOMB(NPN,ECOU)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'ETABLE.FOR'

	INTEGER I,J,IMIN,IMAX,IDR
	REAL*8 ECOU,DR2,COU
	DIMENSION COU(500)
	CHARACTER*(*) NPN

	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      END IF 
	
	DO 11  I = IMIN, IMAX
       COU(I)=0.
11     CONTINUE
      
	DO 22  I = IMIN, IMAX
        DO 33  J = I+1,IMAX

          DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))+
     *      (Z(I)-Z(J))*(Z(I)-Z(J))
                      
	    IDR=DNINT((DSQRT(DR2))*1000.)		      ! FOR COULOMB
	    IF(DSQRT(DR2).GE.60)IDR=60000
	    IF(DSQRT(DR2).LT.0.001)IDR=2

          IF(ISO(I).EQ.ISO(J).AND.ISO(I).EQ.1)THEN
          COU(I)=COU(I)+COULPOT(IDR)
          COU(J)=COU(J)+COULPOT(IDR)
          ELSE 
          COU(I)=COU(I)
          COU(J)=COU(J)
          ENDIF
  33   CONTINUE
22    CONTINUE
      
      ECOU=0.0D0 
	DO 6  I = IMIN, IMAX
	ECOU=ECOU+0.5*COU(I)
6     CONTINUE      
      RETURN
	END 
CCC*****************************************************CCC
C
CCC*****************************************************CCC
	SUBROUTINE COULEX(NPN,ECOUEX)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I,IMIN,IMAX
	REAL*8 ECOUEX,CEX
	CHARACTER*(*) NPN
      
	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      ELSEIF (NPN.EQ.'TAR') THEN
      IMIN=NPR+1
      IMAX=NP
      ELSEIF(NPN.EQ.'TOT') THEN
      IMIN=1
      IMAX=NP
      END IF 
		
      CEX=-3/4.*0.00144*(3./PI)**0.333
      ECOUEX=0.0D0 
	DO 7  I = IMIN, IMAX
	ECOUEX=ECOUEX+CEX*(RHP0*RHOP(I))**0.3333
7     CONTINUE      
      RETURN
	END         
