	SUBROUTINE EMD1(NPN,EMD)

	IMPLICIT NONE
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
      include 'COMINT.FOR'

	INTEGER I,J,IMIN,IMAX
	CHARACTER*(*) NPN
	REAL*8 EALPHA,EMD0,EMD
	REAL*8 AL,SAL,EX,DR2,DP2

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

	EMD0=0.00157

	EMD=0
	DO I=IMIN,IMAX
		if(iused(i).NE.0) cycle		! added by Only 2013.6.1 for LCP emission 
		DO J=I+1,IMAX
		if(iused(j).NE.0) cycle		! added by Only 2013.6.1 for LCP emission 
		AL=2.*(SL(I)+SL(J))
		SAL=(PI*AL)**1.5D0*RHP0
		DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +		+(Z(I)-Z(J))*(Z(I)-Z(J))
		DP2=(PX(I)-PX(J))*(PX(I)-PX(J))+(PY(I)-PY(J))*(PY(I)-PY(J))
     +		+(PZ(I)-PZ(J))*(PZ(I)-PZ(J))

		EX=DEXP(-DR2/AL)/SAL
		EMD=EMD+EMD0*(LOG(1.0+500*DP2))**2*EX

		ENDDO
	ENDDO

	RETURN
	END


CCC*********************************************CCC
	SUBROUTINE DMD

	IMPLICIT NONE

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
      INCLUDE 'COMINT.FOR'

	integer I1,I2
	real*8 EMDX,EMDY,EMDZ
	REAL*8 AL,SAL,DR2,DP2,T2,EMD0
	DIMENSION T2(500)

	EMD0=0.00157*2.0

	DO I1=1,NP
	if(iused(i1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission 
		DO I2=I1+1,NP
	if(iused(i2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission 
		  al=2*(sl(i1)+sl(i2))
		  sal=(Pi*al)**1.5*rhp0
		  DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	       +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
		  DP2=(PX(I1)-PX(I2))*(PX(I1)-PX(I2))+
     +		  (PY(I1)-PY(I2))*(PY(I1)-PY(I2))
     +	       +(PZ(I1)-PZ(I2))*(PZ(I1)-PZ(I2))

		  T2(I2)=dEXP(-DR2/AL)/sal
	FMDX(I1)=FMDX(I1)+
     +	EMD0*(LOG(1.0+500*DP2))**2*T2(I2)*(X(I1)-X(I2))/AL
	FMDX(I2)=FMDX(I2)-
     +	EMD0*(LOG(1.0+500*DP2))**2*T2(I2)*(X(I1)-X(I2))/AL
	FMDY(I1)=FMDY(I1)+
     +	EMD0*(LOG(1.0+500*DP2))**2*T2(I2)*(Y(I1)-Y(I2))/AL
	FMDY(I2)=FMDY(I2)-
     +	EMD0*(LOG(1.0+500*DP2))**2*T2(I2)*(Y(I1)-Y(I2))/AL
	FMDZ(I1)=FMDZ(I1)+
     +	EMD0*(LOG(1.0+500*DP2))**2*T2(I2)*(Z(I1)-Z(I2))/AL
	FMDZ(I2)=FMDZ(I2)-
     +	EMD0*(LOG(1.0+500*DP2))**2*T2(I2)*(Z(I1)-Z(I2))/AL
		ENDDO
	ENDDO
	RETURN
	END

	

