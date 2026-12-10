CCC***********************************************CCC
C	DEAL THE $RHO*TAU$ TERM IN THE SKYRME INTERA- C
C	CTION WITH THE THOMAS-FERMI APPROXIMATION	  C
CCC*************************************************C

      SUBROUTINE TF(NPN,EFMASS)   
	IMPLICIT NONE
	
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I,IMIN,IMAX
	CHARACTER*(*) NPN
	REAL*8 EFMASS


	IF(NPN.EQ.'PRO')THEN
      IMIN=1
      IMAX=NPR
      END IF
      IF(NPN.EQ.'TAR')THEN
      IMIN=NPR+1
      IMAX=NP
      END IF
      IF(NPN.EQ.'TOT')THEN
      IMIN=1
      IMAX=NP
      END IF 


      EFMASS=0. 
	DO 5  I = IMIN, IMAX
	EFMASS=EFMASS+GTAU*RHO(I)**ETA	 
5     CONTINUE      
      RETURN
	END 


      SUBROUTINE DTF   !Thomas-Fermi approximation tau=rho(i)**5./3
	implicit none

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	integer I1,I2
	real*8 EfmassX,EfmassY,EfmassZ,EMASS
	REAL*8 AL,SAL,DR2,T2,WX,WY,WZ
	DIMENSION T2(500)

       
      EfmassX=0.0d0
      EfmassY=0.0d0
      EfmassZ=0.0d0

	Emass=ETA-1.D0

	DO 2 I1=1,NP
		 DO 22 I2=I1+1,NP
		  al=2*(sl(i1)+sl(i2))
		  sal=(Pi*al)**1.5*rhp0
		  DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	       +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
		  T2(I2)=dEXP(-DR2/AL)/sal
		  WX=(X(I1)-X(I2))*T2(I2)/al
		  WY=(Y(I1)-Y(I2))*T2(I2)/al
		  WZ=(Z(I1)-Z(I2))*T2(I2)/al

		  IF(RHO(I1).GE.0.05.AND.RHO(I2).GE.0.05) THEN	
		  EFMASSX=WX*(RHO(I1)**EMASS+RHO(I2)**EMASS)
		  EFMASSY=WY*(RHO(I1)**EMASS+RHO(I2)**EMASS)
		  EFMASSZ=WZ*(RHO(I1)**EMASS+RHO(I2)**EMASS)
		  ELSE
		  EFMASSX=0.D0
		  EFMASSY=0.D0
		  EFMASSZ=0.D0
		  ENDIF

		  FTFX(I1)=FTFX(I1)+EfmassX
		  FTFX(I2)=FTFX(I2)-EfmassX
		  FTFY(I1)=FTFY(I1)+EfmassY
		  FTFY(I2)=FTFY(I2)-EfmassY
		  FTFZ(I1)=FTFZ(I1)+EfmassZ
		  FTFZ(I2)=FTFZ(I2)-EfmassZ

22		 CONTINUE
2       CONTINUE        
	return
	end 