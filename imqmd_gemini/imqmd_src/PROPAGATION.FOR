CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
! Calculate the Derivative for Potential    2004.9.21  tian     C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      SUBROUTINE UPDT0
     
      implicit none
      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
      INCLUDE 'COMINT.FOR'
C     include 'LCP.fOR'	
	INTEGER I,J
	REAL*8 FX,FY,FZ,E1,VELX,VELY,VELZ
	REAL*8 AL,SAL,DR2,DP2,EX
	REAL*8 ALPHA0,BETA0,GS0,GSAS0,CS0,GTAU0
	REAL*8 MD0,DVDPX(500),DVDPY(500),DVDPZ(500)
	DIMENSION FX(500),FY(500),FZ(500)
	DIMENSION VELX(500),VELY(500),VELZ(500)


	IDUM0=I_SEED	
	DO I=1,NP
	FAX(I)=0.D0
	FAY(I)=0.D0
	FAZ(I)=0.D0

	FBX(I)=0.D0
	FBY(I)=0.D0
	FBZ(I)=0.D0

	FSX(I)=0.D0
	FSY(I)=0.D0
	FSZ(I)=0.D0

	FCX(I)=0.D0
	FCY(I)=0.D0
	FCZ(I)=0.D0

	FSURX(I)=0.D0
	FSURY(I)=0.D0
	FSURZ(I)=0.D0

	FSASX(I)=0.D0
	FSASY(I)=0.D0
	FSASZ(I)=0.D0

	RHO(I)=0.D0
	RHON_P(I)=0.D0
	RHON(I)=0.D0
	RHOP(I)=0.D0

	FSQUX(I)=0.D0
	FSQUY(I)=0.D0
	FSQUZ(I)=0.D0

	FTFX(I)=0.D0
	FTFY(I)=0.D0
	FTFZ(I)=0.D0

	FX(I)=0.D0
	FY(I)=0.D0
	FZ(I)=0.D0

	FSYMX(I)=0.D0
	FSYMY(I)=0.D0
	FSYMZ(I)=0.D0

	FMDX(I)=0.D0
	FMDY(I)=0.D0
	FMDZ(I)=0.D0
      DVDPX(I)=0.
      DVDPY(I)=0.
      DVDPZ(I)=0.

	ENDDO


CCC*****************************************************CCC
C	FOR THE MOMENTUM DEPENDENCE TERM IN THE POSITION	C
CCC*****************************************************CCC
	IF(MDIFLAG.EQ.1) THEN
	MD0=4.0*0.00157*500
	DO I=1,NP
	if(iused(i).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
		DO J=I+1,NP
	if(iused(J).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	AL=2.*(SL(I)+SL(J))
	SAL=(AL*PI)**1.5*RHP0

        DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +  +(Z(I)-Z(J))*(Z(I)-Z(J))
        DP2=(PX(I)-PX(J))*(PX(I)-PX(J))+(PY(I)-PY(J))*(PY(I)-PY(J))
     +  +(PZ(I)-PZ(J))*(PZ(I)-PZ(J))
   
      EX=dEXP(-DR2/AL)/sal
	DVDPX(I)=DVDPX(I)+
     +	MD0*LOG(1+500.*DP2)/(1+500.*DP2)*EX*(PX(I)-PX(J))
	DVDPX(J)=DVDPX(J)-
     +	MD0*LOG(1+500.*DP2)/(1+500.*DP2)*EX*(PX(I)-PX(J))
	DVDPY(I)=DVDPY(I)+
     +	MD0*LOG(1+500.*DP2)/(1+500.*DP2)*EX*(PY(I)-PY(J))
	DVDPY(J)=DVDPY(J)-
     +	MD0*LOG(1+500.*DP2)/(1+500.*DP2)*EX*(PY(I)-PY(J))
	DVDPZ(I)=DVDPZ(I)+
     +	MD0*LOG(1+500.*DP2)/(1+500.*DP2)*EX*(PZ(I)-PZ(J))
	DVDPZ(J)=DVDPZ(J)-
     +	MD0*LOG(1+500.*DP2)/(1+500.*DP2)*EX*(PZ(I)-PZ(J))
		ENDDO
	ENDDO
	ENDIF

CCC*****************************************************CCC

      DO 1 I=1,NP
        E1=dSQRT(EM(I)*EM(I)+PX(I)*PX(I)+PY(I)*PY(I)+PZ(I)*PZ(I))

        VELX(I) = PX(I)/E1
        VELY(I) = PY(I)/E1
        VELZ(I) = PZ(I)/E1

        X(I) = X(I) + VELX(I)*DT
        Y(I) = Y(I) + VELY(I)*DT
        Z(I) = Z(I) + VELZ(I)*DT
1	CONTINUE

      DO 2  I = 1, NP
	if(iused(i).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
		DO 3  J = I+1,NP
	if(iused(j).NE.0) cycle		! added by Only 2013.6.1 for LCP emission       
		AL=2*(SL(I)+SL(J))
		SAL=(PI*AL)**1.5*RHP0
		DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))+
     *      (Z(I)-Z(J))*(Z(I)-Z(J))
          EX = DEXP(-DR2/AL)/SAL
          RHO(I) = RHO(I) + EX
          RHO(J) = RHO(J) + EX
         
		IF(ISO(I).EQ.ISO(J).AND.ISO(I).EQ.1)THEN
			RHOP(I)=RHOP(I)+EX
			RHOP(J)=RHOP(J)+EX
		ELSEIF(ISO(I).EQ.ISO(J).AND.ISO(I).EQ.-1)THEN
			RHON(I)=RHON(I)+EX
			RHON(J)=RHON(J)+EX
		ENDIF
	 
	    RHON_P(I)=RHON_P(I)-ISO(J)*EX
          RHON_P(J)=RHON_P(J)-ISO(I)*EX
                         	 
3		CONTINUE
2	CONTINUE

	DO I=1,NP
	if(iused(i).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	if(rho(i).eq.0.) cycle    !by Only 2013.1.4 to avoid the case of rhon_p=nan for single nucleon
	RHON_P(I)=RHON_P(I)/RHO(I)
	ENDDO


	CALL DALPHA
	CALL DBETA
	CALL DSURF
	CALL DSUR_ASY

	IF(EOS.EQ.1.AND.GAMMAES.EQ.0) GOTO 9
	IF(EOS.EQ.0.OR.EOS.EQ.-1) THEN
		CALL DVASY
	ELSEIF(EOS.EQ.1) THEN
		CALL DVASYNL
	ELSEIF(EOS.EQ.2) THEN
		CALL DVASYSKR
	ENDIF

9	CALL DTF
	IF(MDIFLAG.EQ.1) CALL DMD

	CALL DRCOUL

	ALPHA0=2.D0*ALPHA
	BETA0=BETA*GAMMA/(GAMMA+1)
	CS0=2.D0*CS
	GS0=0.5*GSUR
	GSAS0=2.0D0*GSURASY
	GTAU0=2.0D0*GTAU*ETA


	DO 4 I=1,NP
	if(iused(i).NE.0) cycle		! added by Only 2013.6.1 for LCP emission 
	FX(I)=ALPHA0*FAX(I)+BETA0*FBX(I)
     +		+GS0*FSURX(I)+GSAS0*FSASX(I)
     +		+FCX(I) +GTAU0*FTFX(I)
     +		+CS0*FSX(I) ! LINEAR
     +		+FSQUX(I)   ! NOLINEAR
     +		+FSYMX(I)	! SKYRME TYPE
     +        + FMDX(I)   ! MDI TERM
	FY(I)=ALPHA0*FAY(I)+BETA0*FBY(I)
     +		+GS0*FSURY(I)+GSAS0*FSASY(I)
     +		+FCY(I) +GTAU0*FTFY(I)
     +		+CS0*FSY(I) ! LINEAR
     +		+FSQUY(I)   ! NOLINEAR
     +		+FSYMY(I)	! SKYRME TYPE
     +        + FMDY(I)   ! MDI TERM
	FZ(I)=ALPHA0*FAZ(I)+BETA0*FBZ(I)
     +		+GS0*FSURZ(I)+GSAS0*FSASZ(I)
     +		+FCZ(I) +GTAU0*FTFZ(I)
     +		+CS0*FSZ(I) ! LINEAR
     +		+FSQUZ(I)   ! NOLINEAR
     +		+FSYMZ(I)	! SKYRME TYPE
     +        + FMDZ(I)   ! MDI TERM
        PX(I)=PX(I)+DT*FX(I)
	  PY(I)=PY(I)+DT*FY(I)
        PZ(I)=PZ(I)+DT*FZ(I)
C	print*,      CS0*FSZ(I), ! LINEAR
C     +		FSQUZ(I),   ! NOLINEAR
C     +		FSYMZ(I),	! SKYRME TYPE
C     +         FMDZ(I),MDIFLAG   ! MDI TERM
C	PAUSE

4     CONTINUE


      RETURN
      END
!_______________________________________________________

      SUBROUTINE DRCOUL
      implicit none

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'ETABLE.FOR'

	integer I,I1,I2,NCCC
	real*8 DR2,DR,T3,T4,T5,UCOUL
	DIMENSION UCOUL(60000)

      
	Do 2 I1=1,NP
	if(iused(I1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	  Do 21 I2=I1+1,NP
	if(iused(I2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	  DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	  +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
	  DR=DSQRT(DR2)
        NCCC=nint(DR*1000)
	  if(DR.ge.60)nccc=60000
	  if(DR.lt.0.001)nccc=2
	   Ucoul(I2)=Dcoul(nccc) 

        T3=(X(I1)-X(I2))*Ucoul(I2)
        T4=(Y(I1)-Y(I2))*Ucoul(I2)
        T5=(Z(I1)-Z(I2))*Ucoul(I2)
      
        if(iso(i1).eq.iso(i2).and.iso(i1).eq.1)then
        FCX(I1)=FCX(I1)+T3
        FCX(I2)=FCX(I2)-T3
        FCY(I1)=FCY(I1)+T4
        FCY(I2)=FCY(I2)-T4
        FCZ(I1)=FCZ(I1)+T5
        FCZ(I2)=FCZ(I2)-T5
        else
        FCX(I1)= FCX(I1)
        FCX(I2)= FCX(I2)
        FCY(I1)= FCY(I1)
        FCY(I2)= FCY(I2)
        FCZ(I1)= FCZ(I1)
        FCZ(I2)= FCZ(I2)
        end if
21      CONTINUE
2       CONTINUE
        RETURN
        END
CCC*************************************************CCC
C	THE ALPHA TERM IN THE SKYRME INTERACTION, GIVE  C
C	THE DERIVATIVE OF THIS TERM IN THIS SUBROUTINE  C
C	REWRITED HY JL TIAN; CHECK AND NOTICED BY YX ZH C
C	----------CIAE,DNP,04.9.                        C
CCC**************************************************CC	
	
	SUBROUTINE DALPHA
	implicit none

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	integer I,I1,I2
	real*8 AL,SAL,DR2,T2(500),WX,WY,WZ
        

	Do 2 I1=1,NP
	if(iused(I1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	  Do 21 I2=I1+1,NP
	if(iused(I2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	   AL=2*(sl(i1)+sl(i2))
	   SAL=(pi*AL)**1.5*rhp0
         DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	   +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
         T2(I2)=DEXP(-DR2/AL)/SAL
	  
	  WX=(X(I1)-X(I2))*T2(I2)/al
        WY=(Y(I1)-Y(I2))*T2(I2)/al
        WZ=(Z(I1)-Z(I2))*T2(I2)/al

        FAX(I1)=FAX(I1)+WX
        FAX(I2)=FAX(I2)-WX
        FAY(I1)=FAY(I1)+WY
        FAY(I2)=FAY(I2)-WY
        FAZ(I1)=FAZ(I1)+WZ
        FAZ(I2)=FAZ(I2)-WZ       
       
21      CONTINUE
2       CONTINUE
      return
	end 
CCC*************************************************CCC
C	THE BETA TERM IN THE SKYRME INTERACTION, GIVE   C
C	THE DERIVATIVE OF THIS TERM IN THIS SUBROUTINE  C
C	REWRITED HY JL TIAN; CHECK, NOTICED  AND RECON- C
C	STRUCTED BY YX ZHANG                            C
C	                ----------CIAE,DNP,04.9.        C
CCC**************************************************CC	
      SUBROUTINE DBeta
	implicit none

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	integer I,I1,I2
	real*8 POTC,AL,SAL,DR2,T2(500)
	REAL*8 WX,WY,WZ,F3X,F3Y,F3Z

	
      POTC=GAMMA-1.
	Do 2 I1=1,NP
	if(iused(I1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	  Do 21 I2=I1+1,NP
	if(iused(I2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	   AL=2*(sl(i1)+sl(i2))
	   SAL=(pi*AL)**1.5*rhp0
         DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	   +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
         T2(I2)=DEXP(-DR2/AL)/SAL	 
	  
	  WX=(X(I1)-X(I2))*T2(I2)/(al/2)
        WY=(Y(I1)-Y(I2))*T2(I2)/(al/2)
        WZ=(Z(I1)-Z(I2))*T2(I2)/(al/2)
	 
        F3X=WX*(RHO(I1)**POTC+RHO(I2)**POTC)
        F3Y=WY*(RHO(I1)**POTC+RHO(I2)**POTC)
        F3Z=WZ*(RHO(I1)**POTC+RHO(I2)**POTC)

	  FBX(I1)=FBX(I1)+F3X     
	  FBX(I2)=FBX(I2)-F3X
        FBY(I1)=FBY(I1)+F3Y
	  FBY(I2)=FBY(I2)-F3Y
        FBZ(I1)=FBZ(I1)+F3Z
	  FBZ(I2)=FBZ(I2)-F3Z
        
  21      CONTINUE
2       CONTINUE
      return
	end 
CCC*************************************************CCC
C	DERIVATIVE OF THE SURFACE TERM					C
CCC***************************************************C
	SUBROUTINE DSURF
	implicit none

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	integer I,I1,I2
	real*8 AL,SAL,WX,WY,WZ,DR2
	REAL*8 GRX,GRY,GRZ,GSS,TMP

	DO 2 I1=1,NP
	if(iused(I1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
        DO 22 I2=I1+1,NP
	if(iused(I2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
        al=2*(sl(i1)+sl(i2))
	  sal=(Pi*al)**1.5*rhp0
        DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	  +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
        TMP=dEXP(-DR2/AL)/sal

        GSS=(2.5-DR2/AL)/al*16		

        WX=(X(I1)-X(I2))*TMP/al
        WY=(Y(I1)-Y(I2))*TMP/al
        WZ=(Z(I1)-Z(I2))*TMP/al

        GRX=WX*GSS
        GRY=WY*GSS
        GRZ=WZ*GSS
       
        FSURX(I1)=FSURX(I1)+GRX
        FSURX(I2)=FSURX(I2)-GRX
        FSURY(I1)=FSURY(I1)+GRY
        FSURY(I2)=FSURY(I2)-GRY
        FSURZ(I1)=FSURZ(I1)+GRZ
        FSURZ(I2)=FSURZ(I2)-GRZ        

22      CONTINUE
2       CONTINUE
      return
	end 
CCC**********************************************CCC
C	DERIVATIVE OF THE SURFACE ASYMMETRY TERM     C
C*************************************************CC       
      SUBROUTINE DSUR_ASY
	
	implicit none
      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	integer I,I1,I2
	real*8 DR2,SX,SY,SZ
	REAL*8 AL,SAL,T2

	DIMENSION T2(500)
	REAL*8 DFSYM

	
      DO 2 I1=1,NP
	if(iused(I1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
       DO 22 I2=I1+1,NP
	if(iused(I2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
        al=2*(sl(i1)+sl(i2))
	  sal=(Pi*al)**1.5*rhp0
        DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	  +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
        T2(I2)=dEXP(-DR2/AL)/sal

        dfsym=(2.5-DR2/AL)/AL*4
        sX=(X(I1)-X(I2))*T2(I2)/al*iso(I1)*iso(I2)*dfsym
        sY=(Y(I1)-Y(I2))*T2(I2)/al*iso(I1)*iso(I2)*dfsym
        sZ=(Z(I1)-Z(I2))*T2(I2)/al*iso(I1)*iso(I2)*dfsym

        FSASX(I1)=FSASX(I1)+sX
        FSASX(I2)=FSASX(I2)-sX
        FSASY(I1)=FSASY(I1)+sY
        FSASY(I2)=FSASY(I2)-sY
        FSASZ(I1)=FSASZ(I1)+sZ
        FSASZ(I2)=FSASZ(I2)-sZ

22      CONTINUE
2       CONTINUE     
      return
	end 
CCC****************************************************CC
      SUBROUTINE DVASY
	
	implicit none
      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	integer I,I1,I2
	real*8 DR2,SX,SY,SZ
	REAL*8 AL,SAL,T2

	DIMENSION T2(500)
	REAL*8 DFSYM

	
      DO 2 I1=1,NP
	if(iused(I1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
       DO 22 I2=I1+1,NP
	if(iused(I2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
        al=2*(sl(i1)+sl(i2))
	  sal=(Pi*al)**1.5*rhp0
        DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))
     +	  +(Z(I1)-Z(I2))*(Z(I1)-Z(I2))
        T2(I2)=dEXP(-DR2/AL)/sal

        sX=(X(I1)-X(I2))*T2(I2)/al*iso(I1)*iso(I2)
        sY=(Y(I1)-Y(I2))*T2(I2)/al*iso(I1)*iso(I2)
        sZ=(Z(I1)-Z(I2))*T2(I2)/al*iso(I1)*iso(I2)

        FsX(I1)=FsX(I1)+sX
        FsX(I2)=FsX(I2)-sX
        FsY(I1)=FsY(I1)+sY
        FsY(I2)=FsY(I2)-sY
        FsZ(I1)=FsZ(I1)+sZ
        FsZ(I2)=FsZ(I2)-sZ

22      CONTINUE
2       CONTINUE     
      return
	end 
