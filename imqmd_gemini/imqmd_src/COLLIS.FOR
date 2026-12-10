	SUBROUTINE RCOLL    

      implicit none

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMCOLLI.FOR'
      INCLUDE 'COMINT.FOR'

	integer i1,i2,IP
	integer iso1,iso2,nso

	real*8 x1,y1,z1,x2,y2,z2,em1,em2
	REAL*8 PZ1,PZ2,PX1,PX2,PY1,PY2,E1,E2
	REAL*8 PZR,PXR,PYR,DX,DY,DZ,DR,PR

	REAL*8 R,S,BX,BY,BZ,B2,GAM,PB,GG,RB
	REAL*8 EA,EB,SRT,DD,E1R,E2R,BBMAX,SIGTOT,PLAB
	REAL*8 DZZ,BB,CTH,STH,CRF,SRF,PHI
	REAL*8 RAN2,RANF,PHASE

	REAL*8 PXTMP1,PYTMP1,PZTMP1,PXTMP2,PYTMP2,PZTMP2
	COMMON/EURT/ PXTMP1,PYTMP1,PZTMP1,PXTMP2,PYTMP2,PZTMP2
	REAL*8 THETA1,PHI1,THETA_R,PHI_R

	REAL*8 RHOTMP(500),RHOCOLL
	REAL*8 AL,SAL,DR2,EX
	REAL*8 SIGINEL,SIGEL,ETAC
	REAL*8 FPP,FNP,FF
	REAL*8 F0,FUAP,FU,FA,FUP,FAP,P0,KAPPA,LAMBDA,ZETA,DELTA,TAUIJ,AU

        NCOLL=0
        NBLOCK=0
		NCOLLPSE=0
		NBLOCKPSE=0

		noppcoll=0
		nonncoll=0
		nonpcoll=0
		nonnndcoll=0
		nondnncoll=0
		noppblk=0
		nonnblk=0
		nonpblk=0
		nonnndblk=0
		nondnnblk=0
	IF(KTIME.EQ.1) THEN
		CTIME=0
		RHOCOL1=0
		NPPE=0
		NPNE=0
		SCOL1=0
		NPPI=0
		NPNI=0
		COLPRO=0
	ENDIF

	RHOTMP=0.D0
      do i1=1,np
		fi(i1)=phase(i1)
C		DO I2=I1+1,NP
C		AL=2*(SL(I1)+SL(I2))
C		SAL=(PI*AL)**1.5*RHP0
C		DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))+
C     *      (Z(I1)-Z(I2))*(Z(I1)-Z(I2))
C          EX = DEXP(-DR2/AL)/SAL
C          RHOTMP(I1) = RHOTMP(I1) + EX
C          RHOTMP(I2) = RHOTMP(I2) + EX
C		ENDDO
      end do
	GOTO 986
      DO   I1 = 1, NP
	if(iused(i1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
		DO   I2 = I1+1,NP
	if(iused(I2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission       
		AL=2*(SL(I1)+SL(I2))
		SAL=(PI*AL)**1.5*RHP0
		DR2=(X(I1)-X(I2))*(X(I1)-X(I2))+(Y(I1)-Y(I2))*(Y(I1)-Y(I2))+
     *      (Z(I1)-Z(I2))*(Z(I1)-Z(I2))
          EX = DEXP(-DR2/AL)/SAL
          RHO(I1) = RHO(I1) + EX
          RHO(I2) = RHO(I2) + EX
         
		IF(ISO(I1).EQ.ISO(I2).AND.ISO(I1).EQ.1)THEN
			RHOP(I1)=RHOP(I1)+EX
			RHOP(I2)=RHOP(I2)+EX
		ELSEIF(ISO(I1).EQ.ISO(I2).AND.ISO(I1).EQ.-1)THEN
			RHON(I1)=RHON(I1)+EX
			RHON(I2)=RHON(I2)+EX
		ENDIF
	 
	    RHON_P(I1)=RHON_P(I1)-ISO(I2)*EX
          RHON_P(I2)=RHON_P(I2)-ISO(I1)*EX
                         	 
		ENDDO
	ENDDO

	DO I1=1,NP
	if(iused(i1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission
	if(rho(i1).eq.0.) then
	RHON_P(I1)=0.	
	cycle    !by Only 2013.1.4 to avoid the case of rhon_p=nan for single nucleon
	endif
	RHON_P(I1)=RHON_P(I1)/RHO(I1)
	ENDDO


986   DO 21 I1=2,NP
	if(iused(i1).NE.0) cycle		! added by Only 2013.6.1 for LCP emission 
        X1=X(I1)
        Y1=Y(I1)
        Z1=Z(I1)
        IP=I1-1
        DO 22 I2=1,IP   ! (do 22 i2=1,i1-1)
	if(iused(i2).NE.0) cycle		! added by Only 2013.6.1 for LCP emission 
        IF(IL(I1).EQ.I2.AND.IL(I2).EQ.I1)GOTO 22		
ccc----- if i1,i2 collision happened, do next!  -------
        IF(COL.EQ.1.AND.ID(I2).EQ.1.AND.ID(I1).EQ.1)GOTO 22

cccc||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||
ccc----- if i1,i2 for proton, collision number is zero=1-1, do next
ccc----- the id(i) give this picture: for the reduce collision, iflag1=1,
ccc----- the collision not happened, when these nuclei not touch.
cccc|||||||||||||||||||||||||||||||||||||||||||||||||||||||||||||

	IF(COL.EQ.1.AND.ID(I2).EQ.5001.AND.ID(I1).EQ.5001)GOTO 22   
ccc----- if i1,i2 for neutron, collision number is zero=1-1, do next
CCC----- HERE, IFLAG1 = 1, REPRESENT THE REDUCED COLLISION ----

        X2=X(I2)
        Y2=Y(I2)
        Z2=Z(I2)
        R=(X1-X2)*(X1-X2)+(Y1-Y2)*(Y1-Y2)+(Z1-Z2)*(Z1-Z2)


c	IF(R.GT.2.9) GOTO 22		
	IF(R.GT.3.5) GOTO 22	
		
        PZ1=PZ(I1)
        PZ2=PZ(I2)

        PX1=PX(I1)
        PX2=PX(I2)

        PY1=PY(I1)
        PY2=PY(I2)

        EM1=EM(I1)    !! in here EM1,2 is the rest mass
        EM2=EM(I2)
        iso1=iso(i1)
        iso2=iso(i2)

        E1=dSQRT(EM(I1)*EM(I1)+PZ1*PZ1+PX1*PX1+PY1*PY1)
        E2=dSQRT(EM(I2)*EM(I2)+PZ2*PZ2+PX2*PX2+PY2*PY2)
        S=(E1+E2)*(E1+E2)-(PZ1+PZ2)*(PZ1+PZ2)-(PX1+PX2)*(PX1+PX2)
     +	  -(PY1+PY2)*(PY1+PY2)

	!! these two nuclei system's energy in the c.m., for in the c.m.
	!! p1'=p, p2'=-p, so P1+P2={E1+E2,p1+p2} four dimension in the lab
	!! in the c.m.P1'+P2'={E1'+E2',0}, considering the covariant value,
	!! so s is the energy in the c.m.  s=3.556896 GeV^2,---> plab=0.1947GeV/c

      IF(S.LT.3.556896) GO TO 22  
c	  plab=dsqrt(s*(s-4.*0.939**2))/(2.*0.939)	    
c      IF(plab.LT.0.05) GO TO 22  
        BX=(PX1+PX2)/(E1+E2)
        BY=(PY1+PY2)/(E1+E2)
        BZ=(PZ1+PZ2)/(E1+E2)
        GAM=1./dSQRT(1.-BX*BX-BY*BY-BZ*BZ)

        B2=BX*BX+BY*BY+BZ*BZ   

		IF(B2.EQ.0) THEN
		  PZR=PZ1
		  PXR=PX1
		  PYR=PY1

		  DX=(X1-X2)
		  DY=(Y1-Y2)
		  DZ=(Z1-Z2)
		ELSE

		  PB=BX*PX1+BY*PY1+BZ*PZ1
		  GG=(GAM-1.)*PB/B2-GAM*E1

		  PZR=GG*BZ+PZ1
		  PXR=GG*BX+PX1
		  PYR=GG*BY+PY1

		  RB=BX*(X1-X2)+BY*(Y1-Y2)+BZ*(Z1-Z2)
		  GG=(GAM-1.)*RB/B2
		  DX=GG*BX+(X1-X2)
		  DY=GG*BY+(Y1-Y2)
		  DZ=GG*BZ+(Z1-Z2)
		ENDIF


        DR=dSQRT(DX*DX+DY*DY+DZ*DZ)
        PR=dSQRT(PXR*PXR+PYR*PYR+PZR*PZR)   ! in the c.m. for these systems

        DZZ=(PXR*DX+PYR*DY+PZR*DZ)/PR    !

        if((dr*dr-dzz*dzz).lt.0.)then
        bb=0.
        else
        BB=dSQRT(DR*DR-DZZ*DZZ)
        endif
CCC*************************************************CCC
	if(flagpc.eq.1) then
        
	  IF(fi(i1).gt.1.or.fi(i2).gt.1)then         ! fermi Constrain

		NSO=1			

		THETA1=DACOS(PZR/PR)
		IF(PXR.GT.0.AND.PYR.GE.0) PHI1=DATAN(PYR/PXR)
		IF(PXR.GT.0.AND.PYR.LT.0) PHI1=2.*PI+DATAN(PYR/PXR)
		IF(PXR.LT.0.D0) PHI1=PI+DATAN(PYR/PXR)


10		THETA_R=PI/6.0D0*(DSQRT(LOG(1./(RAN2(IDUM0)**2)))
     +					*COS(2.*PI*RAN2(IDUM0))  )
		IF(THETA_R.LE.0) GOTO 10
		PHI_R=2.*PI*RAN2(IDUM0)


			PXTMP1=PR*SIN(THETA_R)*COS(PHI_R)
			PYTMP1=PR*SIN(THETA_R)*SIN(PHI_R)
			PZTMP1=PR*COS(THETA_R)
CCC*********************************************CCC
C	CHANGE THIS TWO PARTICLES M.C. REFERENCE TO C
C	A NEW REFERENCE, $Z$ AIX PARALLEL WITH THE  C
C	DIRECTION OF THE MOMENTUM                   C
CCC*********************************************CCC
			CALL EUROTA(0.D0,-THETA1,-PHI1)
			PXR=PXTMP2
			PYR=PYTMP2
			PZR=PZTMP2

C		CTH=1.-2.*RAN2(IDUM0)
C		STH=dSQRT(1.-CTH*CTH)
C		PHI=2*PI*RAN2(IDUM0)
C		crf=dcos(phi)
C		srf=dsin(phi)
C	    PZR=PR*CTH
C		PXR=PR*STH*crf      !COS(PHI)
C		PYR=PR*STH*srf      !SIN(PHI)
CC------ TRANSFORM THE CM2-->CM1 ------

		IF(B2.EQ.0) THEN
		  PX(I1)=PXR
		  PY(I1)=PYR
		  PZ(I1)=PZR

		  PX(I2)=-PXR
		  PY(I2)=-PYR
		  PZ(I2)=-PZR
		ELSE

			PB=BX*PXR+BY*PYR+BZ*PZR
			EA=dSQRT(EM(I1)*EM(I1)+PXR*PXR+PYR*PYR+PZR*PZR)
			GG=(GAM-1.)*PB/B2+GAM*EA
			PX(I1)=GG*BX+PXR
			PY(I1)=GG*BY+PYR
			PZ(I1)=GG*BZ+PZR

			EB=dSQRT(EM(I2)*EM(I2)+PXR*PXR+PYR*PYR+PZR*PZR)
			GG=(GAM-1.)*(-PB)/B2+GAM*EB
			PX(I2)=GG*BX-PXR
			PY(I2)=GG*BY-PYR
			PZ(I2)=GG*BZ-PZR
		ENDIF

			NCOLLPSE=NCOLLPSE+1

		CALL PAULIN(I1,I2,nso) 
		IF(NTAG.EQ.-1) THEN
			NBLOCKPSE=NBLOCKPSE+1
			GO TO 33 
		ENDIF

		IF(NTAG.EQ.0) THEN
			IPC(I1)=IPC(I1)+1
			IPC(I2)=IPC(I2)+1
			GOTO 22
		ENDIF
	 endif
c	print*, 'fff',nblockpse
	endif

ccc--------------------------------------
CCC--------------------------------------

c        iso1=iso(i1)
c        iso2=iso(i2)
	  plab=dsqrt(s*(s-4.*0.939**2))/(2.*0.939)
c	write(*,'(i3,3f12.5)') ktime,plab, 
c     +	1000*(sqrt(plab*plab+0.938*0.938)-0.938),2*pr
	RHOCOLL=(RHO(I1)+RHO(I2))/2.0
     +	+1.d0/((PI*2*(SL(I1)+SL(I2)))**1.5*RHP0)	! second term is added on 2013.1.30
	DELTA=RHON_P(I1)
c	write(*,'(2f12.5)') rhocoll,delta
C	---------------------------------
	IF(CRO_VER.NE.'CUG') THEN  ! IN-MEDIUM NN CROSS SCTION ! BY ONLY 2006.10.14 
	  IF(ISO1.EQ.ISO2) THEN  ! total cross section for pp and nn 
	    IF(PLAB.LE.1.0.and.rhocoll.le.1.0) THEN
		  SIGEL=SIGPP(NINT(RHOCOLL/0.01),NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhocoll.le.1.0) THEN
		  SIGEL=SIGPP(NINT(RHOCOLL/0.01),100)
		ELSEif(PLAB.le.1.0.and.rhocoll.gt.1.0) THEN
		  SIGEL=SIGPP(100,NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhocoll.gt.1.0) THEN
		  SIGEL=SIGPP(100,100)
		ENDIF

		if(plab.le.0.4) then
			sigtot=34.*(plab*2.5)**(-2.104)   !!! this cross section are added by zhangyx 
			siginel=0.d0
		elseif(plab.gt.0.4.and.plab.le.0.8)then
c		if(plab.le.0.8) then		! old by lizx
			sigtot=23.5+1000.*(plab-0.7)**4
			siginel=0.d0
		elseif(plab.le.1.5.and.plab.gt.0.8)then
			sigtot=23.5+24.6/(1.0+dexp(-10.*(plab-1.2)))
			SIGINEL=SIGTOT-(1250./(plab+50.)-4.*(plab-1.3)**2)
		else
			sigtot=41.+60.*(plab-0.9)*dexp(-1.2*plab)
			IF(PLAB.LE.2.0) THEN
			SIGINEL=SIGTOT-(1250./(plab+50.)-4.*(plab-1.3)**2)
			ELSE
			SIGINEL=SIGTOT-77./(plab+1.5)
			ENDIF
		end if

	  ELSE ! total cross section for pn
	    IF(PLAB.LE.1.0.and.rhocoll.le.1.0) THEN
		  SIGEL=SIGnP(NINT(RHOCOLL/0.01),NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhocoll.le.1.0) THEN
		  SIGEL=SIGnP(NINT(RHOCOLL/0.01),100)
		ELSEif(PLAB.le.1.0.and.rhocoll.gt.1.0) THEN
		  SIGEL=SIGnP(100,NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhocoll.gt.1.0) THEN
		  SIGEL=SIGnP(100,100)
		ENDIF
		if(plab.le.0.4) then
			sigtot=6.3555*plab**(-3.2481)*
     +				exp(-0.377*log(plab)*log(plab))
			siginel=0.d0
		elseif(plab.gt.0.4.and.plab.le.1.0)then
c		if(plab.le.1.0) then   ! old by lizx
			sigtot=33+196.*abs(plab-0.95)**2.5
			if(plab.le.0.8) then
			siginel=0.d0
			else
			siginel=sigtot-31.d0/sqrt(plab)
			endif
		elseif(plab.le.2.and.plab.gt.1.)then
			sigtot=24.2+8.9*plab
			siginel=sigtot-31.d0/sqrt(plab)
		else
			sigtot=42.   ! unit is (mb)
			siginel=sigtot-77.d0/(plab+0.5d0)
		end if
	  ENDIF
C	PRINT*, 0,SIGTOT-SIGINEL,SIGINEL,SIGTOT
	SIGTOT=SIGEL+SIGINEL
C	PRINT*, RHOCOLL,PLAB,NINT(RHOCOLL/0.01),NINT(PLAB/0.01)
C	PRINT*, ISO1,ISO2,SIGNP(NINT(RHOCOLL/0.01),NINT(PLAB/0.01)),
C     &		SIGPP(NINT(RHOCOLL/0.01),NINT(PLAB/0.01)),SIGEL
C	PRINT*, 1,SIGEL,SIGINEL,SIGTOT,RHOCOLL,PLAB
C	PAUSE
	ELSE  ! CUGNON TYPE FREE NN CROSS SECTION
C	C--------------------------------------------------------
c the following parametrization of NN and NP total cross sections
c is based on 'J.Cugnon,et.al. NIM in Phys. B111(1996)'.
ccc
c//////    total cross section for pp and nn
       if(iso1.eq.iso2)then

		if(plab.le.0.4) then
			sigtot=34.*(plab*2.5)**(-2.104)   !!! this cross section are added by zhangyx 
			siginel=0.d0
		elseif(plab.gt.0.4.and.plab.le.0.8)then
c		if(plab.le.0.8) then		! old by lizx
			sigtot=23.5+1000.*(plab-0.7)**4
			siginel=0.d0
		elseif(plab.le.1.5.and.plab.gt.0.8)then
			sigtot=23.5+24.6/(1.0+dexp(-10.*(plab-1.2)))
			SIGINEL=SIGTOT-(1250./(plab+50.)-4.*(plab-1.3)**2)
		else
			sigtot=41.+60.*(plab-0.9)*dexp(-1.2*plab)
			IF(PLAB.LE.2.0) THEN
			SIGINEL=SIGTOT-(1250./(plab+50.)-4.*(plab-1.3)**2)
			ELSE
			SIGINEL=SIGTOT-77./(plab+1.5)
			ENDIF
		end if

	else
c  total cross section for np
		if(plab.le.0.4) then
			sigtot=6.3555*plab**(-3.2481)*
     +				exp(-0.377*log(plab)*log(plab))
			siginel=0.d0
		elseif(plab.gt.0.4.and.plab.le.1.0)then
c		if(plab.le.1.0) then   ! old by lizx
			sigtot=33+196.*abs(plab-0.95)**2.5
			if(plab.le.0.8) then
			siginel=0.d0
			else
			siginel=sigtot-31.d0/sqrt(plab)
			endif
		elseif(plab.le.2.and.plab.gt.1.)then
			sigtot=24.2+8.9*plab
			siginel=sigtot-31.d0/sqrt(plab)
		else
			sigtot=42.   ! unit is (mb)
			siginel=sigtot-77.d0/(plab+0.5d0)
		end if
      endif

	!---------------------2005.11.19
c		if(plab.le.0.8) then
c			if(EPP.le.250) then
c			bbmax=sqrt(sigtot*0.1/pi)  !! 1b=100 (fm^2); 1 mb=0.1 (fm^2)
c			elseif(EPP.gt.250)then
c			bbmax=sqrt(sigtot*(1.0+0.4*rhocoll)*0.1/pi)  !! 1b=100 (fm^2); 1 mb=0.1 (fm^2)
c			endif
c		else
c		BBMAX=SQRT(SIGTOT*0.1/PI)
c		endif
	!---------------------2005.11.19

	!!!========= TEMP PART 2005.11.20--
c		if(plab.le.0.8) then
c		bbmax=sqrt(sigtot*(1.0-0.2*rhocoll)*0.1/pi)  !! 1b=100 (fm^2); 1 mb=0.1 (fm^2)
c		else
c		BBMAX=SQRT(SIGTOT*0.1/PI)
c		endif
	!!!========= TEMP PART 2005.11.20--

C	PRINT*, 1,FF,PLAB,(SIGTOT-SIGINEL)*FF,(SIGTOT-SIGINEL)*FF+SIGINEL
	if(cs_flag.eq.0) THEN
	etac=0.d0    ! free nn cross section 
	GOTO 1
	ENDIF

	IF(cs_flag.eq.1) THEN
		IF(EPP.LE.150.D0) THEN
c		IF(plab.LE.0.55D0) THEN
		ETAC=0.2D0
		ELSEIF(EPP.GT.150.D0.AND.EPP.LT.200.D0) THEN
c	ELSEIF(plab.GT.0.55D0.AND.plab.LT.0.64D0) THEN
		ETAC=0.0D0
		ELSEIF(EPP.GE.200.D0.AND.EPP.LT.400.D0) THEN
c	ELSEIF(plab.GE.0.64D0.AND.plab.LT.0.95D0) THEN
		ETAC=-0.2D0
		ELSEIF(EPP.GE.400.D0) THEN
c	ELSEIF(plab.GE.0.95D0) THEN
		ETAC=-0.4D0
		ENDIF
c	etac=2.4-5.18*plab+2.1*plab*plab
		if(iso1.eq.iso2) then
		if(plab.le.0.55) then
		etac=0.5
		elseif(plab.gt.0.55 .and. plab.le.1.2) then
		etac=4.33-5.2*plab
		else
		etac=5.46+1.1*plab
		endif
		endif
		if(iso1.ne.iso2) then
		if(plab.le.0.55) then
		etac=0.05
		elseif(plab.gt.0.55 .and. plab.le.1.9) then
		etac=0.5-0.63*plab
		else
		etac=-1.+0.18*plab
		endif
		endif
		SIGTOT=(SIGTOT-SIGINEL)*(1.D0-ETAC*RHOCOLL)+SIGINEL
	ELSEIF(cs_flag.eq.2) THEN		! Yongjia Wang arXiv:1305.4730, Qingfeng Li JPG32 407(2006), PRC83 044617(2011)
		IF(ISO1.EQ.ISO2 .AND. ISO1.EQ.1) TAUIJ=1
		IF(ISO1.EQ.ISO2 .AND. ISO1.EQ.-1) TAUIJ=-1
		IF(ISO1.NE.ISO2) TAUIJ=0
		AU=0.85/(1.+3.25*RHOCOLL)
		FA=1.-TAUIJ*AU*DELTA
		F0=1.
		IF(2.*PR.GT. 1.0) THEN
			FAP=F0
			FUP=F0
			FUAP=F0
			GOTO 2
		ENDIF
		IF(CSMU.EQ.'FU1') THEN
		ZETA=0.54568
		LAMBDA=0.3333333
		ELSEIF(CSMU.EQ.'FU2') THEN
		ZETA=0.54568
		LAMBDA=0.25
		ELSEIF(CSMU.EQ.'FU3') THEN
		ZETA=0.3333333
		LAMBDA=0.16667
		ELSEIF(CSMU.EQ.'FU4') THEN
		ZETA=0.45
		LAMBDA=0.2
		ENDIF
		FU=LAMBDA+(1.-LAMBDA)*EXP(-RHOCOLL/ZETA)
		IF(CSMP.EQ.'FP1') THEN
			P0=0.425
	        KAPPA=5
		ELSEIF(CSMP.EQ.'FP2') THEN
			P0=0.225
	        KAPPA=3
		ELSEIF(CSMP.EQ.'FP3') THEN
			P0=0.625
	        KAPPA=8
		ELSEIF(CSMP.EQ.'FP4') THEN
			P0=0.3
	        KAPPA=8
		ELSEIF(CSMP.EQ.'FP5') THEN
			P0=0.34
	        KAPPA=12
		ELSEIF(CSMP.EQ.'FP6') THEN
			P0=0.525
	        KAPPA=6
		ELSEIF(CSMP.EQ.'FP7') THEN
			P0=0.725
	        KAPPA=10
		ELSEIF(CSMP.EQ.'FP8') THEN
			P0=0.75
	        KAPPA=8
		ENDIF
		FUP=(FU-F0)/(1.+(2.*PR/P0)**KAPPA)+F0
		FAP=(FA-F0)/(1.+(2.*PR/P0)**KAPPA)+F0
8		FUAP=FUP*FAP
2		SIGTOT=(SIGTOT-SIGINEL)*FUAP+SIGINEL
	endif

	

1	CONTINUE

	ENDIF

	BBMAX=SQRT(SIGTOT*0.1/PI)

       IF(bb.GT.bbmax) GO TO 22    !! bb too large for collision

        E1R=dSQRT(EM(I1)*EM(I1)+PR*PR)    !! the energy in the c.m.
        E2R=dSQRT(EM(I2)*EM(I2)+PR*PR)
        DD=PR*(1./E1R+1./E2R)*GAM*DT/2.  !! the passed distance in the time dt/2
        IF(ABS(DD).LT.ABS(DZZ)) GO TO 22

cccc>
        NCOLL=NCOLL+1
        SRT=dSQRT(S)
! give the momentum in the c.m., rest mass, isospin,total section and plab into  
! this subroutine cross1
C	PRINT*, 1,FF,PLAB,(SIGTOT-SIGINEL)*FF,SIGINEL,SIGTOT
C	IF(NEVENT.EQ.15)	PRINT*, KTIME,I1,I2
C	PRINT*, 1,SIGTOT-SIGINEL,SIGINEL,SIGTOT
C	PRINT*, KTIME,ID(I1),ID(I2)
      CALL CROSS1(PXR,PYR,PZR,SRT,EM(I1),EM(I2),iso(i1),iso(i2),nso,
     +  plab,sigtot,FF,RHOCOLL,DELTA)

	  PB=BX*PXR+BY*PYR+BZ*PZR
c        from the cm2--->cm1, change back to the old frame
        EA=dSQRT(EM(I1)*EM(I1)+PXR*PXR+PYR*PYR+PZR*PZR)
		IF(B2.EQ.0) THEN
		  PX(I1)=PXR
		  PY(I1)=PYR
		  PZ(I1)=PZR

		  PX(I2)=-PXR
		  PY(I2)=-PYR
		  PZ(I2)=-PZR

		ELSE
		  GG=(GAM-1.)*PB/B2+GAM*EA
		  PX(I1)=GG*BX+PXR
		  PY(I1)=GG*BY+PYR
		  PZ(I1)=GG*BZ+PZR

		  EB=dSQRT(EM(I2)*EM(I2)+PXR*PXR+PYR*PYR+PZR*PZR)
		  GG=(GAM-1.)*(-PB)/B2+GAM*EB
		  PX(I2)=GG*BX-PXR
		  PY(I2)=GG*BY-PYR
		  PZ(I2)=GG*BZ-PZR
		ENDIF

        CALL PAULIN1(I1,I2,nso)     
c        CALL PAULIN(I1,I2,nso)  
C	IF(NEVENT.EQ.3) PRINT*, 'KTIME',KTIME,'NTAG',NTAG   
      IF(NTAG.EQ.-1)GO TO 32    
      IF(NTAG.EQ.0)GO TO 222    

32    NBLOCK=NBLOCK+1
33    PZ(I1)=PZ1
      PX(I1)=PX1
      PY(I1)=PY1

      PZ(I2)=PZ2
      PX(I2)=PX2
      PY(I2)=PY2

      EM(I1)=EM1
      EM(I2)=EM2
	ISO(I1)=ISO1
	ISO(I2)=ISO2
      GOTO 22
222   CONTINUE


	
      IL(I1)=I2               
      IL(I2)=I1
      ID(I1)=ID(I1)+1
      ID(I2)=ID(I2)+1

	IF(IOFILE.EQ.83) THEN
	IF(ID(I1).LT.5000.OR.ID(I2).LT.5000) THEN
c	PRINT*, ID(I1),ID(I2),ISO(I1),ISO(I2)
c	PRINT*, KTIME,NOPPCOLL,NONPCOLL,NONNNDCOLL,'OUT'
c	PAUSE
		WRITE(82,'(I6,3F12.6,2I6)') MIN(ID(I1),ID(I2))-1,RHOCOLL,
     &	SRT,plab,NOPPCOLL,NONPCOLL
	ENDIF
	ENDIF
		IF(ID(I2).EQ.2.and.NCOLL.eq.1) THEN
C	PRINT*, KTIME,ID(I1),ID(I2)
C	PRINT*, KTIME,NOPPCOLL,NONPCOLL,NONNNDCOLL,'OUT'
C	PAUSE
		CTIME=KTIME
		RHOCOL1=RHOCOLL
		NPPE=NOPPCOLL
		NPNE=NONPCOLL
		SCOL1=SRT
		IF(ISO(I1).EQ.ISO(I2)) THEN
			NPPI=NONNNDCOLL
			ELSE
			NPNI=NONNNDCOLL
		ENDIF
		COLPRO=NPPE+NPNE+NPPI+NPNI
	ENDIF
22    CONTINUE   !! the inside loop do 22
21    CONTINUE   !! the out loop    do 21

      RETURN
      END
ccc---------------------------------	
ccc---------------------------------
      SUBROUTINE CROSS1(PX,PY,PZ,SRT,EM1,EM2,iso1,iso2,nso,
     !   plab,sigtot,TMPA,RHOTMP,DELTA)
	implicit none
	
	INCLUDE 'COMCOLLI.FOR'
	INCLUDE 'INPUTS.FOR'

	REAL*8 PX,PY,PZ,SRT,EM1,EM2,PLAB,SIGTOT
	INTEGER ISO1,ISO2,NSO
	REAL*8 PI,S,SS,SS2,PR,C2,X1,SIGEL,A,TA,X
	REAL*8 T1,C1,RATIOA,AB,SIGND,FUCK,PRF,SIGDN
	REAL*8 S2,T2,S1,CT1,ST1,CT2,ST2
	REAL*8 RAN2,RANF,XTMP1
	REAL*8 RHOTMP,TMPA
	real*8 psq,btmax,aaa,aac,argu,fracpn,fraapn,x0,y,z
	real*8 anp,bnp,cnp,acnp,t
	REAL*8 F0,FUAP,FUP,FAP,FU,FA,P0,KAPPA,LAMBDA,ZETA,DELTA,TAUIJ,AU
ccc------ nso=1:   two nucleons collide;
ccc------ nso=0:   collisions not happen 

      PI=3.1415926D0
      S=SRT
      ss2=srt*srt
	nso=0   ! is the varible return from the subroutine
      IF(S.LE.0) RETURN
        PR=dSQRT(PX*PX+PY*PY+PZ*PZ)
        C2=PZ/PR    
	  X1=RAN2(IDUM0)

	if(cs_flag.eq.0) THEN
	tmpa=0.d0
	GOTO 1
	ENDIF

	IF(cs_flag.eq.1) THEN
	IF(EPP.LE.150.D0) THEN
c	IF(plab.LE.0.55D0) THEN
	TMPA=0.2D0
	ELSEIF(EPP.GT.150.D0.AND.EPP.LT.200.D0) THEN
c	ELSEIF(plab.GT.0.55D0.AND.plab.LT.0.64D0) THEN
	TMPA=0.0D0
	ELSEIF(EPP.GE.200.D0.AND.EPP.LT.400.D0) THEN
c	ELSEIF(plab.GE.0.64D0.AND.plab.LT.0.95D0) THEN
	TMPA=-0.4D0
	ELSEIF(EPP.GE.400.D0) THEN
c	ELSEIF(plab.GE.0.95D0) THEN
	TMPA=-0.8D0
	ENDIF	

c	tmpa=2.4-5.18*plab+2.1*plab*plab
	if(iso1.eq.iso2) then
	if(plab.le.0.55) then
	tmpa=0.5
	elseif(plab.gt.0.55 .and. plab.le.1.2) then
	tmpa=4.33-5.2*plab
	else
	tmpa=5.46+1.1*plab
	endif
	endif
	if(iso1.ne.iso2) then
	if(plab.le.0.55) then
	tmpa=0.05
	elseif(plab.gt.0.55 .and. plab.le.1.9) then
	tmpa=0.5-0.63*plab
	else
	tmpa=-1.+0.18*plab
	endif
	endif
	ELSEIF(cs_flag.eq.2) THEN		! Yongjia Wang arXiv:1305.4730
		IF(ISO1.EQ.ISO2 .AND. ISO1.EQ.1) TAUIJ=1
		IF(ISO1.EQ.ISO2 .AND. ISO1.EQ.-1) TAUIJ=-1
		IF(ISO1.NE.ISO2) TAUIJ=0
		AU=0.85/(1.+3.25*RHOTMP)
		FA=1.-TAUIJ*AU*DELTA
		F0=1.
		IF(2.*PR.GT. 1.0) THEN
			FAP=F0
			FUP=F0
			FUAP=F0
			GOTO 2
		ENDIF
		IF(CSMU.EQ.'FU1') THEN
		ZETA=0.54568
		LAMBDA=0.3333333
		ELSEIF(CSMU.EQ.'FU2') THEN
		ZETA=0.54568
		LAMBDA=0.25
		ELSEIF(CSMU.EQ.'FU3') THEN
		ZETA=0.3333333
		LAMBDA=0.16667
		ELSEIF(CSMU.EQ.'FU4') THEN
		ZETA=0.45
		LAMBDA=0.2
		ENDIF
		FU=LAMBDA+(1.-LAMBDA)*EXP(-RHOTMP/ZETA)
		IF(CSMP.EQ.'FP1') THEN
			P0=0.425
	        KAPPA=5
		ELSEIF(CSMP.EQ.'FP2') THEN
			P0=0.225
	        KAPPA=3
		ELSEIF(CSMP.EQ.'FP3') THEN
			P0=0.625
	        KAPPA=8
		ELSEIF(CSMP.EQ.'FP4') THEN
			P0=0.3
	        KAPPA=8
		ELSEIF(CSMP.EQ.'FP5') THEN
			P0=0.34
	        KAPPA=12
		ELSEIF(CSMP.EQ.'FP6') THEN
			P0=0.525
	        KAPPA=6
		ELSEIF(CSMP.EQ.'FP7') THEN
			P0=0.725
	        KAPPA=10
		ELSEIF(CSMP.EQ.'FP8') THEN
			P0=0.75
	        KAPPA=8
		ENDIF
		FUP=(FU-F0)/(1.+(2.*PR/P0)**KAPPA)+F0
		FAP=(FA-F0)/(1.+(2.*PR/P0)**KAPPA)+F0
81		FUAP=FUP*FAP
2		CONTINUE
	ENDIF
c	if(fuap.gt.1.) then
c	PRINT*, FAP,FUP,FUAP
c	PRINT*, RHOTMP,DELTA,ISO1,ISO2
c	PRINT*, 2*PR,1000*(sqrt(plab*plab+0.938*0.938)-0.938)
c	PAUSE
c	endif
1	CONTINUE


	


c the following parametrization of NN and NP elastic (and differential) cross sections
c is based on 'J.Cugnon,et.al. NIM in Phys. B111(1996)'.
ccc
ccc///////////// for elastic cross section  ///////
c  elastic cross section for pp or nn
ccc    three section : |~  <0.8,   
ccc				    <    0.8<plab<2.
ccc                    |_
ccc/////////////////////////////////////////////////
       if(iso1.eq.iso2)then
CCCCCC||||||||||||||||||||||||||||||||
CCCCCC  FOR NN OR PP
CCCCCC||||||||||||||||||||||||||||||||
c	PRINT*, S,PLAB,(1250./(plab+50.)-4.*(plab-1.3)**2)
	   IF(CRO_VER.NE.'CUG') THEN
	    IF(PLAB.LE.1.0.and.rhotmp.le.1.0) THEN
		  SIGEL=SIGPP(NINT(rhotmp/0.01),NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhotmp.le.1.0) THEN
		  SIGEL=SIGPP(NINT(rhotmp/0.01),100)
		ELSEif(PLAB.le.1.0.and.rhotmp.gt.1.0) THEN
		  SIGEL=SIGPP(100,NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhotmp.gt.1.0) THEN
		  SIGEL=SIGPP(100,100)
		ENDIF
	   ELSE
		if(plab.le.0.8) then
		sigel=sigtot
		else
		if(plab.le.2.and.plab.gt.0.8)then
		sigel=(1250./(plab+50.)-4.*(plab-1.3)**2)
		else   
		sigel=77./(plab+1.5)
		end if
		end if
C		PRINT*, SIGEL,KTIME
		IF(CS_FLAG.EQ.1) THEN
			SIGEL=SIGEL*(1.0-TMPA*RHOTMP)
		ELSEIF(CS_FLAG.EQ.2) THEN
			SIGEL=SIGEL*FUAP
		ENDIF
C		PRINT*, SIGEL,(1.0-TMPA*RHOTMP),RHOTMP
C		PAUSE
	   ENDIF

CC--------------------------------
	if(x1.gt.sigel/sigtot)then
	goto 3    !!---> 3 is for the delt condition,INEL collision
	else
	goto 7    !!---> 7 is for the differential elastic cross OF NN AND PP,EL
	endif
CC--------------------------------

cc-----(7) give the differential elastic cross section for pp and nn
cc----- and the angle of collision under this condition  -----------
ccc     d(sigma)/dt=a*exp(a*t),   t = -2p^2*(1-cos(theta_s)), a 
ccc								a : another section parameter.
7     if(plab.le.2.)then
       A=5.5*plab**8/(7.7+plab**8)
       else
       A=5.334+0.67*(plab-2.)
      endif

       TA=-2*PR*PR		! -2P^2
       X=RAN2(IDUM0)

       T1=DLOG((1-X)*dEXP(A*TA)+X)/A
       C1=1.-T1/TA    ! give the cos(theta_S) from the differential elastic cross section
       T1=2*PI*RAN2(IDUM0) ! T1 is the (phi_s) , distribution uniformly


        if(iso1.eq.iso2.and.iso1.eq.1)noppcoll=noppcoll+1   ! for PP
	  if(iso1.eq.iso2.and.iso1.eq.-1)nonncoll=nonncoll+1   ! for NN
cc-----(7) is over  ------------------------
	
CCCCCC||||||||||||||||||||||||||||||||||||||||||
CCCCCC   FOR THE CASE NP 
CCCCCC||||||||||||||||||||||||||||||||||||||||||
	else
c  elactic cross section for np
	 IF(CRO_VER.NE.'CUG') THEN
	    IF(PLAB.LE.1.0.and.rhotmp.le.1.0) THEN
		  SIGEL=SIGnP(NINT(rhotmp/0.01),NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhotmp.le.1.0) THEN
		  SIGEL=SIGnP(NINT(rhotmp/0.01),100)
		ELSEif(PLAB.le.1.0.and.rhotmp.gt.1.0) THEN
		  SIGEL=SIGnP(100,NINT(PLAB/0.01))
		ELSEif(PLAB.gt.1.0.and.rhotmp.gt.1.0) THEN
		  SIGEL=SIGnP(100,100)
		ENDIF
	 ELSE
		 if(plab.le.0.8)then
		 sigel=sigtot
		 else
		 if(plab.le.2.and.plab.gt.0.8)then
		 sigel=31./dsqrt(plab)
		 else
		 sigel=77./(plab+1.5)
		 end if
		 end if
		IF(CS_FLAG.EQ.1) THEN
			SIGEL=SIGEL*(1.0-TMPA*RHOTMP)
		ELSEIF(CS_FLAG.EQ.2) THEN
			SIGEL=SIGEL*FUAP
		ENDIF
	ENDIF

      if(x1.gt.sigel/sigtot)then
	goto 3    !! 3 is for the delt condition, INEL
	else
		if(dx_VER.eq.'VER05') then
			goto 8    !! 8 is for differential elastic cross section for NP,EL By Yingxun Zhang
		elseif(dx_VER.eq.'VER13') then
			goto 88    !! 8 is for differential elastic cross section for NP,EL By Only 2013.1
		endif
	endif

ccccc-----(8) give the differential elastic cross section for np
cc----  By Yingxun Zhang  based on 'J.Cugnon,et.al. NIM in Phys. B111(1996)'.---------- 
cc	
8     if(plab.lt.0.225)then
       C1=1.-2*RAN2(IDUM0)

	 goto 10     !!! 10 is no NP reaction happened,and give the C1 AND T1
       else

        if(plab.gt.0.225.and.plab.le.0.6) then
         A=16.53*(plab-0.225)
         goto 9   !!--->  9
         else

         if(plab.gt.0.6.and.plab.le.1.6)then
			A=-1.63*plab+7.16
			goto 9   !!---------------------------->  9
         else
c		if(plab.gt.1.6.and.plab.le.2) then  ! new 
			A=5.5*plab**8/(7.7+plab**8)
c			goto 9	! new 
c	else ! new 
c	  if (plab.gt.2.0) then ! new 
c			A=5.334+0.67*(plab-2.) ! new 
c			goto 9 ! new 
!--------- temp cancealed by zhang yx 05.4.18 -----
			TA=-2*PR*PR
			X=RAN2(IDUM0)

			T1=DLOG((1-X)*dEXP(A*TA)+X)/A
			C1=1.-T1/TA
			goto 10  !!
!--------- temp cancealed by zhang yx 05.4.18 -----
c	endif ! new 
c	endif ! new 
          endif

        endif
      endif
cccc-----(8) is  over --------------
ccccc----(9) ---give the angle of collision under this condition
ccccc-----------
9      if(plab.lt.0.8)then
       ratioa=1.       !! =1, THE ANGULAR DISTRIBUTION IS SYSMMETRIC IN THE C.M. FRAME
       else
       ratioa=0.64/plab**2  !! SMALLER , THE ANGULAR DISTRIBUTION --->FORWARD PEAKED
       endif

        ab=ratioa/(1.+ratioa)
        TA=-2*PR*PR
        X=RAN2(IDUM0)

        T1=DLOG((1-X)*dEXP(A*TA)+X)/A

	  x=RAN2(IDUM0)

        if(x.lt.ab)then
        C1=-1.+T1/TA
        else
        C1=1.-T1/TA
        endif
c	PRINT*, DX_VER,'ZHANG'
	goto 10
ccc-----(9) is over    ------------------
ccc--------Version 05 by Yingxun Zhang is over----------------

88	continue
c	PRINT*, DX_VER,'OU'
*	******************************************************************
* FOR N+P COLLISION with asymmetry differential cross section
*COM:		Parameterization beyon 300MEV is taken from 
*		J. CUGNON ET AL., NUCL. PHYS. A620, 475 (1997)
*		J. CUGNON ET AL., Phys. Rev. C56, 2431 (1997)
*		Parameterization below 300MEV is made by Only
*	By Only Jan. 2013	
*	******************************************************************
	if(plab.ge.0.80833) then	   
		if(plab.lt.1.1) then
			bnp=10.6-5.12*plab
		else
			bnp=3.68+0.76*plab
		endif

		if(plab.lt.1.7) then
			cnp=6.23*exp(-1.78*plab)
		else
			cnp=0.3
		endif
		acnp=100.
		anp=0.64/(plab*plab)
	else
c		if(plab.le.0.174) then
c			fnp=469.946-4406.936*plab+10740.306*plab*plab
c     		else
c			fnp=33.52-74.866*plab+49.586*plab*plab
c		endif
c	fnp is normalization factor which is useless in MC

		if(plab.le.0.174) then
			bnp=-5.046+9.733*plab
     		elseif(plab.le.0.34) then
			bnp=-100.300+1099.000*plab
     &			-3433.006*plab*plab+3635.221*plab**3
		else
			bnp=1.140+132.380*plab-281.85*plab*plab+157.190*plab**3
		endif

		if(plab.le.0.174) then
			anp=0.
     		elseif(plab.le.0.34) then
			anp=1.337-2.063*plab+3.098*plab*plab
		else
			anp=-0.322+4.427*plab-3.260*plab*plab
		endif

		if(plab.le.0.34) then
			cnp=0.2
     		else
			cnp=1.14-6.059*plab+11.861*plab*plab-5.773*plab**3
		endif
		acnp=100.
	endif


	psq=pr*pr
	btmax=4*psq*bnp
	aaa=(1.+anp)*(1-exp(-btmax))/bnp
	argu=psq*acnp
c	if(argu.ge.8) then
c	argu=0.
c	else
	argu=exp(-4.0*argu)
c	endif
	aac=cnp*(1.-argu)/acnp

	fracpn=aaa/(aac+aaa)
	fraapn=1./(1.+anp)


      X0=RAN2(idum0)
	if(x0.le.fraapn) then
		X0=RAN2(idum0)
		z=exp(-4.*psq*bnp)	
		y=1.-x0*(1.-z)
		t=dlog(y)/bnp
		C1=1.+0.5*T/psq
	elseif(x0.gt.fraapn .and. x0.le. fracpn) then
		X0=RAN2(idum0)
		z=exp(-4.*psq*bnp)	
		y=1.-x0*(1.-z)
		t=dlog(y)/bnp
		C1=-1.-0.5*T/psq
	else
		X0=RAN2(idum0)
		z=exp(-4.*psq*acnp)	
		y=1.-x0*(1.-z)
		t=dlog(y)/acnp
		C1=-1.-0.5*T/psq
	endif
ccc---End 	By Only Jan. 2013 --------

ccc-----(10) is for the condition ----the np collision no happen
ccc----- and give the angle of collision under this condition
ccc----- when the plab is too large or small .------------------
10      continue
c	PAUSE
        T1=2*PI*RAN2(IDUM0)
        nonpcoll=nonpcoll+1

	endif
CCCCCC THE CONDITION NN,PP AND NP ARE OVER  

	  nso=1
      GO TO 5
CC===!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!==========

c	2.015^2=4.06023
3     IF(S.LT.2.015) RETURN
        IF(EM1.GT.0.939.AND.EM2.GT.0.939) RETURN ! if two particles are both delta --> return
        SIGND=(S-2.015)*(S-2.015)/(.015+(S-2.015)*(S-2.015))*20.  !2.015 is 2N+Pi
        IF((EM1+EM2).GT.2.015) GO TO 4     !  the reaction of ( nd----->nn )
        IF(X1.GT.(SIGel+SIGND)/SIGtot) RETURN  !
! this condition give the reaction of (nn---->nd)
	  EM1=(S-2.015)*.75+1.077      !! why???
        IF(EM1.GT.1.231) EM1=1.231

      fuck=(S*S-EM1*EM1-EM2*EM2)**2-4*EM1*EM1*EM2*EM2
      if(fuck.le.0.) fuck=0.
        PR=dSQRT(fuck)/(2.*S)
        C1=1.-2.*RAN2(IDUM0)   ! is the cos(theta_s) changing from (-1) to (+1) uniformly
        T1=2*PI*RAN2(IDUM0)

	  nonnndcoll=nonnndcoll+1                       !!! nn--->nd +1
C	IF(NEVENT.EQ.15) PRINT*, NONNNDCOLL
	nso=1
CCC--------- WRITED BY ZHANGYX FOR NN-ND ----------------2005.3.22
C3     IF(S.LT.2.015) RETURN
C        IF(EM1.GT.0.93957D0.AND.EM2.GT.0.93957D0) RETURN
C        SIGND=(S-2.015)*(S-2.015)/(.015+(S-2.015)*(S-2.015))*20.  !2.015 is 2N+Pi
C        IF((EM1+EM2).GT.2.015) GO TO 4     !  the reaction of ( nd----->nn )
C        IF(X1.GT.(SIGel+SIGND)/SIGtot) RETURN  !
	! this condition give the reaction of (nn---->nd)
C	  EM1=(S-2.015)*.75+1.077    
C        IF(EM1.GT.1.231) EM1=1.231
CCC>>>>>> FOR THE P+P->N+D^(++),OR, P+P->P+D^(+)
C        IF(ISO1.EQ.ISO2.AND.ISO1.EQ.1) THEN
C			XTMP1=RAN2(IDUM0)
C			IF(XTMP1.LE.0.75) THEN
C			ISO1=3
C			ISO2=-1
C	print*," P+P->N+D^(++) iso1 and iso2:",iso1,iso2
C			ELSE
C			ISO1=1
C			ISO2=1
C	print*," P+P->P+D^(+) iso1 and iso2:",iso1,iso2
C			ENDIF
C	  ENDIF
CCC>>>>>> FOR THE N+N->P+D^(-),OR, N+N->N+D^(0)
C        IF(ISO1.EQ.ISO2.AND.ISO1.EQ.-1) THEN
C			XTMP1=RAN2(IDUM0)
C			IF(XTMP1.LE.0.75) THEN
C			ISO1=-3
C			ISO2=1
C	print*," N+N->P+D^(-) iso1 and iso2:",iso1,iso2
C			ELSE
C			ISO1=-1
C			ISO2=-1
C	print*," N+N->N+D^(0) iso1 and iso2:",iso1,iso2
C			ENDIF
C	  ENDIF
CCC>>>>>> FOR THE N+P->P+D^(0),OR, N+P->N+D^(+)
C        IF(ISO1.NE.ISO2) THEN
C			XTMP1=RAN2(IDUM0)
C			IF(XTMP1.LE.0.5) THEN
C			ISO1=-1
C			ISO2=1
C	print*," N+P->P+D^(0) iso1 and iso2:",iso1,iso2
C			ELSE
C			ISO1=1
C			ISO2=-1
C	print*," N+P->N+D^(+) iso1 and iso2:",iso1,iso2
C			ENDIF
C	  ENDIF
CCC>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>>

CCC----------------------------------------------2005.3.22
        GO TO 5
ccc------(4) give the condition of ND-->NN (d--->n)
4       PRF=dSQRT(S*S/4.-.938*.938)
        SIGDN=SIGND*PRF*PRF/PR/PR/8.
        IF(X1.GT.(SIGel+SIGDN)/SIGtot) RETURN

        EM1=0.938D0
        EM2=.938D0
        PR=PRF

      C1=1.-2.*RAN2(IDUM0)
      T1=2*PI*RAN2(IDUM0)

	  nondnncoll=nondnncoll+1                        !!! nd---->nn  +1
	nso=1
cccc-------------->  (5) give the end state of each parti
5     CONTINUE

        S2=dSQRT(1.-C2*C2)    ! is the sin(theta0)
      IF(PX.EQ.0.0.AND.PY.EQ.0.0) GO TO 6
        T2=ATAN2(PY,PX)      ! is the phi0
6       S1=dSQRT(1.-C1*C1)
        CT1=dCOS(T1)
        ST1=dSIN(T1)
        CT2=dCOS(T2)
        ST2=dSIN(T2)
        PZ=PR*(C1*C2-S1*S2*CT1)
        SS=C2*S1*CT1+S2*C1
        PX=PR*(SS*CT2-S1*ST1*ST2)
        PY=PR*(SS*ST2+S1*ST1*CT2)
ccc--------- this interpretion writted by zhangyx ----------------
	! (theta0,phi0) is the initial angle of the  momentum in the c.m.s of two nucleons;
	! (theta_s,phis) is the the angle of scattering relative to the initial momentum  

	! cos(theta0)=pz/pr,

	! C2=cos(theta0),C1=cos(theta_s) 
	! S2=sin(theta0),S1=sin(theta_s)
	! CT2=cos(phi0),  CT1=cos(phi_s)
	! ST2=sin(phi0),  ST1=sin(phi_s)
ccc--------------------------------------------------------------
C	PRINT*, KTIME, NOPPCOLL,NONPCOLL,NONNNDCOLL,'COL',ISO1,ISO2
C	PRINT*, 2,SIGEL,SIGTOT-SIGEL,SIGTOT,RHOTMP,PLAB
C	PAUSE
        RETURN
        END
ccc!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  
	 subroutine paulin1(i,n,nso)
	
	implicit none

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMCOLLI.FOR'

	INTEGER I,N,J,NN,NSO
	REAL*8 X1,Y1,Z1,PX1,PY1,PZ1
	REAL*8 X2,Y2,Z2,PX2,PY2,PZ2
	REAL*8 AUX,DRDPX,PIHB
	REAL*8 DX,DY,DZ,PDX,PDY,PDZ,DR,DPR
	REAL*8 ERI,EPI,FI1,FI2,FI12,FII
	REAL*8 RAN2,RANF
C        COMMON/PAUFLAG/NTAG
cc-----------------------------------end of this use

cc--- this is used by the old version (by lizx)---------


c       COMMON/BB/NP,NTAG,X00
c        COMMON/SKYRME/AL,SAL,ARANG,VY
c      COMMON/PAULIS/RADN,PADN,ANORM,CONST,RADN2,PADN2
c      COMMON/AAA/NPR,NTA,HC,TPO,PPO
c      common/EE/iseed
cc------------------------------------------------
      
cccc-  for the Pauli blocking checked between two collide particles,
cccc-   when one of these two particle is blocked, this collision is
cccc-	  cancealed.         --- added by zhang

      if((em(i).gt.1.).or.(em(n).gt.1.))return

      ntag=0

      x1=x(i)
      px1=px(i)
      y1=y(i)					! for the i'th particle
      py1=py(i)
      z1=z(i)
      pz1=pz(i)

      x2=x(n)
      px2=px(n)
      y2=y(n)					! for the n'th particle
      py2=py(n)
      z2=z(n)
      pz2=pz(n)

      aux=(4.*PI/3.)*(4.*PI/3.)
c      drdpx=hc/aux**(1./3.)/4.**(1./3.)   ! hc no give             !!!!!!!!!!!!!?????????
C	drdpx=hc/aux**(1./3.)/PI
      drdpx=hc/aux**(1./3.)/8.**(1./3.)
      pihb=8./hc**3			!!! notice the hc and hbc

cccc}}}}}}}}}}} calculate the FI1 }}}}}}} as follows code
      FII=0.   !! two of these is the                
      nn=0

      do 1 j=1,np
      if(j.eq.i)goto 1   ! same particle
      if(em(j).gt.1.)goto 1

      if(iso(j).eq.iso(i))then
      dx=x(j)-x1
      dy=y(j)-y1
      dz=z(j)-z1
      pdx=px(j)-px1
      pdy=py(j)-py1
      pdz=pz(j)-pz1

      dr=dsqrt(dx*dx+dy*dy+dz*dz)
      dpr=dsqrt(pdx*pdx+pdy*pdy+pdz*pdz)

ccc----------------the uncertain relation ----------
      if(dr*dpr.lt.drdpx)then   !  (   (4*Pi/3)*dr^3*(4*Pi/3)*dp^3<h^3/4    )
	 !under this condition, when the collision happened, the  first blocking happened
	if(nso.eq.1)then
	  if(iso(i).eq.iso(n).and.iso(i).eq.1)noppblk=noppblk+1
	  if(iso(i).eq.iso(n).and.iso(i).eq.-1)nonnblk=nonnblk+1
	  if(iso(i).ne.iso(n))nonpblk=nonpblk+1
	endif
      ntag=-1
      return
      endif


      eri=dexp(-(dx*dx+dy*dy+dz*dz)/(2.*sl(j)))    !!!    notice the value of the al
      epi=dexp(-(pdx*pdx+pdy*pdy+pdz*pdz)*(2.*sl(j))
     +	/(hc**2/(4.*PI**2)))      !!  notice the unit in the calculation
cccccc------------------------------------------------
      FII=FII+0.5*pihb*eri*epi   ! 0.5 is for the spin
      nn=nn+1
      endif

1     continue

      fi1=FII			!  the possibility of the i' particle state after collision 
					!  is occupied by other particles.

ccc}}}}}}}}}}}}}}}}}}}}calculate the	FI2 }}}}}}}}}}}}}}}}}}}
      nn=0
      FII=0.
      do 2 j=1,np
      if(j.eq.n)goto 2
      if(em(j).gt.1.)goto 2
      if(iso(j).eq.iso(n))then
      dx=x(j)-x2
      dy=y(j)-y2
      dz=z(j)-z2
      pdx=px(j)-px2
      pdy=py(j)-py2
      pdz=pz(j)-pz2
      dr=sqrt(dx*dx+dy*dy+dz*dz)
      dpr=sqrt(pdx*pdx+pdy*pdy+pdz*pdz)

      if(dr*dpr.lt.drdpx)then
	 !under this condition, when the collision happened, the  first blocking happened
	if(nso.eq.1)then
	  if(iso(i).eq.iso(n).and.iso(i).eq.1)noppblk=noppblk+1
	  if(iso(i).eq.iso(n).and.iso(i).eq.-1)nonnblk=nonnblk+1
	  if(iso(i).ne.iso(n))nonpblk=nonpblk+1
	endif
	ntag=-1
      return
      endif

      eri=dexp(-(dx*dx+dy*dy+dz*dz)/(2.*sl(j)))
      epi=dexp(-(pdx*pdx+pdy*pdy+pdz*pdz)*(2.*sl(j))
     */(hc**2/(4.*PI**2)))

      FII=FII+0.5*pihb*eri*epi    !! why has the 0.5
      nn=nn+1
      endif
2     continue
      fi2=FII		! fi must less than 1, fi is fi(Xi)

      fi12=1.-(1.-fi1)*(1.-fi2)

	! 
      if(fi12.ge.RAN2(IDUM0))then
	if(nso.eq.1)then
	  if(iso(i).eq.iso(n).and.iso(i).eq.1)noppblk=noppblk+1
	  if(iso(i).eq.iso(n).and.iso(i).eq.-1)nonnblk=nonnblk+1
	  if(iso(i).ne.iso(n))nonpblk=nonpblk+1
	endif
	  ntag=-1
	endif
      return
      end


ccc---------------------------------------------------
	subroutine paulin(i1,i2,nso)			 
	
	implicit none

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMCOLLI.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER I1,I2,NSO
	REAL*8 F1,F2,FI1,FI2,FI12,F0
	REAL*8 PHASE,RAN2,RANF

      if((em(i1).gt.1.).or.(em(i2).gt.1.))return

	ntag=0
	f1=phase(i1)
	f2=phase(i2)
	f0=0.622
	fi1=dmin1(1.0,(f1-f0)/(1.0-f0))
	fi2=dmin1(1.0,(f2-f0)/(1.0-f0))


	fi12=1.-(1.-fi1)*(1.-fi2)  
c---------------------------------------------------------
c	fi12, give the probility of the end state of the particle i1 and i2, 
c	occupied by other particles (three conditions: i1 and i2 , 
c	only i1 not i2,	only i2 not i1)
c---------------------------------------------------------
      if(fi12.ge.RAN2(IDUM0).and.nso.eq.1)ntag=-1      !! pauli blocking happened
	return
	end

ccc--------------------------------------------------
	function phase(i)
ccc------------------------------------
ccc     give the phase space density in the "i" cube.
ccc     x: -a/2,a/2
ccc------------------------------------
	implicit none

	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMPHASE.FOR'
	INCLUDE 'INPUTS.FOR'

	REAL*8 PHASE,SSR,SSP,AAR,AAP,HR,HP
	REAL*8 DX,DY,DZ,DPX,DPY,DPZ,DR2
	REAL*8 ERFX,ERFY,ERFZ,ERFPX,ERFPY,ERFPZ
	REAL*8 FI0,ERFC,FIJ,FII,TMP
	INTEGER I,j,IAN
	INTEGER IRX,IRY,IRZ,IRPX,IRPY,IRPZ

	FII=0
	IAN=0
	TMP=0

	do 20 j=1,np

		if(iso(j).eq.iso(i))then

		ssr=sqrt(sl(j))
		ssp=0.5*hb/ssr

		aar=sqrt(2.)*ssr
		aap=sqrt(2.)*ssp


		DX=X(I)-X(J)
		IRX=NINT(DX/AAR*500)+5000
		IF(IRX.LE.0) THEN
		IRX=0
		ELSEIF(IRX.GE.10000) THEN
		IRX=10000
		ENDIF

		DY=Y(I)-Y(J)
		IRY=NINT(DY/AAR*500)+5000
		IF(IRY.LE.0) THEN
		IRY=0
		ELSEIF(IRY.GE.10000) THEN
		IRY=10000
		ENDIF

		DZ=Z(I)-Z(J)
		IRZ=NINT(DZ/AAR*500)+5000
		IF(IRZ.LE.0) THEN
		IRZ=0
		ELSEIF(IRZ.GE.10000) THEN
		IRZ=10000
		ENDIF

		DPX=PX(I)-PX(J)
		IRPX=NINT(DPX/AAP*500)+5000
		IF(IRPX.LE.0) THEN
		IRPX=0
		ELSEIF(IRPX.GE.10000) THEN
		IRPX=10000
		ENDIF

		DPY=PY(I)-PY(J)
		IRPY=NINT(DPY/AAP*500)+5000
		IF(IRPY.LE.0) THEN
		IRPY=0
		ELSEIF(IRPY.GE.10000) THEN
		IRPY=10000
		ENDIF

		DPZ=PZ(I)-PZ(J)
		IRPZ=NINT(DPZ/AAP*500)+5000
		IF(IRPZ.LE.0) THEN
		IRPZ=0
		ELSEIF(IRPZ.GE.10000) THEN
		IRPZ=10000
		ENDIF

		FIJ=ERFR(IRX)*ERFR(IRY)*ERFR(IRZ)
     +		*ERFR(IRPX)*ERFR(IRPY)*ERFR(IRPZ)/64.D0
	
		IF(J.EQ.I) THEN
			FII=FII+FIJ
		ELSE
			FII=FII+0.5*fij		! 0.5 IS FOR THE SPIN
		ENDIF

	endif
20	continue

	phase=FII
	return
	end

CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC

	subroutine EUROTA(a1,b1,c1)		! by zhangyx,04.1.12
	! in this subroutine, we rotate the nuclei with the Euler angle
	! a1: is the angle rotated with the z aixs,
	! b1: with the y' aixs;    C1: with the Z'' aixs
	implicit NONE
	REAL*8 A1,B1,C1
	REAL*8 PXTMP1,PYTMP1,PZTMP1,PXTMP2,PYTMP2,PZTMP2
	COMMON/EURT/ PXTMP1,PYTMP1,PZTMP1,PXTMP2,PYTMP2,PZTMP2


      PXTMP2=  PXTMP1*(cos(c1)*cos(b1)*cos(a1)-sin(c1)*sin(a1))
     +	    +PYTMP1*(cos(c1)*cos(b1)*sin(a1)+sin(c1)*cos(a1))
     +	     -PZTMP1*cos(c1)*sin(b1)
	PYTMP2=  PXTMP1*(-sin(c1)*cos(b1)*cos(a1)-cos(c1)*sin(a1))
     +		+PYTMP1*(-sin(c1)*cos(b1)*sin(a1)+cos(c1)*cos(a1))
     +		+PZTMP1*sin(c1)*sin(b1)
	PZTMP2=  PXTMP1*sin(b1)*cos(a1)
     +		+PYTMP1*sin(b1)*sin(a1)
     +		+PZTMP1*cos(b1)
	return
	end
