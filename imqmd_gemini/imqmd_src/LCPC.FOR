	SUBROUTINE lcp0
CCC********************************************CCC
C	For light composite particle emission      C
C	By Li Ou & Dexian Wei					   C
C	 2013.6.4								   C
CCC********************************************CCC
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'ETABLE.FOR'
C	INCLUDE 'POTEGY.FOR'

	INTEGER I
	REAL*8 RLEAD,PLEAD,PFLEAD,AUX
	INTEGER :: II(4)
	COMMON/LCPN/II
	REAL*8 XC,YC,ZC,PXC,PYC,PZC,EMC
	INTEGER Ipriority

      XC=0.
      YC=0.
      ZC=0.
      EMC=0.
	IZ1=0
	IA1=0
	DO 4 I=1,NP
		EMC=EMC+EM(I)
		XC=XC+X(I)*EM(I)
		YC=YC+Y(I)*EM(I)
		ZC=ZC+Z(I)*EM(I)
4     CONTINUE
      XC=XC/EMC
      YC=YC/EMC
      ZC=ZC/EMC

	DO 6 I=1,NP
	RLEAD=SQRT( (X(I)-XC)**2+(Y(I)-YC)**2+(Z(I)-ZC)**2 )
	IF(RLEAD.LE.RC0) THEN
		IA1=IA1+1
		IF(ISO(I).EQ.1) IZ1=IZ1+1
	ENDIF

6     CONTINUE

	DO 5 I=1,NP
			write(98,'(2i6,f12.6)') nevent,i,rho(i)
	IF( iused(i).NE.0) CYCLE
C		AUX=(3.*RHO(I))/(8.*PI)     
C		IF(AUX.LT.0) AUX=0.D0
C		PFLEAD=HC*AUX**0.3333
	Ipriority=0
	RLEAD=SQRT( (X(I)-XC)**2+(Y(I)-YC)**2+(Z(I)-ZC)**2 )
	IF(RLEAD.GE.RC0 .AND. RLEAD.LE.(RC0+DC0)) THEN
		CALL LCPCLUSTER(I,'4HE',Ipriority)
		IF(Ipriority.EQ.1) then
		write(97,'(2i6,f12.6)') nevent,i,rho(i)
		write(*,'(2i6,f12.6)') nevent,i,rho(i)		
		CYCLE
		endif
		CALL LCPCLUSTER(I,'3HE',Ipriority)
		IF(Ipriority.EQ.1)  then
		write(97,'(2i6,f12.6)') nevent,i,rho(i)
		write(*,'(2i6,f12.6)') nevent,i,rho(i)		
		CYCLE
		endif
		CALL LCPCLUSTER(I,'3H',Ipriority)
		IF(Ipriority.EQ.1)  then
		write(97,'(2i6,f12.6)') nevent,i,rho(i)
		write(*,'(2i6,f12.6)') nevent,i,rho(i)		
		CYCLE
		endif
		CALL LCPCLUSTER(I,'2H',Ipriority)
		IF(Ipriority.EQ.1)  then
		write(97,'(2i6,f12.6)') nevent,i,rho(i)
		write(*,'(2i6,f12.6)') nevent,i,rho(i)		
		CYCLE
		endif
		CALL LCPCLUSTER(I,'1H',Ipriority)
		IF(Ipriority.EQ.1) CYCLE
	ENDIF
5     CONTINUE
C	print*, nevent
c	pause

1	RETURN
	END





	SUBROUTINE LCPCLUSTER(M,NPN,Ipriority)

	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'ETABLE.FOR'
C	INCLUDE 'POTEGY.FOR'



	INTEGER I,IZ,IN,IA,IMIN,IMAX,icoll,IISEED,j
	INTEGER IZ0,IN0,IA0
	INTEGER M,MM,MMM,M1,K,KK,IC,NUMP,NUMP0
	INTEGER :: IT(4),II(4)
	REAL*8 DR,DP
C	INTEGER :: MC(500),MZ(500)
	COMMON/LCPN/II

	REAL*8 XC,YC,ZC,PXC,PYC,PZC,EMC
	REAL*8 dPX,dPY,dPZ
	REAL*8 XMM,YMM,ZMM,PXMM,PYMM,PZMM,vcmod,pmod
	REAL*8 MTOT,MTOT1,MTOT2,MTOT3,MTOT4
	REAL*8 pcmod,pcmod1,pcmod2,pcmod3,pcmod4
	REAL*8 eb,eklcp,ECOUL
	INTEGER Ipriority
	REAL*8 RANTMP
	REAL*8 RANFF
	INTEGER KRAN
	PARAMETER (IISEED=123456)
	CHARACTER*(*) NPN
C****************************************************CCC
	IF(KTIME.EQ.NT) THEN
		N4HE=0
		N3HE=0
		N3H=0
		N2H=0
	ENDIF


	IF(NPN.EQ.'4HE')THEN
      IZ0=2
      IN0=2
	IA0=4
	EB=28.297E-3
	ELSEIF(NPN.EQ.'3HE')THEN
      IZ0=2
      IN0=1
	IA0=3
	EB=7.719E-3
	ELSEIF(NPN.EQ.'3H')THEN
      IZ0=1
      IN0=2
	IA0=3
	EB=8.483E-3
	ELSEIF(NPN.EQ.'2H')THEN
      IZ0=1
      IN0=1
	IA0=2
	EB=2.225E-3
	ELSEIF(NPN.EQ.'1H')THEN
      IZ0=1
      IN0=0
	IA0=1
	EB=0.
      END IF

	II=0
	IT=0
c	IUSED=0
	IZ=0
	IN=0
	IA=0
	mtot=0.
	icoll=0
	IF(ISO(M).EQ.1) THEN
		IZ=IZ+1
	ELSEIF(ISO(M).EQ.-1) THEN
		IN=IN+1
	ENDIF
	IA=IA+1
C	IT(M)=1
	II(IA)=M
	XC=X(M)
	YC=Y(M)
	ZC=Z(M)
	PXC=PX(M)
	PYC=PY(M)
	PZC=PZ(M)
	EMC=EM(M)

	IF(NPN.EQ.'1H' .and. iso(m).eq.1)THEN
				icoll=0
				if(id(M) .le. 5000) then
					icoll=id(M)-1
				else
					icoll=id(M)-5001
				endif
			if(icoll.eq.0) goto 4
		CALL ELCP(NPN,eklcp)
		ecoul=0.00144*(IZ1-1)/(1.12*(IA1-1)**.33333)
			eklcp=eklcp+eb-ECOUL

			if(eklcp.gt.0) then
				pcmod=sqrt(pxc*pxc+pyc*pyc+pzc*pzc)
				if(pcmod.le.1.e-8) pcmod=1.e-8
				vcmod=sqrt(eklcp*2./EMC)
				RANTMP=RANFF()
				KRAN=INT(10000*RANTMP)

C				do i=1,IA0
					iused(M)=KRAN
					pmod=vcmod*emC
					dpx=PX(M)-PXC/pcmod*pmod
					dpy=Py(M)-PyC/pcmod*pmod
					dpz=Pz(M)-PzC/pcmod*pmod
					PX(M)=PXC/pcmod*pmod
					PY(M)=PYC/pcmod*pmod
					PZ(M)=PZC/pcmod*pmod
C				enddo

				do i=1,np
					if(iused(i).NE.KRAN) THEN
					PX(i)=PX(i)-dPX
					PY(i)=PY(i)-dPy
					PZ(i)=PZ(i)-dPz
					ENDIF
				enddo
				Ipriority=1
				goto 4
			else
				Ipriority=0
				goto 4
			endif 
	ENDIF


        DO 40 MM=1,NP
          IF(M.EQ.MM) GOTO 40
          IF(IUSED(MM).NE.0) GOTO 40
		IF(IZ.EQ.IZ0 .AND. ISO(MM).EQ.1)  GOTO 40
		IF(IN.EQ.IN0 .AND. ISO(MM).EQ.-1) GOTO 40
		MTOT=EMC+EM(MM)
		XMM=X(MM)-XC
		YMM=Y(MM)-YC
		ZMM=Z(MM)-ZC
		PXMM=(EMC*PX(MM)-EM(MM)*PXC)/MTOT
		PyMM=(EMC*Py(MM)-EM(MM)*PyC)/MTOT
		PzMM=(EMC*Pz(MM)-EM(MM)*PzC)/MTOT

		DR=SQRT(XMM*XMM+YMM*YMM+ZMM*ZMM)
		DP=SQRT(PXMM*PXMM+PYMM*PYMM+PZMM*PZMM)
		IF(DR*DP.LE.HC0 .AND. DR.GE.1.0) THEN
			XC=(EM(MM)*X(MM)+EMC*XC)/MTOT
			YC=(EM(MM)*Y(MM)+EMC*YC)/MTOT
			ZC=(EM(MM)*Z(MM)+EMC*ZC)/MTOT
			PXC=PX(MM)+PXC
			PYC=PY(MM)+PYC
			PZC=PZ(MM)+PZC
			EMC=MTOT
			IF(ISO(MM).EQ.1) THEN
				IZ=IZ+1
			ELSEIF(ISO(MM).EQ.-1) THEN
				IN=IN+1
			ENDIF
			IA=IA+1
C			IT(MM)=1
			II(IA)=MM
		ENDIF

		IF(IZ.EQ.IZ0 .AND. IN.EQ.IN0) THEN
			icoll=0
			do k=1,IA0
				if(id(ii(k)) .le. 5000) then
					icoll=icoll+id(ii(k))-1
				else
					icoll=icoll+id(ii(k))-5001
				endif
			enddo
			if(icoll.eq.0) goto 4
			CALL ELCP(NPN,eklcp)
			IF(NPN.EQ.'4HE')
     &				ecoul=0.00144*(IZ1-2)*2/(1.12*(IA1-4)**.33333)
			IF(NPN.EQ.'3HE')
     &				ecoul=0.00144*(IZ1-2)*2/(1.12*(IA1-3)**.33333)
			IF(NPN.EQ.'3H')
     &				ecoul=0.00144*(IZ1-1)/(1.12*(IA1-3)**.33333)
			IF(NPN.EQ.'2H')
     &				ecoul=0.00144*(IZ1-1)/(1.12*(IA1-2)**.33333)

			eklcp=eklcp+eb-ECOUL

			if(eklcp.gt.0) then
				IF(NPN.EQ.'4HE') N4He=N4He+1
				IF(NPN.EQ.'3HE') N3He=N3He+1
				IF(NPN.EQ.'3H' ) N3H =N3H +1
				IF(NPN.EQ.'2H' ) N2H =N2H +1
c				print*,N4He,N3He,N3H,N2H,ID(1),nevent
				pcmod=sqrt(pxc*pxc+pyc*pyc+pzc*pzc)
				if(pcmod.le.1.e-8) pcmod=1.e-8
				vcmod=sqrt(eklcp*2./mtot)
				RANTMP=RANFF()
				KRAN=INT(10000*RANTMP)
				do i=1,IA0
					iused(ii(i))=KRAN
					pmod=vcmod*em(ii(i))
					dpx=dpx+PX(II(I))-PXC/pcmod*pmod
					dpy=dpy+Py(II(I))-PyC/pcmod*pmod
					dpz=dpz+Pz(II(I))-PzC/pcmod*pmod
					PX(II(I))=PXC/pcmod*pmod
					PY(II(I))=PYC/pcmod*pmod
					PZ(II(I))=PZC/pcmod*pmod
c					print*, ii(i),id(ii(i)),'nhe4',KRAN
				enddo
				do i=1,np
					if(iused(i).NE.KRAN) THEN
					PX(i)=PX(i)-dPX/(np-IA0)
					PY(i)=PY(i)-dPy/(np-IA0)
					PZ(i)=PZ(i)-dPz/(np-IA0)
					ENDIF
				enddo
				Ipriority=1
				goto 4
			else
c				print*, 'he4 fails', m,mm
				Ipriority=0
				goto 4
			endif 
		ENDIF


40	  continue
4	continue



	RETURN
	END




CCC********************************************CC	
C	 CALCULATE THE TOTAL ENERGY; WITH THE TE- C
C     RMS: ALPHA, BETA,SURFACE,SURFACE_ASY,SYM- C
C	METRY_VOLUME( WITH LINEAR DENSITY DEPEND- C
C	ENCE) AND COULOMB    ,2004.9.21  TIAN     C
C	 --------------------------------------	  C
C	 Modified by Li Ou to calculate energy    C
C	 of LCP      2013.6.4					  C
CCC********************************************CC	
      SUBROUTINE ELCP(NPN,eki)

	IMPLICIT NONE
      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMINT.FOR'

	CHARACTER*(*) NPN
	INTEGER I,J,IMIN,IMAX,NNUC
	REAL*8 AVPOT,EKI,AVEKI
	REAL*8 EALPHA,EBETA,ESURF,ESURF_ASY,EFMASS,ESYM,
     +	ECOU,ECOUEX
	REAL*8 ESYMENL,ESYMESKR,EMD
	REAL*8 AL,SAL,DR2,EX,GG
	INTEGER :: II(4)
	COMMON/LCPN/II

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 


	AVPOT=0.0D0
	EKI=0.0D0

		
	CALL ALPHA1L(NPN,EALPHA)
	CALL BETA1L(NPN,EBETA)
	CALL SURFL(NPN,ESURF)
	CALL SURF_ASYL(NPN,ESURF_ASY)
	esym=0.
	esymenl=0.
	esymeskr=0.

	IF(EOS.EQ.1.AND.GAMMAES.EQ.0) GOTO 9	! without symmetry energy
	IF(EOS.EQ.0.OR.EOS.EQ.-1) THEN	! linear symmetry nenergy
		CALL SYMVL(NPN,ESYM)
	ELSEIF(EOS.EQ.1) THEN		! nonlinear symmetery energy
		CALL SYMENLL(NPN,ESYMENL)
	ELSEIF(EOS.EQ.2) THEN		! Skyrme type symmetery energy
		CALL SYMESKRL(NPN,ESYMESKR)
	ENDIF
9	CALL TFL(NPN,EFMASS)
	IF(MDIFLAG.EQ.1) THEN
		CALL EMD1L(NPN,EMD)
	ELSE
		EMD=0.0
	ENDIF
	CALL COULOMBL(NPN,ECOU)
C	CALL COULEX(NPN,ECOUEX)	
      DO 8  I = IMIN, IMAX
c	EKI=EKI+(PX(I)*PX(I)+PY(I)*PY(I)+PZ(I)*PZ(I))/2./EM(I)
c	print*, eki
	EKI=EKI+sqrt(PX(II(I))*PX(II(I))+PY(II(I))*PY(II(I))
     +	+PZ(II(I))*PZ(II(I))
     +		+em(II(I))*em(II(I)))-EM(II(I))
c	print*, eki,'eki',i
c	print*, PX(II(I)),PY(II(I)),PZ(II(I)),em(II(I))
c	pause
8     CONTINUE  

	AVPOT =EALPHA+EBETA+ESURF+ESURF_ASY+
     +	ECOU+EFMASS+ESYM+ESYMESKR+esymenl+EMD  !+ECOUEX
      eki=avpot+eki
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
	SUBROUTINE ALPHA1L(NPN,EALPHA)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,IMIN,IMAX
	CHARACTER*(*) NPN
	REAL*8 EALPHA,ALPHA0

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 
	 
      ALPHA0 =0.5D0* ALPHA
      EALPHA=0.0D0
	DO 1  I = IMIN, IMAX
        EALPHA=EALPHA+ALPHA0*RHO(II(I))
1     CONTINUE      
      RETURN
	END 
CCC********************************************CCC
C     FOR THE BETA TERM IN THE ENERGY            C
CCC**********************************************C
      SUBROUTINE BETA1L(NPN,EBETA)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,IMIN,IMAX
	REAL*8 EBETA,BETA0
	CHARACTER*(*) NPN

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 

      BETA0 =  BETA/(GAMMA+1.)
      EBETA=0.0D0
	DO 2  I = IMIN, IMAX
	EBETA=EBETA+BETA0*RHO(II(I))**GAMMA
2     CONTINUE      
      RETURN
	END 
CCC**********************************************CCC
C	 FOR THE SURFACE TERM IN THE ENERGY          C
CCC***********************************************CC
	SUBROUTINE SURFL(NPN,ESURF)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,IMIN,IMAX
	REAL*8 ESURF
	CHARACTER*(*) NPN

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 
	

      ESURF=0.0D0 
	DO 3  I = IMIN, IMAX
	ESURF=ESURF+0.5*GSUR*GRA(II(I))
3     CONTINUE      
      RETURN
	END 
CCC**********************************************CCC
C	 FOR THE SURFACE ASY TERM IN THE ENERGY      C
CCC***********************************************CC
	SUBROUTINE SURF_ASYL(NPN,ESURF_ASY)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,J,IMIN,IMAX
	REAL*8 ESURF_ASY,DR2,EX,GG
	REAL*8 AL,SAL
	CHARACTER*(*) NPN

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 
	
      ESURF_ASY=0.0D0 
	DO 3  I = IMIN, IMAX
		DO 4 J=I+1,NP
		AL=2.*(SL(II(I))+SL(J))
		SAL=(PI*AL)**1.5D0*RHP0
		DR2=(X(II(I))-X(J))*(X(II(I))-X(J))+(Y(II(I))-Y(J))
     +		*(Y(II(I))-Y(J))+(Z(II(I))-Z(J))*(Z(II(I))-Z(J))
		EX=DEXP(-DR2/AL)/SAL
		GG=(6.D0/AL-4.*DR2/(AL**2) )
		ESURF_ASY=ESURF_ASY+0.5*GSURASY*ISO(II(I))*ISO(J)*EX*GG
   4		CONTINUE
3     CONTINUE      
      RETURN
	END 

CCC********************************************C
C     FOR THE VOLUME SYMMETERY ENERGY TERM   **C
C	 WITH THE LINEAR DENSITY DEPENDENT     **C
CCC********************************************C
      SUBROUTINE SYMVL(NPN,ESYM)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,J,IMIN,IMAX
	REAL*8 ESYM,SYMT,FSYM
	CHARACTER*(*) NPN

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 

      SYMT=CS*0.5
      ESYM=0.0D0 

      DO 21  I = IMIN, IMAX
			ESYM=ESYM+SYMT*RHONP(II(I))
21	CONTINUE

      RETURN
	END 
CCC***********************************************CCC
	
	SUBROUTINE COULOMBL(NPN,ECOU)
	IMPLICIT NONE
	INTEGER :: II(4)
	COMMON/LCPN/II
      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'ETABLE.FOR'

	INTEGER I,J,IMIN,IMAX,IDR
	REAL*8 ECOU,DR2,COU
	DIMENSION COU(500)
	CHARACTER*(*) NPN

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 
	
	DO 11  I = IMIN, IMAX
       COU(II(I))=0.
11     CONTINUE
      
	DO 22  I = IMIN, IMAX
        DO 33  J = I+1,NP

          DR2=(X(II(I))-X(J))*(X(II(I))-X(J))+
     *		(Y(II(I))-Y(J))*(Y(II(I))-Y(J))+
     *      (Z(II(I))-Z(J))*(Z(II(I))-Z(J))
                      
	    IDR=DNINT((DSQRT(DR2))*1000.)		      ! FOR COULOMB
	    IF(DSQRT(DR2).GE.60)IDR=60000
	    IF(DSQRT(DR2).LT.0.001)IDR=2

          IF(ISO(II(I)).EQ.ISO(J).AND.ISO(II(I)).EQ.1)THEN
          COU(II(I))=COU(II(I))+COULPOT(IDR)
          COU(J)=COU(J)+COULPOT(IDR)
          ELSE 
          COU(II(I))=COU(II(I))
          COU(J)=COU(J)
          ENDIF
  33   CONTINUE
22    CONTINUE
      
      ECOU=0.0D0 
	DO 6  I = IMIN, IMAX
	ECOU=ECOU+0.5*COU(II(I))
6     CONTINUE      
      RETURN
	END 
CCC*****************************************************CCC
C
CCC*****************************************************CCC
	SUBROUTINE COULEXL(NPN,ECOUEX)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,IMIN,IMAX
	REAL*8 ECOUEX,CEX
	CHARACTER*(*) NPN
      
	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 
		
      CEX=-3/4.*0.00144*(3./PI)**0.333
      ECOUEX=0.0D0 
	DO 7  I = IMIN, IMAX
	ECOUEX=ECOUEX+CEX*(RHP0*RHOP(II(I)))**0.3333
7     CONTINUE      
      RETURN
	END         


      SUBROUTINE TFL(NPN,EFMASS)   
	IMPLICIT NONE
	
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,IMIN,IMAX
	CHARACTER*(*) NPN
	REAL*8 EFMASS


	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 


      EFMASS=0. 
	DO 5  I = IMIN, IMAX
	EFMASS=EFMASS+GTAU*RHO(II(I))**ETA	 
5     CONTINUE      
      RETURN
	END 


	SUBROUTINE EMD1L(NPN,EMD)

	IMPLICIT NONE
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
      include 'COMINT.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,J,IMIN,IMAX
	CHARACTER*(*) NPN
	REAL*8 EALPHA,EMD0,EMD
	REAL*8 AL,SAL,EX,DR2,DP2

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 


	EMD0=0.00157

	EMD=0
	DO I=IMIN,IMAX
		DO J=I+1,NP
		AL=2.*(SL(II(I))+SL(J))
		SAL=(PI*AL)**1.5D0*RHP0
		DR2=(X(II(I))-X(J))*(X(II(I))-X(J))
     +		+(Y(II(I))-Y(J))*(Y(II(I))-Y(J))
     +		+(Z(II(I))-Z(J))*(Z(II(I))-Z(J))
		DP2=(PX(II(I))-PX(J))*(PX(II(I))-PX(J))
     +		+(PY(II(I))-PY(J))*(PY(II(I))-PY(J))
     +		+(PZ(II(I))-PZ(J))*(PZ(II(I))-PZ(J))

		EX=DEXP(-DR2/AL)/SAL
		EMD=EMD+EMD0*(LOG(1.0+500*DP2))**2*EX

		ENDDO
	ENDDO

	RETURN
	END

CCCCC*************************************************CCC
C	THIS SUBROUTINE IS DESIGNED FOR SYMMETRY ENERGY	  C
C	WITH THE DIFFERENT DENSITY DEPENDENT.			  C
CCCCC                YINGXUN ZHANG, --CIAE,DNP;	2004.9C
      SUBROUTINE SYMENLL(NPN,ESYMENL)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,IMIN,IMAX
	REAL*8 ESYMENL
	CHARACTER*(*) NPN

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 


      ESYMENL=0.0D0
	DO 2  I = IMIN, IMAX
	ESYMENL=ESYMENL+CS/2.D0*RHO(II(I))**GAMMAES*RHON_P(II(I))**2
2     CONTINUE     
      RETURN
	END 

CCCCC************************************************CCCC
C	THIS SUBROUTINE IS DESIGNED FOR THE SYMMMETRY     C
C	ENERGY OBTAINED WITH THE DIFFERENT SKYRME INTERA- C
C	CTION.			YINGXUN ZHANG,CIAE,DNP, 2004.9.	  C
CCCCC************************************************CCCC
      SUBROUTINE SYMESKRL(NPN,ESYMESKR)
	IMPLICIT NONE

      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'COMINT.FOR'
	INCLUDE 'INPUTS.FOR'
	INTEGER :: II(4)
	COMMON/LCPN/II
	INTEGER I,IMIN,IMAX
	REAL*8 ESYMESKR
	REAL*8 SYMA1,SYMA2,SYMA3
	CHARACTER*(*) NPN

	IF(NPN.EQ.'4HE')THEN
      IMIN=1
      IMAX=4
	ELSEIF(NPN.EQ.'3HE')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'3H')THEN
      IMIN=1
      IMAX=3
	ELSEIF(NPN.EQ.'2H')THEN
      IMIN=1
      IMAX=2
	ELSEIF(NPN.EQ.'1H')THEN
      IMIN=1
      IMAX=1
      END IF 


	SYMA1=-TT0/4.*(SKX0+0.5)*0.001*RHP0
	SYMA2=-TT3/24.*(SKX3+0.5)*0.001*RHP0**GAMMA
	SYMA3=3/40.*(3.*PI**2/2.)**0.66667*RHP0**1.66667*
     +	( 5/9.*(TT1*SKX1+2.*TT1+TT2*SKX2+2.*TT2)
     +	+10./9*(2.*TT2*SKX2+TT2-2.*TT1*SKX1-TT1) )*0.001

      ESYMESKR=0.0D0
	DO 2  I = IMIN, IMAX
	ESYMESKR=ESYMESKR+(SYMA1*RHO(II(I))+SYMA2*RHO(II(I))**GAMMA
     +		+SYMA3*RHO(II(I))**1.6667)*RHON_P(II(I))**2
2     CONTINUE      
      RETURN
	END 
CCC**************************************************CCC

		


CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
      FUNCTION RANFF()
      implicit real*8 (a-h,o-z)

      COMMON/RANN/III(3)
      CALL RANZ(RANFW)
      RANFF=RANFW
      RETURN
      END
!!!!!!!!!!!!
	subroutine ranZ(ranfw)
	implicit real*8 (a-h,o-z)
	common/rann/iii(3)
	m=iii(1)
	n=iii(2)
	m=973*M+1
	M=M-M/1594323*1594323 
	N=769*N+1
      n=n-n/2097152*2097152
	RANfw=6.27225E-7*M+4.76837E-7*N
	iii(1)=m
	iii(2)=n
	IF(RANfw.GT.1.0)ranfw=ranfw-1.0
	IF(RANfw.LT.0.0)ranfw=ranfw+1.0
	return
	END