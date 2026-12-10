
c-------------------------------------------------------------------------
c      Authors : The QMD collaboration 
c				
c                Zhuxia Li, Kai Zhao, Yingxun Zhang, Xizhen Wu @ CIAE
c                Li Ou, Ning Wang @ Guangxi Normal University
c                JunLong Tian @ Anyang normal university
c                Qingfeng Li @ Huzhou teacher school
c                
c
cc    contact address:
cc
cc                     only.ouli@gmail.com
cc
	program qmdml
C--------------------------------------------------------------------------
c               
c This is the main module of {\tt qmd}. It servers as a connection between
c the initialization, the propagation (including the real part of the 
c optical potential) and the collision term (imaginary part of the optical
c potential).
C--------------------------------------------------------------------------

	IMPLICIT NONE
      INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMINT.FOR'
	INTEGER :: II(500)
	COMMON/LCPN/II
	INTEGER EVENT,KT,I,ITIME,IK,j,ntseed
	REAL*8 AVPOT,AVEKI
	REAL*8 XTMP,RAN2,RANF,RRA
	REAL*8 RMSP,RMSPP,RMSPN,RMST,RMSTP,RMSTN
	REAL*8 RMSPp0, RMSpn0,DRMS0,rmsp0
	Real*8 etot,etot0
	real*8 erro,erromax
	real*8 px0,py0,pz0
	real*8 x0,y0,z0,rhot(-50:50,-50:50),ix,iz,rhotn(0:150)
	REAL*8 AL,SAL,DR2,EX,GG
	INTEGER MIST0

	real*8 bx,by,b2,bbuu

	REAL*8 ranpr,ranpr0,sampletag
      COMMON/randpr/ranpr,ranpr0,sampletag
!	OPEN(6,FILE='SEED.DAT',STATUS='OLD')
	open(8,FILE='SEED_temp.DAT',STATUS='unknown')
	OPEN(unit=1001,FILE='1stcollsion.DAT')
	open(1111,file='erro.dat',status='unknown')
	OPEN(unit=1011,FILE='bvalue.DAT')
	OPEN(unit=255,FILE='rhot.DAT')
	CALL INPUT

	I_SEED=is0
	ntseed=50
	RMSTAR=0.82*NTA**0.33333+0.58

	if(rc0.eq.0) RC0=RMSTAR
	RC0=1.4*NTA**.333333
c	DC0=2.3
c	PRINT*, is0
c	pause
	CALL U_INIT
	
	IB0=0
c	DO 10 BVALUE=BMIN,BMAX,DB
c	REWIND(6)
	IB0=IB0+1	
c	CALL CPU_TIME(time0)
c	CALL GUI
	CALL LAB2MC

	j=1

		DO 20 EVENT=1,NRUNS

C	------------------------------------------------------------------
C	ADD BY ONLY FOR SAMPLE  2005.1.18

!	print*, 'erromax=',erromax
	erromax=0.0
c	-------------------------------------------------------------------
	px0=0.
	py0=0.
	pz0=0.
		NEVENT=EVENT


!10100		READ(6,*) I_SEED
c 		IF(I_SEED.EQ.0) THEN 
c 			REWIND(6) 
c 			GOTO 10100
c 		ENDIF
 		IF(BMIN.EQ.BMAX) THEN
           BVALUE=BMIN
 		ELSE
           BVALUE = sqrt( max( 0.0, 
     &               bmin**2 + ( bmax**2 - bmin**2 ) * RAN2(is0) ) )

! 110	    BX=1.0-2.0*RAN(I_SEED)
! 		BY=1.0-2.0*RAN(I_SEED)
! 		B2=BX*BX+BY*BY
! 		IF(B2.GT.1.0) GO TO 110	

! 					BVALUE = bmin+SQRT(B2)*(BMax-Bmin)		
c111	    BX=1.0-2.0*RAN(I_SEED)
c		BY=1.0-2.0*RAN(I_SEED)
c		B2=BX*BX+BY*BY
c		IF(B2.GT.1.0) GO TO 111	
c		Bbuu=Bmin + SQRT(B2)*(BMax-Bmin)	
		ENDIF
	write(*,'(A4,x,i8,5x,A3,x,f8.5,x,A8,i8)'), 'NEV:',NEVENT,
     &	'B:',BVALUE,'iseed:',I_SEED
      write(1011,'(i8,x,f12.5,i8)'), nevent,bvalue,I_SEED
c      write(*,'(i4,x,f12.6)'), nevent,bvalue
	if (npr.ne.2 .and. nta.ne.2) goto 113
	if (nevent.gt.1) goto 113
	sampletag=0.0   ! to obtain good deuteron
	do 111 ranpr=1.0,0.1,-0.01
c	print*, 'ranpr',ranpr
		CALL INITXP(MIST0)
c		CALL INITXP
c		IF(MIST0.GT.50000) GOTO 10100   ! BY ONLY 2005.1.24

		CALL PROPINIT

		IDUM0=-I_SEED
		XTMP=RAN2(IDUM0)
c	pause
			DO 30 KT=1,NTseed
c	print*, nevent,kt
c	print*, 	px0,py0,pz0
c	pause
c			PRINT*," KT IS :", KT
			KTIME=KT
			IF(COL.EQ.0) CALL UPDT0
			IF(COL.NE.0) THEN
				CALL UPDT0
				CALL RCOLL
			ENDIF
			if(LCPFLAG.eq.1) call lcp0
c	print*, kt, sqrt((x(1)-x(2))**2+(y(1)-y(2))**2+(z(1)-z(2))**2)
	DO 5 I=1,NP
	px0=px0+px(i)
	py0=py0+py(i)
	pz0=pz0+pz(i)
5     CONTINUE
c	if (SOQ.eq.0) goto 40    
C	----------------------------------------------- BY ONLY 2005.1.18
		  CALL POTEGY(AVPOT,AVEki,Proj)
		  ETOT=AVPOT+AVEKI
c	drms0=-0.04+1.01*(npr-2.*nzpr)/npr
c	print*, drms0
	call sample(RMSP,RMSPP,RMSPN, RMST,RMSTP,RMSTN,etot)
	if (kt.eq.1) then
		rmspp0=rmspp
		rmspn0=rmspn
		rmsp0=rmsp
		write(1111,*) nevent,rmspn-rmspp
c		if((rmspn-rmspp).lt.0.17.or.
c     +		(rmspn-rmspp).gt.0.21) then
c			write(8,'(3I)') i_seed,kt,2
c			goto 20
c		end if
c	pause
	end if


c	if(abs(etot+progeb)*1000.gt.0.5) then
c	write(8,'(3I)') i_seed,kt,0
c	CALL CPU_TIME(time2)
c	IF(TIME2-TIME1.GE.60) THEN
c	TIME1=TIME2
c	CALL GUI
c	ENDIF
c	goto 20
c	end if
c	print*, rmsp,rmsp0,kt
c	if (abs((rmspp-rmspp0)/rmspp0).Gt.0.05.or.
c    +		abs((rmspn-rmspn0)/rmspn0).Gt.0.05)then
C	if (abs((rmsp-rmsp0)/rmsp0).Gt.0.05)then
	if (abs(rmsp-rmsp0).Gt.0.5)then
c	write(8,'(3I)') i_seed,kt,1
	goto 111
	elseif (abs(rmsp-rmsp0).lt.-0.5)then
c	write(8,'(3I)') i_seed,kt,2
c	print*, kt,abs((rmsp-rmsp0)/rmsp0*100),
c     +	abs((-etot-PROGEB)/PROGEB*100)
c	CALL CPU_TIME(time2)
c	IF(TIME2-TIME1.GE.60) THEN
c	TIME1=TIME2
c	CALL GUI
c	ENDIF
	goto 111
	end if

c40			CALL OUTPUT(IOFILE)
c	pause



   30			CONTINUE


c	write(1111,'(1x,i6,1x,f12.6)')  ,i_seed,100*erromax

c	if (erromax.le.0.05) then
c		j=j+1
c		print*, 'Good Seed!     Erro:' !,erromax*100,'%'
	write(8,'(3I,f12.8)') i_seed,kt,3,ranpr
	ranpr0=ranpr
c		print*,i_seed,kt,3,ranpr
	goto 113
c	  else
c		write(*,*) 'Bad  Seed!     Erro:' !,erromax*100,'%'

c	end if
c	if(mod(nevent,20).eq.0) 	
c     + print*, '--------------Select/Total--------------',j, '/', Nevent
c	--------------------------------------------------------- 2005.1.24
c	PRINT*," NEV=  :",NEVENT

c	WRITE(2,'(F12.6,X,I6)') BVALUE,NEVENT
c	CALL CPU_TIME(time2)
c	IF(TIME2-TIME1.GE.60) THEN
c	TIME1=TIME2
c	CALL GUI
c	ENDIF
111	continue

113	if (SOQ.eq.1) goto 112 
	sampletag=1.0

		CALL INITXP(MIST0)
c		CALL INITXP
c		IF(MIST0.GT.50000) GOTO 10100   ! BY ONLY 2005.1.24

		CALL PROPINIT

		IDUM0=-I_SEED
		XTMP=RAN2(IDUM0)

		DO 301 KT=1,1000
			ITIME=KT
			IF(COL.EQ.0) CALL UPDT0
			IF(COL.NE.0) THEN
				CALL UPDT0
				CALL RCOLL
			ENDIF
			if(LCPFLAG.eq.1) call lcp0

c			print*, itime
c401			CALL OUTPUT(IOFILE)
		do i=1,np
			if(i.le.npr) then
				if(id(i).gt.1) then
					print*, itime,i,id(i)
					write(1001,"(3I8)") itime,i,id(i)
					goto 302
				endif
			endif
	    enddo

  301  CONTINUE

302			DO 300 KT=1,NT
c	print*, nevent,kt,kt+itime
c	print*, 	px0,py0,pz0
c	pause
c			PRINT*," KT IS :", KT
			KTIME=KT
			IF(COL.EQ.0) CALL UPDT0
			IF(COL.NE.0) THEN
				CALL UPDT0
				CALL RCOLL
			ENDIF
			if(LCPFLAG.eq.1) call lcp0
c	print*, kt, sqrt((x(1)-x(2))**2+(y(1)-y(2))**2+(z(1)-z(2))**2)

40			CALL OUTPUT(IOFILE)


	if(kt.eq.nT) then 


	do x0=-5,5,0.2
	ix=nint(x0/0.2)
	do z0=-5,5,0.2
	iz=nint(z0/0.2)
c		rhot=0.
      DO 2  I = 1, 2
       
		AL=2*(SL(I)+SL(J))
		SAL=(PI*AL)**1.5*RHP0

		DR2=(X(I)-X0)*(X(I)-X0)+(Y(I))*(Y(I))+
     *      (Z(I)-Z0)*(Z(I)-Z0)
          EX = DEXP(-DR2/AL)/SAL
          RHOt(iz,ix) = RHOt(iz,ix)  + EX

2	CONTINUE
c	write(255,'(3f12.6)') z0,x0,rhot
	enddo
	enddo

	x0=0
	y0=0
	do z0=0,15,0.1
		iz=nint(z0/0.1)
		do i=1,np
		SAL=(2*PI*sl(i))**1.5
			DR2=(X(I)-X0)*(X(I)-X0)+(Y(I)-y0)*(Y(I)-y0)+
     *      (Z(I)-Z0)*(Z(I)-Z0)
     	EX = DEXP(-DR2/2/sl(i))/SAL
          RHOtn(iz) = RHOtn(iz)  + EX
		enddo

	enddo
	endif

  300			CONTINUE

112	continue
				          
    		I_SEED=I_SEED+1
  20		CONTINUE

	do iz=-25,25
	do ix=-25,25
c	write(255,'(3f12.6)') iz*0.2,ix*0.2,rhot(iz,ix)/float(nruns)
	enddo
	enddo
	
	do iz=0,150
	write(255,'(3f12.6)') iz*0.1,rhotn(iz)/float(nruns)
	enddo	

10	CONTINUE
c	BVALUE=-1
c	CALL GUI
	END
