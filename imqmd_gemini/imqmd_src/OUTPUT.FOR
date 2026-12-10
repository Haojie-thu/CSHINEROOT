!************************************************************************
!
!************************************************************************
	SUBROUTINE	OUTPUT(IO)

	implicit none       
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMCOLLI.FOR'

      real*8 xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT
	COMMON/MCSYS/ xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT

	INTEGER IO,I,J
	REAL*8 X1,Y1,Z1,RRR1,RRR2,DR1,DR2
	REAL*8 RMSP, RMST, AVPOT,AVEKI,ETOT
	REAL*8 RRR1P,RRR1N,RRR2P,RRR2N
	REAL*8 RMSPP,RMSPN,RMSTP,RMSTN
	REAL*8 AL,SAL,AVRHO,TMPRHO,ANGLE
	INTEGER IX,IZ
	REAL*8 STR
	DIMENSION STR(9),AVRHO(500),TMPRHO(500),ANGLE(500)

	REAL*8 Xx,Yy,Zz,ex,rhoc,dtrc
	dimension rhoc(-25:25,-30:30,5)

CCC************************************************CCC
C	IN ORDER TO CHECK THE CONSERVATION OF THE MOM- C
C	ENTUM .                                        C
CCC************************************************CCC

	IF(IO.EQ.80) THEN !.AND.KTIME.EQ.NT
		call Mcenter

CCC************************************************CCC
C	GIVE THE RMS  OF THE PROJECTILE AND TARGET     C
CCC************************************************CCC
		RRR1=0.D0
		RRR2=0.D0
		RRR1P=0.D0
		RRR1N=0.D0
		RRR2P=0.D0
		RRR2N=0.D0		  			
		DO 773,I=1,NP
		IF(I.LE.NPR) THEN
			x1=x(i)-xcP
			y1=y(i)-ycP
			z1=z(i)-zcP
			dr1=x1**2+y1**2+z1**2+3*SL(I)
			RRR1=RRR1+dr1
			IF(ISO(I).EQ.1) THEN
				RRR1P=RRR1P+DR1
			ELSE
				RRR1N=RRR1N+DR1
			ENDIF
		ELSE
			x1=x(i)-xcT
			y1=y(i)-ycT
			z1=z(i)-zcT
			dr2=x1*x1+y1*y1+z1*z1+3*SL(I)
			RRR2=RRR2+dr2
			IF(ISO(I).EQ.1) THEN
				RRR2P=RRR2P+DR2
			ELSE
				RRR2N=RRR2N+DR2
			ENDIF
		ENDIF
773	    CONTINUE

	    
		if(nzpr.ne.0)RMSPP=dsqrt(RRR1P/float(nzpr))
		if((npr-nzpr).ne.0)RMSPN=dsqrt(RRR1N/float(npr-nzpr))
		if(nzta.ne.0)RMSTP=dsqrt(RRR2P/float(nzta))
		if((nta-nzta).ne.0)RMSTN=dsqrt(RRR2N/float(nta-nzta))
		if(npr.ne.0)RMSP=dsqrt(RRR1/float(npr))
		if(nta.ne.0)RMST=dsqrt(RRR2/float(nta))
		  CALL POTEGY(AVPOT,AVEki,PANDT)
		  ETOT=AVPOT+AVEKI
c	print*, 'output',etot
c		WRITE(80,101) KTIME,XCPT,YCPT,ZCPT,XCP,YCP,ZCP,
c     +	     	XCT,YCT,ZCT,ETOT,RMSP,rmspp,rmspn,RMST,rmstp,rmstn
		WRITE(80,101) KTIME,RMSP,rmspp,rmspn,rmspn-rmspp,etot*1000,nevent

101		format(1x,i4,5F12.6,i4)	
CCC************************************************CCC
C
CCC************************************************CCC
	ELSEIF(IO.EQ.81.AND.MOD(KTIME,DOUT).EQ.0) THEN
     		WRITE(81,'(X,I5,6X,I6,8X,I6,6X,I6,8X,I6)') 
     +		KTIME,NCOLL,NCOLLPSE,NBLOCK,NBLOCKPSE
CCC************************************************CCC
C
CCC************************************************CCC
	ELSEIF(IO.EQ.82.AND.MOD(KTIME,DOUT).EQ.0) THEN
		AVRHO=0.D0
		TMPRHO=0.D0
		ANGLE=0.D0
		DO I=1,NP
			DO J=I+1,NP
			AL=2*(SL(I)+SL(J))
			SAL=(PI*AL)**1.5
			DR2=(X(I)-X(J))*(X(I)-X(J))+(Y(I)-Y(J))*(Y(I)-Y(J))
     +			+(Z(I)-Z(J))*(Z(I)-Z(J))
			AVRHO(I)=AVRHO(I)+EXP(-DR2/AL)/SAL
			AVRHO(J)=AVRHO(J)+EXP(-DR2/AL)/SAL
			ENDDO
		AVRHO(I)=AVRHO(I)+1./SAL
C		TMPRHO(I)=AVRHO(I)
			IF(Z(I).GT.0.AND.X(I).GT.0) THEN
			ANGLE(I)=DATAN(X(I)/Z(I))			
			ELSEIF(Z(I).LT.0.D0) THEN
			ANGLE(I)=DATAN(X(I)/Z(I))+PI
			ELSEIF(Z(I).GT.0.AND.X(I).LT.0) THEN
			ANGLE(I)=DATAN(X(I)/Z(I))+2.*PI
			ENDIF
		TMPRHO(I)=ANGLE(I)		
		ENDDO
C		CALL QUICK_SORT(AVRHO,NP,1,NP)
C		CALL QUICK_SORT(ANGLE,NP,1,NP)
		DO I=1,NP
				WRITE(82,'(7F12.6,2I5)') 
     +			 		X(I),Y(I),Z(I),PX(I),PY(I),PZ(I),
     +			EM(I),ISO(I),ID(I)
		ENDDO


CCC************************************************CCC
C
CCC************************************************CCC
	ELSEIF(IO.EQ.83) THEN				!! MODIFY BY ONLY 2005.9.5
c	print*, io
	IF(MOD(KTIME,DOUT).EQ.0) 
     +	WRITE(81,'(X,I5,6X,I6,8X,I6,6X,I6,8X,I6)') 
     +		KTIME,NCOLL,NCOLLPSE,NBLOCK,NBLOCKPSE
     
	IF(KTIME.EQ.NT) THEN
		WRITE(83,'(F12.6,6I6,2F12.6)') 
     +		BVALUE,CTIME,COLPRO,NPPE,NPNE,NPPI,NPNI,RHOCOL1,SCOL1
		WRITE(82,'(I6,2F12.6,2I6)') -1,-1.0,-1.0,-1,-1
	ENDIF
c	IF(KTIME.EQ.TRC2) THEN
c			call Mcenter
c			  CALL POTEGY(AVPOT,AVEki,PANDT)
c		  ETOT=AVPOT+AVEKI
c	print*, progeb*1000
c	PRINT*, avpot*1000,aveki*1000,(avpot+aveki+progeb)*1000
c	WRITE(80,*) ETOT,ETOT+PROGEB
c	ENDIF	   
      IF(KTIME.EQ.TRC1) THEN

			DO 331 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(91,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
331		    continue
		ENDIF

	   IF(KTIME.EQ.TRC2) THEN

			DO 332 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(92,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
332		    continue
		ENDIF

	   IF(KTIME.EQ.TRC3) THEN

			DO 333 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(93,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
333		    continue
		ENDIF

	   IF(KTIME.EQ.TRC4) THEN

			DO 334 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(94,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
334		    continue
		ENDIF

	   IF(KTIME.EQ.TRC5) THEN

			DO 335 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(95,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
335		    continue
		ENDIF

	   IF(KTIME.EQ.TRC6) THEN

			DO 336 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(96,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
336		    continue
		ENDIF

	   IF(KTIME.EQ.TRC7) THEN

			DO 337 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(97,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
337		    continue
		ENDIF

	   IF(KTIME.EQ.TRC8) THEN

			DO 338 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(98,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
338		    continue
		ENDIF

	   IF(KTIME.EQ.TRC9) THEN

			DO 339 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(99,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
339		    continue
		ENDIF


	   IF(KTIME.EQ.TRC10) THEN

			DO 340 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(100,REC=(J+(I-1)*9)+(NEVENT-1)*NP*9+
     +				(IB0-1)*NRUNS*NP*9 ) STR(J)
				ENDDO
340		    continue
		ENDIF
		
CCC************************************************CCC
C	ADDED BY ONLY 2012.12.30
C	FOR CONTOUR PLOTS DRAWING
CCC************************************************CCC
c	ELSEIF(IO.EQ.84.AND.MOD(KTIME,DOUT).EQ.0) THEN
	ELSEIF(IO.EQ.84) THEN
	dtrc=1
	IF(KTIME.eq.trc1) THEN
	do xx=-25,25,2
c		do yy=-25,25,1

			do zz=-30,30,2
	yy=0.
c	RHO=0.  
		DO 341  J = 1,np
     
		AL=2*SL(J)
		SAL=(PI*AL)**1.5

		DR2=(Xx-X(J))*(Xx-X(J))+(Yy-Y(J))*(Yy-Y(J))+
     *      (Zz-Z(J))*(Zz-Z(J))
          EX = DEXP(-DR2/AL)/SAL
          RHOc(xx,zz,1) = RHOc(xx,zz,1)+ EX
                         	 
341		CONTINUE

c	pause
c	enddo
	enddo
	enddo

	endif

	IF(KTIME.eq.trc2) THEN
	do xx=-25,25,2
c		do yy=-25,25,1

			do zz=-30,30,2
	yy=0.
c	RHO=0.  
		DO 342  J = 1,np
     
		AL=2*SL(J)
		SAL=(PI*AL)**1.5

		DR2=(Xx-X(J))*(Xx-X(J))+(Yy-Y(J))*(Yy-Y(J))+
     *      (Zz-Z(J))*(Zz-Z(J))
          EX = DEXP(-DR2/AL)/SAL
          RHOc(xx,zz,2) = RHOc(xx,zz,2)+ EX
                         	 
342		CONTINUE
c	write(52,'(3f16.8,x,i3)') zz,xx,rho,ktime
c	pause
c	enddo
	enddo
	enddo
	endif

	IF(KTIME.eq.trc3) THEN
	do xx=-25,25,2
c		do yy=-25,25,1

			do zz=-30,30,2
	yy=0.
c	RHO=0.  
		DO 343  J = 1,np
     
		AL=2*SL(J)
		SAL=(PI*AL)**1.5

		DR2=(Xx-X(J))*(Xx-X(J))+(Yy-Y(J))*(Yy-Y(J))+
     *      (Zz-Z(J))*(Zz-Z(J))
          EX = DEXP(-DR2/AL)/SAL
          RHOc(xx,zz,3) = RHOc(xx,zz,3)+ EX
                         	 
343		CONTINUE
c	write(53,'(3f16.8,x,i3)') zz,xx,rho,ktime
c	pause
c	enddo
	enddo
	enddo
	endif

	IF(KTIME.eq.trc4) THEN
	do xx=-25,25,2
c		do yy=-25,25,1

			do zz=-30,30,2
	yy=0.
c	RHO=0.  
		DO 344  J = 1,np
     
		AL=2*SL(J)
		SAL=(PI*AL)**1.5

		DR2=(Xx-X(J))*(Xx-X(J))+(Yy-Y(J))*(Yy-Y(J))+
     *      (Zz-Z(J))*(Zz-Z(J))
          EX = DEXP(-DR2/AL)/SAL
          RHOc(xx,zz,4) = RHOc(xx,zz,4)+ EX
                         	 
344		CONTINUE
c	write(54,'(3f16.8,x,i3)') zz,xx,rho,ktime
c	pause
c	enddo
	enddo
	enddo
	endif

	IF(KTIME.eq.trc5) THEN
	do xx=-25,25,2
c		do yy=-25,25,1

			do zz=-30,30,2
	yy=0.
c	RHO=0.  
		DO 345  J = 1,np
     
		AL=2*SL(J)
		SAL=(PI*AL)**1.5

		DR2=(Xx-X(J))*(Xx-X(J))+(Yy-Y(J))*(Yy-Y(J))+
     *      (Zz-Z(J))*(Zz-Z(J))
          EX = DEXP(-DR2/AL)/SAL
          RHOc(xx,zz,5) = RHOc(xx,zz,5)+ EX
                         	 
345		CONTINUE
c	write(55,'(3f16.8,x,i3)') zz,xx,rho,ktime
c	pause
c	enddo
	enddo
	enddo
	endif

		IF(KTIME.EQ.nt .and. nEVENT.eq.NRUNS) then
	do xx=-25,25,2
c		do yy=-25,25,1

			do zz=-30,30,2
	write(51,'(3f16.8,x,i3)') zz,xx,rhoc(xx,zz,1)/float(NRUNS),trc1
	write(52,'(3f16.8,x,i3)') zz,xx,RHOc(xx,zz,2)/float(NRUNS),trc2
	write(53,'(3f16.8,x,i3)') zz,xx,RHOc(xx,zz,3)/float(NRUNS),trc3
	write(54,'(3f16.8,x,i3)') zz,xx,RHOc(xx,zz,4)/float(NRUNS),trc4
	write(55,'(3f16.8,x,i3)') zz,xx,RHOc(xx,zz,5)/float(NRUNS),trc5

	enddo
	enddo
	endif

CCC************************************************CCC
C	ADDED BY ONLY 2012.12.30
CCC************************************************CCC
	ELSEIF(IO.EQ.85) THEN
      IF(MOD(KTIME,DOUT).EQ.0) THEN
			DO 351 i=1,np

			STR(1)=X(I)
			STR(2)=Y(I)
			STR(3)=Z(I)
			STR(4)=PX(I)
			STR(5)=PY(I)
			STR(6)=PZ(I)
			STR(7)=EM(I)
			STR(8)=ISO(I)
			STR(9)=ID(I)

				DO J=1,9
				write(101,REC=(J+(I-1)*9)
     &				+(ktime/dout-1)*NP*9
     &				+(NEVENT-1)*NP*9*nt/dout
     &				+(IB0-1)*NRUNS*NP*9*nt/dout ) STR(J)
				ENDDO
351		    continue
		ENDIF

	ENDIF

	end
CCC************************************************************CC
C       center of mass for Projectile & target or total		  C	
C        2004.9.24  tian										  C	
CCC*************************************************************C
	subroutine MCENTER
	implicit none

	INCLUDE 'COMSTAND.FOR' 
	INCLUDE 'INPUTS.FOR'

      real*8 xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT
	COMMON/MCSYS/ xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT
	integer I0
	REAL*8 TOTMASS,TOTMASSP,TOTMASST

	    xcPT=0.
		ycPT=0.
		zcPT=0.

	    xcP=0.
		ycP=0.
		zcP=0.

	    xcT=0.
		ycT=0.
		zcT=0.

	TOTMASS=DBLE((NZPR+NZTA)*EM(NZPR)+
     +	(NP-NZPR-NZTA)*EM(NZPR+1))
	TOTMASSP=DBLE((NZPR)*EM(NZPR)+
     +	(NPR-NZPR)*EM(NZPR+1))
	TOTMASST=DBLE((NZTA)*EM(NZPR)+
     +	(NTA-NZTA)*EM(NZPR+1))


	Do 817 I0=1,NP
		IF(I0.LE.NPR) THEN
		xcP=xcP+EM(I0)*x(i0)/TOTMASSP
		ycP=ycP+EM(I0)*y(i0)/TOTMASSP
		zcP=zcP+EM(I0)*z(i0)/TOTMASSP
		ELSE
		xcT=xcT+EM(I0)*x(i0)/TOTMASST
		ycT=ycT+EM(I0)*y(i0)/TOTMASST
		zcT=zcT+EM(I0)*z(i0)/TOTMASST
		ENDIF
		xcPT=xcPT+EM(I0)*x(i0)/TOTMASS
		ycPT=ycPT+EM(I0)*y(i0)/TOTMASS
		zcPT=zcPT+EM(I0)*z(i0)/TOTMASS
817	continue

	return
	end

CCC*********************************************CCC
                
