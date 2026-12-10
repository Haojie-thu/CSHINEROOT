	SUBROUTINE	sample(RMSP,RMSPP,RMSPN, RMST,RMSTP,RMSTN,etot)

	implicit none       
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
	INCLUDE 'COMCOLLI.FOR'

      real*8 xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT
	COMMON/MCSYS/ xcPT,ycPT,zcPT,XCP,YCP,ZCP,XCT,YCT,ZCT

	INTEGER IO,I,J
	REAL*8 X1,Y1,Z1,RRR1,RRR2,RRR1p,RRR1n,RRR2p,RRR2n,DR1,DR2
	REAL*8 RMSP,RMSPP,RMSPN, RMST,RMSTP,RMSTN, AVPOT,AVEKI,ETOT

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
		  CALL POTEGY(AVPOT,AVEki,PANDT)
		  ETOT=AVPOT+AVEKI
c	print*, 'RMSPP',RMSPP,'RMSPN',RMSPN
C	PAUSE

	end