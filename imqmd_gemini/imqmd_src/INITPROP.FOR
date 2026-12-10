	subroutine propinit
	
	implicit none
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'

	INTEGER I
	REAL*8 R0PR,R0TA,RTHEPR,RTHETA,CTHETAPR,CTHETATA
	REAL*8 X0,X00,Z00,XMC0,ZMC0
	REAL*8 APX,APY,APZ,BPX,BPY,BPZ
	REAL*8 ATX,ATY,ATZ,BTX,BTY,BTZ
	REAL*8 RAN2 ,RANF,E1,MASSP,MASST,MASSTOT

	X00=BVALUE
      X0=X00/2.		                   

      if(NPR.ge.30)then
	  r0PR=1.180*float(NPR)**.333-0.60D0
	else if(NPR.lt.30)then
        r0PR=1.142*float(NPR)**.333-0.60D0
      endif
      if(NTA.ge.30)then
	  r0TA=1.180*float(NPR)**.333-0.60D0
	else if(NTA.lt.30)then
        r0TA=1.142*float(NPR)**.333-0.60D0
      endif
	
	
	NUOPTION=0.
	IF(NUOption.EQ.0) THEN
		RTHEPR=R0PR*(1+QDEFPR*0.631)
		RTHETA=R0TA*(1+QDEFTR*0.631)
	ELSEIF(NUOPtion.eq.1) THEN
		CTHETAPR=1.D0-2.D0*RAN2(IDUM0)
		CTHETATA=1.D0-2.D0*RAN2(IDUM0)

		RTHEPR=R0PR*(1+QDEFPR*0.3155*(3.*CTHETAPR**2-1))
		RTHETA=R0TA*(1+QDEFTR*0.3155*(3.*CTHETATA**2-1))
      ENDIF
      z00=d00+RTHEPR+RTHETA
	


      if(npr.eq.0.or.nta.eq.0.or.epp.eq.0)goto 110

110   NP=NTA+NPR

	OPEN(10,FILE='PROG.DAT')
	OPEN(20,FILE='TARG.DAT')



!!!!!!!!!!!!!!!!!!!!!   input project nuclei data
	APX=0
	APY=0
	APZ=0
	BPX=0
	BPY=0
	BPZ=0
	
	ATX=0
	ATY=0
	ATZ=0
	BTX=0
	BTY=0
	BTZ=0

      do 819,i=1,npr
	    READ(10,1000) X(I),Y(I),Z(I),PX(I),PY(I),PZ(I),EM(I),
     +			 ISO(I),ID(I)

		APX=APX+X(I)/FLOAT(NPR)
		APY=APY+Y(I)/FLOAT(NPR)	  
		APZ=APZ+Z(I)/FLOAT(NPR)
		BPX=BPX+PX(I)/FLOAT(NPR)
		BPY=BPY+PY(I)/FLOAT(NPR)
		BPZ=BPZ+PZ(I)/FLOAT(NPR)	  
819    continue 

      do 820,i=npr+1,np
          READ(20,1000) X(I),Y(I),Z(I),
     +		PX(I),PY(I),PZ(I),EM(I),ISO(I),ID(I)

		ATX=ATX+X(I)/FLOAT(NTA)
		ATY=ATY+Y(I)/FLOAT(NTA)	  
		ATZ=ATZ+Z(I)/FLOAT(NTA)	  
		BTX=BTX+PX(I)/FLOAT(NTA)
		BTY=BTY+PY(I)/FLOAT(NTA)
		BTZ=BTZ+PZ(I)/FLOAT(NTA)	  
820    continue 
ccccccccccccccccccccccccccccccccc
	MASSP=NZPR*EM(NZPR)+(NPR-NZPR)*EM(NZPR+1)
	MASST=NZTA*EM(NZPR)+(NTA-NZTA)*EM(NZPR+1)
	MASSTOT=(NZPR+NZTA)*EM(NZPR)+(NP-NZPR-NZTA)*EM(NZPR+1)
	IF(NPR.NE.0.AND.NTA.NE.0) THEN
		XMC0=MASST*X00/MASSTOT
		ZMC0=MASST*z00/MASSTOT
	ELSE
		XMC0=0.
		ZMC0=0.
	ENDIF
ccccccccccccccccccccccccccccccccc

      DO 11 I=1,NP
		IF(I.LE.NPR) THEN
			pz(i)=pz(i)-bpz+ppo			
			PX(I)=PX(I)-BPX
			PY(I)=PY(I)-BPY

			Z(I)=Z(I)-APZ-ZMC0
			X(I)=X(I)-APX+XMC0
			Y(I)=Y(I)-APY
			ID(I)=1
		ELSE
			PZ(I)=PZ(I)-BTZ  -tpo 
			PX(I)=PX(I)-BTX
			PY(I)=PY(I)-BTY
			Z(I)=Z(I)-ATZ+MASSP*z00/MASSTOT
			X(I)=X(I)-ATX-MASSP*X00/MASSTOT
			Y(I)=Y(I)-ATY

			ID(I)=5001	              
		ENDIF
  11  CONTINUE

CCC--------HALF STEP -------------------CCC
	DT=DT/2.
	
	DO I=1,NP
		E1=SQRT(EM(I)*EM(I)+PX(I)*PX(I)+PY(I)*PY(I)+PZ(I)*PZ(I))
		X(I)=X(I)+DT*PX(I)/E1
		Y(I)=Y(I)+DT*PY(I)/E1
		Z(I)=Z(I)+DT*PZ(I)/E1
	ENDDO

	DT=DT*2.
CC---------------------

 1000  FORMAT(1x,7D25.16,i3,i5)
ccc---------------------------
	CLOSE(10)
	CLOSE(20)

      RETURN
      END
