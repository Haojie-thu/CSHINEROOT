	program analy
	
	IMPLICIT NONE
	REAL*8 PI
	PARAMETER (PI=3.1415926)
	INTEGER,PARAMETER :: nev=10000
	INTEGER,PARAMETER :: PD=2 ! PD=1 for Gemini input format PD=2 for Gemini output format
	INTEGER,PARAMETER :: Ecut=1 ! =1  with Ek cut =0 without Ek cut
	INTEGER,PARAMETER :: deg0=2 ! theta step for DX
	INTEGER,PARAMETER :: de0=5 ! energy step for DX	
	INTEGER,PARAMETER :: deg1=5 ! theta step for DDX	
!	INTEGER,PARAMETER :: dE1=2 ! energy step for DDX	
	real*8 de1	
	INTEGER MC(0:500),MZ(0:500),ISOTOP(0:500,0:250),IDelta(-100:100)
	real*8 delfr
	integer nfr,nfr1
	REAL*8 AKEA(0:500),AKEZ(0:500)
	INTEGER I,J,K
	INTEGER I1,I2,II,J1,J2,JJ,JD

	
	
C	============ ABOUT INPUT ============

	REAL*8 BIMP,bimp0
	real*8 temp

CCCC	============  ABOUT THE RAPIDITY ============
	REAL*8 PX,PY,PZ,Pmod,PCT,PHI,YPAR,Ek,Epot
	real*8 betaNN,betalab,betapro,beta,gamma
C	
C	====================================================

	INTEGER RNZ_Z(500)
	INTEGER N,Z,INO,A

	CHARACTER TAG
	

	real*8 theta,omega,omegak

C	============ ABOUT CROSS SECTION ============
      real*8 f,f1,f2,f3,f4,f5,f6,f7,f8
      real*8 ferr,f1err,f2err,f3err,f4err,f5err,f6err,f7err,f8err
      real*8 err1(0:1000),err2(0:1000),err3(0:1000),err4(0:1000)
      real*8 err5(0:1000),err6(0:1000),err7(0:1000),err8(0:1000)      
      integer ideg,degs
      real*8 Yex
      
	REAL*8 DEGREE1,DEGREE2,DEGREE3,DEGREE4,
     +	   DEGREE5,DEGREE6,DEGREE7,DEGREE8
     
      INTEGER NH1
	INTEGER NXITA_H1(0:180),DXITA_H1(0:180,0:1000),Ek_H1(0:1000)
	REAL*8  DCS_H1(0:180),DDCS_H1(0:1000)
	REAL*8 NNE_H1(0:1000),NNN_H1(0:1000)

      INTEGER NH2
	INTEGER NXITA_H2(0:180),DXITA_H2(0:180,0:1000),Ek_H2(0:1000)
	REAL*8  DCS_H2(0:180),DDCS_H2(0:1000)
	REAL*8 NNE_H2(0:1000),NNN_H2(0:1000)

      INTEGER NH3
	INTEGER NXITA_H3(0:180),DXITA_H3(0:180,0:1000),Ek_H3(0:1000)
	REAL*8  DCS_H3(0:180),DDCS_H3(0:1000)
	REAL*8 NNE_H3(0:1000),NNN_H3(0:1000)

      INTEGER NA3
	INTEGER NXITA_A3(0:180),DXITA_A3(0:180,0:1000),Ek_A3(0:1000)
	REAL*8  DCS_A3(0:180),DDCS_A3(0:1000)
	REAL*8 NNE_A3(0:1000),NNN_A3(0:1000)

      INTEGER NA4
	INTEGER NXITA_A4(0:180),DXITA_A4(0:180,0:1000),Ek_A4(0:1000)
	REAL*8  DCS_A4(0:180),DDCS_A4(0:1000)
	REAL*8 NNE_A4(0:1000),NNN_A4(0:1000)

      INTEGER NA6
	INTEGER NXITA_A6(0:180),DXITA_A6(0:180,0:1000),Ek_A6(0:1000)
	REAL*8  DCS_A6(0:180),DDCS_A6(0:1000)
	REAL*8 NNE_A6(0:1000),NNN_A6(0:1000)

			
	INTEGER Nn
	INTEGER NXITA_N(0:180),DXITA_N(0:180,0:1000),Ek_N(0:1000)
	REAL*8  DCS_N(0:180),DDCS_N(0:1000)
	REAL*8 NNE_N(0:1000),NNN_N(0:1000)
	
	INTEGER Npm
	INTEGER NXITA_pm(0:180),DXITA_pm(0:180,0:1000),Ek_pm(0:1000)
	REAL*8  DCS_pm(0:180),DDCS_pm(0:1000)
	REAL*8 NNE_pm(0:1000),NNN_pm(0:1000)
	
	INTEGER Npp
	INTEGER NXITA_pp(0:180),DXITA_pp(0:180,0:1000),Ek_pp(0:1000)
	REAL*8  DCS_pp(0:180),DDCS_pp(0:1000)
	REAL*8 NNE_pp(0:1000),NNN_pp(0:1000)
	
	REAL*8 fE1(0:180,0:1000),fE2(0:180,0:1000),
     &	fE3(0:180,0:1000),fE4(0:180,0:1000),
     &	fE5(0:180,0:1000),fE6(0:180,0:1000),
     &	fE7(0:180,0:1000),fE8(0:180,0:1000)
          
C	======================================================================
c	OPEN(1,FILE='INPUT.file',STATUS='OLD')
	if (PD.eq.1) OPEN(2,FILE='geminiin.dat',STATUS='OLD')
	if (PD.eq.2) OPEN(2,FILE='geminiout.dat',STATUS='OLD') 
c	OPEN(33,FILE='DEGREE.DAT')
	OPEN(4,FILE='FE.DAT')
c	OPEN(44,FILE='Rnp.dat')
	OPEN(6,FILE='AZ-DIS.DAT')
	OPEN(66,FILE='ISOTOP.DAT')
c	OPEN(7,FILE='NZ-ZI.DAT')
	OPEN(9,FILE='FO.DAT')
	OPEN(99,FILE='FEO.DAT')	
c	OPEN(101,FILE='FEO1.DAT')
c	OPEN(102,FILE='FEO2.DAT')
c	OPEN(103,FILE='FEO3.DAT')
c	OPEN(104,FILE='FEO4.DAT')
c	OPEN(105,FILE='FEO5.DAT')
c	OPEN(106,FILE='FEO6.DAT')
c	OPEN(107,FILE='FEO7.DAT')
c	OPEN(108,FILE='FEO8.DAT')
      open(8,file='Yex.dat')
c      open(88,file='Yn.dat')
c      open(888,file='Ypp.dat')
c      open(8888,file='Ypm.dat')


!       WRITE(44,'(13A12)') 'BIMP','p','perr','n','nerr',
!      &	'Rnp','Rnperr','pp','pperr','pm','pmerr','Rpmpp','R3err'
! 	WRITE(101,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
! 	WRITE(102,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
!       WRITE(103,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
!       WRITE(104,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
!       WRITE(105,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
!       WRITE(106,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
!       WRITE(107,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
!       WRITE(108,'(1X,A6,1X,13A12)') 'E','BIMP',
!      &	'p','pERR','n','nERR','Rnp','Rnperr',
!      &	'pp','ppERR','pm','pmERR','Rpmpp','Rpmpperr'
       WRITE(66,'(X,2A6,X,2A12)') 'A','Z','yield','err'
  	WRITE(4,'(1X,A6,1X,13A12)') 'Ek','BIMP',
     &	'H1','H1ERR','H2','H2ERR','H3','H3err',
     &	'A3','A3ERR','A4','A4ERR','A6','A6err'
      WRITE(6,'(X,X,A6,A12,X,4A12)')
     &       'NAZ','Bimp','fA','fAerr','fZ','fZerr'
     	WRITE(9,'(1X,A6,1X,14A12)') 'deg','BIMP',
     &	'H1','H1ERR','H2','H2ERR','H3','H3err',
     &	'A3','A3ERR','A4','A4ERR','A6','A6err','Yex'
C	--------------------------------------------------------------------
c	READ(33,*) DEGREE00,DEGREE1,DEGREE2,DEGREE3,DEGREE4,
c     +			   DEGREE5,DEGREE6,DEGREE7,DEGREE8

C	GOTO 30

c	DEGREE00=10
c      de0=20

      goto 13 

 
13	continue		

	DO I=0,180
		NXITA_H1(I)=0
		NXITA_H2(I)=0
		NXITA_H3(I)=0
		NXITA_A3(I)=0
		NXITA_A4(I)=0
		NXITA_A6(I)=0
	END DO
	DO J=0,180
	DO I=1,1000
		DXITA_H1(J,I)=0
		DXITA_H2(J,I)=0
		DXITA_H3(J,I)=0
		DXITA_A3(J,I)=0
		DXITA_A4(J,I)=0
		DXITA_A6(J,I)=0
	END DO	
	END DO
	DO I=1,500
		MC(I)=0
		MZ(I)=0
		RNZ_Z(I)=0
		DO J=1,250
			ISOTOP(I,J)=0
		ENDDO
	END DO
C	READ(2,*) 
		if (PD.eq.2)  READ(2,*,END=555) 
500	continue        
 		if (PD.eq.1)  then
 			READ(2,*,END=555) Z,N,px,py,pz,ePot,temp,temp,temp,temp,bimp0,temp
 			if(z.ne.0 .and. n.ne.0) bimp=bimp0
 			if(z.eq.0 .and. n.eq.0) then
 				print*, z,n,bimp
 				goto 555
 			endif
 		endif 			
 		if (PD.eq.2)  then
 			READ(2,*,END=555) Z,N,px,py,pz,temp,temp,temp,bimp0,temp,temp
 			if(z.ne.0 .and. n.ne.0) bimp=bimp0
 			if(z.eq.0 .and. n.eq.0) then
 				print*, z,n,bimp
 				goto 555
 			endif
 		endif
        A=Z+N
        px=px*A
        py=py*A
        pz=pz*A
        MC(A)=MC(A)+1
        MZ(Z)=MZ(Z)+1
        
        PMOD=SQRT(PX*PX+PY*PY+PZ*PZ)
        EK=SQRT(PMOD*PMOD+(938D0*A)**2)-938D0*A
        theta=ACOS(PZ/Pmod)
        ideg=INT(theta/PI*180)
        ISOTOP(A,Z) = ISOTOP(A,Z) +1
        
!        if(Ek/A .le. 8 .or. Ek/A .gt. 20) goto 1001
!					if(ideg .lt. 12 .or. ideg .ge. 60) goto 1001
!         	print*, ek, ideg
!          print*, .not.(ek.ge.10.5 .and.ideg.ge.12 .and.ideg.lt.16)
!          pause
        if(Z.eq.1 .and. A.eq.1) then !H1
501            NH1=NH1+1
            Ek_H1(int(Ek))=Ek_H1(int(Ek))+1
            NXITA_H1(ideg)=NXITA_H1(ideg)+1
            DXITA_H1(ideg,int(Ek))=DXITA_H1(ideg,int(Ek))+1
513				continue
        endif
        if(Z.eq.1 .and. A.eq.2) then !H2
601            NH2=NH2+1
            Ek_H2(int(Ek))=Ek_H2(int(Ek))+1
            NXITA_H2(ideg)=NXITA_H2(ideg)+1
            DXITA_H2(ideg,int(Ek))=DXITA_H2(ideg,int(Ek))+1
613				continue            
        endif
        if(Z.eq.1 .and. A.eq.3) then !H3
701            NH3=NH3+1
            Ek_H3(int(Ek))=Ek_H3(int(Ek))+1
            NXITA_H3(ideg)=NXITA_H3(ideg)+1
            DXITA_H3(ideg,int(Ek))=DXITA_H3(ideg,int(Ek))+1
713				continue            
        endif
        if(Z.eq.2 .and. A.eq.3) then !A3      	
801            NA3=NA3+1
            Ek_A3(int(Ek))=Ek_A3(int(Ek))+1
            NXITA_A3(ideg)=NXITA_A3(ideg)+1
            DXITA_A3(ideg,int(Ek))=DXITA_A3(ideg,int(Ek))+1
813				continue            
        endif
        if(Z.eq.2 .and. A.eq.4) then !A4     	
901            NA4=NA4+1
            Ek_A4(int(Ek))=Ek_A4(int(Ek))+1
            NXITA_A4(ideg)=NXITA_A4(ideg)+1
            DXITA_A4(ideg,int(Ek))=DXITA_A4(ideg,int(Ek))+1
913				continue            
        endif
        if(Z.eq.2 .and. A.eq.6) then !A6
401            NA6=NA6+1
            Ek_A6(int(Ek))=Ek_A6(int(Ek))+1
            NXITA_A6(ideg)=NXITA_A6(ideg)+1
            DXITA_A6(ideg,int(Ek))=DXITA_A6(ideg,int(Ek))+1
413				continue            
        endif
        if(Z.eq.0 .and. A.eq.1) then !n
            Nn=Nn+1
            Ek_N(int(Ek))=Ek_N(int(Ek))+1
            NXITA_N(ideg)=NXITA_N(ideg)+1
            DXITA_N(ideg,int(Ek))=DXITA_N(ideg,int(Ek))+1        	
        endif      
1001	GOTO 500
555	CONTINUE ! END ENVET
				print*, 'data reading completed'
       !goto 5551

		Do i=1,500
	if(mc(i).ne.0) then
	  f1=MC(I)/FLOAT(nev)
	  f1err=1./sqrt(FLOAT(MC(I)))
	 else 
	 F1=0
	  f1err=0.
	endif
	if(mz(i).ne.0) then
	  f2=Mz(I)/FLOAT(nev)
	  f2err=1./sqrt(FLOAT(Mz(I)))
	 else
	 F2=0
	  f2err=0.
	endif
		WRITE(6,'(X,X,I6,F15.8,X,4F15.8)') I,BIMP,f1,f1*f1err,
     +	     		f2,f2*f2err	
	ENDDO
	
	do j =0,250
		do i=0,500
				if(mc(i).ne.0) then
				  f1=isotop(I,j)/FLOAT(nev)
				  f1err=1./sqrt(FLOAT(isotop(I,j)))
				  write(66,'(2i6,2f12.6)') i,j,f1,f1*f1err
				 else 
				 F1=0
				 f1err=0.
				endif
		enddo
	enddo
	
	if(NH1.ne.0) then
	    f1=FLOAT(NH1)/nev
	    f1err=1./sqrt(FLOAT(NH1))
	   else
	    f1=0.
	    f1err=0.
	endif

! 	WRITE(44,'(13F12.3)') BIMP,f1,f1*f1err,f2,f2*f2err,
!      &	f3,f3*f3err,f4,f4*f4err,f5,f5*f5err,f6,f6*f6err	
     
	DO I=deg0,180-deg0,deg0
		j1=i-deg0
		j2=i+deg0
	  			if(j2.gt.180) cycle
					if(j1.lt.0) cycle
!  		omega=2*PI*((COS(j1/180.*Pi)-COS(j2/180.*Pi)))
	  		omega=2*PI*((COS((i)/180.*Pi)-COS((i+1)/180.*Pi)))	 
	  	f1=0.
	  	f2=0.
	  	f3=0.
	  	f4=0.
	  	f5=0.
	  	f6=0.
	  	f7=0.	  	
	  	degs=0
	  	do k=j1,j2
				degs=degs+1
	  		f1=f1+float(NXITA_H1(k))
	  		f2=f2+float(NXITA_H2(k))	
	  		f3=f3+float(NXITA_H3(k))	
	  		f4=f4+float(NXITA_A3(k))
	  		f5=f5+float(NXITA_A4(k))	
	  		f6=f6+float(NXITA_A6(k))	
	  		f7=f7+float(NXITA_N(k))	  		
	  	enddo	
      if(f1.ne.0) then
      	f1err=1./sqrt(f1)
	      f1=f1/FLOAT(nev)/omega !/degs
	    else
	      F1=0
	      f1err=0
	 		endif
      if(f2.ne.0) then
      	f2err=1./sqrt(f2)
	      f2=f2/FLOAT(nev)/omega !/degs
	    else
	      F2=0
	      f2err=0
	 		endif
      if(f3.ne.0) then
      	f3err=1./sqrt(f3)
	      f3=f3/FLOAT(nev)/omega !/degs
	    else
	      f3=0
	      f3err=0
	 		endif
      if(f4.ne.0) then
      	f4err=1./sqrt(f4)
	      f4=f4/FLOAT(nev)/omega !/degs
	    else
	      f4=0
	      f4err=0
	 		endif
      if(f5.ne.0) then
      	f5err=1./sqrt(f5)
	      f5=f5/FLOAT(nev)/omega !/degs
	    else
	      f5=0
	      f5err=0
	 		endif
      if(f6.ne.0) then
      	f6err=1./sqrt(f6)
	      f6=f6/FLOAT(nev)/omega !/degs
	    else
	      f6=0
	      f6err=0
	 		endif
      if(f7.ne.0) then
      	f7err=1./sqrt(f7)
	      f7=f7/FLOAT(nev)/omega !/degs
	    else
	      f7=0
	      f7err=0
	 		endif			
	 		Yex=(f1*(0-1)+f2*(1-1)+f3*(2-1) +f4*(1-2)+f5*(2-2)+f6*(4-2))/
     &				(f1*1+f2*1+f3*1 +f4*2+f5*2+f6*2)
! 	 		Yex=(f7+f1*(-1)+f2*0+f3*(1) +f4*(-1)+f5*(0)+f6*(2))/
!      &				(f1+f2+f3 +f4*2+f5*2+f6*2)     
	WRITE(9,'(1X,I6,1X,14F15.8)') I,BIMP,
     &	F1,F1*F1ERR,F2,F2*F2ERR,F3,F3*F3ERR,
     &	F4,F4*F4ERR,F5,F5*F5ERR,F6,F6*F6ERR,Yex  
	END DO     

		DO I=de0,1000-de0,de0
			i1=i-de0
			i2=i+de0
	  			if(i2.gt.1000) cycle
					if(i1.lt.0) cycle			
			f1=0.
	  	f2=0.
	  	f3=0.
	  	f4=0.
	  	f5=0.
	  	f6=0.
	  	f7=0.	 
			do ii=i1,i2
      if(Ek_H1(Ii).ne.0) then
        f1=f1+Ek_H1(Ii)/FLOAT(nev)/(2*de0+1)
        f1err=1./sqrt(float(Ek_H1(Ii)))
       else
        f1=0
        f1err=0
      endif
      if(Ek_H2(Ii).ne.0) then
        f2=f2+Ek_H2(Ii)/FLOAT(nev)/(2*de0+1)
        f2err=1./sqrt(float(Ek_H2(Ii)))
       else
        f2=0
        f2err=0
      endif 
      if(Ek_H3(Ii).ne.0) then
        f3=f3+Ek_H3(Ii)/FLOAT(nev)/(2*de0+1)
        f3err=1./sqrt(float(Ek_H3(Ii)))
       else
        f3=0
        f3err=0
      endif
      if(Ek_A3(Ii).ne.0) then
        f4=f4+Ek_A3(Ii)/FLOAT(nev)/(2*de0+1)
        f4err=1./sqrt(float(Ek_A3(Ii)))
       else
        f4=0
        f4err=0
      endif
      if(Ek_A4(Ii).ne.0) then
        f5=f5+Ek_A4(Ii)/FLOAT(nev)/(2*de0+1)
        f5err=1./sqrt(float(Ek_A4(Ii)))
       else
        f5=0
        f5err=0
      endif
      if(Ek_A6(Ii).ne.0) then
        f6=f6+Ek_A6(Ii)/FLOAT(nev)/(2*de0+1)
        f6err=1./sqrt(float(Ek_A6(Ii)))
       else
        f6=0
        f6err=0
      endif
    		enddo
				WRITE(4,'(1X,I6,1X,13F15.8)') I,BIMP,
     &	F1,F1*F1ERR,F2,F2*F2ERR,F3,F3*F3ERR,
     &	F4,F4*F4ERR,F5,F5*F5ERR,F6,F6*F6ERR         			
			ENDDO
	  	fE1=0.
	  	fE2=0.
	  	fE3=0.
	  	fE4=0.
	  	fE5=0.
	  	fE6=0.
	  	fE7=0.	     
		DO I=deg1,180-deg1,deg1
		i1=i-deg1
		i2=i+deg1
	  			if(I2.gt.180) cycle
					if(I1.lt.0) cycle
!	  		omega=2*PI*((COS((i1)/180.*Pi)-COS((i2)/180.*Pi)))	   	
! 	  	degs=0
	  	do ii=i1,i2
				degs=degs+1
				do j=0,1000
					IF (j<10)  de1=1.
					IF (j<100.AND.j>=10)  de1=5.
					IF (j<1000.AND.j>=100)  de1=10.
					IF (j<10000.AND.j>=1000)  de1=20.
					j1=j !-de1
					j2=j+de1
					IF(J2.GT.1000) CYCLE
				do jj=j1,j2
	  		fE1(i,j)=fE1(i,j)+float(DXITA_H1(ii,jj)) !/(2*de1+1)
	  		fE2(i,j)=fE2(i,j)+float(DXITA_H2(ii,jj)) !/(2*de1+1)	
	  		fE3(i,j)=fE3(i,j)+float(DXITA_H3(ii,jj)) !/(2*de1+1)	
	  		fE4(i,j)=fE4(i,j)+float(DXITA_A3(ii,jj)) !/(2*de1+1)
	  		fE5(i,j)=fE5(i,j)+float(DXITA_A4(ii,jj)) !/(2*de1+1)	
	  		fE6(i,j)=fE6(i,j)+float(DXITA_A6(ii,jj)) !/(2*de1+1)	
	  		fE7(i,j)=fE7(i,j)+float(DXITA_N(ii,jj)) !/(2*de1+1)	
C	  		PRINT*, JJ,F1
	  		enddo 	  !jj			  			
	  	enddo	 !j
	  ENDDO !ii
	END DO       

		DO I=deg1,180-deg1,deg1
					i1=i-deg1
				i2=i+deg1
	  			if(I2.gt.180) cycle
					if(I1.lt.0) cycle
	  		omega=2*PI*((COS((i1)/180.*Pi)-COS((i2)/180.*Pi)))	
!						do j=1,1000
				J=0
				DE1=0
551				J=J+DE1
				IF (J.GT.1000) GOTO 552
					IF (j<10)  de1=1.
					IF (j<100.AND.j>=10)  de1=5.
					IF (j<1000.AND.j>=100)  de1=10.
					IF (j<10000.AND.j>=1000)  de1=20.
c				print*, j,i,fE1(i,j)
      if(fE1(i,j).ne.0) then
        f1=fE1(i,j)/FLOAT(nev)/omega/de1 !(2*de1+1)	
        f1err=1./sqrt(fE1(i,j))
       else
        f1=0
        f1err=0
      endif	
      if(fE7(i,j).ne.0) then
        f7=fE7(i,j)/FLOAT(nev)/omega/de1 !(2*de1+1)	
        f7err=1./sqrt(fE7(i,j))
       else
        f7=0
        f7err=0
      endif	      		
      		WRITE(99,'(1X,2I6,1X,13F15.8)') j,i,
     &	F1,F1*F1ERR,F2,F2*F2ERR,F3,F3*F3ERR,
     &	F4,F4*F4ERR,F5,F5*F5ERR,F7,F7*F7ERR,Yex  	
     	GOTO 551		
!			enddo
552		CONTINUE
		enddo
     

5551	PRINT*, 'ANALY DONE'

	END 
