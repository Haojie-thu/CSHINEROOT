				program graze

				implicit none

				integer npr,nta,nzpr,nzta
				real*8 epp
				real*8 czhang1,czhang2,r00p,r00t
				real*8 rint12,thetag

				npr=1
				nzpr=1
				nta=56
				nzta=26
				epp=113
				write(*,*) 'input npr,nzpr,nta,nzta,epp'
				read(*,*) npr,nzpr,nta,nzta,epp
cccccccccc----------------------------------------cccccc

				r00p=1.2*npr**0.33333
				r00t=1.2*nta**0.33333

       if(npr*nta.ne.0) then
       CZHANG1=R00P*(1-R00P**(-2))
       CZHANG2=R00T*(1-R00T**(-2))

       RINT12=CZHANG1+CZHANG2+4.49-(CZHANG1+CZHANG2)/6.35
       THETAG=2.88*NZPR*NZTA*( 931.5+ EPP )
     +    /(NPR* ( EPP**2+1863*EPP) *RINT12)

       write(*,'(" RINT12=",F12.6,X,"FM;  NUCLEAR INTERACTION RADIUS")')
     +       RINT12
       write(*,'(" THETAG=",F12.6,X," MRAD;  GRAZING ANGLE" /
     +         8X,F12.6,X," DEGREE"     )')
     +          THETAG*1000, THETAG*180/3.1415926535
       endif

c	do epp=0,1000,10
c      THETAG=2.88*NZPR*NZTA*( 931.5+ EPP )
c     +    /(NPR* ( EPP**2+1863*EPP) *RINT12)
c      print*, epp, thetag	*180/3.1415926535
c	enddo
			 end
C      FROM WWW-AIX.GSI.DE/`WOLLE/EB_AT_GSI/FRS-WORKING/GRAZING.HTML
ccc-----------------------------------------------ccccc
c	in above code, te r00p and r00t are the radius of the projectile and target,
c	Rint12 is the interaction radius of the projectile and target nucleus,
c	Thetag is the grazing angle.
