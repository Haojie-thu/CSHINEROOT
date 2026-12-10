	SUBROUTINE GUI
C	IMPLICIT NONE
C	CMD WINDOW SIZES 81X36
C	USE DFLIB
C	USE DFPORT
	INCLUDE 'COMSTAND.FOR'
	INCLUDE 'INPUTS.FOR'
C	CHARACTER*16 CPRO,CTAR
C	CHARACTER*16 CNPR,PRO,CNTA,TAR,CELAB,CBMIN,CBMAX
	CHARACTER*75 BLANK
	CHARACTER*32 BLANK1
C	CHARACTER*16 STR1,STR2,STR3
	INTEGER*4 I,J,NEVENT0
C	REAL*8 X
	LOGICAL(4) result

C	REAL*8 ELAB,BMIN,BMAX,BVALUE
C	INTEGER NPR,NTA
C	INTEGER 	NRUNS,NT
C	CHARACTER*8 SKYSEL,CRO_VER
C	REAL*8 TIMELA

	REAL*8 PERCENT
	CHARACTER*32 OUTPUT
	CHARACTER*12 TIMENOW
	INTEGER*4 DNT (8),DNTN (8)
	INTEGER DD,HH,MM,DDN,HHN,MMN,DDR,HHR,MMR
	REAL*8 TIMTOTAL

	OPEN(90,FILE='SUMMARY.DAT')

	DATA BLANK/' '/
	DATA BLANK1/' '/
C	NPR=122
C	NTA=255
C	BMIN=0.5
C	BMAX=10.5
C	BVALUE=0.5
C	EPP=5000.00
C	NRUNS=100000
C	NEVENT=10
C	NT=20000
C	SKYSEL='SKP'
C	CRO_VER='CUG111'
C	IOFILE=82
C	IF(J.NE.0) GOTO 10
C	J=0
	X=TIMEF( )
	IF(NEVENT.GT.1) GOTO 10
	OUTPUT='No file output'
	IF(IOFILE.EQ.80) OUTPUT='Etot and rms'
	IF(IOFILE.EQ.81) OUTPUT='Coll. No.'
	IF(IOFILE.EQ.82) OUTPUT='Nucleons Evol.'
	IF(IOFILE.EQ.83) OUTPUT='Final State'
	CALL DATE_AND_TIME(TIMENOW,TIMENOW,TIMENOW,DNT)
10	TIMTOTAL=(TIMEF( )/(((BVALUE-BMIN)/DB)*NRUNS+NEVENT))*
     +		((BMAX-BMIN)/DB+1)*NRUNS
C	TIMTOTAL=(TIME2-TIME0)*NRUNS/(NEVENT-NEVENT0+1)*((BMAX-BMIN)/DB+1)

	NEVENT0=NEVENT


C	I=SYSTEM("CLS")
	result = SYSTEMQQ('cls')


	CALL DATE_AND_TIME(TIMENOW,TIMENOW,TIMENOW,DNTN)
	DD=INT(TIMEF( )/86400.)
	HH=INT(TIMEF( )/3600.-DD*24)
	MM=NINT((TIMEF( ))/60.-HH*60-DD*1440)
	DDR=INT((TIMTOTAL-TIMEF( ))/86400.)
	HHR=INT((TIMTOTAL-TIMEF( ))/3600.-DDR*24)
	MMR=NINT((TIMTOTAL-TIMEF( ))/60.-HHR*60-DDR*1440)
C	PERCENT=FLOAT(NEVENT)/FLOAT(NRUNS)*100.
	PERCENT=TIMEF( )/TIMTOTAL*100.

	IF(NEVENT.EQ.0.OR.NEVENT.EQ.NRUNS) THEN
	DDR=0
	HHR=0
	MMR=0
	IF(NEVENT.EQ.0) PERCENT=0.
	ENDIF
	IF(BVALUE.EQ.-1) PERCENT=100.
	J=1
C	PRINT*, HH,':',MM
	CALL DATE_AND_TIME(TIMENOW,TIMENOW,TIMENOW,DNTN)
	WRITE(*,*) '+---------------------------------
     &--------------------------------------------+'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, ''*****                  *****     ***     ***  
     &*******'')')
	WRITE(*,'(12X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, '' ***                 *********   ****   ****  
     &********'')')
	WRITE(*,'(11X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, '' ***  ***     ***   ***     ***  ***** *****  
     &***   ***'')')
	WRITE(*,'(10X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, '' ***  ****   ****   ***     ***  *** *** ***  
     &***    ***'')')
	WRITE(*,'(9X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, '' ***  ***** *****   ***     ***  ***  *  ***  
     &***    ***'')')
	WRITE(*,'(9X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, '' ***  ***  *  ***   ***     ***  ***     ***  
     &***    ***'')')
	WRITE(*,'(9X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'

      write(*,'(12X,$, '' ***  ***     ***    *********   ***     ***  
     &***   ***'')')
	WRITE(*,'(10X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, '' ***  ***     ***      ******    ***     ***  
     &********'')')
	WRITE(*,'(11X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(12X,$, ''***** ***     ***          ***   ***     ***  
     &*******'')')
	WRITE(*,'(12X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(20x,$,''Improved Quantum Molecular Dynamics'')')
	WRITE(*,'(22X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	write(*,'(32x,$,''Version ImQMD13'')')
	WRITE(*,'(30X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
      write(*,'(27x,$,''QMD Group in GXNU & CIAE'')')
	WRITE(*,'(26X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK
	WRITE(*,'(1X,A)') '|'

	WRITE(*,*) "+---------- Input Informations ---------
     &---+------------- Process ------------+"
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(5X,A,I3,A2,A,I3,A2,$)') "Reaction System : ", 
     &	NPR,TRIM(CPRO),' on ',NTA,TRIM(CTAR)
	WRITE(*,'(1X,A,$)') '    |'
	WRITE(*,'(1X,A,$)') BLANK1  ! RIGHT TO BE FILLED
	WRITE(*,'(1X,A)') '|'

	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(3x,A,F8.2,A,$)') "Beam Energy in Lab. : ",EPP,' MeV/u'
	WRITE(*,'(1X,A,$)') '  |'
	WRITE(*,'(8x,A,F8.3,A,$)') "b Value : ",BVALUE,' fm'  ! RIGHT TO BE FILLED
	WRITE(*,'(1X,A)') '    |'

	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(2x,A,F5.2,A,F5.2,A,$)') "Impact Parameter :  ",BMIN,
     &	' - ',BMAX,' fm'
	WRITE(*,'(1X,A,$)') '   |'
	WRITE(*,'(3x,I6,A,$)') NEVENT," events were simulated"
	WRITE(*,'(1X,A)') '  |'

	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(9x,A,I6,$)') "Events Number :  ", NRUNS
	WRITE(*,'(1X,A,$)') '         |'
	WRITE(*,'(9x,F6.2,A,$)') PERCENT,"% completed !"
	WRITE(*,'(1X,A)') '     |'

	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(8x,A,I6,$)') "Evolution Time :  ", NT
	WRITE(*,'(1X,A,$)') '         |'
	WRITE(*,'(4x,A,I4,4(A,I2),$)') "   Start : ",
     %	DNT(1),'-',DNT(2),'-',DNT(3),' ',DNT(5),':',DNT(6)
	WRITE(*,'(1X,A)') '  |'

	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(8x,A,A5,$)') "Skyrme Parameter :  ", SKYSEL
	WRITE(*,'(1X,A,$)') '        |'
	WRITE(*,'(9x,A,I4,4(A,I2),$)') "Now : ",
     %	DNTN(1),'-',DNTN(2),'-',DNTN(3),' ',DNTN(5),':',DNTN(6)
	WRITE(*,'(1X,A)') '  |'

	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(8x,A,A5,$)') "NN Cross Section :  ", CRO_VER
	WRITE(*,'(1X,A,$)') '        |'
	WRITE(*,'(3x,A,3(I4,A),$)') "Elaspe : ",
     %	DD,' D',HH,' H',MM,' Min'
	WRITE(*,'(1X,A)') ' |'

	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1//'        '
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(1X,A,$)') BLANK1
	WRITE(*,'(1X,A)') '|'
	WRITE(*,'(1X,A,$)') '|'
	WRITE(*,'(7x,A,A15,$)') "Output Files :  ", OUTPUT
	WRITE(*,'(1X,A,$)') '   |'
	WRITE(*,'(2x,A,3(I4,A),$)') "Remaind : ",
     %	DDR,' D',HHR,' H',MMR,' Min'
	WRITE(*,'(1X,A)') ' |'

C	WRITE(*,'(1X,A,$)') '|'
C	WRITE(*,'(1X,A,$)') BLANK1//'        '
C	WRITE(*,'(1X,A,$)') '|'
C	WRITE(*,'(1X,A,$)') BLANK1
C	WRITE(*,'(1X,A)') '|'
	WRITE(*,*) '+---------------------------------
     &---------+----------------------------------+'
C	WRITE(*,'(8x,A,A4,A,A4,A,A4,A,A4,A,A4)') "Starting Time :  ",
C    %	DNT(1),'-',DNT(2),'-',DNT(3),' ',DNT(5),':',DNT(6)
C	CALL CPU_TIME(time2)
C	print*, 'time',time2*1000-time1,time1,time2
C	WRITE(*,'(A ,$)') 'CCCC' !T(I,J)
C	WRITE(*,'(5I4)')DNT(1),DNT(2),DNT(3),DNT(5),DNT(6)
C	IF(NEVENT.EQ.NRUNS.AND.BVALUE.EQ.BMAX) THEN
	IF(BVALUE.EQ.-1) THEN
	WRITE(90,'(5X,A,I3,A2,A,I3,A2)') "Reaction System : ", 
     &	NPR,TRIM(CPRO),' on ',NTA,TRIM(CTAR)
	WRITE(90,'(3x,A,F8.2,A)') "Beam Energy in Lab. : ",EPP,' MeV/u'
	WRITE(90,'(2x,A,F5.2,A,F5.2,A)') "Impact Parameter :  ",BMIN,
     &	' - ',BMAX,' fm/c'
	WRITE(90,'(9x,A,I6)') "Events Number :  ", NRUNS
	WRITE(90,'(4x,A,I4,4(A,I2))') "   Start : ",
     %	DNT(1),'-',DNT(2),'-',DNT(3),' ',DNT(5),':',DNT(6)
	WRITE(90,'(9x,A,I4,4(A,I2))') "End : ",
     %	DNTN(1),'-',DNTN(2),'-',DNTN(3),' ',DNTN(5),':',DNTN(6)
	WRITE(90,'(3x,A,3(I4,A))') "Elaspe : ",
     %	DD,' D',HH,' H',MM,' Min'

	ENDIF
	RETURN
	END !SUBROUTINE