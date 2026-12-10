C*******************************************************CC
C     STANDARD COMMON BLOCK FOR QMD BY KZHAO/2004.9.13,  C
C	REWRITED AND NOTICED BY : ----ZHANG YX ,CIAE,DNP   C
C*******************************************************CC

	REAL*8 PI,HB,HC
	INTEGER NMAX
	PARAMETER (PI=3.1415926D0)
	PARAMETER (HB=0.197D0)
	PARAMETER (HC=1.24D0)
	PARAMETER (NMAX=500)

	REAL*8 SL(NMAX)
	COMMON/RWID/SL

	REAL*8 X(NMAX),Y(NMAX),Z(NMAX)
	REAL*8 PX(NMAX),PY(NMAX),PZ(NMAX)
	REAL*8 EM(NMAX)
	INTEGER ISO(NMAX),ID(NMAX),IL(NMAX),IPC(NMAX)
	COMMON/RPSPACE/X,Y,Z,PX,PY,PZ,EM,ISO,ID,IL,IPC
C*******************************************************CC
C     ISO     : $2 \CDOT I_3$ OF PARTICLE
C     X       : $X$ COORDINATE
C     Y       : $Y$ COORDINATE
C     Z       : $Z$ COORDINATE
C     PX      : $P_X$ MOMENTUM
C     PY      : $P_Y$ MOMENTUM
C     PZ      : $P_Z$ MOMENTUM
C	EM		: THE MASS OF THE NUCLEON
C	ID		: THE NUCLEON ID FOR THE PRO AND TAR, AND THE COLLISION NUMBERS
C	IPC		: THE COLLISIONS NUMBER DUE TO THE PHASE SPACE CONSTRAIN
C	SL		: THE WIDTH OF THE WAVEPACKET 
C*********************************************************CC
