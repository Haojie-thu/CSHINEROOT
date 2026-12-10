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

C--------------------------------------------------------------------------

		INCLUDE 'QMD.FOR'
		INCLUDE 'UINIT.FOR'
		INCLUDE 'NUMC.FOR'
		INCLUDE 'INPUT.FOR'
		INCLUDE 'INITNUCLEI.FOR'
		INCLUDE 'INITPROP.FOR'
		INCLUDE 'PROPAGATION.FOR'
		INCLUDE 'COLLIS.FOR'
		INCLUDE 'POTEG.FOR'
		INCLUDE 'OUTPUT.FOR'
		INCLUDE 'SAMPLE.FOR'
CCC********************************************CCC
C	$ SYMENE.FOR $ IS FOR THE SYMMETRY ENERGY  C
C	WITH NOLINEAR DENSITY DEPENDENCE.		   C
CCC********************************************CCC
		INCLUDE 'SYMENE.FOR'
CCC********************************************CCC
C	$ RHOTAU.FOR $ IS FOR THE $RHO*TAU$ TERM   C
C	IN THE SKYRME INTERACTION, IT IS DEALED	   C
C	APPROXIMATEDLY WITH THE THOMAS-FERMI.      C
CCC********************************************CCC
		INCLUDE 'RHOTAU.FOR'
		INCLUDE 'ROTATE.FOR'
		INCLUDE 'GUI.FOR'	
		INCLUDE 'MD.FOR'
		INCLUDE 'LCP.FOR'


CCC********************************************CCC
C	History of ImQMD						   C
CCC********************************************CCC

c	Bug fixed
CCC--------------------------------------------CCC
c	 2013.1.4
c	 Bug fixed L.Ou
c	 1. @poteg.for # add 4 line to calculate \delta (asymmetery degree of 
c         nucleon) which absented in original code (Ver. ImQMD05) by Yingxun Zhang;
c      2. @propagation.for # add a line to avoid the case of rhon_p=nan for single 
c         nucleon when calculate \delta.
c      3. @ininuclei.for # add codes to cancle the sample process when A=1 and make xi=0,pi=0.
CCC--------------------------------------------CCC

c	Update
CCC--------------------------------------------CCC
c	 2013.6.4
c	1. lcp.for is included for introduction of LCP emmision emission by Li Ou
CCC--------------------------------------------CCC