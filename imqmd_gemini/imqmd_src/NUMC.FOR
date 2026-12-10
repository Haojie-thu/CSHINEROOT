CCCC-- IS THE ERFC FUNCTION AS THE IN THE OLD QMD --CCC
      DOUBLE PRECISION FUNCTION ERFC (X)
      implicit none

      DOUBLE PRECISION S15ADF
      DOUBLE PRECISION                 X
      INTEGER                          IFAIL
      DOUBLE PRECISION       T,XHI,XLO,Y

	REAL*8 AY,BY

      INTRINSIC                        ABS, EXP
      DATA XLO/-6.50D0/
      DATA XHI/9.5D0/
      IFAIL = 0
      IF (X.GE.XHI) GOTO 20
      IF (X.LE.XLO) GOTO 40
      T = 1.0D0 - 7.5D0/(DABS(X)+3.75D0)
      AY = ((((((+3.328130055126039D-10
     *    *T-5.718639670776992D-10)*T-4.066088879757269D-9)
     *    *T+7.532536116142436D-9)*T+3.026547320064576D-8)
     *    *T-7.043998994397452D-8)*T-1.822565715362025D-7)
      BY=((((((AY*T+6.575825478226343D-7)*T+7.478317101785790D-7)
     *    *T-6.182369348098529D-6)*T+3.584014089915968D-6)
     *    *T+4.789838226695987D-5)*T-1.524627476123466D-4)
      Y=(((BY*T-2.553523453642242D-5)*T+1.802962431316418D-3)
     *    *T-8.220621168415435D-3)*T+2.414322397093253D-2
      Y = (((((Y*T-5.480232669380236D-2)*T+1.026043120322792D-1)
     *    *T-1.635718955239687D-1)*T+2.260080669166197D-1)
     *    *T-2.734219314954260D-1)*T + 1.455897212750385D-1

      S15ADF =EXP(-X*X)*Y
      IF (X.LT.0.0D0) S15ADF = 2.0D0 - S15ADF
      ERFC = S15ADF
      RETURN
   20 S15ADF = 0.0D0
      ERFC = S15ADF
      RETURN
   40 S15ADF = 2.0D0
      ERFC = S15ADF
      RETURN
      END
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
      function ran2(idum)
c
c Long period (>2E18) random number generator of L'Ecuyer with
c Bays-Durham shuffle and added safeguards. Returns a uniform random
c deviate between 0.0 and 1.0 (exclusive of the endpoint values).
c Call with idum a negative integer to initialize; thereafter, do
c not alter idum between successive deviates in a sequence. RNMX
c should approximate the largest floating value that is less than 1.
c
C  (C) Copr. 1986-92 Numerical Recipes Software.
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      implicit none

      integer idum,IM1,IM2,IMM1,IA1,IA2,IQ1,IQ2,IR1,IR2,NTAB,NDIV
      real*8 ran2,AM,EPS,RNMX

      parameter (IM1=2147483563,IM2=2147483399,AM=1.0D0/IM1,IMM1=IM1-1,
     $     IA1=40014,IA2=40692,IQ1=53668,IQ2=52774,IR1=12211,IR2=3791,
     $     NTAB=32,NDIV=1+IMM1/NTAB,EPS=1.0D0-16,RNMX=1.0D0-EPS)
      integer idum2, j, k, iv(NTAB), iy
      save iv, iy, idum2
      data idum2/123456789/, iv/NTAB*0/, iy/0/
      
      if (idum.le.0) then
         idum=max(-idum,1)
         idum2=idum
         do 11 j=NTAB+8,1,-1
            k=idum/IQ1
            idum=IA1*(idum-k*IQ1)-k*IR1
            if (idum.lt.0) idum=idum+IM1
            if (j.le.NTAB) iv(j)=idum
 11      continue
         iy=iv(1)
      endif
      k=idum/IQ1
      idum=IA1*(idum-k*IQ1)-k*IR1
      if (idum.lt.0) idum=idum+IM1
      k=idum2/IQ2
      idum2=IA2*(idum2-k*IQ2)-k*IR2
      if (idum2.lt.0) idum2=idum2+IM2
      j=1+iy/NDIV
      iy=iv(j)-idum2
      iv(j)=idum
      if (iy.lt.1) iy=iy+IMM1
      ran2=min(AM*iy,RNMX)

      return
      end

C  (C) Copr. 1986-92 Numerical Recipes Software 5&40.
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
	recursive subroutine Quick_Sort(A,N,S,E)
	implicit none
	  integer :: N    ! THE RANK OF DIMENSION
	  REAL*8 :: A(N) ! STORE THE DATA
	  integer :: S    ! START PARAMETER, AND THE START POINT OF THIS ARRAY
	  integer :: E    ! TRANSFERED PARAMETER, AND THE END POINT OF THIS ARRAY
	  integer :: L,R  ! IN ORDER TO SEARCK $A(L)>K$ AND $A(R)<K$ 
	  REAL*8 :: K    ! RECORD THE KEY VALUE $A(S)$
	  REAL*8 :: temp ! TO EXCHANGE TWO PARAMETERS

	  ! 首先要先给定L,R的初值. L要从头开始,E则要从尾开始
	  L=S  
	  R=E+1
	  ! Right值 > Left值 时才有必要进行排序  
	  if ( R<=L ) return

	  K=A(S)  ! 设定键值
	  do while(.true.)
	    ! 找出A(L)<K的所在
	    do while( .true. )
		L=L+1
		if ( (A(L) > K) .or. (L>=E) ) exit
	    end do
	    ! 找出A(R)>K的所在
	    do while( .true. )
		R=R-1
		if ( (A(R) < K) .or. (R<=S) ) exit
	    end do
	    ! 如果Right 跑到 Left的左边时, 循环就该结束了
	    if ( R <= L ) exit
	    ! 交换A(L),A(R)的数值
	    temp=A(L)
	    A(L)=A(R)
	    A(R)=temp
	  end do
	  ! 交换A(S),A(R)的数值
	  temp=A(S)
	  A(S)=A(R)
	  A(R)=temp
	  ! 把R之前的数据重新分组,再做排序
	  call Quick_Sort(A,N,S,R-1)
	  ! 把R之后的数据重新分组,再做排序
	  call Quick_Sort(A,N,R+1,E)
	  return
	end subroutine Quick_Sort
CCC-------------------------------------------------CCC
