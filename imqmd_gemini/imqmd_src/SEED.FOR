	program seed
	implicit real*8 (a-h,o-z)

	OPEN(1,FILE='seed.DAT')
	
	!print*, "input total seed number and initial seed"
	!read(*,*) nseed, iseed
	print*, "input initial seed"
	nseed=10000
	read(*,*) iseed	
	do n=1,nseed,1
	
	write(1,*) iseed+n
	
	enddo

	end