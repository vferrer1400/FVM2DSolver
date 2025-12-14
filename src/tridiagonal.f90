!****************************************************************************!
!****************************************************************************!    
!************   ALGORITMO DE THOMAS PARA MATRICES TRIDIAGONALES   ***********!
!****************************************************************************!
!****************************************************************************!
subroutine tridiagonal(a,b,c,r,u,n)
    implicit real*8(a-h,o-z)
     PARAMETER(NMAX=100000)
     DIMENSION GAM(NMAX),A(N),B(N),C(N),R(N),U(N)
     IF (B(1).EQ.0.d0) PAUSE 'SINGULAR MATRIZ'
     BET=B(1)
     U(1)=R(1)/BET
     DO 11 k=2,N
       GAM(k)=C(k-1)/BET
	   BET =B(k)-A(k)*GAM(k)
	   IF(BET.EQ.0.d0) PAUSE 'MATRIZ SINGULAR'
	     U(k)=(R(k)-A(k)*U(k-1))/BET
         11 CONTINUE 
         DO 12 k=N-1,1,-1
	     U(k)=U(k)-GAM(k+1)*U(k+1)
      12 CONTINUE
      RETURN
  end subroutine tridiagonal