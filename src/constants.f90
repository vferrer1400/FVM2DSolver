module constants
    implicit none
    integer(kind=4),parameter::MI=401,NJ=41
    integer(kind=4),parameter::NN=MI*(NJ),NEL=(MI-1)*(NJ-1),NF=(MI-1)*NJ+(NJ-1)*MI!contadores
    real(kind=8),parameter   ::IMPTEC=2000.D0
    !REAL(KIND=4),PARAMETER   ::a1=15.d0,b1=15.d0,delta1=0.25d0,z01=8.d0,z11=15.d0 !constantes para la funci�n NoRec1 delta1= delta1=0.276
    !REAL(KIND=4),PARAMETER   ::pi=ACOS(-1.d0)
    !REAL(KIND=8),PARAMETER   ::omega=0.02d0,kr=0.0d0,N=1.d0!,phi=1.9d0*Pi!phi=2.d0-(pi/2.d0) omega0.25*PI
    real(kind=8),parameter   ::dti=0.001d0,nu=0.003d0
end module