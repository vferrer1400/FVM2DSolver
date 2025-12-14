module functions
    implicit none
    real(kind=4),parameter::a1=15.d0,b1=15.d0,delta1=0.50d0,z01=7.d0,z11=15.d0
    real(kind=4),parameter::p=a1-z01,q=b1+z01,pi=acos(-1.d0)!,s=a2-z02,t=b2+z02
    real(kind=8),parameter::omega=0.0d0,kr=0.d0,N=1.d0,phi1=1.9d0*Pi!phi=2.d0-(pi/2.d0) omega0.25*PI
    
    contains
    function area_quad(x1,x2,x3,x4,y1,y2,y3,y4) result(area)
    implicit none
    real(kind=8)           ::area
    real(kind=8),intent(in)::x1,x2,x3,x4,y1,y2,y3,y4
    area=0.5d0*( (x1-x3)*(y2-y4) + (x4-x2)*(y1-y3) )
    end function area_quad

    function area_tri(x1,x2,x3,y1,y2,y3) result(area)
    implicit none
    real(kind=8)           ::area
    real(kind=8),intent(in)::x1,x2,x3,y1,y2,y3
    area=0.5d0*( y1*(x3-x2)+y2*(x1-x3)+y3*(x2-x1) )
    end function area_tri

    function centroid_quad(x1,x2,x3,x4,a1,a2) result(centroid)
    implicit none
    real(kind=8)            ::centroid,a1,a2
    real(kind=8),intent(in) ::x1,x2,x3,x4
    real(kind=8)            ::centroid_tri_1,centroid_tri_2
    centroid_tri_1=(x1+x2+x4)/3.d0
    centroid_tri_2=(x2+x3+x4)/3.d0
    centroid=(a1*centroid_tri_1+a2*centroid_tri_2)/(a1+a2)
    end function centroid_quad

    function x_vector(x0,x1,y0,y1) result(nx)
    implicit none
    real(kind=8)            ::nx
    real(kind=8),intent(in) ::x0,x1,y0,y1
    nx=(y1-y0)/sqrt((y1-y0)**2.d0+(x1-x0)**2.d0)
    end function x_vector

    function y_vector(x0,x1,y0,y1) result(ny)
    implicit none
    real(kind=8)            ::ny
    real(kind=8),intent(in) ::x0,x1,y0,y1
    ny=(x0-x1)/sqrt((y1-y0)**2.d0+(x1-x0)**2.d0)
    end function y_vector

    function face_area(x0,x1,y0,y1) result(f_area)
    implicit none
    real(kind=8)            ::f_area
    real(kind=8),intent(in) ::x0,x1,y0,y1
    f_area=sqrt((x0-x1)**2.d0+(y0-y1)**2.d0)
    end function face_area
    
    function v_projection(nx,ny,xc,yc,xne,yne) result(vv)
    implicit none
    real(kind=8)            ::vv
    real(kind=8),intent(in) ::nx,ny,xc,yc,xne,yne
    vv=nx*(xne-xc)+ny*(yne-yc)
    end function v_projection
    
    function NoRec1(barx,bary)
    real(kind=8)NoRec1,bary,barx,hx,ti,ati
    !real(kind=4),parameter::a1=1.d0,b1=1.1d0,delta1=0.276,z01=1.d0,z11=1.d0 !constantes para la función NoRec1 delta1= delta1=0.276
    ati=1.d0+kr*cos(omega*ti-phi1)!COS(0.1*omega*ti-phi)!
    if(barx<=p.OR.barx>=q)then
        hx=1.d0*ati
    else
        hx=(1.d0-(delta1/2.d0)*(1.d0+cos((pi*(barx-z11))/z01)))*ati
    end if
    NoRec1=bary*hx
    end function

    function dRztdt(barx,ti)
    real(kind=8)dRztdt,barx,hx,ti,dati
    dati=-omega*kr*sin(omega*ti-phi1)
    if(barx<=p.or.barx>=q)then
        hx=dati
    else
        hx=(1.d0-(delta1/2.d0)*(1.d0+cos((pi*(barx-z11))/z01)))*dati
    end if
    dRztdt=hx
    end function

    real function grad_presion(t,w,N)
    implicit none
    real(kind=8)    ::PI=4.d0*atan(1.d0)
    real(kind=8)    ::t,AUXF,AUXF1,j,w
    integer(kind=4) ::i,N
    AUXF=0.d0
    j=1.d0
        do i=2,2*N,2
            j=j+1.d0
            AUXF1=( (1+COS(w*j))/(PI*( (j**2.d0)-1.d0) )*cos(j*w*t))
                AUXF=AUXF+AUXF1
        end do
            GRAD_PRESION=((1.d0/PI)+0.5d0*sin(w*t)-AUXF) !+ SIN(2.d0*t)
            !GRAD_PRESION=0.1+0.02*COS(t)-AUXF !+ SIN(2.d0*t)
    end function
    
    real function grad_presion2(t,w)
    implicit none
    real(kind=8) t,w,A0,A11
    A0=0.1d0
    A11=0.2d0*A0
    GRAD_PRESION2=-A0-A11*cos(w*t)
    end function
    
    function dRztdz(barx,ti)
    real(kind=8)dRztdz,barx,hx,ti,ati
    ati=1.d0+kr*cos(omega*ti-phi1)!COS(0.1*omega*ti-phi)!
    if(barx<=p.OR.barx>=q)then
        hx=0.d0
    else
        hx=(pi/z01)*(delta1/2.d0)*sin((pi*(barx-z11))/z01)*ati
    end if
    dRztdz=hx
    end function dRztdz   
    
    function selector_frontera(i,j,mi,nj) result(selector)
    integer(kind=4)::i,j,mi,nj,selector
    selector=0
    if(i==1)then
        if(j==1)selector=1                      !Esquina inferior izquierda
        if(j==nj-1)selector=2                   !Esquina superior izquierda
        if(j.ge.2.and.j.le.nj-2) selector=5     !Frontera izquierda menos las esquinas
    end if
    if(i==mi-1)then
        if(j==1)selector=3                      !Esquina inferior derecha
        if(j==nj-1)selector=4                   !Esquina superior derecha
        if(j.ge.2.and.j.le.nj-2)selector=6      !Frontera derecha menos las esquinas
        
    end if
    if(j==1)then
        if(i.ge.2.and.i.le.mi-2)selector=7      !Frontera inferior menos las esquinas
    else
        if(j==nj-1)then
            if(i.ge.2.and.i.le.mi-2)selector=8  !Frontera superior menos las esquinas
        end if
    end if
    end function
end module functions