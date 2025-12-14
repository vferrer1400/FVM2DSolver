!Descripción : programa que resuelve ecuaciones parabólicas mediante volumen finito.
!Compilación : gfortran -g -o fvm_structured fvm_structured.f90 subroutines.f90 constants.f90 derived_types.f90 functions.f90
!Nombre      : Victor Hugo Ferrer Lopez
!Unidad      : ESIME Zacatenco/Azcapotzalco
!Departamento: Ingeniería mecánica
program main_FVM
    use constants
    use subroutines
    use types
    implicit none

    type(cv_info),allocatable,dimension(:,:)::cv             !Datos topologicos del volumen de control,
                                                             !su dimensión es nel=(mi-1)*(nj-1)
    type(fc_info),allocatable,dimension(:,:)::f              !Datos topologicos de las caras del volumen de control
    real(kind=8),allocatable,dimension(:)   ::x,y            !Coordenadas x e y de cada nodo, su dimensión es nn=mi*nj
    real(kind=8),allocatable,dimension(:,:) ::u,u_n,v,v_n    !u,v:velocidades en tiempo r+1, u_n,v_n:velocidades en tiempo n
    real(kind=8),allocatable,dimension(:,:) ::pr,temp,du,dv  !pr:presión, temp:temperatura, du y dv diferencias de u y v
    integer(kind=4)                         ::i,j,itera,count!Contadores y variables para loops

    allocate(cv(mi-1,nj-1),f(mi-1,nj-1))
    allocate(u(0:mi,0:nj),u_n(0:mi,0:nj))
    allocate(v(0:mi,0:nj),v_n(0:mi,0:nj))
    allocate(temp(0:mi,0:nj),pr(0:mi,0:nj))
    allocate(du(0:mi,0:nj),dv(0:mi,0:nj))
    allocate(x(nn),y(nn))

    itera=1
    u_n=0.d0
    v_n=0.d0
    u=0.d0
    v=0.d0
    pr=0.d0
    !*******Generación de la malla
    call mesh_str(cv,f,x,y)
    
    !*******Solución de las ecuaciones
    do itera=1,500000
        du=1.d0 ! inicialización de los residuos
        dv=1.d0
        call initial_boundary(u,v,du,dv,pr,cv%x_cell,cv%y_cell,itera,0.02d0)
        u_n=u ! u_n: es la velcidad en tiempo n para la siguiente iteración
        v_n=v
        !******* Solución de las ecuaciones con el método ADI/Newton
        do while(maxval(dabs(du(1:mi-1,1:nj-1))).gt.1e-8.or.maxval(dabs(dv(1:mi-1,1:nj-1))).gt.1e-8)
            !******* Solución de cantidad de movimiento en dirección i
            call u_vel(cv%area,f%area(1),f%area(2),f%area(3),f%area(4),&
                       f%nfnc(1),f%nfnc(2),f%nfnc(3),f%nfnc(4),&
                       f%nx(1),f%nx(2),f%nx(3),f%nx(4),f%ny(1),f%ny(2),f%ny(3),f%ny(4),&
                       u_n,u,du,v_n,v,dv,pr,itera)
            call v_vel(cv%area,f%area(1),f%area(2),f%area(3),f%area(4),&
                       f%nfnc(1),f%nfnc(2),f%nfnc(3),f%nfnc(4),&
                       f%nx(1),f%nx(2),f%nx(3),f%nx(4),f%ny(1),f%ny(2),f%ny(3),f%ny(4),&
                       v_n,v,dv,u_n,u,du,pr,itera)
            !******* Solución de cantidad de movimiento n dirección j
        end do

      print*,'Velocity field prediction'
      call u_prediction(u,pr,f%nfnc(2),f%nfnc(4))
      call v_prediction(v,pr,f%nfnc(1),f%nfnc(3))
      print*,'Pressure field prediction'
      call pressure_correction(f%area(1),f%area(2),f%area(3),f%area(4),&
                               f%nx(1),f%ny(1),f%nx(2),f%ny(2),f%nx(3),f%ny(3),f%nx(4),f%ny(4),&
                               f%nfnc(1),f%nfnc(2),f%nfnc(3),f%nfnc(4),&
                               u,v,pr,cv%area)
     print*, 'Velocity field correction'
     call u_corrector(u,pr,f%nfnc(2),f%nfnc(4))
     call v_corrector(v,pr,f%nfnc(1),f%nfnc(3))
        
3002    format(I6,T20,f15.8,T40,f15.8,T60,f15.8)
        write(*,3002) itera,maxval(dabs(du(1:mi-1,1:nj-1))),maxval(dabs(u)),maxval(dabs(v))
        write(3,1002) dti*itera,grad_presion2(real(itera)*dti,1.d0); 1002 format(2g20.10)
        
        if(mod(dfloat(itera),imptec)==0.d0)then
            call tecplot(dfloat(itera),cv,x,y,u,v,pr)          
        end if
    end do
    deallocate(cv,f,u,u_n,v,v_n)
    deallocate(temp,pr,du,dv,x,y)
    
end program main_FVM    