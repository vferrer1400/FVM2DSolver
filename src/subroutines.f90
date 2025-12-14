module subroutines
    use constants
    use functions
    use types
    implicit none
    
  !***Declaraci�n de interfaces para las subroutinas
    interface fvm
        module procedure mesh_str
        module procedure initial_boundary
        module procedure u_vel
        module procedure tecplot
    end interface fvm
    
    contains
    !****************************************************************************!
    !****************************************************************************!    
    !*********  SUBRUTINA QUE PRODUCE LA MALLA Y LOS DATOS TOPOLOGICOS  *********!
    !****************************************************************************!
    !****************************************************************************!
    subroutine mesh_str(cv,f,x,y)
    implicit none
    type(cv_info),dimension(:,:),intent(out)::cv
    type(fc_info),dimension(:,:),intent(out)::f
    real(kind=8),dimension(:),intent(out)   ::x,y
    real(kind=8)                            ::area1,area2
    integer(kind=4)                         ::i,j,k,ii,jj,kk
    character(len=9)::type_element='NO APLICA'
    open(unit=2,file='temperaturas.dat')
    !*******Generaci�n de las coordenadas nodales
    do j=1,nj
        do i=1,mi
            ii=(j-1)*mi+i !contador para nodos
            x(ii)=50.d0*(dfloat(i-1)/dfloat(mi-1))    !Coordenada "x" del ii-�simo nodo
            y(ii)=1.d0*(dfloat(j-1)/dfloat(nj-1))    !Coordenada "y" del ii-�simo nodo
            y(ii)=NoRec1(x(ii),y(ii)) !falta el argumento ti para las contracciones
        end do
    end do
    !*******Inicializaci�n de contador jj
    jj=0
    !*******Generaci�n de datos topol�gicos y de conectividad
    do j=1,nj-1
       do i=1,mi-1
          ii=(j-1)*(mi-1)+i                        !contador para el n�mero de volumen de control
          
          if(mod(dfloat(ii+jj),dfloat(mi))==0)then !Condici�n para la correcta numeraci�n de los
             jj=jj+1                               !nodos al momento de cambiar el indice "i"
          end if
          !*******Asignaci�n del n�mero de elemento
          cv(i,j)%number=ii
          !*******Determinacion de volumenes de control con caras frontera
          if(i==1.or.i==mi-1.or.j==1.or.j==nj-1)then
             cv(i,j)%type_v=.true.
          else
             cv(i,j)%type_v=.false.
          end if
          !*******Asignaci�n de nodos del volumen de control
          cv(i,j)%nodes(1)=ii+jj
          cv(i,j)%nodes(2)=ii+jj+1
          cv(i,j)%nodes(3)=ii+mi+jj+1
          cv(i,j)%nodes(4)=ii+mi+jj
          !*******Asignaci�n de las coordenadas "x" que conforman al volumen de control
          cv(i,j)%xi_node(1)=x(ii+jj)
          cv(i,j)%xi_node(2)=x(ii+jj+1)
          cv(i,j)%xi_node(3)=x(ii+mi+jj+1)
          cv(i,j)%xi_node(4)=x(ii+mi+jj)
          !*******Asignaci�n de las coordenadas "y" que conforman al volumen de control
          cv(i,j)%yi_node(1)=y(ii+jj)
          cv(i,j)%yi_node(2)=y(ii+jj+1)
          cv(i,j)%yi_node(3)=y(ii+mi+jj+1)
          cv(i,j)%yi_node(4)=y(ii+mi+jj)
          !*******Calculo del �rea del volumen de control
          area1=area_tri(cv(i,j)%xi_node(1),cv(i,j)%xi_node(2),cv(i,j)%xi_node(4),&
                         cv(i,j)%yi_node(1),cv(i,j)%yi_node(2),cv(i,j)%yi_node(4))
          area2=area_tri(cv(i,j)%xi_node(2),cv(i,j)%xi_node(3),cv(i,j)%xi_node(4),&
                         cv(i,j)%yi_node(2),cv(i,j)%yi_node(3),cv(i,j)%yi_node(4))
          cv(i,j)%area=area1+area2
          !*******Determinaci�n de las coordenadas de los centroides
          cv(i,j)%x_cell=centroid_quad(cv(i,j)%xi_node(1),cv(i,j)%xi_node(2),cv(i,j)%xi_node(3),&
                                       cv(i,j)%xi_node(4),area1,area2)
          cv(i,j)%y_cell=centroid_quad(cv(i,j)%yi_node(1),cv(i,j)%yi_node(2),cv(i,j)%yi_node(3),&
                                       cv(i,j)%yi_node(4),area1,area2)
          !*******Bucle para calcular datos de las caras del volumen de control
          do k=1,4
             kk=k+1
             if(k==4)then
                kk=1
             end if
             !*******Calculo del vector normal a la cara k-esima
             f(i,j)%nx(k)  = x_vector(cv(i,j)%xi_node(k),cv(i,j)%xi_node(kk),cv(i,j)%yi_node(k),cv(i,j)%yi_node(kk))
             f(i,j)%ny(k)  = y_vector(cv(i,j)%xi_node(k),cv(i,j)%xi_node(kk),cv(i,j)%yi_node(k),cv(i,j)%yi_node(kk))
             !*******Calculo del area de cada cara 
             f(i,j)%area(k)=face_area(cv(i,j)%xi_node(k),cv(i,j)%xi_node(kk),cv(i,j)%yi_node(k),cv(i,j)%yi_node(kk))
             !*******Calculo de las coordenadas que definen el punto medio de la cara
             f(i,j)%x_mi(k)=(cv(i,j)%xi_node(k)+cv(i,j)%xi_node(kk))/2.d0
             f(i,j)%y_mi(k)=(cv(i,j)%yi_node(k)+cv(i,j)%yi_node(kk))/2.d0
          end do
       end do
    end do
    do j=1,nj-1
       do i=1,mi-1
          !*******Calculo de la proyeccion de la distancia entre centroides y el vector normal a la cara
          do k=1,4
             kk=k+1
             if(k==4)then
                kk=1
             end if
             Select case(k)
             case(1)
                if(j==1.and.cv(i,j)%type_v.eqv..true.)then
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k),f(i,j)%ny(k),cv(i,j)%x_cell,cv(i,j)%y_cell,&
                        f(i,j)%x_mi(k),f(i,j)%y_mi(k))
                else
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k),f(i,j)%ny(k),cv(i,j)%x_cell,cv(i,j)%y_cell,&
                        cv(i,j-1)%x_cell,cv(i,j-1)%y_cell)
                end if
             case(2)
                if(i==mi-1.and.cv(i,j)%type_v.eqv..true.)then
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k)  ,f(i,j)%ny(k) ,cv(i,j)%x_cell,cv(i,j)%y_cell,&
                                               f(i,j)%x_mi(k),f(i,j)%y_mi(k))
                else
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k),f(i,j)%ny(k),cv(i,j)%x_cell,cv(i,j)%y_cell,&
                                                                         cv(i+1,j)%x_cell,cv(i+1,j)%y_cell)
                end if
             case(3)
                if(j==nj-1.and.cv(i,j)%type_v.eqv..true.)then
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k)  ,f(i,j)%ny(k) ,cv(i,j)%x_cell,cv(i,j)%y_cell,&
                                               f(i,j)%x_mi(k),f(i,j)%y_mi(k))
                else
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k),f(i,j)%ny(k),cv(i,j)%x_cell,cv(i,j)%y_cell,&
                                                                         cv(i,j+1)%x_cell,cv(i,j+1)%y_cell)
                end if                
             case(4)
                if(i==1.and.cv(i,j)%type_v.eqv..true.)then
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k)  ,f(i,j)%ny(k) ,cv(i,j)%x_cell,cv(i,j)%y_cell,&
                                               f(i,j)%x_mi(k),f(i,j)%y_mi(k))
                else
                   f(i,j)%nfnc(k)=v_projection(f(i,j)%nx(k),f(i,j)%ny(k),cv(i,j)%x_cell,cv(i,j)%y_cell,&
                                                                         cv(i-1,j)%x_cell,cv(i-1,j)%y_cell)
                end if             
             end select
          end do
          !*******Escritura en consola de datos geom�tricos
          if(cv(i,j)%type_v.eqv..true.)then
             type_element='FRONTERA'
          else
             type_element='INTERIOR'
          end if
          write(2,2001),CV(i,j)%NUMBER,TYPE_ELEMENT;2001 format(&
               '----------------------------------------------------------------',/,&
               &T2,'No. ELEMENTO',T13,I6,T20, '|',' TIPO DE ELEMENTO :',A/,&
               &'---------------------------------------------------------------')
2002      format(T8,'NODOS',T20,'|',4I10)
          write(2,2002),CV(i,j)%nodes(1),CV(i,j)%nodes(2),CV(i,j)%nodes(3),CV(i,j)%nodes(4)
2003      format(T10,A,9X,'|',4F10.4)                    
2004      format(T6,A,5X,'|',4F10.4)
          write(2,2003),'X',CV(i,j)%XI_NODE(1),CV(i,j)%XI_NODE(2),CV(i,j)%XI_NODE(3),CV(i,j)%XI_NODE(4)
          write(2,2003),'Y',CV(i,j)%YI_NODE(1),CV(i,j)%YI_NODE(2),CV(i,j)%YI_NODE(3),CV(i,j)%YI_NODE(4)
          write(2,2004),'CENTROIDE',CV(i,j)%X_CELL,CV(i,j)%Y_CELL,CV(i,j)%AREA
          write(2,2005);2005 format('----------------------------------------------------------------',/,&
               &T7,'VECTOR',T20, '|',T40,'CARA'/,&
               &T20,'|--------------------------------------------',/,&
               &T7,'NORMAL',T20,'|',T28,'1',T38,'2',T48,'3',T58,'4',/,&
               &'----------------------------------------------------------------'    )
2006      format(T9,A,T20,'|',4F10.4) 
2007      format(T8,A,T20,'|',4F10.4,/,'----------------------------------------------------------------',/,/)
          write(2,2006),'NX',F(i,j)%NX(1),F(i,j)%NX(2),F(i,j)%NX(3),F(i,j)%NX(4)
          write(2,2006),'NY',F(i,j)%NY(1),F(i,j)%NY(2),F(i,j)%NY(3),F(i,j)%NY(4)
          write(2,2006),'dN',F(i,j)%nfnc(1),F(i,j)%nfnc(2),F(i,j)%nfnc(3),F(i,j)%nfnc(4)
          write(2,2007),'AREA',F(i,j)%area(1),F(i,j)%area(2),F(i,j)%area(3),F(i,j)%area(4)
       end do
    end do
    close(2)
    end subroutine mesh_str

    !****************************************************************************!
    !****************************************************************************!    
    !******  SUBRUTINA QUE DEFINE LAS CONDICIONES INICIALES Y DE FRONTERA  ******!
    !****************************************************************************!
    !****************************************************************************!
    subroutine initial_boundary(u,v,du,dv,pr,x,y,itera,w)
    real(kind=8),dimension(0:,0:),intent(inout)::u,v,du,dv,pr
    real(kind=8),dimension(:,:)  ,intent(in)   ::y,x
    real(kind=8)                 ,intent(in)   ::w
    integer(kind=4)                            ::itera,i,j
    if(itera==1)then
        u=0.d0
        v=0.d0
        do i=1,mi-1
            do j=1,nj-1
                pr(i,j)=0.05d0*(50.d0-x(i,j))
            end do
        end do
    end if
	!*******Condiciones de frontera
    do i=0,mi
        u(i,0)=u(i,1)
       du(i,0)=du(i,1)
        v(i,0)=0.d0
       dv(i,0)=0.d0
       pr(i,0)=pr(i,1)
        u(i,nj)=0.d0
       du(i,nj)=0.d0
        v(i,nj)=0.d0
       dv(i,nj)=0.d0
       pr(i,nj)=pr(i,nj-1)
    end do
    do j=0,nj
       u(0,j)=u(1,j)
       du(0,j)=du(1,j)
       v(0,j)=0.d0
       dv(0,j)=0.d0
       pr(0,j)=2.5d0!grad_presion2(itera*dti,w)
       u(mi,j)=u(mi-1,j)
       du(mi,j)=du(mi-1,j)
       v(mi,j)=0.d0
       dv(mi,j)=0.d0
       pr(mi,j)=0.d0
    end do
    end subroutine initial_boundary

    !****************************************************************************!
    !****************************************************************************! 
    !********  SUBRUTINA QUE RESUELVE LA ECUACI�N DE CALOR EN TERMINOS   ********!
    !********                       DE LA TEMPERATURA                    ********!
    !****************************************************************************!
    !****************************************************************************!
    subroutine u_vel(vol,s1,s2,s3,s4,&
                     dn1,dn2,dn3,dn4,&
                     nx1,nx2,nx3,nx4,ny1,ny2,ny3,ny4,&
                     u_n,u_r,du,v_n,v,dv,pr,itera)
    implicit none
    
    !variables de entrada y/o salida
    real(kind=8),dimension(:,:),intent(in)      ::vol,s1,s2,s3,s4
    real(kind=8),dimension(:,:),intent(in)      ::dn1,dn2,dn3,dn4
    real(kind=8),dimension(:,:),intent(in)      ::nx1,nx2,nx3,nx4,ny1,ny2,ny3,ny4
    real(kind=8),dimension(0:,0:),intent(inout) ::u_n,u_r,v_n,v,du,dv,pr
    integer(kind=4),intent(in)                  ::itera
    !variables internas
    real(kind=8),allocatable,dimension(:,:)     ::res,chi,dpdz,du_r
    real(kind=8),allocatable,dimension(:,:)     ::unk1,unk2,unk3,unk4
    real(kind=8),allocatable,dimension(:,:)     ::urk1,urk2,urk3,urk4
    real(kind=8),allocatable,dimension(:)       ::ai,bi,ci,ri,ui
    real(kind=8),allocatable,dimension(:)       ::aj,bj,cj,rj,uj
    integer(kind=4)                             ::i,j,k,selector

    allocate(res(mi-1,nj-1),chi(mi-1,nj-1))
    allocate(unk1(mi-1,nj-1),unk2(mi-1,nj-1),unk3(mi-1,nj-1),unk4(mi-1,nj-1))
    allocate(urk1(mi-1,nj-1),urk2(mi-1,nj-1),urk3(mi-1,nj-1),urk4(mi-1,nj-1))
    allocate(dpdz(mi-1,nj-1),du_r(0:mi,0:nj))
    allocate(ai(mi-1),bi(mi-1),ci(mi-1),ri(mi-1),ui(mi-1))
    allocate(aj(nj-1),bj(nj-1),cj(nj-1),rj(nj-1),uj(nj-1))
    
    !*******Declaraci�n del residuo
    do j=1,nj-1
        do i=1,mi-1
            dPdz(i,j)=0.5d0*(pr(i+1,j)-pr(i-1,j) )/( dn2(i,j)+dn4(i,j) )
            selector=selector_frontera(i,j,mi,nj)
            select case(selector)
            case(1)!Esquina inferior izquierda
                unk1(i,j)=ny1(i,j)* v_n(i,j-1)              + nx1(i,j)* u_n(i,j-1)
                unk2(i,j)=ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0 + nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0
                unk3(i,j)=ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0 + nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0
                unk4(i,j)=ny4(i,j)* v_n(i-1,j)              + nx4(i,j)* u_n(i-1,j)
                urk1(i,j)=ny1(i,j)* v(i,j-1)              + nx1(i,j)* u_r(i,j-1)
                urk2(i,j)=ny2(i,j)*(v(i,j)+v(i+1,j))/2.d0 + nx2(i,j)*(u_r(i,j)+u_r(i+1,j))/2.d0
                urk3(i,j)=ny3(i,j)*(v(i,j)+v(i,j+1))/2.d0 + nx3(i,j)*(u_r(i,j)+u_r(i,j+1))/2.d0
                urk4(i,j)=ny4(i,j)* v(i-1,j)              + nx4(i,j)* u_r(i-1,j)
            case(2)!Esquina superior izquierda
                unk1(i,j)=ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0 + nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0
                unk2(i,j)=ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0 + nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0
                unk3(i,j)=ny3(i,j)* v_n(i,j+1)              + nx3(i,j)* u_n(i,j+1)
                unk4(i,j)=ny4(i,j)* v_n(i-1,j)              + nx4(i,j)* u_n(i-1,j)
                urk1(i,j)=ny1(i,j)*(v(i,j)+v(i,j-1))/2.d0 + nx1(i,j)*(u_r(i,j)+u_r(i,j-1))/2.d0
                urk2(i,j)=ny2(i,j)*(v(i,j)+v(i+1,j))/2.d0 + nx2(i,j)*(u_r(i,j)+u_r(i+1,j))/2.d0
                urk3(i,j)=ny3(i,j)* v(i,j+1)              + nx3(i,j)* u_r(i,j+1)
                urk4(i,j)=ny4(i,j)* v(i-1,j)              + nx4(i,j)* u_r(i-1,j)
   
            case(3)!Esquina inferior derecha
                unk1(i,j)=ny1(i,j)*v_n(i,j-1)               + nx1(i,j)* u_n(i,j-1)
                unk2(i,j)=ny2(i,j)*v_n(i+1,j)               + nx2(i,j)* u_n(i+1,j)
                unk3(i,j)=ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0 + nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0
                unk4(i,j)=ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0 + nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0
                urk1(i,j)=ny1(i,j)* v(i,j-1)              + nx1(i,j)* u_r(i,j-1)
                urk2(i,j)=ny2(i,j)* v(i+1,j)              + nx2(i,j)* u_r(i+1,j)
                urk3(i,j)=ny3(i,j)*(v(i,j)+v(i,j+1))/2.d0 + nx3(i,j)*(u_r(i,j)+u_r(i,j+1))/2.d0
                urk4(i,j)=ny4(i,j)*(v(i,j)+v(i-1,j))/2.d0 + nx4(i,j)*(u_r(i,j)+u_r(i-1,j))/2.d0
            case(4)!Esquina superior derecha
                unk1(i,j)=ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0 + nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0
                unk2(i,j)=ny2(i,j)* v_n(i+1,j)              + nx2(i,j)* u_n(i+1,j)
                unk3(i,j)=ny3(i,j)* v_n(i,j+1)              + nx3(i,j)* u_n(i,j+1)
                unk4(i,j)=ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0 + nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0
                urk1(i,j)=ny1(i,j)*(v(i,j)+v(i,j-1))/2.d0 + nx1(i,j)*(u_r(i,j)+u_r(i,j-1))/2.d0
                urk2(i,j)=ny2(i,j)*(v(i,j)+v(i+1,j))/2.d0 + nx2(i,j)*(u_r(i,j)+u_r(i+1,j))/2.d0
                urk3(i,j)=ny3(i,j)*(v(i,j)+v(i,j+1))/2.d0 + nx3(i,j)*(u_r(i,j)+u_r(i,j+1))/2.d0
                urk4(i,j)=ny4(i,j)*(v(i,j)+v(i-1,j))/2.d0 + nx4(i,j)*(u_r(i,j)+u_r(i-1,j))/2.d0
            case(5)!Frontera izquierda menos las esquinas
                unk1(i,j)=ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0 + nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0
                unk2(i,j)=ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0 + nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0
                unk3(i,j)=ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0 + nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0
                unk4(i,j)=ny4(i,j)* v_n(i-1,j)              + nx4(i,j)* u_n(i-1,j)
                urk1(i,j)=ny1(i,j)*(v(i,j)+v(i,j-1))/2.d0 + nx1(i,j)*(u_r(i,j)+u_r(i,j-1))/2.d0
                urk2(i,j)=ny2(i,j)*(v(i,j)+v(i+1,j))/2.d0 + nx2(i,j)*(u_r(i,j)+u_r(i+1,j))/2.d0
                urk3(i,j)=ny3(i,j)*(v(i,j)+v(i,j+1))/2.d0 + nx3(i,j)*(u_r(i,j)+u_r(i,j+1))/2.d0
                urk4(i,j)=ny4(i,j)* v(i-1,j)              + nx4(i,j)* u_r(i-1,j)
            case(6)!Frontera derecha menos las esquinas
                unk1(i,j)=ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0 + nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0
                unk2(i,j)=ny2(i,j)* v_n(i+1,j)              + nx2(i,j)* u_n(i+1,j)
                unk3(i,j)=ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0 + nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0
                unk4(i,j)=ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0 + nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0
                urk1(i,j)=ny1(i,j)*(v(i,j)+v(i,j-1))/2.d0 + nx1(i,j)*(u_r(i,j)+u_r(i,j-1))/2.d0
                urk2(i,j)=ny2(i,j)* v(i+1,j)              + nx2(i,j)* u_r(i+1,j)
                urk3(i,j)=ny3(i,j)*(v(i,j)+v(i,j+1))/2.d0 + nx3(i,j)*(u_r(i,j)+u_r(i,j+1))/2.d0
                urk4(i,j)=ny4(i,j)*(v(i,j)+v(i-1,j))/2.d0 + nx4(i,j)*(u_r(i,j)+u_r(i-1,j))/2.d0
            case(7)!Frontera inferior menos las esquinas
                unk1(i,j)=ny1(i,j)* v_n(i,j-1)              + nx1(i,j)* u_n(i,j-1)
                unk2(i,j)=ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0 + nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0
                unk3(i,j)=ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0 + nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0
                unk4(i,j)=ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0 + nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0
                urk1(i,j)=ny1(i,j)* v(i,j-1)              + nx1(i,j)* u_r(i,j-1)
                urk2(i,j)=ny2(i,j)*(v(i,j)+v(i+1,j))/2.d0 + nx2(i,j)*(u_r(i,j)+u_r(i+1,j))/2.d0
                urk3(i,j)=ny3(i,j)*(v(i,j)+v(i,j+1))/2.d0 + nx3(i,j)*(u_r(i,j)+u_r(i,j+1))/2.d0
                urk4(i,j)=ny4(i,j)*(v(i,j)+v(i-1,j))/2.d0 + nx4(i,j)*(u_r(i,j)+u_r(i-1,j))/2.d0
            case(8)!Frontera superior menos las esquinas
                unk1(i,j)=ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0 + nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0
                unk2(i,j)=ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0 + nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0
                unk3(i,j)=ny3(i,j)* v_n(i,j+1)              + nx3(i,j)* u_n(i,j+1)
                unk4(i,j)=ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0 + nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0
                urk1(i,j)=ny1(i,j)*(v(i,j)+v(i,j-1))/2.d0 + nx1(i,j)*(u_r(i,j)+u_r(i,j-1))/2.d0
                urk2(i,j)=ny2(i,j)*(v(i,j)+v(i+1,j))/2.d0 + nx2(i,j)*(u_r(i,j)+u_r(i+1,j))/2.d0
                urk3(i,j)=ny3(i,j)* v(i,j+1)              + nx3(i,j)* u_r(i,j+1)
                urk4(i,j)=ny4(i,j)*(v(i,j)+v(i-1,j))/2.d0 + nx4(i,j)*(u_r(i,j)+u_r(i-1,j))/2.d0
            case default
                unk1(i,j)=ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0 + nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0
                unk2(i,j)=ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0 + nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0
                unk3(i,j)=ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0 + nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0
                unk4(i,j)=ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0 + nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0
                urk1(i,j)=ny1(i,j)*(v(i,j)+v(i,j-1))/2.d0 + nx1(i,j)*(u_r(i,j)+u_r(i,j-1))/2.d0
                urk2(i,j)=ny2(i,j)*(v(i,j)+v(i+1,j))/2.d0 + nx2(i,j)*(u_r(i,j)+u_r(i+1,j))/2.d0
                urk3(i,j)=ny3(i,j)*(v(i,j)+v(i,j+1))/2.d0 + nx3(i,j)*(u_r(i,j)+u_r(i,j+1))/2.d0
                urk4(i,j)=ny4(i,j)*(v(i,j)+v(i-1,j))/2.d0 + nx4(i,j)*(u_r(i,j)+u_r(i-1,j))/2.d0
            end select
            res(i,j)=u_n(i,j)-u_r(i,j)+&
                ((dti)/(2.d0*vol(i,j)))*(&
                (nu*s4(i,j)/dn4(i,j))*( u_n(i-1,j)+u_r(i-1,j)-u_n(i,j)-u_r(i,j) ) +&
                (nu*s2(i,j)/dn2(i,j))*( u_n(i+1,j)+u_r(i+1,j)-u_n(i,j)-u_r(i,j) ) +&
                (nu*s1(i,j)/dn1(i,j))*( u_n(i,j-1)+u_r(i,j-1)-u_n(i,j)-u_r(i,j) ) +&
                (nu*s3(i,j)/dn3(i,j))*( u_n(i,j+1)+u_r(i,j+1)-u_n(i,j)-u_r(i,j) ) -&
                (unk4(i,j)*s4(i,j)/2.d0)*( u_n(i-1,j)+u_n(i,j)) - (urk4(i,j)*s4(i,j)/2.d0)*( u_r(i-1,j)-u_r(i,j))-&
                (unk2(i,j)*s2(i,j)/2.d0)*( u_n(i+1,j)+u_n(i,j)) - (urk4(i,j)*s2(i,j)/2.d0)*( u_r(i+1,j)-u_r(i,j))-&
                (unk1(i,j)*s1(i,j)/2.d0)*( u_n(i,j-1)+u_n(i,j)) - (urk1(i,j)*s1(i,j)/2.d0)*( u_r(i,j-1)-u_r(i,j))-&
                (unk3(i,j)*s3(i,j)/2.d0)*( u_n(i,j+1)+u_n(i,j)) - (urk3(i,j)*s3(i,j)/2.d0)*( u_r(i,j+1)-u_r(i,j))-&
                0.5d0*(nx4(i,j)*s4(i,j))*(u_r(i,j)+u_r(i-1,j))*(dv(i-1,j)+dv(i,j))-&
                0.5d0*(nx2(i,j)*s2(i,j))*(u_r(i,j)+u_r(i+1,j))*(dv(i+1,j)+dv(i,j))-&
                0.5d0*(nx1(i,j)*s1(i,j))*(u_r(i,j)+u_r(i,j-1))*(dv(i,j-1)+dv(i,j))-&
                0.5d0*(nx3(i,j)*s3(i,j))*(u_r(i,j)+u_r(i,j+1))*(dv(i,j+1)+dv(i,j))-2.d0*dPdz(i,j)*vol(i,j) )
        end do
    end do
    
    !*******Barrido en la direcci�n nj
    do j=1,nj-1
        !*******Condiciones de frontera en i = 1--------------
        i=1
        ai(i)=0.d0!(0.5d0*dti*s4(i,j)/vol(i,j))*( 0.5d0*urk4(i,j) )
        ci(i)=(0.5d0*dti*s2(i,j)/vol(i,j))*( 0.50d0*urk2(i,j) + 0.25d0*nx2(i,j)*(u_r(i,j)+u_r(i+1,j)) - nu/dn2(i,j) )
        bi(i)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s4(i,j)*(       urk4(i,j) + 0.50d0*nx4(i,j)*(u_r(i,j)+u_r(i-1,j))               ) + &
                 s2(i,j)*( 0.5d0*urk2(i,j) + 0.25d0*nx2(i,j)*(u_r(i,j)+u_r(i+1,j)) + nu/dn2(i,j) )  )
        ri(i)=res(i,j)
        !*******Condiciones de frontera en i = mi-1--------------
        i=mi-1
        ai(i)=(0.5d0*dti*s4(i,j)/vol(i,j))*( 0.50d0*urk4(i,j) + 0.25d0*nx4(i,j)*(u_r(i,j)+u_r(i-1,j)) - nu/dn4(i,j) )
        ci(i)=0.d0!(0.5d0*dti*s2(i,j)/vol(i,j))*( 0.5d0*urk2(i,j)-nu/dn2(i,j) )
        bi(i)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s4(i,j)*( 0.5d0*urk4(i,j) + 0.25d0*nx4(i,j)*(u_r(i,j)+u_r(i-1,j)) + nu/dn4(i,j) ) + &
                 s2(i,j)*(       urk2(i,j) + 0.50d0*nx2(i,j)*(u_r(i,j)+u_r(i+1,j))               )  )
        ri(i)=res(i,j)
        do i=2,mi-2
            ai(i)=(0.5d0*dti*s4(i,j)/vol(i,j))*( 0.50d0*urk4(i,j) + 0.25d0*nx4(i,j)*(u_r(i,j)+u_r(i-1,j)) - nu/dn4(i,j) )
            ci(i)=(0.5d0*dti*s2(i,j)/vol(i,j))*( 0.50d0*urk2(i,j) + 0.25d0*nx2(i,j)*(u_r(i,j)+u_r(i+1,j)) - nu/dn2(i,j) )
            bi(i)=1.d0+(0.5d0*dti/vol(i,j))*&
                  (  s4(i,j)*( 0.50d0*urk4(i,j) + 0.25d0*nx4(i,j)*(u_r(i,j)+u_r(i-1,j)) + nu/dn4(i,j) ) + &
                     s2(i,j)*( 0.50d0*urk2(i,j) + 0.25d0*nx2(i,j)*(u_r(i,j)+u_r(i+1,j)) + nu/dn2(i,j) )  )
            ri(i)=res(i,j)
        end do
        !******Solucion de la matr�z tridiagonal mediante el algoritmo de Thomas
        call tridiagonal(ai,bi,ci,ri,ui,mi-1)
        do i=1,mi-1
            chi(i,j)=ui(i)
        end do  
    end do
    !*******Barrido en la direcci�n mi
    do i=1,mi-1
        !*******Condiciones de frontera en j = 1 --------------
        j=1
        aj(j)=0.d0!(0.5d0*dti*s1(i,j)/vol(i,j))*( 0.5d0*urk1(i,j)-nu/dn1(i,j) )
        cj(j)=(0.5d0*dti*s3(i,j)/vol(i,j))*( 0.50d0*urk3(i,j) + 0.25d0*nx3(i,j)*(u_r(i,j)+u_r(i,j+1)) - nu/dn3(i,j) )
        bj(j)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s1(i,j)*(        urk1(i,j) + 0.50d0*nx1(i,j)*(u_r(i,j)+u_r(i,j-1))               ) + &
                 s3(i,j)*( 0.50d0*urk3(i,j) + 0.25d0*nx3(i,j)*(u_r(i,j)+u_r(i,j+1)) + nu/dn3(i,j) )  )
        rj(1)=chi(i,1)!+(dti*nu*s3(i,1))/(2.d0*vol(i,1)*dn3(i,1))*(200-)
        !*******Condiciones de frontera en j = nj --------------
        j=nj-1
        aj(j)=(0.5d0*dti*s1(i,j)/vol(i,j))*( 0.5d0*urk1(i,j) + 0.25d0*nx1(i,j)*(u_r(i,j)+u_r(i,j-1)) - nu/dn1(i,j) )
        cj(j)=0.d0!(0.5d0*dti*s3(i,j)/vol(i,j))*( 0.5d0*urk3(i,j)-nu/dn3(i,j) )
        bj(j)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s1(i,j)*( 0.50d0*urk1(i,j) + 0.25d0*nx1(i,j)*(u_r(i,j)+u_r(i,j-1)) + nu/dn1(i,j) ) + &
                 s3(i,j)*(        urk3(i,j) + 0.50d0*nx3(i,j)*(u_r(i,j)+u_r(i,j+1)) + nu/dn3(i,j))  )
        rj(nj-1)=chi(i,nj-1)
        do j=2,nj-2
            aj(j)=(0.5d0*dti*s1(i,j)/vol(i,j))*( 0.5d0*urk1(i,j) + 0.25d0*nx1(i,j)*(u_r(i,j)+u_r(i,j-1)) - nu/dn1(i,j) )
            cj(j)=(0.5d0*dti*s3(i,j)/vol(i,j))*( 0.5d0*urk3(i,j) + 0.25d0*nx3(i,j)*(u_r(i,j)+u_r(i,j+1)) - nu/dn3(i,j) )
            bj(j)=1.d0+(0.5d0*dti/vol(i,j))*&
                  (  s1(i,j)*( 0.5d0*urk1(i,j) + 0.25d0*nx1(i,j)*(u_r(i,j)+u_r(i,j-1)) + nu/dn1(i,j) ) + &
                     s3(i,j)*( 0.5d0*urk3(i,j) + 0.25d0*nx3(i,j)*(u_r(i,j)+u_r(i,j+1)) + nu/dn3(i,j) )  )
            rj(j)=chi(i,j)
        end do
        !******Solucion de la matr�z tridiagonal mediante el algoritmo de Thomas
        call tridiagonal(aj,bj,cj,rj,uj,nj-1)
        do j=1,nj-1
            du_r(i,j)=uj(j)
            du(i,j)=uj(j)
            u_r(i,j)=u_r(i,j)+du_r(i,j)
        end do  
    end do
    write(*,*) maxval(dabs(du_r))    
    deallocate(res,chi,dpdz,du_r)
    deallocate(unk1,unk2,unk3,unk4)
    deallocate(urk1,urk2,urk3,urk4)
    deallocate(ai,bi,ci,ri,ui)
    deallocate(aj,bj,cj,rj,uj)
    end subroutine u_vel

    !****************************************************************************!
    !****************************************************************************! 
    !********  SUBRUTINA QUE RESUELVE LA ECUACI�N DE CALOR EN TERMINOS   ********!
    !********                       DE LA TEMPERATURA                    ********!
    !****************************************************************************!
    !****************************************************************************!
    subroutine v_vel(vol,s1,s2,s3,s4,&
                     dn1,dn2,dn3,dn4,&
                     nx1,nx2,nx3,nx4,ny1,ny2,ny3,ny4,&
                     v_n,v_r,dv,u_n,u,du,pr,itera)
    implicit none
    
    !variables de entrada y/o salida
    real(kind=8),dimension(:,:),intent(in)      ::vol,s1,s2,s3,s4
    real(kind=8),dimension(:,:),intent(in)      ::dn1,dn2,dn3,dn4
    real(kind=8),dimension(:,:),intent(in)      ::nx1,nx2,nx3,nx4,ny1,ny2,ny3,ny4
    real(kind=8),dimension(0:,0:),intent(inout) ::v_n,v_r,u_n,u,dv,du,pr
    integer(kind=4),intent(in)                  ::itera
    !variables internas
    real(kind=8),allocatable,dimension(:,:)     ::res,chi,dpdz,dv_r
    real(kind=8),allocatable,dimension(:,:)     ::unk1,unk2,unk3,unk4
    real(kind=8),allocatable,dimension(:,:)     ::urk1,urk2,urk3,urk4
    real(kind=8),allocatable,dimension(:)       ::ai,bi,ci,ri,ui
    real(kind=8),allocatable,dimension(:)       ::aj,bj,cj,rj,uj
    integer(kind=4)                             ::i,j,k,selector

    allocate(res(mi-1,nj-1),chi(mi-1,nj-1))
    allocate(unk1(mi-1,nj-1),unk2(mi-1,nj-1),unk3(mi-1,nj-1),unk4(mi-1,nj-1))
    allocate(urk1(mi-1,nj-1),urk2(mi-1,nj-1),urk3(mi-1,nj-1),urk4(mi-1,nj-1))
    allocate(dpdz(mi-1,nj-1),dv_r(0:mi,0:nj))
    allocate(ai(mi-1),bi(mi-1),ci(mi-1),ri(mi-1),ui(mi-1))
    allocate(aj(nj-1),bj(nj-1),cj(nj-1),rj(nj-1),uj(nj-1))
    
    !*******Declaraci�n del residuo
    do j=1,nj-1
        do i=1,mi-1
            dPdz(i,j)=0.5d0*(pr(i,j+1)-pr(i,j-1) )/( dn1(i,j)+dn3(i,j) )
            selector=selector_frontera(i,j,mi,nj)
            select case(selector)
            case(1)!Esquina inferior izquierda
                unk1(i,j)=nx1(i,j)* u_n(i,j-1)              + ny1(i,j)* v_n(i,j-1)
                unk2(i,j)=nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0 + ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0
                unk3(i,j)=nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0 + ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0
                unk4(i,j)=nx4(i,j)* u_n(i-1,j)              + ny4(i,j)* v_n(i-1,j)
                urk1(i,j)=nx1(i,j)* u(i,j-1)              + ny1(i,j)* v_r(i,j-1)
                urk2(i,j)=nx2(i,j)*(u(i,j)+u(i+1,j))/2.d0 + ny2(i,j)*(v_r(i,j)+v_r(i+1,j))/2.d0
                urk3(i,j)=nx3(i,j)*(u(i,j)+u(i,j+1))/2.d0 + ny3(i,j)*(v_r(i,j)+v_r(i,j+1))/2.d0
                urk4(i,j)=nx4(i,j)* u(i-1,j)              + ny4(i,j)* v_r(i-1,j)
            case(2)!Esquina superior izquierda
                unk1(i,j)=nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0 + ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0
                unk2(i,j)=nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0 + ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0
                unk3(i,j)=nx3(i,j)* u_n(i,j+1)              + ny3(i,j)* v_n(i,j+1)
                unk4(i,j)=nx4(i,j)* u_n(i-1,j)              + ny4(i,j)* v_n(i-1,j)
                urk1(i,j)=nx1(i,j)*(u(i,j)+u(i,j-1))/2.d0 + ny1(i,j)*(v_r(i,j)+v_r(i,j-1))/2.d0
                urk2(i,j)=nx2(i,j)*(u(i,j)+u(i+1,j))/2.d0 + ny2(i,j)*(v_r(i,j)+v_r(i+1,j))/2.d0
                urk3(i,j)=nx3(i,j)* u(i,j+1)              + ny3(i,j)* v_r(i,j+1)
                urk4(i,j)=nx4(i,j)* u(i-1,j)              + ny4(i,j)* v_r(i-1,j)
   
            case(3)!Esquina inferior derecha
                unk1(i,j)=nx1(i,j)*u_n(i,j-1)               + ny1(i,j)* v_n(i,j-1)
                unk2(i,j)=nx2(i,j)*u_n(i+1,j)               + ny2(i,j)* v_n(i+1,j)
                unk3(i,j)=nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0 + ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0
                unk4(i,j)=nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0 + ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0
                urk1(i,j)=nx1(i,j)* u(i,j-1)              + ny1(i,j)* v_r(i,j-1)
                urk2(i,j)=nx2(i,j)* u(i+1,j)              + ny2(i,j)* v_r(i+1,j)
                urk3(i,j)=nx3(i,j)*(u(i,j)+u(i,j+1))/2.d0 + ny3(i,j)*(v_r(i,j)+v_r(i,j+1))/2.d0
                urk4(i,j)=nx4(i,j)*(u(i,j)+u(i-1,j))/2.d0 + ny4(i,j)*(v_r(i,j)+v_r(i-1,j))/2.d0
            case(4)!Esquina superior derecha
                unk1(i,j)=nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0 + ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0
                unk2(i,j)=nx2(i,j)* u_n(i+1,j)              + ny2(i,j)* v_n(i+1,j)
                unk3(i,j)=nx3(i,j)* u_n(i,j+1)              + ny3(i,j)* v_n(i,j+1)
                unk4(i,j)=nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0 + ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0
                urk1(i,j)=nx1(i,j)*(u(i,j)+u(i,j-1))/2.d0 + ny1(i,j)*(v_r(i,j)+v_r(i,j-1))/2.d0
                urk2(i,j)=nx2(i,j)*(u(i,j)+u(i+1,j))/2.d0 + ny2(i,j)*(v_r(i,j)+v_r(i+1,j))/2.d0
                urk3(i,j)=nx3(i,j)*(u(i,j)+u(i,j+1))/2.d0 + ny3(i,j)*(v_r(i,j)+v_r(i,j+1))/2.d0
                urk4(i,j)=nx4(i,j)*(u(i,j)+u(i-1,j))/2.d0 + ny4(i,j)*(v_r(i,j)+v_r(i-1,j))/2.d0
            case(5)!Frontera izquierda menos las esquinas
                unk1(i,j)=nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0 + ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0
                unk2(i,j)=nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0 + ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0
                unk3(i,j)=nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0 + ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0
                unk4(i,j)=nx4(i,j)* u_n(i-1,j)              + ny4(i,j)* v_n(i-1,j)
                urk1(i,j)=nx1(i,j)*(u(i,j)+u(i,j-1))/2.d0 + ny1(i,j)*(v_r(i,j)+v_r(i,j-1))/2.d0
                urk2(i,j)=nx2(i,j)*(u(i,j)+u(i+1,j))/2.d0 + ny2(i,j)*(v_r(i,j)+v_r(i+1,j))/2.d0
                urk3(i,j)=nx3(i,j)*(u(i,j)+u(i,j+1))/2.d0 + ny3(i,j)*(v_r(i,j)+v_r(i,j+1))/2.d0
                urk4(i,j)=nx4(i,j)* u(i-1,j)              + ny4(i,j)* v_r(i-1,j)
            case(6)!Frontera derecha menos las esquinas
                unk1(i,j)=nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0 + ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0
                unk2(i,j)=nx2(i,j)* u_n(i+1,j)              + ny2(i,j)* v_n(i+1,j)
                unk3(i,j)=nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0 + ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0
                unk4(i,j)=nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0 + ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0
                urk1(i,j)=nx1(i,j)*(u(i,j)+u(i,j-1))/2.d0 + ny1(i,j)*(v_r(i,j)+v_r(i,j-1))/2.d0
                urk2(i,j)=nx2(i,j)* u(i+1,j)              + ny2(i,j)* v_r(i+1,j)
                urk3(i,j)=nx3(i,j)*(u(i,j)+u(i,j+1))/2.d0 + ny3(i,j)*(v_r(i,j)+v_r(i,j+1))/2.d0
                urk4(i,j)=nx4(i,j)*(u(i,j)+u(i-1,j))/2.d0 + ny4(i,j)*(v_r(i,j)+v_r(i-1,j))/2.d0
            case(7)!Frontera inferior menos las esquinas
                unk1(i,j)=nx1(i,j)* u_n(i,j-1)              + ny1(i,j)* v_n(i,j-1)
                unk2(i,j)=nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0 + ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0
                unk3(i,j)=nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0 + ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0
                unk4(i,j)=nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0 + ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0
                urk1(i,j)=nx1(i,j)* u(i,j-1)              + ny1(i,j)* v_r(i,j-1)
                urk2(i,j)=nx2(i,j)*(u(i,j)+u(i+1,j))/2.d0 + ny2(i,j)*(v_r(i,j)+v_r(i+1,j))/2.d0
                urk3(i,j)=nx3(i,j)*(u(i,j)+u(i,j+1))/2.d0 + ny3(i,j)*(v_r(i,j)+v_r(i,j+1))/2.d0
                urk4(i,j)=nx4(i,j)*(u(i,j)+u(i-1,j))/2.d0 + ny4(i,j)*(v_r(i,j)+v_r(i-1,j))/2.d0
            case(8)!Frontera superior menos las esquinas
                unk1(i,j)=nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0 + ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0
                unk2(i,j)=nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0 + ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0
                unk3(i,j)=nx3(i,j)* u_n(i,j+1)              + ny3(i,j)* v_n(i,j+1)
                unk4(i,j)=nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0 + ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0
                urk1(i,j)=nx1(i,j)*(u(i,j)+u(i,j-1))/2.d0 + ny1(i,j)*(v_r(i,j)+v_r(i,j-1))/2.d0
                urk2(i,j)=nx2(i,j)*(u(i,j)+u(i+1,j))/2.d0 + ny2(i,j)*(v_r(i,j)+v_r(i+1,j))/2.d0
                urk3(i,j)=nx3(i,j)* u(i,j+1)              + ny3(i,j)* v_r(i,j+1)
                urk4(i,j)=nx4(i,j)*(u(i,j)+u(i-1,j))/2.d0 + ny4(i,j)*(v_r(i,j)+v_r(i-1,j))/2.d0
            case default
                unk1(i,j)=nx1(i,j)*(u_n(i,j)+u_n(i,j-1))/2.d0 + ny1(i,j)*(v_n(i,j)+v_n(i,j-1))/2.d0
                unk2(i,j)=nx2(i,j)*(u_n(i,j)+u_n(i+1,j))/2.d0 + ny2(i,j)*(v_n(i,j)+v_n(i+1,j))/2.d0
                unk3(i,j)=nx3(i,j)*(u_n(i,j)+u_n(i,j+1))/2.d0 + ny3(i,j)*(v_n(i,j)+v_n(i,j+1))/2.d0
                unk4(i,j)=nx4(i,j)*(u_n(i,j)+u_n(i-1,j))/2.d0 + ny4(i,j)*(v_n(i,j)+v_n(i-1,j))/2.d0
                urk1(i,j)=nx1(i,j)*(u(i,j)+u(i,j-1))/2.d0 + ny1(i,j)*(v_r(i,j)+v_r(i,j-1))/2.d0
                urk2(i,j)=nx2(i,j)*(u(i,j)+u(i+1,j))/2.d0 + ny2(i,j)*(v_r(i,j)+v_r(i+1,j))/2.d0
                urk3(i,j)=nx3(i,j)*(u(i,j)+u(i,j+1))/2.d0 + ny3(i,j)*(v_r(i,j)+v_r(i,j+1))/2.d0
                urk4(i,j)=nx4(i,j)*(u(i,j)+u(i-1,j))/2.d0 + ny4(i,j)*(v_r(i,j)+v_r(i-1,j))/2.d0
            end select
            res(i,j)=v_n(i,j)-v_r(i,j)+&
                ((dti)/(2.d0*vol(i,j)))*(&
                (nu*s4(i,j)/dn4(i,j))*( v_n(i-1,j)+v_r(i-1,j)-v_n(i,j)-v_r(i,j) ) +&
                (nu*s2(i,j)/dn2(i,j))*( v_n(i+1,j)+v_r(i+1,j)-v_n(i,j)-v_r(i,j) ) +&
                (nu*s1(i,j)/dn1(i,j))*( v_n(i,j-1)+v_r(i,j-1)-v_n(i,j)-v_r(i,j) ) +&
                (nu*s3(i,j)/dn3(i,j))*( v_n(i,j+1)+v_r(i,j+1)-v_n(i,j)-v_r(i,j) ) -&
                (unk4(i,j)*s4(i,j)/2.d0)*( v_n(i-1,j)+v_n(i,j)) - (urk4(i,j)*s4(i,j)/2.d0)*( v_r(i-1,j)-v_r(i,j))-&
                (unk2(i,j)*s2(i,j)/2.d0)*( v_n(i+1,j)+v_n(i,j)) - (urk4(i,j)*s2(i,j)/2.d0)*( v_r(i+1,j)-v_r(i,j))-&
                (unk1(i,j)*s1(i,j)/2.d0)*( v_n(i,j-1)+v_n(i,j)) - (urk1(i,j)*s1(i,j)/2.d0)*( v_r(i,j-1)-v_r(i,j))-&
                (unk3(i,j)*s3(i,j)/2.d0)*( v_n(i,j+1)+v_n(i,j)) - (urk3(i,j)*s3(i,j)/2.d0)*( v_r(i,j+1)-v_r(i,j))-&
                0.5d0*(nx4(i,j)*s4(i,j))*(v_r(i,j)+v_r(i-1,j))*(du(i-1,j)+du(i,j))-&
                0.5d0*(nx2(i,j)*s2(i,j))*(v_r(i,j)+v_r(i+1,j))*(du(i+1,j)+du(i,j))-&
                0.5d0*(nx1(i,j)*s1(i,j))*(v_r(i,j)+v_r(i,j-1))*(du(i,j-1)+du(i,j))-&
                0.5d0*(nx3(i,j)*s3(i,j))*(v_r(i,j)+v_r(i,j+1))*(du(i,j+1)+du(i,j))-2.d0*dPdz(i,j)*vol(i,j) )
        end do
    end do
    
    !*******Barrido en la direcci�n nj
    do j=1,nj-1
        !*******Condiciones de frontera en i = 1--------------
        i=1
        ai(i)=0.d0!(0.5d0*dti*s4(i,j)/vol(i,j))*( 0.5d0*urk4(i,j) )
        ci(i)=(0.5d0*dti*s2(i,j)/vol(i,j))*( 0.50d0*urk2(i,j) + 0.25d0*ny2(i,j)*(v_r(i,j)+v_r(i+1,j)) - nu/dn2(i,j) )
        bi(i)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s4(i,j)*( 0.5d0*urk4(i,j) + 0.25d0*ny4(i,j)*(v_r(i,j)+v_r(i-1,j)) + nu/dn4(i,j) ) + &
                 s2(i,j)*( 0.5d0*urk2(i,j) + 0.25d0*ny2(i,j)*(v_r(i,j)+v_r(i+1,j)) + nu/dn2(i,j) )  )
        ri(i)=res(i,j)
        !*******Condiciones de frontera en i = mi-1--------------
        i=mi-1
        ai(i)=(0.5d0*dti*s4(i,j)/vol(i,j))*( 0.5d0*urk4(i,j) + 0.25d0*ny4(i,j)*(v_r(i,j)+v_r(i-1,j)) - nu/dn4(i,j) )
        ci(i)=0.d0!(0.5d0*dti*s2(i,j)/vol(i,j))*( 0.5d0*urk2(i,j)-nu/dn2(i,j) )
        bi(i)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s4(i,j)*( 0.5d0*urk4(i,j) + 0.25d0*ny4(i,j)*(v_r(i,j)+v_r(i-1,j)) + nu/dn4(i,j) ) + &
                 s2(i,j)*( 0.5d0*urk2(i,j) + 0.25d0*ny2(i,j)*(v_r(i,j)+v_r(i+1,j)) + nu/dn2(i,j) )  )
        ri(i)=res(i,j)
        do i=2,mi-2
            ai(i)=(0.5d0*dti*s4(i,j)/vol(i,j))*( 0.5d0*urk4(i,j) + 0.25d0*ny4(i,j)*(v_r(i,j)+v_r(i-1,j)) - nu/dn4(i,j) )
            ci(i)=(0.5d0*dti*s2(i,j)/vol(i,j))*( 0.5d0*urk2(i,j) + 0.25d0*ny2(i,j)*(v_r(i,j)+v_r(i+1,j)) - nu/dn2(i,j) )
            bi(i)=1.d0+(0.5d0*dti/vol(i,j))*&
                  (  s4(i,j)*( 0.5d0*urk4(i,j) + 0.25d0*ny4(i,j)*(v_r(i,j)+v_r(i-1,j)) + nu/dn4(i,j) ) + &
                     s2(i,j)*( 0.5d0*urk2(i,j) + 0.25d0*ny2(i,j)*(v_r(i,j)+v_r(i+1,j)) + nu/dn2(i,j) )  )
            ri(i)=res(i,j)
        end do
        !******Solucion de la matr�z tridiagonal mediante el algoritmo de Thomas
        call tridiagonal(ai,bi,ci,ri,ui,mi-1)
        do i=1,mi-1
            chi(i,j)=ui(i)
        end do  
    end do
    !*******Barrido en la direcci�n mi
    do i=1,mi-1
        !*******Condiciones de frontera en j = 1--------------
        j=1
        aj(j)=0.d0!(0.5d0*dti*s1(i,j)/vol(i,j))*( 0.5d0*urk1(i,j)-nu/dn1(i,j) )
        cj(j)=(0.5d0*dti*s3(i,j)/vol(i,j))*( 0.5d0*urk3(i,j) + 0.25d0*ny3(i,j)*(v_r(i,j)+v_r(i,j+1)) - nu/dn3(i,j) )
        bj(j)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s1(i,j)*( 0.5d0*urk1(i,j) + 0.25d0*ny1(i,j)*(v_r(i,j)+v_r(i,j-1)) + nu/dn1(i,j) ) + &
                 s3(i,j)*( 0.5d0*urk3(i,j) + 0.25d0*ny3(i,j)*(v_r(i,j)+v_r(i,j+1)) + nu/dn3(i,j) )  )
        rj(1)=chi(i,1)!+(dti*nu*s3(i,1))/(2.d0*vol(i,1)*dn3(i,1))*(200-)
        !*******Condiciones de frontera en j = nj-1--------------
        j=nj-1
        aj(j)=(0.5d0*dti*s1(i,j)/vol(i,j))*( 0.5d0*urk1(i,j) + 0.25d0*ny1(i,j)*(v_r(i,j)+v_r(i,j-1)) - nu/dn1(i,j) )
        cj(j)=0.d0!(0.5d0*dti*s3(i,j)/vol(i,j))*( 0.5d0*urk3(i,j)-nu/dn3(i,j) )
        bj(j)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s1(i,j)*( 0.5d0*urk1(i,j) + 0.25d0*ny1(i,j)*(v_r(i,j)+v_r(i,j-1)) + nu/dn1(i,j) ) + &
                 s3(i,j)*( 0.5d0*urk3(i,j) + 0.25d0*ny3(i,j)*(v_r(i,j)+v_r(i,j+1)) + nu/dn3(i,j) )  )
        rj(nj-1)=chi(i,nj-1)
        do j=2,nj-2
            aj(j)=(0.5d0*dti*s1(i,j)/vol(i,j))*( 0.5d0*urk1(i,j) + 0.25d0*ny1(i,j)*(v_r(i,j)+v_r(i,j-1)) - nu/dn1(i,j) )
            cj(j)=(0.5d0*dti*s3(i,j)/vol(i,j))*( 0.5d0*urk3(i,j) + 0.25d0*ny3(i,j)*(v_r(i,j)+v_r(i,j+1)) - nu/dn3(i,j) )
            bj(j)=1.d0+(0.5d0*dti/vol(i,j))*&
              (  s1(i,j)*( 0.5d0*urk1(i,j) + 0.25d0*ny1(i,j)*(v_r(i,j)+v_r(i,j-1)) + nu/dn1(i,j) ) + &
                 s3(i,j)*( 0.5d0*urk3(i,j) + 0.25d0*ny3(i,j)*(v_r(i,j)+v_r(i,j+1)) + nu/dn3(i,j) )  )
            rj(j)=chi(i,j)
        end do
        !******Solucion de la matr�z tridiagonal mediante el algoritmo de Thomas
        call tridiagonal(aj,bj,cj,rj,uj,nj-1)
        do j=1,nj-1
            dv_r(i,j)=uj(j)
            dv(i,j)=uj(j)
            v_r(i,j)=v_r(i,j)+dv_r(i,j)
        end do  
    end do
    write(*,*) maxval(dabs(dv_r))    
    deallocate(res,chi,dpdz,dv_r)
    deallocate(unk1,unk2,unk3,unk4)
    deallocate(urk1,urk2,urk3,urk4)
    deallocate(ai,bi,ci,ri,ui)
    deallocate(aj,bj,cj,rj,uj)
    end subroutine v_vel

  !****************************************************************************!
  !****************************************************************************!    
  !*******  SUBRUTINA PARA LA IMPRESI�N DE DATOS EN EL FORMATO TECPLOT  *******!
  !****************************************************************************!
  !****************************************************************************! 
  subroutine u_prediction(phi,pr,dn1,dn3)
  implicit none
  real(kind=8),dimension(0:,0:),intent(inout)::phi
  real(kind=8),dimension(0:,0:),intent(in)   ::pr
  real(kind=8),dimension(:,:),intent(in)     ::dn1,dn3
  integer(kind=4)                            ::i,j
  
  do i=1,mi-1
      do j=1,nj-1
          phi(i,j)=0.5d0*dti*(pr(i+1,j)-pr(i-1,j))/(dn1(i,j)+dn3(i,j)) + phi(i,j)
      end do
  end do
  end subroutine
  
  subroutine v_prediction(phi,pr,dn1,dn3)
  implicit none
  real(kind=8),dimension(0:,0:),intent(inout)::phi
  real(kind=8),dimension(0:,0:),intent(in)   ::pr
  real(kind=8),dimension(:,:),intent(in)     ::dn1,dn3
  integer(kind=4)                            ::i,j
  
  do i=1,mi-1
      do j=1,nj-1
          phi(i,j)=0.5d0*dti*(pr(i,j+1)-pr(i,j-1))/(dn1(i,j)+dn3(i,j)) + phi(i,j)
      end do
  end do
  end subroutine v_prediction

  subroutine u_corrector(phi,pr,dn1,dn3)
  implicit none
  real(kind=8),dimension(0:,0:),intent(inout)::phi
  real(kind=8),dimension(0:,0:),intent(in)   ::pr
  real(kind=8),dimension(:,:),intent(in)     ::dn1,dn3
  integer(kind=4)                            ::i,j
  
  do i=1,mi-1
      do j=1,nj-1
          phi(i,j)=-0.5d0*dti*(pr(i+1,j)-pr(i-1,j))/(dn1(i,j)+dn3(i,j)) + phi(i,j)
      end do
  end do
  end subroutine u_corrector
  
  subroutine v_corrector(phi,pr,dn1,dn3)
  implicit none
  real(kind=8),dimension(0:,0:),intent(inout)::phi
  real(kind=8),dimension(0:,0:),intent(in)   ::pr
  real(kind=8),dimension(:,:),intent(in)     ::dn1,dn3
  integer(kind=4)                            ::i,j
  
  do i=1,mi-1
      do j=1,nj-1
          phi(i,j)=-0.5d0*dti*(pr(i,j+1)-pr(i,j-1))/(dn1(i,j)+dn3(i,j)) + phi(i,j)
      end do
  end do
  end subroutine v_corrector
  
  !****************************************************************************!
  !****************************************************************************!    
  !*******  SUBRUTINA PARA LA IMPRESI�N DE DATOS EN EL FORMATO TECPLOT  *******!
  !****************************************************************************!
  !****************************************************************************! 
  subroutine pressure_correction(s1,s2,s3,s4,&
                                 nx1,ny1,nx2,ny2,&
                                 nx3,ny3,nx4,ny4,&
                                 dn1,dn2,dn3,dn4,&
                                 phi,xi,pr,vol)
  implicit none
  !variables externas
  real(kind=8),dimension(0:,0:),intent(in)   ::phi,xi
  real(kind=8),dimension(0:,0:),intent(inout)::pr
  real(kind=8),dimension(:,:),intent(in)     ::dn1,dn2,dn3,dn4
  real(kind=8),dimension(:,:),intent(in)     ::s1,s2,s3,s4,vol
    real(kind=8),dimension(:,:),intent(in)   ::nx1,ny1,nx2,ny2,nx3,ny3,nx4,ny4
  !variables internas
  real(kind=8),allocatable,dimension(:,:)    ::res,chi,dpr
    real(kind=8),allocatable,dimension(:,:)  ::uk1,uk2,uk3,uk4
  real(kind=8),allocatable,dimension(:)      ::ai,bi,ci,ri,ui
  real(kind=8),allocatable,dimension(:)      ::aj,bj,cj,rj,uj
  integer(kind=4)                            ::i,j
  
  allocate(res(mi-1,nj-1),chi(mi-1,nj-1))
  allocate(uk1(mi-1,nj-1),uk2(mi-1,nj-1),uk3(mi-1,nj-1),uk4(mi-1,nj-1))
  allocate(dpr(0:mi,0:nj))
  allocate(ai(mi-1),bi(mi-1),ci(mi-1),ri(mi-1),ui(mi-1))
  allocate(aj(nj-1),bj(nj-1),cj(nj-1),rj(nj-1),uj(nj-1))
  !dpr=0.d0
  !dpr(1:mi-1,1:nj-1)=1.d0
  !do while(maxval(dabs(dpr)).gt.1e-5)
  do i=1,mi-1
      do j=1,nj-1
        uk1(i,j)= ny1(i,j)*(xi(i,j)+xi(i,j-1))/2.d0 + nx1(i,j)*(phi(i,j)+phi(i,j-1))/2.d0
        uk2(i,j)= ny2(i,j)*(xi(i,j)+xi(i+1,j))/2.d0 + nx2(i,j)*(phi(i,j)+phi(i+1,j))/2.d0
        uk3(i,j)= ny3(i,j)*(xi(i,j)+xi(i,j+1))/2.d0 + nx3(i,j)*(phi(i,j)+phi(i,j+1))/2.d0
        uk4(i,j)= ny4(i,j)*(xi(i,j)+xi(i-1,j))/2.d0 + nx4(i,j)*(phi(i,j)+phi(i-1,j))/2.d0
        
        res(i,j)=(1.d0/vol(i,j))*(&
                  dti*( (s1(i,j)/dn1(i,j))*(pr(i,j-1)-pr(i,j)) + (s2(i,j)/dn2(i,j))*(pr(i+1,j)-pr(i,j)) + &
                        (s3(i,j)/dn3(i,j))*(pr(i,j+1)-pr(i,j)) + (s4(i,j)/dn4(i,j))*(pr(i-1,j)-pr(i,j)) )-&
                        (uk1(i,j)*s1(i,j)+uk2(i,j)*s2(i,j)+uk3(i,j)*s3(i,j)+uk4(i,j)*s4(i,j))  )
      end do
  end do

  !*******Barrido en la direcci�n nj
  do j=1,nj-1
    !*****condiciones de frontera en x=0
    i=1
    ai(1)=0.d0
    ci(1)=-0.5d0*dti*s2(i,j)/(vol(i,j)*dn2(i,j))
    bi(1)= 1.d0+(0.5d0*dti/vol(i,j))*( s2(i,j)/dn2(i,j)+s4(i,j)/dn4(i,j) )
    ri(1)=res(1,j)
    !*****Condiciones de frontera en x=mi
    i=mi-1
    ai(mi-1)=-0.5d0*dti*s4(i,j)/(vol(i,j)*dn4(i,j))
    ci(mi-1)=0.d0
    bi(mi-1)=1.d0+(0.5d0*dti/vol(i,j))*( s2(i,j)/dn2(i,j)+s4(i,j)/dn4(i,j) )
    ri(mi-1)=res(mi-1,j)
    do i=2,mi-2
        ai(i)=-0.5d0*dti*s4(i,j)/(vol(i,j)*dn4(i,j))
        ci(i)=-0.5d0*dti*s2(i,j)/(vol(i,j)*dn2(i,j))
        bi(i)= 1.d0+(0.5d0*dti/vol(i,j))*( s2(i,j)/dn2(i,j)+s4(i,j)/dn4(i,j) )
        ri(i)=res(i,j)
    end do
        !******Solucion de la matr�z tridiagonal mediante el algoritmo de Thomas
        call tridiagonal(ai,bi,ci,ri,ui,mi-1)
    do i=1,mi-1
        chi(i,j)=ui(i)
    end do  
  end do
  
  !*******Barrido en la direcci�n mi
  do i=1,mi-1
    !*****condiciones de frontera en y=0
    j=1
    aj(1)=0.d0
    cj(1)=-0.5d0*dti*s3(i,j)/(vol(i,j)*dn3(i,j))
    bj(1)=1.d0+(0.5d0*dti/vol(i,j))*(s3(i,j)/dn3(i,j) )
    rj(1)=chi(i,1)
    !*****Condiciones de frontera en y=nj
    j=nj-1
    aj(nj-1)=-0.5d0*dti*s1(i,j)/(vol(i,j)*dn1(i,j))
    cj(nj-1)=0.d0
    bj(nj-1)=1.d0+(0.5d0*dti/vol(i,j))*( s1(i,j)/dn1(i,j) )
    rj(nj-1)=chi(i,nj-1)
    do j=2,nj-2
        aj(j)=-0.5d0*dti*s1(i,j)/(vol(i,j)*dn1(i,j))
        cj(j)=-0.5d0*dti*s3(i,j)/(vol(i,j)*dn3(i,j))
        bj(j)= 1.d0+(0.5d0*dti/vol(i,j))*( s1(i,j)/dn1(i,j)+s3(i,j)/dn3(i,j) )
        rj(j)=chi(i,j)
    end do
        !******Solucion de la matr�z tridiagonal mediante el algoritmo de Thomas
        call tridiagonal(aj,bj,cj,rj,uj,nj-1)
        do j=1,nj-1
            dpr(i,j)=uj(j)
        end do  
  end do
  
  do i=1,mi-1
    do j=1,nj-1
        pr(i,j)=pr(i,j)+dpr(i,j)
    end do
  end do
  !write(*,*)maxval(dabs(dpr))
  !end do
  
  do i=0,mi
      pr(i,0)=pr(i,1)
      pr(i,nj)=pr(i,nj-1)
  end do

  deallocate(ai,bi,ci,ui,ri)
  deallocate(aj,bj,cj,uj,rj)
  deallocate(res,chi,dpr)
  deallocate(uk1,uk2,uk3,uk4)
  end subroutine
  
                     
    !****************************************************************************!
    !****************************************************************************!    
    !*******  SUBRUTINA PARA LA IMPRESI�N DE DATOS EN EL FORMATO TECPLOT  *******!
    !****************************************************************************!
    !****************************************************************************!
    subroutine tecplot(itera,cv,x,y,u,v,pr)
    implicit none
    !------Declaracion de variables
    type(cv_info),dimension(:,:),intent(in) ::cv
    real(kind=8),dimension(:)               ::x
    real(kind=8),dimension(:)               ::y
    real(kind=8),dimension(0:,0:)           ::u,v,pr
    real(kind=8)                            ::itera
    integer(kind=4)                         ::i,j,itera1
    character(len=5)                        ::Jstr
    character(len=20)                       ::filename
    !INTEGER(KIND=4),DIMENSION(NE)::coni,conj,conk
    !Abrir archivo
    itera1=itera/ImpTec
    write(Jstr,"(I3.3)")itera1
    filename='Stenosis_'
    filename=trim(adjustl(filename))//trim(adjustl(Jstr))//'.plt'
    OPEN(UNIT=10,FILE=filename)
    WRITE(10,*)' TITLE = "Grid" '
    WRITE(10,*)' Variables = "x", "Y" '
    WRITE(10,*)'"u"'
    WRITE(10,*)'"v"'
    write(10,*)'"P"'
    Write(10,*)'ZONE N =', NN,', E = ', NEL,', DATAPACKING=BLOCK, ZONETYPE=FEQUADRILATERAL'
    write(10,*)'VARLOCATION=([3-5]=CELLCENTERED)'
    !-------Escritutra de las variables a graficarse en TecPlot
4001 FORMAT(1000F18.8)      
    WRITE(10,4001)(X(i),i=1,NN)
    WRITE(10,4001)(Y(i),i=1,NN)
    write(10,4001)((u(i,j),i=1,mi-1),j=1,nj-1)
    write(10,4001)((v(i,j),i=1,mi-1),j=1,nj-1)
    write(10,4001)((pr(i,j),i=1,mi-1),j=1,nj-1)    
    do j=1,nj-1
        do i=1,mi-1
            write(10,*)cv(i,j)%nodes(1),cv(i,j)%nodes(2),cv(i,j)%nodes(3),cv(i,j)%nodes(4)
        end do
    end do
    CLOSE(UNIT=10)  
  end subroutine tecplot 
end module subroutines