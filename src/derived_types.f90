module types
  implicit none
  type cv_info
     integer(kind=4)             ::number    !Identificador del volumen de control
     logical(kind=4)             ::type_v    !Determina si el volumen de control es frontera o interior
     integer(kind=4),dimension(4)::nodes     !NODOS i,j,k,l que conforman al volumen de control
     real(kind=8),dimension(4)   ::xi_node   !Coordenada x de los nodos que conforman
                                             !al volumen de control
     real(kind=8),dimension(4)   ::yi_node   !Coordenada y de los nodos que conforman
                                             !al volumen de control
     real(kind=8)                ::area      !Area del volumen de control
     real(kind=8)                ::x_cell    !Coordenada x del centroide del volumen de control
     real(kind=8)                ::y_cell    !Coordenada y del centroide del volumen de control
  end type cv_info

  type fc_info
     real(kind=8),dimension(4)   ::nx        !Vector normal a las caras
     real(kind=8),dimension(4)   ::ny        !Vector normal a las caras
     real(kind=8),dimension(4)   ::area      !Area de cada cara del volumen de control
     real(kind=8),dimension(4)   ::x_mi      !Coordenada x del centro de la cara 1,2,3 o 4 del control
     real(kind=8),dimension(4)   ::y_mi      !Coordenada y del centro de la cara 1,2,3 o 4 del control
     real(kind=8),dimension(4)   ::nfnc      !Proyeccion del vector, que une a dos VC vecinos, con el
                                             !vector normal a la cara
  end type fc_info
  
  type cv_properties
     integer(kind=4)             ::number        !IDENTIFICADOR DEL VOLUMEN DE CONTROL
     real(kind=8)                ::conductivity  !CONDUCTIVIDAD TÉRMICA
     real(kind=8)                ::heat_cap      !CALOS ESPECÍFICO
     real(kind=8)                ::density       !DENSIDAD
  end type cv_properties

end module types