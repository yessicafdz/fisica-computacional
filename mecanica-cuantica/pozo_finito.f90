! Pozo de potencial finito: energías de los estados ligados de un electrón.
! Versión en Fortran de pozo_finito.py.
!
! Calcula las ecuaciones trascendentales de estados pares e impares,
! guarda los datos en resultados.txt y las raíces (energías) en
! eigenvalores_pares.txt y eigenvalores_impares.txt.
!
! Compilar:  gfortran pozo_finito.f90 -o pozo_finito
program pozo_finito
    implicit none
    real(8), parameter :: hbar = 1.054571817d-34   ! constante de Planck reducida (J s)
    real(8), parameter :: eV_a_J = 1.602176634d-19 ! conversión de eV a J
    real(8), parameter :: m = 9.1093837d-31        ! masa del electrón (kg)
    real(8), parameter :: a = 4.0d-10              ! parámetro de ancho del pozo (m)
    real(8), parameter :: V0_eV = 14.0d0           ! altura del pozo (eV)
    integer, parameter :: n_puntos = 5000
    real(8) :: W(n_puntos), k1(n_puntos), k2(n_puntos)
    real(8) :: par(n_puntos), impar(n_puntos)
    real(8) :: dW
    integer :: i

    ! Rango de energía (eV), sin tocar los extremos 0 y V0
    dW = (V0_eV - 0.02d0) / (n_puntos - 1)
    do i = 1, n_puntos
        W(i) = 0.01d0 + (i - 1) * dW
    end do

    do i = 1, n_puntos
        k1(i) = sqrt(2.0d0 * m * W(i) * eV_a_J) / hbar            ! dentro del pozo
        k2(i) = sqrt(2.0d0 * m * (V0_eV - W(i)) * eV_a_J) / hbar  ! fuera del pozo
        par(i) = k1(i) * tan(k1(i) * a) - k2(i)                   ! estados pares
        impar(i) = k1(i) * cos(k1(i) * a) / sin(k1(i) * a) + k2(i) ! estados impares
    end do

    open(unit=10, file='resultados.txt', status='replace')
    write(10, *) '# Energia (eV)   Estados pares   Estados impares'
    do i = 1, n_puntos
        write(10, *) W(i), par(i), impar(i)
    end do
    close(10)

    print *, 'Energias de estados pares (eV):'
    call eigenvalores(W, par, n_puntos, 'eigenvalores_pares.txt')
    print *, 'Energias de estados impares (eV):'
    call eigenvalores(W, impar, n_puntos, 'eigenvalores_impares.txt')

    print *, 'Datos guardados en resultados.txt, eigenvalores_pares.txt y eigenvalores_impares.txt'
end program pozo_finito


! Busca cruces por cero con interpolación lineal y descarta los saltos
! que producen las asíntotas de tan y cot.
subroutine eigenvalores(W, funcion, n, archivo)
    implicit none
    integer, intent(in) :: n
    real(8), intent(in) :: W(n), funcion(n)
    character(len=*), intent(in) :: archivo
    real(8) :: W_cruce, salto_tipico
    integer :: i

    ! Tamaño típico del cambio entre puntos vecinos
    salto_tipico = sum(abs(funcion(2:n) - funcion(1:n-1))) / (n - 1)

    open(unit=20, file=archivo, status='replace')
    write(20, *) '# Eigenvalores (eV)'
    do i = 1, n - 1
        if (funcion(i) * funcion(i + 1) < 0.0d0) then
            if (abs(funcion(i)) + abs(funcion(i + 1)) > 50.0d0 * salto_tipico) cycle  ! asíntota
            W_cruce = W(i) - funcion(i) * (W(i + 1) - W(i)) / (funcion(i + 1) - funcion(i))
            write(20, *) W_cruce
            print '(F10.3)', W_cruce
        end if
    end do
    close(20)
end subroutine eigenvalores
