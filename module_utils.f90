module module_utils

implicit none

contains

subroutine func_message(interactive, string)
    integer,          intent(in) :: interactive
    character(len=*), intent(in) :: string

    if (interactive .eq. 1) then
        write(6,'(1X,A)') string
        flush(6)
    endif
    write(2,'(1X,A)') string
    flush(2)
end subroutine func_message

subroutine func_vect_mod(modulus, vector)
    real, intent(in)  :: vector(3)
    real, intent(out) :: modulus

    modulus = sqrt(sum(vector**2))
end subroutine func_vect_mod

subroutine func_vect_prod(product, vector_a, vector_b)
    real, intent(in)  :: vector_a(3), vector_b(3)
    real, intent(out) :: product(3)

    product(1) = vector_a(2)*vector_b(3) - vector_a(3)*vector_b(2)
    product(2) = vector_a(3)*vector_b(1) - vector_a(1)*vector_b(3)
    product(3) = vector_a(1)*vector_b(2) - vector_a(2)*vector_b(1)
end subroutine func_vect_prod

end module module_utils
