! Precision-independent interfaces to the MKL routines used by APAME.

module module_mkl

use iso_fortran_env, only: real32, real64
implicit none

interface gemm
    subroutine sgemm(trans_a, trans_b, rows_a, columns_b, columns_a, alpha,  &
                    & matrix_a, leading_a, matrix_b, leading_b, beta,       &
                    & matrix_c, leading_c)
        import real32
        character(len=1), intent(in) :: trans_a, trans_b
        integer, intent(in)          :: rows_a, columns_b, columns_a
        integer, intent(in)          :: leading_a, leading_b, leading_c
        real(real32), intent(in)     :: alpha, beta
        real(real32), intent(in)     :: matrix_a(leading_a,*)
        real(real32), intent(in)     :: matrix_b(leading_b,*)
        real(real32), intent(inout)  :: matrix_c(leading_c,*)
    end subroutine sgemm

    subroutine dgemm(trans_a, trans_b, rows_a, columns_b, columns_a, alpha,  &
                    & matrix_a, leading_a, matrix_b, leading_b, beta,       &
                    & matrix_c, leading_c)
        import real64
        character(len=1), intent(in) :: trans_a, trans_b
        integer, intent(in)          :: rows_a, columns_b, columns_a
        integer, intent(in)          :: leading_a, leading_b, leading_c
        real(real64), intent(in)     :: alpha, beta
        real(real64), intent(in)     :: matrix_a(leading_a,*)
        real(real64), intent(in)     :: matrix_b(leading_b,*)
        real(real64), intent(inout)  :: matrix_c(leading_c,*)
    end subroutine dgemm
end interface

interface gesv
    subroutine sgesv(matrix_size, rhs_count, matrix, leading_a, pivots,     &
                    & solutions, leading_b, info)
        import real32
        integer, intent(in)       :: matrix_size, rhs_count
        integer, intent(in)       :: leading_a, leading_b
        integer, intent(out)      :: pivots(matrix_size)
        integer, intent(out)      :: info
        real(real32), intent(inout) :: matrix(leading_a,matrix_size)
        real(real32), intent(inout) :: solutions(leading_b,rhs_count)
    end subroutine sgesv

    subroutine dgesv(matrix_size, rhs_count, matrix, leading_a, pivots,     &
                    & solutions, leading_b, info)
        import real64
        integer, intent(in)       :: matrix_size, rhs_count
        integer, intent(in)       :: leading_a, leading_b
        integer, intent(out)      :: pivots(matrix_size)
        integer, intent(out)      :: info
        real(real64), intent(inout) :: matrix(leading_a,matrix_size)
        real(real64), intent(inout) :: solutions(leading_b,rhs_count)
    end subroutine dgesv
end interface

end module module_mkl
