MODULE ED_KRYLOV_NONSU2
  !:synopsis: Low-level Krylov routines, :code:`NONSU2` case
  USE ED_HAMILTONIAN_NONSU2
  implicit none
  private

  ! Build the fixed-N Lanczos chain for the Fock vector vvinit.
  ! Rank zero (or the serial caller) supplies the full vector and
  ! receives it normalized when nonzero. Other ranks pass a dummy.
  ! Return its squared norm and replicated alpha, beta arrays of
  ! length min(getDim(isector),lanc_ngfiter), with beta(1)=0.
  ! Call collectively. A zero seed gives a zero chain.
  public :: KSC_Krylov_Basis_nonsu2

contains

  subroutine KSC_Krylov_Basis_nonsu2(isector,vvinit,alanc,blanc,norm2)
    integer,intent(in)                    :: isector
    complex(8),dimension(:),intent(inout) :: vvinit
    real(8),dimension(:),allocatable,intent(out) :: alanc
    real(8),dimension(:),allocatable,intent(out) :: blanc
    real(8),intent(out)                  :: norm2

    call tridiag_Hv_sector_nonsu2(isector,vvinit,alanc,blanc,norm2)
  end subroutine KSC_Krylov_Basis_nonsu2

end MODULE ED_KRYLOV_NONSU2
