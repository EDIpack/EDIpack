MODULE ED_HAMILTONIAN_NORMAL_COMMON
  !:synopsis: Common variables for Hamiltonian construction, :code:`NORMAL` case
  !Global variables related to sector Hamiltonian construction.
  !
  USE SF_MISC,    only: assert_shape
  USE SF_LINALG,  only: kronecker_product,eye
  USE SF_SP_LINALG, only: sp_lanc_tridiag
  USE ED_INPUT_VARS
  USE ED_VARS_GLOBAL
  USE ED_BATH
  USE ED_AUX_FUNX
  USE ED_SECTOR
  USE ED_SETUP
  implicit none

  !
  integer                                   :: Dim
  integer                                   :: DimUp
  integer                                   :: DimDw
  integer,allocatable,dimension(:)          :: DimUps
  integer,allocatable,dimension(:)          :: DimDws
  !
  type(sector)                              :: Hsector
  !
  integer                                   :: iiup,iidw,jjup,jjdw
  integer                                   :: iud,jj
  integer                                   :: ishift
  integer                                   :: isector,jsector
  integer                                   :: i,iup,idw
  integer                                   :: j,jup,jdw
  integer                                   :: iph,i_el,j_el
  integer                                   :: m,mup,mdw
  integer                                   :: ms
  integer                                   :: impi
  integer                                   :: iorb,jorb,ispin,jspin,ibath
  integer                                   :: kp,k1,k2,k3,k4
  integer                                   :: p_dw_new, p_dw_old, p_up_new, p_up_old
  integer                                   :: ialfa,ibeta,indx
  real(8)                                   :: sg1,sg2,sg3,sg4
#ifdef _CMPLX_NORMAL
  complex(8)                              :: htmp,htmpup,htmpdw
  complex(8),dimension(:,:,:),allocatable :: diag_hybr ![Nspin,Norb,Nbath] !these are real only, but gets initialized to cmplx for consistency
  complex(8),dimension(:,:,:),allocatable :: bath_diag ![Nspin,Norb/1,Nbath]
#else
  real(8)                                 :: htmp,htmpup,htmpdw
  real(8),dimension(:,:,:),allocatable    :: diag_hybr ![Nspin,Norb,Nbath]
  real(8),dimension(:,:,:),allocatable    :: bath_diag ![Nspin,Norb/1,Nbath]
#endif
  logical                                   :: Jcondition
  integer                                   :: Nfoo
  integer                                   :: spinchange,icount
  integer                                   :: iline
  integer,dimension(2)                      :: orbvec, orbvec_dag, spinvec, spinvec_dag


  integer,save,public                       :: iter=0

end MODULE ED_HAMILTONIAN_NORMAL_COMMON
