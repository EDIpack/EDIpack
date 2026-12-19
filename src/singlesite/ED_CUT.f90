MODULE ED_CUT
  !:synopsis: Contiguous bipartition of the electronic levels.
  implicit none
  private
  !
  public :: get_cut
  !
  ! Return the numbers of levels per spin on the two sides of a cut.
  ! Both spins of levels 1:Nleft belong to L, the remaining Nright
  ! levels to R. Ns includes the first Norb impurity levels.
  ! Supply the lower-case bath_type and cut names used below.
  ! imp_bath keeps only the impurity on L. balanced minimizes the
  ! size difference, keeping complete replicas and breaking ties
  ! towards smaller L. An empty bath gives Nright=0 in both cases.
  ! All arguments are scalar. Each MPI rank uses the same inputs
  ! and obtains the same results without communication.
  ! Invalid dimensions, incomplete replicas or unknown names stop.
  !
  public :: get_cut_bath_stride
  !
  ! Split the global per-spin bath indices Stride(Norb,Nbath) from
  ! ED_SETUP using Nleft,Nright from get_cut for the same geometry.
  ! get_cut ensures that replicas are kept whole. Hybrid orbitals
  ! may share a level. Nbath=0 is allowed.
  ! StrideLeft and StrideRight have the same shape as Stride.
  ! Each entry is zero on the opposite side. Left indices include
  ! the impurity, right indices start at one after the cut.
  ! Stop on invalid dimensions, output shapes or bath index range.
  ! All maps are replicated on each MPI rank. No communication.
  !
contains
  !
  subroutine get_cut(Ns,Norb,bath_type,cut,Nleft,Nright)
    integer, intent(in)           :: Ns,Norb
    character(len=*), intent(in)  :: bath_type,cut
    integer, intent(out)          :: Nleft,Nright
    integer                       :: width
    !
    ! Check the geometry and determine the indivisible group size.
    if(Norb<1)error stop "get_cut: Norb must be positive"
    if(Ns<Norb)error stop "get_cut: Ns must be at least Norb"
    !
    !Get the mid point of the entanglement cut
    select case(bath_type)
    case("normal","hybrid")
       width = 1
    case("replica","general")
       width = Norb
       if(mod(Ns,width)/=0)error stop "get_cut: Ns incompatible with complete replicas"
    case default
       error stop "get_cut: invalid bath_type"
    end select
    !
    ! Round the midpoint down to a group boundary, keeping all
    ! impurity levels on L even when they exceed half the system.
    select case(cut)
    case("imp_bath")
       Nleft = Norb
    case("balanced")
       Nleft = max(Norb,(Ns/width/2)*width)
    case default
       error stop "get_cut: invalid cut"
    end select
    !
    !Get R levels
    Nright = Ns-Nleft
    !
  end subroutine get_cut
  




  subroutine get_cut_bath_stride(Stride,Nleft,Nright,StrideLeft,StrideRight)
    integer, intent(in)  :: Stride(:,:),Nleft,Nright
    integer, intent(out) :: StrideLeft(:,:),StrideRight(:,:)
    integer              :: Norb
    !
    ! Check the cut and the global bath indices.
    Norb = size(Stride,1)
    if(Norb<1.or.Nleft<Norb.or.Nright<0)error stop "get_cut_bath_stride: invalid cut dimensions"
    if(any(shape(StrideLeft)/=shape(Stride)))error stop "get_cut_bath_stride: invalid StrideLeft shape"
    if(any(shape(StrideRight)/=shape(Stride)))error stop "get_cut_bath_stride: invalid StrideRight shape"
    if(any(Stride<=Norb).or.any(Stride>Nleft+Nright))error stop "get_cut_bath_stride: invalid Stride index"
    !
    ! Keep the original orbital and bath labels on both sides.
    where(Stride<=Nleft)
       StrideLeft  = Stride
       StrideRight = 0
    elsewhere
       StrideLeft  = 0
       StrideRight = Stride-Nleft
    end where
  end subroutine get_cut_bath_stride
  


  
END MODULE ED_CUT
