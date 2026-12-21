MODULE ED_OPERATORS
  !:synopsis: Local Hamiltonians and tensor factors for one active sector.
  USE SF_CONSTANTS, only: zero
  USE ED_AUX_FUNX
  USE ED_SPARSE_MATRIX
  USE ED_VARS_GLOBAL
  USE ED_BLOCKS
  implicit none
  private
  !
  integer,public,protected                          :: Nso=0,Nterms=0
  integer,allocatable,public,protected               :: Target(:,:)
  type(sparse_matrix_csr),allocatable,public         :: Hleft(:),Hright(:)
  type(sparse_matrix_csr),allocatable,public         :: A(:,:),B(:,:)
  !
  ! Replace the active sector using complementary blocks(:), Norb>0
  ! and mode normal (total up/down), superc or nonsu2 (N only).
  ! Hleft/Hright have one slot per block. A, B and Target have shape
  ! (4*Norb,size(blocks)). Target(it,q)=k maps source q to output k,
  ! or zero for a forbidden transition. No sparse rows allocated yet.
  ! All routines operate on replicated data without MPI communication.
  ! Invalid charges, dimensions, indices or setup order stop execution.
  public :: init_operators
  ! Release all owned rows and containers, including partial setups.
  public :: delete_operators
  ! Sample the local sparse payload once after each active build.
  ! Coupling holds optional phonon factors and may be unallocated.
  public :: profile_sector_storage
  !
  ! Return one replicated CSR for sum_ab,s g_ph(a,b) d^+_as d_bs
  ! per left block. Nleft counts sites per spin including the impurity.
  ! Missing couplings or transitions outside the N or Sz block stop.
  ! Release each factor with sp_delete_matrix. No MPI calls.
  public :: build_displacement
contains
  subroutine profile_sector_storage(method,coupling)
    USE ED_PROFILING
    integer,intent(in)                              :: method
    type(sparse_matrix_csr),allocatable,intent(in) :: coupling(:)
    integer(8)                                     :: nnz,bytes
    integer                                        :: q,j
    !
    nnz = 0
    bytes = 0
    select case(method)
    case(HXV_STORED)
       call count_matrix(spH0)
       call count_matrix(spH0d)
       call count_matrix(spH0nd)
       call count_matrix(spH0_ph)
       call count_matrix(spH0e_eph)
       call count_matrix(spH0ph_eph)
       if(allocated(spH0ups))then
          do q=1,size(spH0ups)
             call count_matrix(spH0ups(q))
             call count_matrix(spH0dws(q))
          enddo
       endif
       call profile_metric("stored_nnz",nnz)
       call profile_metric("stored_sparse_matrix_bytes",bytes)
    case(HXV_FACTORIZED)
       do q=1,size(Hleft)
          call count_matrix(Hleft(q))
          call count_matrix(Hright(q))
          do j=1,size(A,1)
             call count_matrix(A(j,q))
             call count_matrix(B(j,q))
          enddo
          if(allocated(coupling))call count_matrix(coupling(q))
       enddo
       call profile_metric("factorized_nnz",nnz)
       call profile_metric("factorized_operators_bytes",bytes)
    end select
    !
  contains
    subroutine count_matrix(mat)
      type(sparse_matrix_csr),intent(in) :: mat
      !
      if(.not.mat%status)return
      call count_rows(mat%row)
      if(mat%mpi)call count_rows(mat%loc)
    end subroutine count_matrix

    subroutine count_rows(rows)
      type(sparse_row_csr),intent(in) :: rows(:)
      integer                         :: i
      !
      ! Stored entries include explicit zeros. Count both value types
      ! from their allocated lengths, including real NORMAL factors.
      do i=1,size(rows)
         associate(r=>rows(i))
           nnz = nnz+r%size
           bytes = bytes+int(r%size,8)*(storage_size(r%cols)/8)
           if(allocated(r%dvals))bytes = bytes+size(r%dvals,kind=8)*(storage_size(r%dvals)/8)
           if(allocated(r%cvals))bytes = bytes+size(r%cvals,kind=8)*(storage_size(r%cvals)/8)
         end associate
      enddo
    end subroutine count_rows
  end subroutine profile_sector_storage

  subroutine build_displacement(blocks,Nleft,G)
    USE ED_INPUT_VARS
    type(block),intent(in)                          :: blocks(:)
    integer,intent(in)                              :: Nleft
    type(sparse_matrix_csr),allocatable,intent(out) :: G(:)
    integer                                         :: q,s,a,b,i,j,m,k,l
    real(8)                                         :: sg1,sg2
    !
    if(Nleft<Norb.or.Nleft>Ns)error stop "build_displacement: invalid Nleft"
    if(.not.allocated(g_ph))error stop "build_displacement: missing g_ph"
    if(any(shape(g_ph)/=[Norb,Norb]))error stop "build_displacement: invalid g_ph"
    !
    ! Apply the hopping to ket i. Both spin channels preserve N and Sz.
    allocate(G(size(blocks)))
    do q=1,size(blocks)
       call sp_init_matrix(G(q),blocks(q)%DimLeft)
       associate(Map=>blocks(q)%Left(1)%map)
         do i=1,size(Map)
            m = Map(i)
            do s=0,Nleft,Nleft
               do b=1,Norb
                  if(.not.btest(m,s+b-1))cycle
                  call c(s+b,m,k,sg1)
                  do a=1,Norb
                     if(g_ph(a,b)==zero.or.btest(k,s+a-1))cycle
                     call cdg(s+a,k,l,sg2)
                     j = binary_search(Map,l)
                     if(j==0)error stop "build_displacement: missing ket"
                     call sp_insert_element(G(q),g_ph(a,b)*sg1*sg2,j,i)
                  enddo
               enddo
            enddo
         enddo
       end associate
    enddo
  end subroutine build_displacement

  subroutine init_operators(blocks,Norb,ed_mode)
    type(block),dimension(:),intent(in) :: blocks
    integer,intent(in)                  :: Norb
    character(len=*),intent(in)         :: ed_mode
    integer                             :: nblocks,q,k,ispin,first,last
    integer,dimension(2)                :: total,delta
    integer,dimension(2,2)              :: change
    !
    ! Charge increments for creation on the left.
    if(Norb<1)error stop "init_operators: invalid Norb"
    nblocks = size(blocks)
    if(nblocks==0)error stop "init_operators: empty blocks"
    change(:,1) = [1,0]
    select case(ed_mode)
    case("normal")
       change(:,2) = [0,1]
    case("superc")
       change(:,2) = [-1,0]
    case("nonsu2")
       change(:,2) = [1,0]
    case default
       error stop "init_operators: invalid ed_mode"
    end select
    !
    total = blocks(1)%Qleft+blocks(1)%Qright
    do q=1,nblocks
       if(min(blocks(q)%DimLeft,blocks(q)%DimRight)<1)error stop "init_operators: invalid block dimensions"
       if(any(blocks(q)%Qleft+blocks(q)%Qright/=total))error stop "init_operators: inconsistent total charge"
       if(get_block_index(blocks,blocks(q)%Qleft)/=q)error stop "init_operators: duplicate block charge"
       if(ed_mode/="normal".and.any([blocks(q)%Qleft(2),blocks(q)%Qright(2)]/=0))&
            error stop "init_operators: expected scalar charges"
    enddo
    !
    ! Keep both physical spins even for spin-independent bath parameters.
    call delete_operators()
    Nso = 2*Norb
    Nterms = 2*Nso
    allocate(Hleft(nblocks),Hright(nblocks))
    allocate(A(Nterms,nblocks),B(Nterms,nblocks),Target(Nterms,nblocks))
    Target = 0
    !
    ! All orbitals of a given spin have the same target charge.
    do ispin=1,2
       delta = change(:,ispin)
       first = (ispin-1)*Norb+1
       last  = ispin*Norb
       do q=1,nblocks
          k = get_block_index(blocks,blocks(q)%Qleft+delta)
          if(k==0)cycle
          Target(first:last,q) = k
          Target(first+Nso:last+Nso,k) = q
       enddo
    enddo
  end subroutine init_operators
  !
  subroutine delete_operators()
    integer :: q,it
    !
    if(.not.allocated(Target))return
    ! Release pointer-owned rows before dropping the matrix arrays.
    do q=1,size(Target,2)
       call sp_delete_matrix(Hleft(q))
       call sp_delete_matrix(Hright(q))
       do it=1,Nterms
          call sp_delete_matrix(A(it,q))
          call sp_delete_matrix(B(it,q))
       enddo
    enddo
    deallocate(Hleft,Hright,A,B,Target)
    Nso = 0
    Nterms = 0
  end subroutine delete_operators
END MODULE ED_OPERATORS
