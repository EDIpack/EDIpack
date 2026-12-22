MODULE ED_FACTORIZED_HxV
  !:synopsis: Serial and MPI contractions on electronic blocks, left index fast.
  USE iso_fortran_env,  only: int64
  !
  USE ED_SPARSE_MATRIX
  USE ED_INPUT_VARS
  USE ED_BLOCKS
  USE ED_OPERATORS, HL=>Hleft,HR=>Hright
  USE ED_VARS_GLOBAL
  USE ED_MPI
  implicit none
  private
  !
  integer,allocatable    :: offsets(:)
  integer                :: sector_size=0
  real(8),allocatable    :: work_d(:)
  complex(8),allocatable :: work_c(:)
  real(8),allocatable,target    :: scratch_d(:,:)
  complex(8),allocatable,target :: scratch_c(:,:)
  integer,allocatable    :: offsetT(:)
  real(8),allocatable,target    :: Hvt_d(:)
  complex(8),allocatable,target :: Hvt_c(:)
  integer                :: mpi_blocks=0
  !
  !
  interface apply_factorized_HxV
     module procedure :: apply_factorized_HxV_d
     module procedure :: apply_factorized_HxV_c
  end interface
  !
  interface apply_local_direct
     module procedure :: apply_local_direct_d
     module procedure :: apply_local_direct_c
  end interface
  !
  interface apply_AxB_direct
     module procedure :: apply_AxB_direct_d
     module procedure :: apply_AxB_direct_c
  end interface
  !
  interface apply_factorized_HxV_MPI
     module procedure apply_factorized_HxV_MPI_d,apply_factorized_HxV_MPI_c
  end interface
  !
  interface apply_local_MPI_direct
     module procedure apply_local_MPI_d,apply_local_MPI_c
  end interface
  !
  interface apply_AxB_MPI_direct
     module procedure apply_AxB_MPI_d,apply_AxB_MPI_c
  end interface
  !
  interface apply_slices
     module procedure :: apply_slices_d,apply_slices_c
  end interface

  ! Initialize after building all ED_OPERATORS for blocks(:).
  public :: init_factorized_HxV
  public :: delete_factorized_HxV
  public :: apply_factorized_HxV
  public :: spMatVec_factorized_d
  public :: spMatVec_factorized_c
  ! Accumulate Hleft V + V transpose(Hright) in Hv.
  public :: apply_local_direct
  ! Accumulate Aop V transpose(Bop), i.e. (Bop x Aop) vec(V).
  public :: apply_AxB_direct
  ! Initialize after init_blocks_MPI and operator construction on each rank.
  public :: init_factorized_HxV_MPI
  public :: delete_factorized_HxV_MPI
  ! Collectively overwrite Hv with H v for one electronic slice.
  ! Both arrays have mpiVecDim local entries, possibly zero. A missing
  ! setup, wrong arithmetic or inconsistent local size stops execution.
  ! Only the full product defers the inverse transpose per target.
  public :: apply_factorized_HxV_MPI
  public :: spMatVec_factorized_MPI_d
  public :: spMatVec_factorized_MPI_c
  public :: apply_local_MPI_direct
  public :: apply_AxB_MPI_direct
  !
  ! Apply the full Hamiltonian to equal length v and Hv in block
  ! order, with the oscillator index last. With distributed=.true.
  ! each active rank passes its local slices, including empty ones.
  ! For Nph>0 supply one replicated coupling per electronic block.
  ! Invalid slice lengths or missing factors stop execution.
  public :: apply_slices
  ! Release the channel's replicated phonon factors if allocated.
  public :: delete_displacement

contains




  subroutine delete_displacement(coupling)
    type(sparse_matrix_csr),allocatable,intent(inout) :: coupling(:)
    integer                                          :: q
    !
    if(.not.allocated(coupling))return
    do q=1,size(coupling)
       call sp_delete_matrix(coupling(q))
    enddo
    deallocate(coupling)
  end subroutine delete_displacement





  subroutine apply_slices_d(v,Hv,coupling,distributed)
    real(8),contiguous,intent(in)                  :: v(:)
    real(8),intent(out)                            :: Hv(:)
    type(sparse_matrix_csr),allocatable,intent(in) :: coupling(:)
    logical,intent(in)                             :: distributed
    integer                                        :: n,m,lo,hi,q,r,i,j,p,base,nr
    real(8)                                        :: weight
    real(8)                                        :: val
    !
    if(Nph<0)error stop "apply_slices: invalid Nph"
    if(size(Hv)/=size(v).or.mod(size(v),Nph+1)/=0)&
         error stop "apply_slices: invalid vector size"
    if(Nph>0)then
       if(.not.allocated(coupling))error stop "apply_slices: missing coupling"
       if(.not.allocated(HR))error stop "apply_slices: inactive sector"
       if(size(coupling)/=size(HR))error stop "apply_slices: invalid block count"
    endif
    m = size(v)/(Nph+1)
    !
    ! Complete all electronic slices before coupling neighbours.
    do n=0,Nph
       lo = n*m+1
       hi = lo+m-1
       if(distributed)then
          call apply_factorized_HxV_MPI(v(lo:hi),Hv(lo:hi))
       else
          call apply_factorized_HxV(v(lo:hi),Hv(lo:hi))
       endif
       if(Nph==0)return
       Hv(lo:hi) = Hv(lo:hi)+w0_ph*n*v(lo:hi)
    enddo
    !
    ! The same Hermitian G acts on both oscillator transitions.
    do n=1,Nph
       weight = sqrt(dble(n))
       base = (n-1)*m
       do q=1,size(coupling)
          associate(G=>coupling(q))
            nr = HR(q)%Nrow
            if(distributed)nr = mpiDimRight(q)
            do r=1,nr
               do i=1,G%Nrow
                  Hv(base+i) = Hv(base+i)+weight*A_ph*v(base+m+i)
                  Hv(base+m+i) = Hv(base+m+i)+weight*A_ph*v(base+i)
                  do p=1,G%row(i)%size
                     j = G%row(i)%cols(p)
                     val = weight*real(G%row(i)%cvals(p),8)
                     Hv(base+i) = Hv(base+i)+val*v(base+m+j)
                     Hv(base+m+i) = Hv(base+m+i)+val*v(base+j)
                  enddo
               enddo
               base = base+G%Nrow
            enddo
          end associate
       enddo
    enddo
  end subroutine apply_slices_d


  subroutine apply_slices_c(v,Hv,coupling,distributed)
    complex(8),contiguous,intent(in)               :: v(:)
    complex(8),intent(out)                         :: Hv(:)
    type(sparse_matrix_csr),allocatable,intent(in) :: coupling(:)
    logical,intent(in)                             :: distributed
    integer                                        :: n,m,lo,hi,q,r,i,j,p,base,nr
    real(8)                                        :: weight
    complex(8)                                     :: val
    !
    if(Nph<0)error stop "apply_slices: invalid Nph"
    if(size(Hv)/=size(v).or.mod(size(v),Nph+1)/=0)&
         error stop "apply_slices: invalid vector size"
    if(Nph>0)then
       if(.not.allocated(coupling))error stop "apply_slices: missing coupling"
       if(.not.allocated(HR))error stop "apply_slices: inactive sector"
       if(size(coupling)/=size(HR))error stop "apply_slices: invalid block count"
    endif
    m = size(v)/(Nph+1)
    !
    ! Complete all electronic slices before coupling neighbours.
    do n=0,Nph
       lo = n*m+1
       hi = lo+m-1
       if(distributed)then
          call apply_factorized_HxV_MPI(v(lo:hi),Hv(lo:hi))
       else
          call apply_factorized_HxV(v(lo:hi),Hv(lo:hi))
       endif
       if(Nph==0)return
       Hv(lo:hi) = Hv(lo:hi)+w0_ph*n*v(lo:hi)
    enddo
    !
    ! The same Hermitian G acts on both oscillator transitions.
    do n=1,Nph
       weight = sqrt(dble(n))
       base = (n-1)*m
       do q=1,size(coupling)
          associate(G=>coupling(q))
            nr = HR(q)%Nrow
            if(distributed)nr = mpiDimRight(q)
            do r=1,nr
               do i=1,G%Nrow
                  Hv(base+i) = Hv(base+i)+weight*A_ph*v(base+m+i)
                  Hv(base+m+i) = Hv(base+m+i)+weight*A_ph*v(base+i)
                  do p=1,G%row(i)%size
                     j = G%row(i)%cols(p)
                     val = weight*G%row(i)%cvals(p)
                     Hv(base+i) = Hv(base+i)+val*v(base+m+j)
                     Hv(base+m+i) = Hv(base+m+i)+val*v(base+j)
                  enddo
               enddo
               base = base+G%Nrow
            enddo
          end associate
       enddo
    enddo
  end subroutine apply_slices_c






  subroutine check_factor(op,is_complex)
    type(sparse_matrix_csr),intent(in) :: op
    logical,intent(in)                 :: is_complex
    integer                            :: i
    !
    if(.not.op%status)error stop "check_factor: uninitialized operator"
    if(min(op%Nrow,op%Ncol)<1)error stop "check_factor: invalid dimensions"
    if(op%mpi)error stop "check_factor: distributed operator"
    do i=1,op%Nrow
       if(op%row(i)%size==0)cycle
       if(is_complex)then
          if(size(op%row(i)%cvals)/=op%row(i)%size)error stop "check_factor: expected complex values"
       else
          if(size(op%row(i)%dvals)/=op%row(i)%size)error stop "check_factor: expected real values"
       endif
    enddo
  end subroutine check_factor





  subroutine validate_sector(blocks,is_complex,total,nwork)
    type(block),intent(in) :: blocks(:)
    logical,intent(in)     :: is_complex
    integer                :: q,k,it,n,dl,dr
    integer(int64),intent(out) :: total,nwork
    !
    n = size(blocks)
    if(n==0.or..not.allocated(Target))error stop "init_factorized_HxV: no active sector"
    if(size(Target,2)/=n)error stop "init_factorized_HxV: inconsistent block count"
    !
    ! Validate each factor once. A maps left q to k, B maps right q to k.
    total = 0
    nwork = 0
    do q=1,n
       dl = blocks(q)%DimLeft
       dr = blocks(q)%DimRight
       if(blocks(q)%Offset/=total)error stop "init_factorized_HxV: inconsistent offset"
       call check_factor(HL(q),is_complex)
       call check_factor(HR(q),is_complex)
       if(HL(q)%Nrow/=dl.or.HL(q)%Ncol/=dl)error stop "init_factorized_HxV: Hleft shape"
       if(HR(q)%Nrow/=dr.or.HR(q)%Ncol/=dr)error stop "init_factorized_HxV: Hright shape"
       total = total+int(dl,int64)*dr
       if(total>huge(sector_size))error stop "init_factorized_HxV: sector exceeds callback range"
       do it=1,Nterms
          if(A(it,q)%status.neqv.B(it,q)%status)error stop "init_factorized_HxV: incomplete pair"
          if(.not.A(it,q)%status)cycle
          k = Target(it,q)
          if(k<1.or.k>n)error stop "init_factorized_HxV: invalid target"
          call check_factor(A(it,q),is_complex)
          call check_factor(B(it,q),is_complex)
          if(A(it,q)%Ncol/=dl.or.A(it,q)%Nrow/=blocks(k)%DimLeft)error stop "init_factorized_HxV: A shape"
          if(B(it,q)%Ncol/=dr.or.B(it,q)%Nrow/=blocks(k)%DimRight)error stop "init_factorized_HxV: B shape"
          nwork = max(nwork,int(A(it,q)%Nrow,int64)*dr)
       enddo
    enddo
  end subroutine validate_sector





  subroutine init_factorized_HxV(blocks,is_complex)
    type(block),intent(in) :: blocks(:)
    logical,intent(in)     :: is_complex
    integer(int64)         :: total,nwork
    !
    call validate_sector(blocks,is_complex,total,nwork)
    ! No copies of the Fock maps or CSR rows.
    call delete_factorized_HxV()
    sector_size = int(total)
    offsets = blocks%Offset
    if(is_complex)then
       allocate(work_c(nwork))
    else
       allocate(work_d(nwork))
    endif
  end subroutine init_factorized_HxV

  subroutine delete_factorized_HxV()
    if(allocated(offsets))deallocate(offsets)
    if(allocated(work_d))deallocate(work_d)
    if(allocated(work_c))deallocate(work_c)
    sector_size = 0
  end subroutine delete_factorized_HxV






  subroutine spMatVec_factorized_d(Nloc,v,Hv)
    integer                  :: Nloc
    real(8)                  :: v(Nloc),Hv(Nloc)
    !
    call apply_factorized_HxV_d(v,Hv)
  end subroutine spMatVec_factorized_d

  subroutine apply_factorized_HxV_d(v,Hv)
    real(8),intent(in)        :: v(:)
    real(8),intent(out)       :: Hv(:)
    integer                   :: q,k,it
    !
    if(.not.allocated(work_d).or..not.allocated(Target))error stop "apply_factorized_HxV_d: inactive sector"
    if(size(Target,2)/=size(offsets))error stop "apply_factorized_HxV_d: changed sector"
    if(size(v,kind=int64)/=sector_size.or.size(Hv,kind=int64)/=sector_size)&
         error stop "apply_factorized_HxV_d: invalid vector size"
    !
    ! Contributions may reach a block before its local terms.
    Hv = 0d0
    do q=1,size(offsets)
       call local_kernel_d(HL(q),HR(q),offsets(q),v,Hv)
       do it=1,Nterms
          if(.not.A(it,q)%status)cycle
          k = Target(it,q)
          call tensor_kernel_d(A(it,q),B(it,q),offsets(k),offsets(q),v,Hv,work_d)
       enddo
    enddo
  end subroutine apply_factorized_HxV_d







  subroutine apply_local_direct_d(Hleft,Hright,offset,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Hleft,Hright
    integer,intent(in)                 :: offset
    real(8),intent(in)                 :: v(:)
    real(8),intent(inout)              :: Hv(:)
    integer                            :: dl,dr
    !
    call check_factor(Hleft,.false.)
    call check_factor(Hright,.false.)
    dl = Hleft%Nrow
    dr = Hright%Nrow
    if(dl/=Hleft%Ncol.or.dr/=Hright%Ncol)error stop "apply_local_direct: expected square factors"
    if(offset<0.or.offset+int(dl,int64)*dr>min(size(v,kind=int64),size(Hv,kind=int64)))&
         error stop "apply_local_direct: invalid offset or vector size"
    !
    call local_kernel_d(Hleft,Hright,offset,v,Hv)
  end subroutine apply_local_direct_d

  subroutine local_kernel_d(Hleft,Hright,offset,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Hleft,Hright
    integer,intent(in)                 :: offset
    real(8),intent(in)                 :: v(:)
    real(8),intent(inout)              :: Hv(:)
    integer                            :: il,ir,jl,jr,p,dl,dr
    integer(int64)                     :: base,src
    real(8)                            :: val
    !
    dl = Hleft%Nrow
    dr = Hright%Nrow
    ! Hleft V, one contiguous input column at a time.
    do ir=1,dr
       base = offset+int(ir-1,int64)*dl
       do il=1,dl
          do p=1,Hleft%row(il)%size
             jl = Hleft%row(il)%cols(p)
             val = Hleft%row(il)%dvals(p)
             Hv(base+il) = Hv(base+il)+val*v(base+jl)
          enddo
       enddo
    enddo
    !
    ! V transpose(Hright), accumulating contiguous columns.
    do ir=1,dr
       base = offset+int(ir-1,int64)*dl
       do p=1,Hright%row(ir)%size
          jr = Hright%row(ir)%cols(p)
          src = offset+int(jr-1,int64)*dl
          val = Hright%row(ir)%dvals(p)
          do il=1,dl
             Hv(base+il) = Hv(base+il)+val*v(src+il)
          enddo
       enddo
    enddo
  end subroutine local_kernel_d






  subroutine apply_AxB_direct_d(Aop,Bop,row_offset,col_offset,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: row_offset,col_offset
    real(8),intent(in)                 :: v(:)
    real(8),intent(inout)              :: Hv(:)
    real(8),allocatable                :: C(:,:)
    !
    call check_factor(Aop,.false.)
    call check_factor(Bop,.false.)
    if(col_offset<0.or.col_offset+int(Aop%Ncol,int64)*Bop%Ncol>size(v,kind=int64))&
         error stop "apply_AxB_direct: invalid col_offset or v size"
    if(row_offset<0.or.row_offset+int(Aop%Nrow,int64)*Bop%Nrow>size(Hv,kind=int64))&
         error stop "apply_AxB_direct: invalid row_offset or Hv size"
    !
    allocate(C(Aop%Nrow,Bop%Ncol))
    call tensor_kernel_d(Aop,Bop,row_offset,col_offset,v,Hv,C)
  end subroutine apply_AxB_direct_d

  subroutine tensor_kernel_d(Aop,Bop,row_offset,col_offset,v,Hv,C)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: row_offset,col_offset
    real(8),intent(in)                 :: v(:)
    real(8),intent(inout)              :: Hv(:)
    real(8),intent(out)                :: C(Aop%Nrow,Bop%Ncol)
    real(8)                            :: val
    integer                            :: ai,aj,bi,bj,p
    integer(int64)                     :: base
    !
    ! C = Aop V. The left index is fast in both V and C.
    C = 0d0
    do bj=1,Bop%Ncol
       base = col_offset+int(bj-1,int64)*Aop%Ncol
       do ai=1,Aop%Nrow
          do p=1,Aop%row(ai)%size
             aj = Aop%row(ai)%cols(p)
             val = Aop%row(ai)%dvals(p)
             C(ai,bj) = C(ai,bj)+val*v(base+aj)
          enddo
       enddo
    enddo
    !
    ! Hv += C transpose(Bop). Reverse terms already store adjoints.
    do bi=1,Bop%Nrow
       base = row_offset+int(bi-1,int64)*Aop%Nrow
       do p=1,Bop%row(bi)%size
          bj = Bop%row(bi)%cols(p)
          val = Bop%row(bi)%dvals(p)
          do ai=1,Aop%Nrow
             Hv(base+ai) = Hv(base+ai)+val*C(ai,bj)
          enddo
       enddo
    enddo
  end subroutine tensor_kernel_d


  subroutine spMatVec_factorized_c(Nloc,v,Hv)
    integer                  :: Nloc
    complex(8)               :: v(Nloc),Hv(Nloc)
    !
    call apply_factorized_HxV_c(v,Hv)
  end subroutine spMatVec_factorized_c

  subroutine apply_factorized_HxV_c(v,Hv)
    complex(8),intent(in)     :: v(:)
    complex(8),intent(out)    :: Hv(:)
    integer                   :: q,k,it
    !
    if(.not.allocated(work_c).or..not.allocated(Target))error stop "apply_factorized_HxV_c: inactive sector"
    if(size(Target,2)/=size(offsets))error stop "apply_factorized_HxV_c: changed sector"
    if(size(v,kind=int64)/=sector_size.or.size(Hv,kind=int64)/=sector_size)&
         error stop "apply_factorized_HxV_c: invalid vector size"
    !
    ! Contributions may reach a block before its local terms.
    Hv = 0d0
    do q=1,size(offsets)
       call local_kernel_c(HL(q),HR(q),offsets(q),v,Hv)
       do it=1,Nterms
          if(.not.A(it,q)%status)cycle
          k = Target(it,q)
          call tensor_kernel_c(A(it,q),B(it,q),offsets(k),offsets(q),v,Hv,work_c)
       enddo
    enddo
  end subroutine apply_factorized_HxV_c


  subroutine apply_local_direct_c(Hleft,Hright,offset,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Hleft,Hright
    integer,intent(in)                 :: offset
    complex(8),intent(in)              :: v(:)
    complex(8),intent(inout)           :: Hv(:)
    integer                            :: dl,dr
    !
    call check_factor(Hleft,.true.)
    call check_factor(Hright,.true.)
    dl = Hleft%Nrow
    dr = Hright%Nrow
    if(dl/=Hleft%Ncol.or.dr/=Hright%Ncol)error stop "apply_local_direct: expected square factors"
    if(offset<0.or.offset+int(dl,int64)*dr>min(size(v,kind=int64),size(Hv,kind=int64)))&
         error stop "apply_local_direct: invalid offset or vector size"
    !
    call local_kernel_c(Hleft,Hright,offset,v,Hv)
  end subroutine apply_local_direct_c

  subroutine local_kernel_c(Hleft,Hright,offset,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Hleft,Hright
    integer,intent(in)                 :: offset
    complex(8),intent(in)              :: v(:)
    complex(8),intent(inout)           :: Hv(:)
    integer                            :: il,ir,jl,jr,p,dl,dr
    integer(int64)                     :: base,src
    complex(8)                         :: val
    !
    dl = Hleft%Nrow
    dr = Hright%Nrow
    ! Hleft V, one contiguous input column at a time.
    do ir=1,dr
       base = offset+int(ir-1,int64)*dl
       do il=1,dl
          do p=1,Hleft%row(il)%size
             jl = Hleft%row(il)%cols(p)
             val = Hleft%row(il)%cvals(p)
             Hv(base+il) = Hv(base+il)+val*v(base+jl)
          enddo
       enddo
    enddo
    !
    ! V transpose(Hright), accumulating contiguous columns.
    do ir=1,dr
       base = offset+int(ir-1,int64)*dl
       do p=1,Hright%row(ir)%size
          jr = Hright%row(ir)%cols(p)
          src = offset+int(jr-1,int64)*dl
          val = Hright%row(ir)%cvals(p)
          do il=1,dl
             Hv(base+il) = Hv(base+il)+val*v(src+il)
          enddo
       enddo
    enddo
  end subroutine local_kernel_c


  subroutine apply_AxB_direct_c(Aop,Bop,row_offset,col_offset,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: row_offset,col_offset
    complex(8),intent(in)              :: v(:)
    complex(8),intent(inout)           :: Hv(:)
    complex(8),allocatable             :: C(:,:)
    !
    call check_factor(Aop,.true.)
    call check_factor(Bop,.true.)
    if(col_offset<0.or.col_offset+int(Aop%Ncol,int64)*Bop%Ncol>size(v,kind=int64))&
         error stop "apply_AxB_direct: invalid col_offset or v size"
    if(row_offset<0.or.row_offset+int(Aop%Nrow,int64)*Bop%Nrow>size(Hv,kind=int64))&
         error stop "apply_AxB_direct: invalid row_offset or Hv size"
    !
    allocate(C(Aop%Nrow,Bop%Ncol))
    call tensor_kernel_c(Aop,Bop,row_offset,col_offset,v,Hv,C)
  end subroutine apply_AxB_direct_c

  subroutine tensor_kernel_c(Aop,Bop,row_offset,col_offset,v,Hv,C)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: row_offset,col_offset
    complex(8),intent(in)              :: v(:)
    complex(8),intent(inout)           :: Hv(:)
    complex(8),intent(out)             :: C(Aop%Nrow,Bop%Ncol)
    complex(8)                         :: val
    integer                            :: ai,aj,bi,bj,p
    integer(int64)                     :: base
    !
    ! C = Aop V. The left index is fast in both V and C.
    C = 0d0
    do bj=1,Bop%Ncol
       base = col_offset+int(bj-1,int64)*Aop%Ncol
       do ai=1,Aop%Nrow
          do p=1,Aop%row(ai)%size
             aj = Aop%row(ai)%cols(p)
             val = Aop%row(ai)%cvals(p)
             C(ai,bj) = C(ai,bj)+val*v(base+aj)
          enddo
       enddo
    enddo
    !
    ! Hv += C transpose(Bop). Reverse terms already store adjoints.
    do bi=1,Bop%Nrow
       base = row_offset+int(bi-1,int64)*Aop%Nrow
       do p=1,Bop%row(bi)%size
          bj = Bop%row(bi)%cols(p)
          val = Bop%row(bi)%cvals(p)
          do ai=1,Aop%Nrow
             Hv(base+ai) = Hv(base+ai)+val*C(ai,bj)
          enddo
       enddo
    enddo
  end subroutine tensor_kernel_c


  subroutine init_factorized_HxV_MPI(blocks,is_complex)
    type(block),intent(in) :: blocks(:)
    logical,intent(in)     :: is_complex
    integer(int64)         :: total,nwork
    integer                :: q,k,it,n
    !
    call validate_sector(blocks,is_complex,total,nwork)
    if(.not.allocated(mpiDim))error stop "init_factorized_HxV_MPI: missing layout"
    if(size(mpiDim)/=size(blocks))error stop "init_factorized_HxV_MPI: invalid block count"
    !
    ! Include both orientations of rectangular intermediates.
    n = max(1,maxval(mpiDim),maxval(mpiDimT))
    do q=1,size(blocks)
       call check_block_MPI(q,blocks(q)%DimLeft,blocks(q)%DimRight)
       do it=1,Nterms
          if(.not.A(it,q)%status)cycle
          k = Target(it,q)
          n = max(n,workspace_size(A(it,q),B(it,q),k,q))
       enddo
    enddo
    !
    call delete_factorized_HxV_MPI()
    mpi_blocks = size(blocks)
    ! The transposed local length can differ from mpiVecDim.
    allocate(offsetT(mpi_blocks))
    offsetT(1) = 0
    do k=2,mpi_blocks
       offsetT(k) = offsetT(k-1)+mpiDimT(k-1)
    enddo
    call reserve_transpose_MPI(n,is_complex)
    if(is_complex)then
       allocate(scratch_c(n,2),Hvt_c(sum(mpiDimT)))
    else
       allocate(scratch_d(n,2),Hvt_d(sum(mpiDimT)))
    endif
  end subroutine init_factorized_HxV_MPI


  
  integer function workspace_size(Aop,Bop,k,q) result(n)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: k,q
    integer(int64)                     :: mixed
    !
    call check_block_MPI(q,Aop%Ncol,Bop%Ncol)
    call check_block_MPI(k,Aop%Nrow,Bop%Nrow)
    mixed = max(int(Aop%Nrow,int64)*mpiDimRight(q),int(Bop%Ncol,int64)*mpiDimLeft(k))
    if(mixed>huge(n))error stop "workspace_size: intermediate exceeds MPI count range"
    n = max(1,int(mixed),mpiDim(k),mpiDimT(k))
  end function workspace_size

  subroutine delete_factorized_HxV_MPI()
    if(allocated(scratch_d))deallocate(scratch_d)
    if(allocated(scratch_c))deallocate(scratch_c)
    if(allocated(offsetT))deallocate(offsetT)
    if(allocated(Hvt_d))deallocate(Hvt_d)
    if(allocated(Hvt_c))deallocate(Hvt_c)
    mpi_blocks = 0
  end subroutine delete_factorized_HxV_MPI


  subroutine spMatVec_factorized_MPI_d(Nloc,v,Hv)
    integer :: Nloc
    real(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_factorized_HxV_MPI_d(v,Hv)
  end subroutine spMatVec_factorized_MPI_d

  subroutine apply_factorized_HxV_MPI_d(v,Hv)
    real(8),contiguous,intent(in) :: v(:)
    real(8),intent(out)           :: Hv(:)
    integer                       :: q,k,it,lk,rk,base
    real(8),pointer               :: Z(:,:),W(:,:)
    !
    if(.not.allocated(scratch_d).or..not.allocated(Target).or..not.allocated(mpiDim))&
         error stop "apply_factorized_HxV_MPI: inactive sector or wrong arithmetic"
    if(size(Target,2)/=mpi_blocks.or.size(mpiDim)/=mpi_blocks)&
         error stop "apply_factorized_HxV_MPI: changed sector"
    if(size(v)/=mpiVecDim.or.size(Hv)/=mpiVecDim)error stop "apply_factorized_HxV_MPI: local size"
    !
    ! Never skip an empty input rank. It may own transposed columns.
    Hv = 0
    Hvt_d = 0
    do q=1,mpi_blocks
       call contract_MPI_d(HL(q),HR(q),q,q,v,Hv,.true.,scratch_d,Hvt_d)
       do it=1,Nterms
          if(.not.A(it,q)%status)cycle
          k = Target(it,q)
          call contract_MPI_d(A(it,q),B(it,q),k,q,v,Hv,.false.,scratch_d,Hvt_d)
       enddo
    enddo
    !
    ! Restore each target once, including ranks with no local rows.
    do k=1,mpi_blocks
       lk = HL(k)%Nrow
       rk = HR(k)%Nrow
       base = offsetT(k)
       Z(1:rk,1:mpiDimLeft(k)) => Hvt_d(base+1:base+mpiDimT(k))
       W(1:lk,1:mpiDimRight(k)) => scratch_d(1:mpiDim(k),2)
       call vector_transpose_MPI(mpiBlockComm(k),rk,lk,Z,W,mpiBlockParent)
       base = mpiOffset(k)
       Hv(base+1:base+mpiDim(k)) = Hv(base+1:base+mpiDim(k))+scratch_d(1:mpiDim(k),2)
    enddo
  end subroutine apply_factorized_HxV_MPI_d

  subroutine apply_local_MPI_d(Hleft,Hright,q,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Hleft,Hright
    integer,intent(in)                 :: q
    real(8),contiguous,intent(in)      :: v(:)
    real(8),intent(inout)              :: Hv(:)
    real(8),allocatable                :: tmp(:,:)
    !
    call check_factor(Hleft,.false.)
    call check_factor(Hright,.false.)
    allocate(tmp(workspace_size(Hleft,Hright,q,q),2))
    call contract_MPI_d(Hleft,Hright,q,q,v,Hv,.true.,tmp)
  end subroutine apply_local_MPI_d

  subroutine apply_AxB_MPI_d(Aop,Bop,k,q,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: k,q
    real(8),contiguous,intent(in)      :: v(:)
    real(8),intent(inout)              :: Hv(:)
    real(8),allocatable                :: tmp(:,:)
    !
    call check_factor(Aop,.false.)
    call check_factor(Bop,.false.)
    allocate(tmp(workspace_size(Aop,Bop,k,q),2))
    call contract_MPI_d(Aop,Bop,k,q,v,Hv,.false.,tmp)
  end subroutine apply_AxB_MPI_d

  subroutine contract_MPI_d(Aop,Bop,k,q,v,Hv,local,work,Hvt)
    type(sparse_matrix_csr),intent(in)               :: Aop,Bop
    integer,intent(in)                               :: k,q
    real(8),contiguous,target,intent(in)             :: v(:)
    real(8),intent(inout)                            :: Hv(:)
    logical,intent(in)                               :: local
    real(8),pointer                                  :: src(:,:)
    real(8),contiguous,target,intent(inout)          :: work(:,:)
    real(8),contiguous,target,intent(inout),optional :: Hvt(:)
    real(8),pointer                                  :: C(:,:),Ct(:,:),Z(:,:),W(:,:)
    integer                                          :: lq,rq,lk,rk,nr,nl,group,i,j,p,col,base
    !
    lq = Aop%Ncol
    rq = Bop%Ncol
    lk = Aop%Nrow
    rk = Bop%Nrow
    if(size(v)/=mpiVecDim.or.size(Hv)/=mpiVecDim)error stop "contract_MPI: wrong local size"
    !
    ! local selects Hleft V + V Hright^T (k=q). Otherwise form
    ! Aop V Bop^T from source q into destination k.
    ! The intermediate has the rows of k and the columns of q.
    nr = mpiDimRight(q)
    nl = mpiDimLeft(k)
    group = merge(k,q,mpiNactive(k)>=mpiNactive(q))
    base = mpiOffset(q)
    src(1:lq,1:nr) => v(base+1:base+lq*nr)
    !
    ! Add Hleft V directly, or form C = Aop V for the tensor product.
    if(.not.local)then
       C(1:lk,1:nr) => work(1:lk*nr,1)
       C = 0
    endif
    do j=1,nr
       if(local)base = mpiOffset(k)+(j-1)*lk
       do i=1,lk
          do p=1,Aop%row(i)%size
             col = Aop%row(i)%cols(p)
             if(local)then
                Hv(base+i) = Hv(base+i)+Aop%row(i)%dvals(p)*src(col,j)
             else
                C(i,j) = C(i,j)+Aop%row(i)%dvals(p)*src(col,j)
             endif
          enddo
       enddo
    enddo
    !
    ! Transpose V or C. A rank with no input columns can receive rows.
    Ct(1:rq,1:nl) => work(1:rq*nl,2)
    if(local)then
       call vector_transpose_MPI(mpiBlockComm(q),lk,rq,src,Ct,mpiBlockParent)
    else
       call vector_transpose_MPI(mpiBlockComm(group),lk,rq,C,Ct,mpiBlockParent)
       nullify(C)
    endif
    !
    ! Multiply by Hright or Bop on local columns of the transpose.
    ! All sources feeding k share its transposed column distribution.
    if(present(Hvt))then
       base = offsetT(k)
       Z(1:rk,1:nl) => Hvt(base+1:base+mpiDimT(k))
    else
       Z(1:rk,1:nl) => work(1:rk*nl,1)
       Z = 0
    endif
    do j=1,nl
       do i=1,rk
          do p=1,Bop%row(i)%size
             col = Bop%row(i)%cols(p)
             Z(i,j) = Z(i,j)+Bop%row(i)%dvals(p)*Ct(col,j)
          enddo
       enddo
    enddo
    nullify(Ct)
    if(present(Hvt))return
    !
    ! Restore the destination layout and accumulate without conjugation.
    W(1:lk,1:mpiDimRight(k)) => work(1:lk*mpiDimRight(k),2)
    call vector_transpose_MPI(mpiBlockComm(k),rk,lk,Z,W,mpiBlockParent)
    do j=1,mpiDimRight(k)
       base = mpiOffset(k)+(j-1)*lk
       Hv(base+1:base+lk) = Hv(base+1:base+lk)+W(:,j)
    enddo
  end subroutine contract_MPI_d


  subroutine spMatVec_factorized_MPI_c(Nloc,v,Hv)
    integer    :: Nloc
    complex(8) :: v(Nloc),Hv(Nloc)
    !
    call apply_factorized_HxV_MPI_c(v,Hv)
  end subroutine spMatVec_factorized_MPI_c

  subroutine apply_factorized_HxV_MPI_c(v,Hv)
    complex(8),contiguous,intent(in) :: v(:)
    complex(8),intent(out)           :: Hv(:)
    integer                          :: q,k,it,lk,rk,base
    complex(8),pointer               :: Z(:,:),W(:,:)
    !
    if(.not.allocated(scratch_c).or..not.allocated(Target).or..not.allocated(mpiDim))&
         error stop "apply_factorized_HxV_MPI: inactive sector or wrong arithmetic"
    if(size(Target,2)/=mpi_blocks.or.size(mpiDim)/=mpi_blocks)&
         error stop "apply_factorized_HxV_MPI: changed sector"
    if(size(v)/=mpiVecDim.or.size(Hv)/=mpiVecDim)error stop "apply_factorized_HxV_MPI: local size"
    !
    ! Never skip an empty input rank. It may own transposed columns.
    Hv = 0
    Hvt_c = 0
    do q=1,mpi_blocks
       call contract_MPI_c(HL(q),HR(q),q,q,v,Hv,.true.,scratch_c,Hvt_c)
       do it=1,Nterms
          if(.not.A(it,q)%status)cycle
          k = Target(it,q)
          call contract_MPI_c(A(it,q),B(it,q),k,q,v,Hv,.false.,scratch_c,Hvt_c)
       enddo
    enddo
    !
    ! Restore each target once, including ranks with no local rows.
    do k=1,mpi_blocks
       lk = HL(k)%Nrow
       rk = HR(k)%Nrow
       base = offsetT(k)
       Z(1:rk,1:mpiDimLeft(k)) => Hvt_c(base+1:base+mpiDimT(k))
       W(1:lk,1:mpiDimRight(k)) => scratch_c(1:mpiDim(k),2)
       call vector_transpose_MPI(mpiBlockComm(k),rk,lk,Z,W,mpiBlockParent)
       base = mpiOffset(k)
       Hv(base+1:base+mpiDim(k)) = Hv(base+1:base+mpiDim(k))+scratch_c(1:mpiDim(k),2)
    enddo
  end subroutine apply_factorized_HxV_MPI_c

  subroutine apply_local_MPI_c(Hleft,Hright,q,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Hleft,Hright
    integer,intent(in)                 :: q
    complex(8),contiguous,intent(in)   :: v(:)
    complex(8),intent(inout)           :: Hv(:)
    complex(8),allocatable             :: tmp(:,:)
    !
    call check_factor(Hleft,.true.)
    call check_factor(Hright,.true.)
    allocate(tmp(workspace_size(Hleft,Hright,q,q),2))
    call contract_MPI_c(Hleft,Hright,q,q,v,Hv,.true.,tmp)
  end subroutine apply_local_MPI_c

  subroutine apply_AxB_MPI_c(Aop,Bop,k,q,v,Hv)
    type(sparse_matrix_csr),intent(in) :: Aop,Bop
    integer,intent(in)                 :: k,q
    complex(8),contiguous,intent(in)   :: v(:)
    complex(8),intent(inout)           :: Hv(:)
    complex(8),allocatable             :: tmp(:,:)
    !
    call check_factor(Aop,.true.)
    call check_factor(Bop,.true.)
    allocate(tmp(workspace_size(Aop,Bop,k,q),2))
    call contract_MPI_c(Aop,Bop,k,q,v,Hv,.false.,tmp)
  end subroutine apply_AxB_MPI_c

  subroutine contract_MPI_c(Aop,Bop,k,q,v,Hv,local,work,Hvt)
    type(sparse_matrix_csr),intent(in)                  :: Aop,Bop
    integer,intent(in)                                  :: k,q
    complex(8),contiguous,target,intent(in)             :: v(:)
    complex(8),intent(inout)                            :: Hv(:)
    logical,intent(in)                                  :: local
    complex(8),pointer                                  :: src(:,:)
    complex(8),contiguous,target,intent(inout)          :: work(:,:)
    complex(8),contiguous,target,intent(inout),optional :: Hvt(:)
    complex(8),pointer                                  :: C(:,:),Ct(:,:),Z(:,:),W(:,:)
    integer                                             :: lq,rq,lk,rk,nr,nl,group,i,j,p,col,base
    !
    lq = Aop%Ncol
    rq = Bop%Ncol
    lk = Aop%Nrow
    rk = Bop%Nrow
    if(size(v)/=mpiVecDim.or.size(Hv)/=mpiVecDim)error stop "contract_MPI: wrong local size"
    !
    ! local selects Hleft V + V Hright^T (k=q). Otherwise form
    ! Aop V Bop^T from source q into destination k.
    ! The intermediate has the rows of k and the columns of q.
    nr = mpiDimRight(q)
    nl = mpiDimLeft(k)
    group = merge(k,q,mpiNactive(k)>=mpiNactive(q))
    base = mpiOffset(q)
    src(1:lq,1:nr) => v(base+1:base+lq*nr)
    !
    ! Add Hleft V directly, or form C = Aop V for the tensor product.
    if(.not.local)then
       C(1:lk,1:nr) => work(1:lk*nr,1)
       C = 0
    endif
    do j=1,nr
       if(local)base = mpiOffset(k)+(j-1)*lk
       do i=1,lk
          do p=1,Aop%row(i)%size
             col = Aop%row(i)%cols(p)
             if(local)then
                Hv(base+i) = Hv(base+i)+Aop%row(i)%cvals(p)*src(col,j)
             else
                C(i,j) = C(i,j)+Aop%row(i)%cvals(p)*src(col,j)
             endif
          enddo
       enddo
    enddo
    !
    ! Transpose V or C. A rank with no input columns can receive rows.
    Ct(1:rq,1:nl) => work(1:rq*nl,2)
    if(local)then
       call vector_transpose_MPI(mpiBlockComm(q),lk,rq,src,Ct,mpiBlockParent)
    else
       call vector_transpose_MPI(mpiBlockComm(group),lk,rq,C,Ct,mpiBlockParent)
       nullify(C)
    endif
    !
    ! Multiply by Hright or Bop on local columns of the transpose.
    ! All sources feeding k share its transposed column distribution.
    if(present(Hvt))then
       base = offsetT(k)
       Z(1:rk,1:nl) => Hvt(base+1:base+mpiDimT(k))
    else
       Z(1:rk,1:nl) => work(1:rk*nl,1)
       Z = 0
    endif
    do j=1,nl
       do i=1,rk
          do p=1,Bop%row(i)%size
             col = Bop%row(i)%cols(p)
             Z(i,j) = Z(i,j)+Bop%row(i)%cvals(p)*Ct(col,j)
          enddo
       enddo
    enddo
    nullify(Ct)
    if(present(Hvt))return
    !
    ! Restore the destination layout and accumulate without conjugation.
    W(1:lk,1:mpiDimRight(k)) => work(1:lk*mpiDimRight(k),2)
    call vector_transpose_MPI(mpiBlockComm(k),rk,lk,Z,W,mpiBlockParent)
    do j=1,mpiDimRight(k)
       base = mpiOffset(k)+(j-1)*lk
       Hv(base+1:base+lk) = Hv(base+1:base+lk)+W(:,j)
    enddo
  end subroutine contract_MPI_c


END MODULE ED_FACTORIZED_HxV
