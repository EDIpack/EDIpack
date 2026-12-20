MODULE ED_FACTORIZED_HxV
  !:synopsis: Serial and MPI contractions on electronic blocks, left index fast.
  USE iso_fortran_env,  only: int64
  !
  USE ED_SPARSE_MATRIX, only: sparse_matrix_csr
  USE ED_BLOCKS,        only: block
  USE ED_OPERATORS,     only: HL=>Hleft,HR=>Hright,A,B,Target,Nterms
  USE ED_BLOCKS,        only: check_block_MPI,mpiDimLeft,mpiDimRight,mpiOffset,mpiVecDim,mpiDim,mpiDimT,mpiNactive,mpiBlockComm
  USE ED_VARS_GLOBAL,   only: mpiBlockParent
  USE ED_MPI,           only: reserve_transpose_MPI,vector_transpose_MPI
  implicit none
  private
  !
  integer,allocatable    :: offsets(:)
  integer                :: sector_size=0
  real(8),allocatable    :: work_d(:)
  complex(8),allocatable :: work_c(:)
  real(8),allocatable    :: scratch_d(:,:)
  complex(8),allocatable :: scratch_c(:,:)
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
  public :: apply_factorized_HxV_MPI
  public :: spMatVec_factorized_MPI_d
  public :: spMatVec_factorized_MPI_c
  public :: apply_local_MPI_direct
  public :: apply_AxB_MPI_direct



  type(sparse_matrix_csr),allocatable,protected,public :: coupling(:)
  integer,allocatable                 :: columns(:)
  ! SUPERC and NONSU2 share the complex left displacement operator.
  ! After electronic setup pass the cut nl and one local right width
  ! per block (full widths in serial). Invalid widths or maps stop.
  ! For Nph>0 release the replicated factors with delete_displacement.
  public :: init_displacement,delete_displacement
  ! Compute Hv from v, both of length Nloc in Nph+1 block slices.
  ! Distributed calls are collective on active ranks. Only electronic
  ! products communicate. Incompatible slice lengths stop.
  public :: apply_complex_slices
contains
  subroutine init_displacement(blocks,nl,widths)
    USE ED_OPERATORS, only: build_displacement
    type(block),intent(in) :: blocks(:)
    integer,intent(in)     :: nl,widths(:)
    !
    if(size(widths)/=size(blocks).or.any(widths<0))&
         error stop "init_displacement: invalid widths"
    call build_displacement(blocks,nl,coupling)
    columns = widths
  end subroutine init_displacement

  subroutine delete_displacement()
    USE ED_SPARSE_MATRIX, only: sp_delete_matrix
    integer :: q
    !
    if(.not.allocated(coupling))return
    do q=1,size(coupling)
       call sp_delete_matrix(coupling(q))
    enddo
    deallocate(coupling,columns)
  end subroutine delete_displacement

  subroutine apply_complex_slices(Nloc,v,Hv,distributed)
    USE ED_INPUT_VARS, only: Nph,w0_ph,A_ph
    integer,intent(in)     :: Nloc
    logical,intent(in)     :: distributed
    complex(8),intent(in)  :: v(Nloc)
    complex(8),intent(out) :: Hv(Nloc)
    integer    :: n,m,lo,hi,q,r,i,j,p,base
    real(8)    :: weight
    complex(8) :: val
    !
    if(mod(Nloc,Nph+1)/=0)error stop "apply_complex_slices: invalid Nloc"
    m = Nloc/(Nph+1)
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
            do r=1,columns(q)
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
  end subroutine apply_complex_slices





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
    call reserve_transpose_MPI(n,is_complex)
    if(is_complex)then
       allocate(scratch_c(n,2))
    else
       allocate(scratch_d(n,2))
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
    mpi_blocks = 0
  end subroutine delete_factorized_HxV_MPI

!DIY Fortran TEMPLATE:
#define SCALAR real(8)
#define SCRATCH scratch_d
#define CALLBACK spMatVec_factorized_MPI_d
#define APPLY_PROC apply_factorized_HxV_MPI_d
#define VALUES dvals
#define IS_COMPLEX .false.
#define LOCAL_PROC apply_local_MPI_d
#define TENSOR_PROC apply_AxB_MPI_d
#define KERNEL_PROC contract_MPI_d
#include "factorized_mpi_impl.f90"
#undef SCALAR
#undef SCRATCH
#undef CALLBACK
#undef APPLY_PROC
#undef VALUES
#undef IS_COMPLEX
#undef LOCAL_PROC
#undef TENSOR_PROC
#undef KERNEL_PROC




#define SCALAR complex(8)
#define SCRATCH scratch_c
#define CALLBACK spMatVec_factorized_MPI_c
#define APPLY_PROC apply_factorized_HxV_MPI_c
#define VALUES cvals
#define IS_COMPLEX .true.
#define LOCAL_PROC apply_local_MPI_c
#define TENSOR_PROC apply_AxB_MPI_c
#define KERNEL_PROC contract_MPI_c
#include "factorized_mpi_impl.f90"
#undef SCALAR
#undef SCRATCH
#undef CALLBACK
#undef APPLY_PROC
#undef VALUES
#undef IS_COMPLEX
#undef LOCAL_PROC
#undef TENSOR_PROC
#undef KERNEL_PROC




END MODULE ED_FACTORIZED_HxV
