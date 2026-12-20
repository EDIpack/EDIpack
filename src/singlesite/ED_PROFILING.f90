MODULE ED_PROFILING
  USE MPI
  implicit none
  private
  !
  ! One non-reentrant sample per site solve. All solver ranks must
  ! enable it together. Begin resets local totals. Finish reduces
  ! on the original communicator (MPI_COMM_NULL for a local solve)
  ! and appends one block on root using the site's file suffix.
  public :: profile_begin,profile_finish
  logical,public,protected :: profiling=.false.
  !
  ! Pair start/stop once per operation on each rank, including early exits.
  ! Optional sent and received counts are local off-rank bytes.
  public :: profile_start,profile_stop,profile_rooted
  integer,parameter,public :: p_solve=1,p_diag=2,p_gf=3,p_chi=4,p_obs=5,p_energy=6,p_rdm=7
  integer,parameter,public :: p_build=8,p_hxv=9,p_transpose=10,p_fock=11,p_allgather=12,p_gather=13,p_scatter=14
  integer,parameter :: n=p_scatter
  character(20),parameter :: label(n)=[character(20) :: &
       'solve','diagonalization','green','chi','observables','local_energy','rdm',&
       'build_sector_H','HxV','transpose','fock_allgatherv','allgatherv','gatherv','scatterv']
  real(8)    :: elapsed(n)
  integer(8) :: started(n),rate
  integer(8) :: totals(n,3)
  integer    :: step=0
  ! Identical reduction slots even on ranks excluded from some sectors.
  character(32),parameter :: metric_names(*)=[character(32) :: &
       "vector_bytes","local_vector_bytes","parpack_nblock","parpack_vectors_bytes",&
       "stored_nnz","stored_sparse_matrix_bytes","factorized_nnz","factorized_operators_bytes"]
  integer,parameter :: nmetrics=size(metric_names)
  integer(8)        :: metric_values(nmetrics)
  ! Record a local integer peak. Finish takes the maximum over ranks.
  public :: profile_metric
contains
  subroutine profile_begin()
    call system_clock(count_rate=rate)
    if(rate<=0)error stop "profile_begin: wall clock unavailable"
    elapsed = 0d0
    totals = 0
    metric_values = 0
    profiling = .true.
    step = step+1
    call profile_start(p_solve)
  end subroutine profile_begin

  subroutine profile_start(id)
    integer,intent(in) :: id
    call system_clock(count=started(id))
  end subroutine profile_start

  subroutine profile_stop(id,sent,received)
    integer,intent(in)             :: id
    integer(8),optional,intent(in) :: sent,received
    integer(8)                     :: now
    !
    call system_clock(count=now)
    elapsed(id) = elapsed(id)+dble(now-started(id))/rate
    totals(id,1) = totals(id,1)+1
    if(present(sent))totals(id,2) = totals(id,2)+sent
    if(present(received))totals(id,3) = totals(id,3)+received
  end subroutine profile_stop

  subroutine profile_metric(name,value)
    character(*),intent(in) :: name
    integer(8),intent(in)   :: value
    integer                 :: i
    !
    do i=1,nmetrics
       if(metric_names(i)/=name)cycle
       metric_values(i) = max(metric_values(i),value)
       return
    enddo
    error stop "profile_metric: unknown name"
  end subroutine profile_metric

  ! Stop a gather/scatter to rank zero. Counts are in elements,
  ! indexed from rank zero. Width is the element size in bytes.
  subroutine profile_rooted(id,counts,rank,width)
    integer,intent(in) :: id,counts(0:),rank,width
    integer(8)         :: bytes
    !
    if(rank==0)then
       bytes = sum(int(counts(1:),8))*width
    else
       bytes = int(counts(rank),8)*width
    endif
    if((rank==0).eqv.(id==p_scatter))then
       call profile_stop(id,bytes,0_8)
    else
       call profile_stop(id,0_8,bytes)
    endif
  end subroutine profile_rooted

  subroutine profile_finish(comm,suffix,mode)
    USE SF_MPI, only: get_rank_MPI,get_size_MPI
    integer,intent(in)          :: comm
    character(*),intent(in)     :: suffix,mode
    integer                     :: unit,i,ierr,np
    real(8)                     :: peak(n)
    integer(8)                  :: global(n,3)
    integer(8)                  :: metric_global(nmetrics)
    !
    call profile_stop(p_solve)
    profiling = .false.
    !
    ! Include inactive sector ranks. Keep byte sums in 64 bits.
    if(comm/=MPI_COMM_NULL)then
       np = get_size_MPI(comm)
       call MPI_Reduce(elapsed,peak,n,MPI_DOUBLE_PRECISION,MPI_MAX,0,comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "profile_finish: time reduction failed"
       call MPI_Reduce(totals,global,size(totals),MPI_INTEGER8,MPI_SUM,0,comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "profile_finish: count reduction failed"
       call MPI_Reduce(metric_values,metric_global,nmetrics,MPI_INTEGER8,MPI_MAX,0,comm,ierr)
       if(ierr/=MPI_SUCCESS)error stop "profile_finish: memory reduction failed"
       if(get_rank_MPI(comm)/=0)return
    else
       np = 1
       peak = elapsed
       global = totals
       metric_global = metric_values
    endif
    !
    open(newunit=unit,file="full_profile"//trim(suffix)//".ed",position="append",action="write")
    write(unit,'(A,I0,A,A,A,I0)')"# solve ",step," mode ",trim(mode)," ranks ",np
    write(unit,'(A)')"# 1.name 2.value"
    do i=1,n
       write(unit,'(A32,1X,ES23.15E3)')trim(label(i))//"_time",peak(i)
       write(unit,'(A32,1X,I0)')trim(label(i))//"_calls",global(i,1)
       write(unit,'(A32,1X,I0)')trim(label(i))//"_sent_bytes",global(i,2)
       write(unit,'(A32,1X,I0)')trim(label(i))//"_recv_bytes",global(i,3)
    enddo
    do i=1,nmetrics
       write(unit,'(A32,1X,I0)')trim(metric_names(i)),metric_global(i)
    enddo
    write(unit,*)
    close(unit)
  end subroutine profile_finish
end module ED_PROFILING
