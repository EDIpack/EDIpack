MODULE ED_PROFILING
  !:synopsis: Per-solve wall times, MPI traffic and storage peaks.
  USE MPI
  implicit none
  private
  !
  ! One non-reentrant sample per site solve. All solver ranks must
  ! enable it together. Begin resets local totals. Finish reduces
  ! on the original communicator (MPI_COMM_NULL for a local solve)
  ! and appends one block to full_profile<suffix>.ed on root.
  ! Pass the site suffix and solver mode as strings. Times and
  ! storage peaks use rank maxima, calls and traffic use rank sums.
  public :: profile_begin,profile_finish
  logical,public,protected :: profiling=.false.
  !
  ! Pair start/stop on each rank with the same p_* timer id.
  ! Different timers may overlap. Times include nested operations.
  ! Optional sent and received counts are local off-rank bytes.
  public :: profile_start,profile_stop
  ! Stop p_gather or p_scatter with root zero. counts(0:) gives
  ! elements per rank and width is the element size in bytes.
  public :: profile_rooted
  ! Record the largest local value for a named storage metric.
  ! Unknown names and invalid timer ids stop execution.
  public :: profile_metric
  !
  ! Keep timer ids in output order.
  integer,parameter,public :: p_solve=1,p_diag=2,p_gf=3,p_chi=4,p_obs=5,p_energy=6,p_rdm=7
  integer,parameter,public :: p_build=8,p_hxv=9,p_transpose=10,p_fock=11
  integer,parameter,public :: p_allgather=12,p_gather=13,p_scatter=14,p_halo=15
  integer,parameter :: ntimers=p_halo
  integer,parameter :: calls=1,bytes_sent=2,bytes_recv=3
  character(20),parameter :: label(ntimers)=[character(20) :: &
       'solve','diagonalization','green','chi','observables','local_energy','rdm',&
       'build_sector_H','HxV','transpose','fock_allgatherv','allgatherv','gatherv','scatterv','halo']
  real(8)    :: elapsed(ntimers)
  integer(8) :: started(ntimers),rate
  integer(8) :: totals(ntimers,3)
  integer    :: step=0
  ! Identical reduction slots even on ranks excluded from some sectors.
  character(32),parameter :: metric_names(*)=[character(32) :: &
       "vector_bytes","local_vector_bytes","parpack_nblock","parpack_vectors_bytes",&
       "stored_nnz","stored_sparse_matrix_bytes","factorized_nnz","factorized_operators_bytes"]
  integer,parameter :: nmetrics=size(metric_names)
  integer(8)        :: metric_values(nmetrics)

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
    !
    if(id<1.or.id>ntimers)error stop "profile_start: invalid timer id"
    call system_clock(count=started(id))
  end subroutine profile_start


  subroutine profile_stop(id,sent,received)
    integer,intent(in)             :: id
    integer(8),optional,intent(in) :: sent,received
    integer(8)                     :: now
    !
    if(id<1.or.id>ntimers)error stop "profile_stop: invalid timer id"
    call system_clock(count=now)
    elapsed(id) = elapsed(id)+dble(now-started(id))/rate
    totals(id,calls) = totals(id,calls)+1
    if(present(sent))totals(id,bytes_sent) = totals(id,bytes_sent)+sent
    if(present(received))totals(id,bytes_recv) = totals(id,bytes_recv)+received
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


  subroutine profile_rooted(id,counts,rank,width)
    integer,intent(in) :: id,counts(0:),rank,width
    integer(8)         :: bytes
    !
    if(id/=p_gather.and.id/=p_scatter)error stop "profile_rooted: invalid timer id"
    if(rank<0.or.rank>=size(counts))error stop "profile_rooted: invalid rank"
    if(width<1)error stop "profile_rooted: invalid element width"
    !
    ! Exclude the root's own data from both directions.
    if(rank==0)then
       bytes = sum(int(counts(1:),8))*width
    else
       bytes = int(counts(rank),8)*width
    endif
    ! Root sends on scatter. Other ranks send on gather.
    if((rank==0.and.id==p_scatter).or.(rank/=0.and.id==p_gather))then
       call profile_stop(id,bytes,0_8)
    else
       call profile_stop(id,0_8,bytes)
    endif
  end subroutine profile_rooted


  subroutine profile_finish(comm,suffix,mode)
    USE SF_MPI, only: get_rank_MPI,get_size_MPI
    integer,intent(in)          :: comm
    character(*),intent(in)     :: suffix,mode
    integer                     :: ierr,np
    real(8)                     :: peak(ntimers)
    integer(8)                  :: global(ntimers,3)
    integer(8)                  :: metric_global(nmetrics)
    !
    call profile_stop(p_solve)
    profiling = .false.
    !
    ! Include inactive sector ranks. Keep byte sums in 64 bits.
    if(comm/=MPI_COMM_NULL)then
       np = get_size_MPI(comm)
       call MPI_Reduce(elapsed,peak,ntimers,MPI_DOUBLE_PRECISION,MPI_MAX,0,comm,ierr)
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
    ! Only root or the serial caller reaches the writer.
    call write_profile(suffix,mode,np,peak,global,metric_global)
  end subroutine profile_finish


  subroutine write_profile(suffix,mode,np,peak,global,metric_global)
    character(*),intent(in) :: suffix,mode
    integer,intent(in)      :: np
    real(8),intent(in)      :: peak(ntimers)
    integer(8),intent(in)   :: global(ntimers,3),metric_global(nmetrics)
    integer                 :: unit,i
    !
    open(newunit=unit,file="full_profile"//trim(suffix)//".ed",position="append",action="write")
    write(unit,'(A,I0,A,A,A,I0)')"# solve ",step," mode ",trim(mode)," ranks ",np
    write(unit,'(A)')"# 1.name 2.value"
    do i=1,ntimers
       write(unit,'(A32,1X,ES23.15E3)')trim(label(i))//"_time",peak(i)
       write(unit,'(A32,1X,I0)')trim(label(i))//"_calls",global(i,calls)
       write(unit,'(A32,1X,I0)')trim(label(i))//"_sent_bytes",global(i,bytes_sent)
       write(unit,'(A32,1X,I0)')trim(label(i))//"_recv_bytes",global(i,bytes_recv)
    enddo
    do i=1,nmetrics
       write(unit,'(A32,1X,I0)')trim(metric_names(i)),metric_global(i)
    enddo
    write(unit,*)
    close(unit)
  end subroutine write_profile

END MODULE ED_PROFILING
