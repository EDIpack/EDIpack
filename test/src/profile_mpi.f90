! Run on two ranks in a clean working directory.
program profile_mpi
  use MPI
  use ED_MPI
  use ED_PROFILING
  use ED_OPERATORS, only: profile_sector_storage
  use ED_VARS_GLOBAL, only: spH0,HXV_STORED
  use ED_INPUT_VARS, only: ed_mode
  use ED_SPARSE_MATRIX
  implicit none
  integer                 :: rank,np,ierr,unit,i,step
  integer(8)              :: expected,value
  type(sparse_matrix_csr),allocatable :: coupling(:)
  real(8)                 :: seconds,global(3)
  real(8),allocatable     :: local(:)
  complex(8)              :: x(2,1),y(2,1)
  character(128)          :: line
  character(32)           :: name
  !
  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD,rank,ierr)
  call MPI_Comm_size(MPI_COMM_WORLD,np,ierr)
  if(np/=2)error stop "profile_mpi: requires two ranks"
  allocate(local(2-rank))
  global = 1d0
  x = 1d0
  !
  ! One remote complex coefficient per rank. Only rank one owns
  ! a remote real coefficient in the rooted transfers.
  call profile_begin()
  ! Rank one owns one local and one remote entry. A repeated
  ! insertion cancels the diagonal value but retains its slot.
  ed_mode = "superc"
  call sp_set_mpi_matrix(MPI_COMM_WORLD,spH0,rank+1,rank+1,rank)
  call sp_init_matrix(MPI_COMM_WORLD,spH0,2)
  call sp_insert_element(MPI_COMM_WORLD,spH0,(1d0,0d0),rank+1,rank+1)
  call sp_insert_element(MPI_COMM_WORLD,spH0,(-1d0,0d0),rank+1,rank+1)
  if(rank==1)call sp_insert_element(MPI_COMM_WORLD,spH0,(0d0,1d0),2,1)
  call profile_sector_storage(HXV_STORED,coupling)
  call profile_sector_storage(HXV_STORED,coupling)
  call sp_delete_matrix(MPI_COMM_WORLD,spH0)
  call vector_transpose_MPI(MPI_COMM_WORLD,2,2,x,y)
  call scatter_sections_MPI(MPI_COMM_WORLD,global,local)
  call gather_sections_MPI(MPI_COMM_WORLD,local,global)
  call allgather_sections_MPI(MPI_COMM_WORLD,local,global)
  call profile_finish(MPI_COMM_WORLD,"_test","normal")
  call profile_begin()
  call profile_finish(MPI_COMM_WORLD,"_test","normal")
  !
  if(rank==0)then
     open(newunit=unit,file="full_profile_test.ed",status="old")
     do step=1,2
        read(unit,'(A)')line
        read(unit,'(A)')line
        do i=1,4*p_scatter
           read(unit,*)name,seconds
           expected = 0
           if(index(name,"_sent_bytes")>0.or.index(name,"_recv_bytes")>0)then
              if(step==1)then
                 if(index(name,"transpose_")==1)expected=32
                 if(index(name,"gatherv_")==1.or.index(name,"scatterv_")==1)expected=8
                 if(index(name,"allgatherv_")==1)expected=24
              endif
              if(int(seconds,8)/=expected)error stop "profile_mpi: incorrect payload"
           elseif(index(name,"_calls")>0)then
              if(step==1.and.index(name,"transpose")>0.and.int(seconds,8)/=2)&
                   error stop "profile_mpi: wrong call count"
              if(step==2.and.int(seconds,8)/=0.and.index(name,"solve")==0)&
                   error stop "profile_mpi: stale calls"
           endif
           if(.not.(seconds>=0d0))error stop "profile_mpi: invalid time"
        enddo
        do i=1,8
           read(unit,*)name,value
           expected = 0
           if(step==1.and.name=="stored_nnz")expected = 2
           if(step==1.and.name=="stored_sparse_matrix_bytes")expected = 2*(storage_size(i)+storage_size(x))/8
           if(value/=expected)error stop "profile_mpi: incorrect memory peak"
        enddo
        read(unit,'(A)')line
     enddo
     close(unit)
  endif
  call MPI_Finalize(ierr)
end program profile_mpi
