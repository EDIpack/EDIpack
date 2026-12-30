MODULE ED_NORMAL_SPIN_MPI
  USE ED_HAMILTONIAN_NORMAL_COMMON
  USE ED_MPI, only: vector_transpose_MPI
  implicit none
  private
  !
  ! Build replicated signed source indices for the active NORMAL
  ! sector. Only MPI direct and stored with ED_TOTAL_UD=T use them.
  ! Zero denotes a forbidden transition. Reject spin changes and
  ! missing sources. Release the maps before changing sectors.
  public :: build_spin_maps,delete_spin_maps
  !
  ! For oscillator output n=1..DimPh accumulate orbital mixing and
  ! interactions in local Hv and transposed Hvt. Vin and Hv contain
  ! DimPh local slices of DimUp*mpiQdw entries. vt is overwritten,
  ! Hvt retains the Down contribution. Both have DimDw*mpiQup
  ! entries. Call collectively before the shared inverse transpose.
  public :: apply_spin_MPI
  !
  integer,allocatable :: up_source(:,:,:),dw_source(:,:,:)
  integer,allocatable :: up_term(:,:),dw_term(:,:)
  logical             :: mixed_ph=.false.

contains

  subroutine build_spin_maps()
    integer :: spin,a,b,row,state,tmp,dest,col
    integer :: line,op,orb(4),sigma(4),parity
    real(8) :: s1,s2
    logical :: allowed
    !
    if(.not.Hsector%status.or..not.ed_total_ud)error stop "build_spin_maps: invalid sector"
    !
    ! Preserve the serial sundry sequence c_l, cd_j, c_k, cd_i
    ! within each spin, including contractions and same-spin terms.
    if(allocated(coulomb_sundry))then
       allocate(up_term(DimUp,size(coulomb_sundry)),dw_term(DimDw,size(coulomb_sundry)))
       up_term = 0
       dw_term = 0
       do line=1,size(coulomb_sundry)
          associate(term=>coulomb_sundry(line))
            orb   = [term%c_l(1),term%cd_j(1),term%c_k(1),term%cd_i(1)]
            sigma = [term%c_l(2),term%cd_j(2),term%c_k(2),term%cd_i(2)]
          end associate
          if(any(orb<1.or.orb>Norb).or.any(sigma<1.or.sigma>2))&
               error stop "build_spin_maps: invalid sundry operator"
          if(sigma(1)+sigma(3)/=sigma(2)+sigma(4))&
               error stop "build_spin_maps: sundry changes spin"
          do spin=1,2
             associate(map=>Hsector%H(spin)%map)
               do row=1,size(map)
                  state = map(row)
                  parity = 1
                  allowed = .true.
                  do op=1,4
                     if(sigma(op)/=spin)cycle
                     if(mod(op,2)==1)then
                        call c(orb(op),state,tmp,s1,allowed)
                     else
                        call cdg(orb(op),state,tmp,s1,allowed)
                     endif
                     if(.not.allowed)exit
                     state = tmp
                     parity = parity*nint(s1)
                  enddo
                  if(.not.allowed)cycle
                  col = binary_search(map,state)
                  if(col<1.or.col>size(map))error stop "build_spin_maps: missing sundry source"
                  if(spin==1)up_term(row,line) = parity*col
                  if(spin==2)dw_term(row,line) = parity*col
               enddo
             end associate
          enddo
       enddo
    endif
    !
    ! Kanamori and off-diagonal phonons share the same bilinears.
    if(DimPh>1)then
       do a=2,Norb
          if(any(g_ph(:a-1,a)/=zero))mixed_ph = .true.
       enddo
    endif
    if(Norb<2.or..not.(mixed_ph.or.any(Jx_internal/=0d0).or.any(Jp_internal/=0d0)))return
    allocate(up_source(DimUp,Norb,Norb),dw_source(DimDw,Norb,Norb))
    up_source = 0
    dw_source = 0
    !
    ! Match the row convention of direct/HxV_non_local.
    ! Apply cdag(a)c(b) to the output ket to find its source.
    do b=1,Norb
       do a=1,Norb
          if(a==b)cycle
          do spin=1,2
             associate(map=>Hsector%H(spin)%map)
               do row=1,size(map)
                  state = map(row)
                  if(btest(state,a-1).or..not.btest(state,b-1))cycle
                  call c(b,state,tmp,s1)
                  call cdg(a,tmp,dest,s2)
                  col = binary_search(map,dest)
                  if(col<1.or.col>size(map))error stop "build_spin_maps: missing source"
                  if(spin==1)up_source(row,a,b) = nint(s1*s2)*col
                  if(spin==2)dw_source(row,a,b) = nint(s1*s2)*col
               enddo
             end associate
          enddo
       enddo
    enddo
  end subroutine build_spin_maps


  subroutine delete_spin_maps()
    if(allocated(up_source))deallocate(up_source,dw_source)
    if(allocated(up_term))deallocate(up_term,dw_term)
    mixed_ph = .false.
  end subroutine delete_spin_maps


  subroutine apply_spin_MPI(n,vin,Hv,vt,Hvt)
    integer,intent(in)       :: n
#ifdef _CMPLX_NORMAL
    complex(8),intent(in)    :: vin(:)
    complex(8),intent(inout) :: Hv(:),vt(:),Hvt(:)
    complex(8),allocatable   :: Cup(:)
    complex(8)               :: g
#else
    real(8),intent(in)       :: vin(:)
    real(8),intent(inout)    :: Hv(:),vt(:),Hvt(:)
    real(8),allocatable      :: Cup(:)
    real(8)                  :: g
#endif
    integer                  :: a,b,row,src,offset,jup,jdw,line
    integer                  :: m,i_start,i_end
    !
    if(.not.allocated(up_source).and..not.allocated(up_term))return
    m = DimUp*mpiQdw
    if(n<1.or.n>DimPh.or.size(vin)/=m*DimPh.or.size(Hv)/=size(vin))&
         error stop "apply_spin_MPI: invalid local slice"
    if(size(vt)/=DimDw*mpiQup.or.size(Hvt)/=size(vt))&
         error stop "apply_spin_MPI: invalid transposed slice"
    i_start = 1+(n-1)*m
    i_end = n*m
    allocate(Cup(m))
    !
    ! Combine both oscillator neighbours before moving Down.
    ! Use the adjoint hop from the output row for complex G.
    if(mixed_ph)then
       Cup = zero
       if(n>1)Cup = sqrt(dble(n-1))*vin(i_start-m:i_end-m)
       if(n<DimPh)Cup = Cup+sqrt(dble(n))*vin(i_start+m:i_end+m)
       call vector_transpose_MPI(MpiComm,DimUp,DimDw,Cup,vt)
       do b=1,Norb
          do a=1,Norb
             if(a==b.or.g_ph(b,a)==zero)cycle
             g = g_ph(b,a)
             do jdw=1,mpiQdw
                offset = (jdw-1)*DimUp
                do row=1,DimUp
                   src = up_source(row,a,b)
                   if(src==0)cycle
                   Hv(i_start-1+offset+row) = Hv(i_start-1+offset+row) + &
                        g*sign(1,src)*Cup(offset+abs(src))
                enddo
             enddo
             do jup=1,mpiQup
                offset = (jup-1)*DimDw
                do row=1,DimDw
                   src = dw_source(row,a,b)
                   if(src==0)cycle
                   Hvt(offset+row) = Hvt(offset+row)+g*sign(1,src)*vt(offset+abs(src))
                enddo
             enddo
          enddo
       enddo
    endif
    !
    ! A general ordered string has one signed source per spin.
    if(allocated(up_term))then
       do line=1,size(up_term,2)
          if(.not.any(up_term(:,line)/=0).or..not.any(dw_term(:,line)/=0))cycle
          Cup = zero
          do jdw=1,mpiQdw
             offset = (jdw-1)*DimUp
             do row=1,DimUp
                src = up_term(row,line)
                if(src==0)cycle
                Cup(offset+row) = sign(1,src)*vin(i_start-1+offset+abs(src))
             enddo
          enddo
          call vector_transpose_MPI(MpiComm,DimUp,DimDw,Cup,vt)
          do jup=1,mpiQup
             offset = (jup-1)*DimDw
             do row=1,DimDw
                src = dw_term(row,line)
                if(src==0)cycle
                Hvt(offset+row) = Hvt(offset+row) + &
                     coulomb_sundry(line)%U*sign(1,src)*vt(offset+abs(src))
             enddo
          enddo
       enddo
    endif
    !
    ! One transpose per active ordered pair for both Hund channels.
    if(allocated(up_source))then
       do b=1,Norb
          do a=1,Norb
             if(a==b)cycle
             if(Jx_internal(a,b)==0d0.and.Jp_internal(a,b)==0d0)cycle
             ! Only replicated maps may decide whether to skip a collective.
             if(.not.any(up_source(:,a,b)/=0))cycle
             if(.not.any(dw_source(:,a,b)/=0))cycle
             !
             ! Up bilinear on all local Down columns of this phonon slice.
             Cup = zero
             do jdw=1,mpiQdw
                offset = (jdw-1)*DimUp
                do row=1,DimUp
                   src = up_source(row,a,b)
                   if(src==0)cycle
                   Cup(offset+row) = sign(1,src)*vin(i_start-1+offset+abs(src))
                enddo
             enddo
             call vector_transpose_MPI(MpiComm,DimUp,DimDw,Cup,vt)
             !
             ! Spin exchange moves Down in the opposite direction.
             ! Pair hopping moves both spins in the same direction.
             do jup=1,mpiQup
                offset = (jup-1)*DimDw
                do row=1,DimDw
                   src = dw_source(row,b,a)
                   if(src/=0)Hvt(offset+row) = Hvt(offset+row) + &
                        Jx_internal(a,b)*sign(1,src)*vt(offset+abs(src))
                   src = dw_source(row,a,b)
                   if(src/=0)Hvt(offset+row) = Hvt(offset+row) + &
                        Jp_internal(a,b)*sign(1,src)*vt(offset+abs(src))
                enddo
             enddo
          enddo
       enddo
    endif
    deallocate(Cup)
  end subroutine apply_spin_MPI

end MODULE ED_NORMAL_SPIN_MPI
