MODULE ED_RDM_NONSU2
  !:synopsis: Routines for Reduced Density Matrix calculation, :code:`NONSU2` case
  USE SF_CONSTANTS, only:zero,pi,xi
  USE SF_IOTOOLS, only:free_unit,reg,txtfy
  USE SF_ARRAYS, only: arange
  USE SF_LINALG
  USE ED_INPUT_VARS
  USE ED_VARS_GLOBAL
  USE ED_AUX_FUNX
  USE ED_EIGENSPACE
  USE ED_SETUP
  USE ED_SECTOR
  USE ED_BATH
  USE ED_HAMILTONIAN_NONSU2
  implicit none
  private
  !
  ! Collectively recover the saved states in global Fock order.
  ! On rank zero trace all bath levels and phonons irrespective of
  ! ED_MPI_CUT. Return the replicated (4**Norb,4**Norb) matrix
  ! in impurity order 1 + up + 2**Norb*down.
  public :: imp_rdm_nonsu2
  !
contains
  !
  subroutine imp_rdm_nonsu2()
    type(sector)           :: basis
    complex(8),allocatable :: v_state(:)
    integer,allocatable    :: bath(:)
    integer                :: istate,isector,i,j,ii,jj,ib,lenBath,iph,offset
    integer                :: iu,id,ju,jd,phase,nBup,mask
    real(8)                :: Egs,e_state,peso
    !
    if(zeta_function<=0d0)error stop "imp_rdm_nonsu2: invalid zeta_function"
    mask = 2**Norb-1
    Egs  = state_list%emin
    !
    !IMPURITY DENSITY MATRIX
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")&
         "DEBUG observables_nonsu2: eval impurity density matrix \rho_IMP = Tr_BATH(\rho)"
#endif
    if(allocated(impurity_density_matrix))deallocate(impurity_density_matrix)
    allocate(impurity_density_matrix(4**Norb,4**Norb))
    impurity_density_matrix=zero

    do istate=1,state_list%size
       !
       isector = es_return_sector(state_list,istate)
       e_state =  es_return_energy(state_list,istate)
       v_state =  es_return_cvec(state_list,istate)
       !
       peso = 1.d0
       if(finiteT)peso=exp(-beta*(e_state-Egs))
       peso = peso/zeta_function
       !
       if(MpiMaster)then

          call build_sector(isector,basis,itrace=.true.)
          ! Equal bath occupations require equal impurity charge.
          do ii=0,4**Norb-1
             iu = iand(ii,mask)
             id = shiftr(ii,Norb)
             do jj=0,4**Norb-1
                if(popcnt(ii)/=popcnt(jj))cycle
                ju = iand(jj,mask)
                jd = shiftr(jj,Norb)
                call sp_return_intersection(basis%H(1)%sp,ii,jj,bath,lenBath)
                do ib=1,lenBath
                   i = binary_search(basis%H(1)%map,iu+shiftl(id,Ns)+shiftl(bath(ib),Norb))
                   j = binary_search(basis%H(1)%map,ju+shiftl(jd,Ns)+shiftl(bath(ib),Norb))
                   if(min(i,j)==0)error stop "imp_rdm_nonsu2: inconsistent bath map"
                   ! Move bath up past impurity down in bra and ket.
                   nBup = popcnt(ibits(bath(ib),0,Ns-Norb))
                   phase = (-1)**(nBup*(popcnt(id)+popcnt(jd)))
                   do iph=1,basis%DimPh
                      offset = (iph-1)*basis%DimEl
                      impurity_density_matrix(ii+1,jj+1) = impurity_density_matrix(ii+1,jj+1) &
                           + peso*phase*v_state(i+offset)*conjg(v_state(j+offset))
                   enddo
                enddo
             enddo
          enddo
          call delete_sector(basis)
       endif
       !
       if(allocated(v_state))deallocate(v_state)
       !
    enddo
#ifdef _MPI
    if(MpiStatus)call Bcast_MPI(MpiComm,impurity_density_matrix)
#endif
    !Useful prints to test:
    if(MPIMASTER .and. ed_verbose>2)then
       if(Norb==1)then
          write(LOGfile,*)"RDM:"
          do i=1,4**Norb
             write(LOGfile,"(*(F5.2,1x))")(dreal(impurity_density_matrix(i,j)),j=1,4**Norb)
          enddo
#ifdef _DEBUG
          ! Cfr Eq. 4 in Mod Phys Lett B 2013 27:05
          write(LOGfile,*)1-ed_dens_up(1)-ed_dens_dw(1)+ed_docc(1),abs(1-ed_dens_up(1)-ed_dens_dw(1)+ed_docc(1)-impurity_density_matrix(1,1))
          write(LOGfile,*)ed_dens_up(1)-ed_docc(1),abs(ed_dens_up(1)-ed_docc(1)-impurity_density_matrix(2,2))
          write(LOGfile,*)ed_dens_dw(1)-ed_docc(1),abs(ed_dens_dw(1)-ed_docc(1)-impurity_density_matrix(3,3))
          write(LOGfile,*)ed_docc(1),abs(ed_docc(1)-impurity_density_matrix(4,4))
#endif
       endif
    endif
    !
#ifdef _DEBUG
    if(ed_verbose>2)write(Logfile,"(A)")""
#endif
  end subroutine imp_rdm_nonsu2






end MODULE ED_RDM_NONSU2
