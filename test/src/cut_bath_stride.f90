program cut_bath_stride
  USE ED_INPUT_VARS, only: Norb,bath_type,ed_mpi_cut
  USE ED_VARS_GLOBAL, only: Ns
  USE ED_AUX_FUNX, only: get_cut,get_cut_bath_stride
  implicit none
  character(8),parameter :: baths(*)=[character(8)::"normal","hybrid","replica","general"]
  character(8),parameter :: cuts(*)=[character(8)::"imp_bath","balanced"]
  integer                :: ib,ic,Nbath,checks,replicas
  !
  checks = 0
  replicas = 0
  do ib=1,size(baths)
     do ic=1,size(cuts)
        do Norb=1,8
           do Nbath=0,20
              call check_geometry(baths(ib),cuts(ic),Norb,Nbath)
              checks = checks+1
           enddo
        enddo
     enddo
  enddo
  print *, "Checked geometries and whole replicas",checks,replicas
  !
contains
  !
  subroutine check_geometry(bath,cut,no,nb)
    character(*),intent(in) :: bath,cut
    integer,intent(in)      :: no,nb
    integer                 :: stride(no,nb),left(no,nb),right(no,nb)
    integer                 :: nl,nr,a,p,i,width
    !
    ! Reproduce ED_SETUP ordering, including shared hybrid levels.
    ns = no+no*nb
    width = 1
    select case(bath)
    case("normal")
       do a=1,no
          do p=1,nb
             stride(a,p) = no+(a-1)*nb+p
          enddo
       enddo
    case("hybrid")
       ns = no+nb
       do p=1,nb
          stride(:,p) = no+p
       enddo
    case("replica","general")
       width = no
       do p=1,nb
          do a=1,no
             stride(a,p) = no*p+a
          enddo
       enddo
    end select
    !
    bath_type  = bath
    ed_mpi_cut = cut
    call get_cut(nl,nr)
    call get_cut_bath_stride(stride,nl,nr,left,right)
    !
    ! Check the split against all admissible cut positions.
    if(nl+nr/=ns.or.nl<no.or.nr<0.or.mod(nl-no,width)/=0)error stop "invalid cut"
    if(cut=="imp_bath".and.nl/=no)error stop "impurity cut"
    if(cut=="balanced")then
       do i=no,ns,width
          if(abs(2*i-ns)<abs(nl-nr))error stop "unbalanced cut"
          if(abs(2*i-ns)==abs(nl-nr).and.i<nl)error stop "cut tie"
       enddo
    endif
    !
    ! Reconstruct global labels and check physical multiplicities.
    if(any((left==0).eqv.(right==0)))error stop "level assigned twice or missing"
    if(any(left<0.or.left>nl).or.any(right<0.or.right>nr))error stop "local range"
    if(any(merge(left,right+nl,left/=0)/=stride))error stop "global label"
    do i=no+1,nl
       if(count(left==i)/=merge(no,1,bath=="hybrid"))error stop "left multiplicity"
    enddo
    do i=1,nr
       if(count(right==i)/=merge(no,1,bath=="hybrid"))error stop "right multiplicity"
    enddo
    !
    ! Every replica must occupy one side with its orbital order intact.
    if(bath=="replica".or.bath=="general")then
       do p=1,nb
          if(all(left(:,p)>0))then
             if(any(left(:,p)/=no*p+[(a,a=1,no)]))error stop "left replica order"
          else if(all(right(:,p)>0))then
             if(any(right(:,p)/=no*p-nl+[(a,a=1,no)]))error stop "right replica order"
          else
             error stop "split replica"
          endif
          replicas = replicas+1
       enddo
    endif
  end subroutine check_geometry
end program cut_bath_stride
