!HAMILTONIAN OF PHONONS: W0*(number of phonons) + A*(bdg + b)
  do i=1,Nloc
     iph = (i-1)/(DimUp*MpiQdw) + 1
     htmp = one*w0_ph*(iph - 1)
     Hv(i) = Hv(i) + htmp*vin(i)
     if(A_ph/=0.d0)then
        if(iph<DimPh)then !b acting on |iph+1>
           j = i + DimUp*MpiQdw
           Hv(i) = Hv(i) + A_ph*sqrt(dble(iph))*vin(j)
        endif
        if(iph>1)then !bdg acting on |iph-1>
           j = i - DimUp*MpiQdw
           Hv(i) = Hv(i) + A_ph*sqrt(dble(iph-1))*vin(j)
        endif
     endif
  enddo
