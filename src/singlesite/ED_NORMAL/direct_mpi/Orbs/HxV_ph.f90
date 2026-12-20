!HAMILTONIAN OF PHONONS: W0*(number of phonons)
  do i=1,Nloc
     iph = (i-1)/(DimUp*MpiQdw) + 1
     htmp = one*w0_ph*(iph - 1)
     Hv(i) = Hv(i) + htmp*vin(i)
     if(iph<DimPh)Hv(i) = Hv(i)+A_ph*sqrt(dble(iph))*vin(i+DimUp*MpiQdw)
     if(iph>1)Hv(i) = Hv(i)+A_ph*sqrt(dble(iph-1))*vin(i-DimUp*MpiQdw)
  enddo
