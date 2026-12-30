Hamiltonian Direct :math:`H\times\vec{v}`
==============================================

In the module :f:mod:`ED_HAMILTONIAN_NORMAL_DIRECT_HXV` we implement
the direct, i.e. on-the-fly, sector Hamiltonian-input vector product
:math:`\vec{w} = H\times \vec{v}`.
Different implementations are available according to the value of 
:f:var:`ed_total_ud`, distinguishing between conservation of total
or orbital resolved spin occupations and the serial or parallel case.
   

With ``ED_TOTAL_UD=T``, ``ED_HXV=halo`` selects a direct MPI product
that exchanges only the required remote down-spin columns. The
ordinary down-spin hopping still uses two distributed transposes
per oscillator slice. Both ``direct`` and ``sparse`` retain their
transpose-based spin products. There is no stored halo variant.

The halo layout supports normal, hybrid, replica and general baths,
including phonon density coupling and orbital mixing. Complex
displacement matrices require ``CMPLX_NORMAL=ON``. In serial, halo
uses the ordinary direct product. Dense sectors are unchanged.
The profiler records peer exchanges under ``halo`` and includes
the initial request exchange in ``build_sector_H``.

.. f:automodule::  ed_hamiltonian_normal_direct_hxv

