Profiling an impurity solve
###########################

Set ``ED_PROFILE = T`` in the input file to append one block per
completed site solve to ``full_profile.ed``. The default is false.
Use the same setting on every rank of a distributed solve. Only
rank zero writes. Independent site solves use the usual site suffix
before ``.ed`` and record their local work separately.

The header reports the process-local sequence number of profiled
site solves, the mode and the solver rank count. The sequence starts
at one in each new process and counts all sites handled by that
process. Each block starts with fresh counters.

Reading the file
----------------

Each data row has exactly two whitespace-separated columns, ``name``
and ``value``. This is the same long format used by nssDMRG and can be
read directly with a two-column parser. Every operation produces four
names: ``<operation>_time``, ``<operation>_calls``,
``<operation>_sent_bytes`` and ``<operation>_recv_bytes``.

Memory peaks
------------

Each metric is an independent maximum across sectors and ranks.
Unused paths report zero. Rebuilding a sector never adds its size
to the previous sample.

* ``stored_nnz`` and ``factorized_nnz`` count locally stored entries
  once per Hamiltonian build. Explicit zeros occupy slots. Both
  local and remote column lists contribute. FACTORIZED includes
  Hleft, Hright, A, B and any phonon displacement factors.
* ``stored_sparse_matrix_bytes`` and ``factorized_operators_bytes``
  include column indices and real or complex values. They exclude
  row descriptors, maps, work buffers and allocator overhead.
* ``vector_bytes`` and ``local_vector_bytes`` measure one full sector
  vector and one rank's slice in iterative diagonalization.
* ``parpack_nblock`` records the requested ARPACK or PARPACK Nblock.
  ``parpack_vectors_bytes`` estimates local basis storage from the
  product of local vector bytes and Nblock in the same sector.
  Both are zero for simple Lanczos. Internal solver adjustments
  and extra work arrays are excluded.

Timing and traffic
------------------

The ``_time`` value is the largest accumulated wall time on any rank
for that operation. ``_calls`` sums local invocations across ranks.
The byte fields sum logical off-rank payloads across ranks.

Times are inclusive. For example, diagonalization includes sector
construction and iterative products. The ``HxV`` row combines products
across all phases, including Green functions and susceptibilities.
It includes their communication. The solve timer covers bath setup
through bath cleanup, excluding profile reductions and file output.
No profiling barriers are inserted.

Traffic is reported on the vector collective rows only. These cover
distributed transposes, Fock replication, section transfers and block
gathers and scatters. The transpose timer excludes packing and
unpacking. Counts use the actual real or complex element size and
exclude self copies. They omit MPI protocol overhead, partition
metadata, broadcasts, reductions and communication internal to
external solvers. A zero byte count on a phase row therefore says
nothing about the communication performed within that phase.
