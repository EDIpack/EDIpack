### TEST

We test all cases using 2-orbital problems:

* `BATH_TYPE = NORMAL`
    * `ED_MODE = NORMAL`
    * `ED_MODE = SUPERC` including order parameter $\langle c_{a\uparrow}c_{a\downarrow} \rangle$.
    * `ED_MODE = NONSU2` including in-plane magnetization  $S_x$.

* `BATH_TYPE = HYBRID`
    * `ED_MODE = NORMAL`
    * `ED_MODE = SUPERC` including order parameter $\langle c_{a\uparrow}c_{a\downarrow} \rangle$.
    * `ED_MODE = NONSU2` including in-plane magnetization  $S_x$.

* `BATH_TYPE = REPLICA`
    * `ED_MODE = NORMAL`
    * `ED_MODE = SUPERC` including intra and inter-orbital SC order parameter $\langle c_{a\uparrow}c_{b\downarrow} \rangle$.
    * `ED_MODE = NONSU2` icluding excitonic terms $S_0,T_{x,y,z}$.    

* `BATH_TYPE = GENERAL`
    * `ED_MODE = NORMAL`
    * `ED_MODE = SUPERC` including intra and inter-orbital SC order parameter $\langle c_{a\uparrow}c_{b\downarrow} \rangle$.
    * `ED_MODE = NONSU2` icluding excitonic terms $S_0,T_{x,y,z}$.    


Each code includes tests for different options, according to the following options:  
* `ED_SPARSE_H     = T/F` *(sparse or direct solver)*  
* `ED_READ_UMATRIX = T/F` *(interaction controlled by local parameter* `Uloc`,`Ust`,`Jh`,`Jx`,`Jp`  *or read from file)*
* `ED_USE_KANAMORI = T/F` *(either read from file or use* `add_twobody_operator`   *procedure to set the interaction terms)*

###BONUS  
We also provide a quick test of the `EDIpack2ineq` functionalities for a two impurities case, corresponding to AFM doubled unit cell with two atoms. 

###Remark
The are currently no tests with phonons

### SUPERC MPI comparison

Run from the repository root with OpenMPI and the same MPI build of
[SciFortran](https://github.com/SciFortran/SciFortran) for both binaries
(local checkout `$HOME/projects_src/scifor`). The commands below use
Accelerate on macOS. Adjust the final numerical libraries on other hosts.

```bash
set -eo pipefail
work=$(mktemp -d)
for rev in master HEAD; do
    mkdir "$work/$rev"
    git rev-parse "$rev" > "$work/$rev.sha"
    git archive "$rev" | tar -x -C "$work/$rev"
    b="$work/$rev-build"
    cmake -S "$work/$rev" -B "$b" -DUSE_MPI=ON -DWITH_INEQ=OFF \
        -DCMAKE_Fortran_COMPILER="$(command -v mpif90)"
    cmake --build "$b" --target edipack -j6
    mpif90 -O2 -cpp -D_MPI -ffree-line-length-none -J"$b" \
        -I"$b/include/edipack" $(pkg-config --cflags scifor) \
        test/src/COMMON.f90 test/src/compare_superc.f90 "$b/libedipack.a" \
        -L"$(pkg-config --variable=libdir scifor)" -lscifor \
        -framework Accelerate -o "$work/$rev.x"
done
python3 test/compare_superc.py "$work/master.x" "$work/HEAD.x" \
    "$work/small" --ranks 1 2 4 --repeat 3
python3 test/compare_superc.py "$work/master.x" "$work/HEAD.x" \
    "$work/large" --extended --ranks 2
```

Each solve starts in a fresh directory using the two-orbital SUPERC
inputs, stored Hamiltonian, 128 frequencies per axis and a dense
threshold of 32. The extended run uses four hybrid sites or three
bath entries for the other geometries to exercise distinct cuts.

Compare each cut with master at the same rank count and repetition.
Inspect errors.dat for absolute maxima and relative Euclidean norms
(NA for zero reference norm). The sector comparison uses the levels
printed by the solver. G, F, Sigma and SigmaA include all orbital
entries at positive Matsubara frequencies. The script checks matching
indices, finite values and identical baths. Numerical differences are
reported without a universal pass threshold.

timing.dat reports the median of the maximum rank time in ed_solve,
including Green functions and observables. Initialization, getters and
MPI startup are excluded. Small local runs mainly probe overhead.
