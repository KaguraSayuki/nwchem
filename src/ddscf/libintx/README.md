# Experimental LibintX CPU backend

This branch provides an opt-in backend for the four-matrix unrestricted Coulomb
and exact-exchange build in molecular DFT. It reuses NWChem's shell-quartet
screening, symmetry factors, integral buffer and Fock contraction. LibintX
evaluates four-center Coulomb integrals for singly contracted Cartesian s and
p shells of up to ten primitives. NWChem evaluates other quartets, including
Cartesian d shells and combined sp shells. Each MPI rank uses one LibintX
thread. The backend currently targets the LINUX64, integer-8 NWChem ABI with
LP64 OpenBLAS. The experiment uses the LibintX CPU MD4 engine.

Build the shared library with CMake using the LibintX checkout at
`dd5bb8b9536c913afea3260a1ef68dae4ce1dc0e`. The branch workflow contains
the complete Ubuntu build, including the NWChem BLAS integer conversion.

```sh
cmake -S src/ddscf/libintx -B "$build" -DLIBINTX_SOURCE="$libintx_src" \
  -DBLA_VENDOR=OpenBLAS -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -march=native -DNDEBUG"
cmake --build "$build" --target nwchem_libintx -j2
export USE_LIBINTX=y LIBINTX_LIBDIR="$build"
```

Enable the backend before the target DFT task with the RTDB setting below.
The default is the native integral engine.

```text
set dft:libintx true
task dft energy
```

`set dft:libintx_verify true` additionally compares labeled components from
one quartet of each angular momentum pattern encountered on each rank per
Fock build to NWChem's native integral engine (absolute tolerance 1e-9).
The output reports the number of quartets evaluated by LibintX and the total
screened quartets delivered to the block iterator, summed over the ranks.

The manual CDFT regression workflow accepts a `benchmark` option. For each rank
count it verifies sampled ERIs on a warmup run, then measures native, LibintX,
LibintX, and native in order. Timed runs use the normal integral path with
verification disabled. Every run checks the final energy and multiplier
differences and starts in a fresh scratch directory.
