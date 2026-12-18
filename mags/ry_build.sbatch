#!/bin/bash
# Build the mag-research graph builder and solver, then try both on three small samples.
#SBATCH --account=def-rec3141
#SBATCH --time=1:30:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=/project/6043541/rec3141/sniffer/logs/ry_build.log
set -eo pipefail
P=/project/6043541/rec3141/sniffer; module load StdEnv/2023 python/3.11 scipy-stack rust/1.91.0; cd $P/ry
[ -d env ] || python -m venv --system-site-packages env; . env/bin/activate; python -c 'import numba' 2>/dev/null || pip install --no-index numba; python -c 'import numpy,scipy,pandas,numba; print(numpy.__version__,scipy.__version__,pandas.__version__,numba.__version__)'
# bm-graph links libdeflate statically, and the cluster modules may only have the shared library.
if [ ! -s deflate/lib/libdeflate.a ]; then cmake -S libdeflate-1.22 -B $SLURM_TMPDIR/ld -DCMAKE_BUILD_TYPE=Release -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_INSTALL_PREFIX=$P/ry/deflate && cmake --build $SLURM_TMPDIR/ld --target install; fi
export RUSTFLAGS="-L native=$P/ry/deflate/lib"
export CARGO_HOME=$P/ry/cargo; for c in bm-graph bm-onephase bm-scg-m4; do (cd repo/crates/$c && cargo build --release --locked); done
bash $P/ry/ry_all.sh $P/ry/smoke $P/ry/smoke_out; tail -qn 3 $P/ry/smoke_out/*.log; cut -f1 $P/ry/smoke_out/bins/contigs.paths.tsv | sed 's/_c.*//' | sort | uniq -c
