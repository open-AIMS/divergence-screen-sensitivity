# Paths of Part 3 on the HPC, sourced with BASE set to the part3 directory on
# scratch. Every analysis run through hpc/part3-hpc.sh uses Part 2's image and
# the production bayesnec library that hpc/lib-build.sh installs.
DIVSENS=$(dirname "$BASE")
SIF="$DIVSENS/part2/image/part2.sif"
SIF_SHA=c2a7b74f9bec3f9bdb8150503c5dd4fd53f8c3d7e7df905d7d46945bca46ff45
BAYESNEC_SHA=d7dc65e81876b3bf5e8e6a8635cfcf30aa4e534d
LIB="$DIVSENS/lib-$(echo "$BAYESNEC_SHA" | cut -c1-8)"
CACHE_ROOT="$BASE/stan-cache/$(echo "$SIF_SHA" | cut -c1-16)"
FITS="$DIVSENS/fits"
