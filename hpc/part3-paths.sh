# Paths of Part 3 on the HPC, sourced with BASE set to the part3 directory on
# scratch. Part 3 uses the image and bayesnec library installed for Part 2.
DIVSENS=$(dirname "$BASE")
SIF="$DIVSENS/part2/image/part2.sif"
SIF_SHA=c2a7b74f9bec3f9bdb8150503c5dd4fd53f8c3d7e7df905d7d46945bca46ff45
LIB="$DIVSENS/lib-bd160b83-part2"
CACHE_ROOT="$BASE/stan-cache/$(echo "$SIF_SHA" | cut -c1-16)"
FITS="$DIVSENS/fits"
