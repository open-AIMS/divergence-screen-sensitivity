# Paths of Part 2 on the HPC, sourced with BASE set to the part2 directory on
# scratch. The image is the reanalysis image, verified by its SHA-256.
DIVSENS=$(dirname "$BASE")
SIF="$BASE/image/part2.sif"
SIF_SHA=c2a7b74f9bec3f9bdb8150503c5dd4fd53f8c3d7e7df905d7d46945bca46ff45
LIB="$DIVSENS/lib-bd160b83-part2"
BAYESNEC_SHA=bd160b834d6f
CACHE_ROOT="$BASE/stan-cache/$(echo "$SIF_SHA" | cut -c1-16)"
