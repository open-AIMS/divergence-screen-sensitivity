# Paths of Part 3 on the HPC, sourced with BASE set to an analysis directory on
# scratch. Every analysis run through hpc/part3-hpc.sh uses Part 2's image. The
# stored analyses (Parts 3-5 and the log-axis refit) keep the bd160b83 library,
# so that a task of theirs run again matches their stored outputs; every other
# analysis loads the production library that hpc/lib-build.sh installs.
DIVSENS=$(dirname "$BASE")
SIF="$DIVSENS/part2/image/part2.sif"
SIF_SHA=c2a7b74f9bec3f9bdb8150503c5dd4fd53f8c3d7e7df905d7d46945bca46ff45
case "$(basename "$BASE")" in
  part3|part4|part5|logaxis)
    BAYESNEC_SHA=bd160b834d6f3b9343c470ff1c4b3a76af917c40
    LIB="$DIVSENS/lib-bd160b83-part2" ;;
  *)
    BAYESNEC_SHA=d7dc65e81876b3bf5e8e6a8635cfcf30aa4e534d
    LIB="$DIVSENS/lib-$(echo "$BAYESNEC_SHA" | cut -c1-8)" ;;
esac
CACHE_ROOT="$BASE/stan-cache/$(echo "$SIF_SHA" | cut -c1-16)"
FITS="$DIVSENS/fits"
