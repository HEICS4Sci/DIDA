#!/bin/sh
DIDAROOT=$PWD
build_dir=build
threads=24

# 如果传入第一个参数，优先用它设置DIDA_PLATFORM，否则用环境变量
if [[ -n "$1" ]]; then
  DIDA_PLATFORM=$1
else
  DIDA_PLATFORM=${DIDA_PLATFORM:-}
fi

# 检查DIDA_PLATFORM是否定义且非空
source ./check.sh

if [[ "$DIDA_PLATFORM" == "x86" ]]; then
  export CC=mpiicx
  export CXX=mpiicpx
  export FC=mpiifx
  # export FFLAGS="-assume byterecl -qopenmp"
  export CFLAGS="-g -O3"
  export CXXFLAGS="-g -O3"
  # export CFLAGS="-g -traceback -fsanitize=address,undefined,memory -fstack-protector-all -fno-omit-frame-pointer"
  # export CXXFLAGS="-g -traceback -fsanitize=address,undefined,memory -fstack-protector-all -fno-omit-frame-pointer"
  export FFLAGS="-assume byterecl -qopenmp -g -O3"
  # export FFLAGS="-assume byterecl -qopenmp -g -traceback -check all"
  export NUMA_ROOT=/apps/support/intel_spr_rocky8.9/spack/0.22.0/opt/spack/linux-rocky8-icelake/gcc-8.5.0/numactl-2.0.14-5u4wdjaronlwnarutc3kvb4qgwl3emdb
  export DNNL_ROOT=/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/dnnl/2024.2
elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
  export CC=mpicc
  export CXX=mpicxx
  export FC=mpifort
  # export FC=mpifort
  # export FFLAGS="-fcheck=bounds -fopenmp"
  export FFLAGS="-fopenmp"
  # export FFLAGS="-v -fopenmp"
elif [[ "$DIDA_PLATFORM" == "sw" ]]; then
  export CC=mpicc
  export CXX=mpicxx
  export FC=mpif90
else
  echo "Unknown DIDA_PLATFORM: $DIDA_PLATFORM"
  exit 1
fi

echo "Set compilers for DIDA_PLATFORM: $DIDA_PLATFORM"
echo "CC=$CC"
echo "CXX=$CXX"
echo "FC=$FC"

### compile ######################################
if [[ -d ${DIDAROOT}/$build_dir ]]; then
  cd ${DIDAROOT}/$build_dir
  make -j $threads

else
### compile ######################################
  echo ' '
  echo ======================================================================
  echo  compile process for whole dida system start.
  echo ======================================================================

  if [[ -d ${DIDAROOT}/$build_dir ]]; then
    rm -r ${DIDAROOT}/$build_dir
  fi
  mkdir ${DIDAROOT}/$build_dir
  cd ${DIDAROOT}/$build_dir
  CMAKE_EXTRA=""
  if [[ "$DIDA_PLATFORM" == "x86" ]]; then
    # FengWu (DA/NN) needs NUMA and oneDNN; same as fengwu_inference/scripts/x86_build.sh
    [[ -n "$NUMA_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DNUMA_ROOT=$NUMA_ROOT"
    [[ -n "$DNNL_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DDNNL_ROOT=$DNNL_ROOT"
  fi
  cmake .. -DDIDA_PLATFORM=$DIDA_PLATFORM $CMAKE_EXTRA
  make -j $threads

  echo ' '
  echo ======================================================================
  echo  compile process for whole dida system complete.
  echo ======================================================================
fi

if [ -e dida.exe ]; then
  echo '     'dida.exe created!
else
  echo '     'dida.exe NOT created!
fi
sleep 1

