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
  # AddressSanitizer：ENABLE_ASAN=1 时打开（仅对 dida.exe 与 da/fengwu 静态库，不用于 libperlin.so，避免 DSO 链接错误）
  if [[ -n "${ENABLE_ASAN}" ]] && [[ "${ENABLE_ASAN}" != "0" ]]; then
    export CFLAGS="-g -O1"
    export CXXFLAGS="-g -O1"
    export FFLAGS="-assume byterecl -qopenmp -g -O1"
    echo "AddressSanitizer enabled (ENABLE_ASAN=$ENABLE_ASAN), pass -DENABLE_ASAN=ON to cmake"
  else
    export CFLAGS="-g -O3"
    export CXXFLAGS="-g -O3"
    export FFLAGS="-assume byterecl -qopenmp -g -O3"
  fi
  export NUMA_ROOT=/apps/support/intel_spr_rocky8.9/spack/0.22.0/opt/spack/linux-rocky8-icelake/gcc-8.5.0/numactl-2.0.14-5u4wdjaronlwnarutc3kvb4qgwl3emdb
  export DNNL_ROOT=/apps/support/intel_spr_rocky8.9/oneapi/2024.2.0/dnnl/2024.2
elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
  export CC=mpicc
  export CXX=mpicxx
  export FC=mpifort
  # export FFLAGS="-fcheck=bounds -fopenmp"
  export FFLAGS="-fopenmp"
  # FengWu (DA/NN) 920F: NUMA、oneDNN、CBLAS(KBLAS)、可选 KSVML；路径与 fengwu_inference-pxy/scripts 一致
  export NUMA_ROOT=${NUMA_ROOT:-/usr}
  export DNNL_ROOT=${DNNL_ROOT:-/usr/local}
  # 仅当存在时设默认，否则由 CMake find_library 查找
  [[ -z "$CBLAS_LIBRARY" ]] && [[ -e /root/HPCKit/25.2.0/kml/gcc/lib/sme/kblas/multi/libkblas.so ]] && export CBLAS_LIBRARY=/root/HPCKit/25.2.0/kml/gcc/lib/sme/kblas/multi/libkblas.so
  [[ -z "$KSVML_ROOT" ]] && [[ -d /root/HPCKit/25.2.0/kml/gcc/lib/sve ]] && export KSVML_ROOT=/root/HPCKit/25.2.0/kml/gcc/lib/sve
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
    # FengWu (DA/NN): NUMA、oneDNN，与 fengwu_inference-pxy/scripts/x86_build.sh 一致
    [[ -n "$NUMA_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DNUMA_ROOT=$NUMA_ROOT"
    [[ -n "$DNNL_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DDNNL_ROOT=$DNNL_ROOT"
    [[ -n "${ENABLE_ASAN}" ]] && [[ "${ENABLE_ASAN}" != "0" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DENABLE_ASAN=ON"
  elif [[ "$DIDA_PLATFORM" == "kp" ]]; then
    # FengWu (DA/NN) 920F: NUMA、oneDNN、CBLAS、KSVML
    [[ -n "$NUMA_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DNUMA_ROOT=$NUMA_ROOT"
    [[ -n "$DNNL_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DDNNL_ROOT=$DNNL_ROOT"
    [[ -n "$CBLAS_LIBRARY" ]] && [[ -e "$CBLAS_LIBRARY" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DCBLAS_LIBRARY=$CBLAS_LIBRARY"
    [[ -n "$KSVML_ROOT" ]] && [[ -d "$KSVML_ROOT" ]] && CMAKE_EXTRA="$CMAKE_EXTRA -DKSVML_ROOT=$KSVML_ROOT"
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

